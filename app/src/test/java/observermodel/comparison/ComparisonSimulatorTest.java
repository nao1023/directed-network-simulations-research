package observermodel.comparison;

import observermodel.spir.network.CompactGraph;
import org.junit.jupiter.api.Test;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class ComparisonSimulatorTest {
    @Test void ratesRecoverAllRatiosAndProbabilities() {
        for(double l:new double[]{1,2})for(double m:new double[]{1,2,3})for(double p:new double[]{0,.01,.3,.8,.95,.99}) {
            double[] r=MatchedRates.rates(p,l,m);
            assertEquals(p,MatchedRates.probability(r[0],r[1],r[2],r[3]),1e-12);
            if(p>0)assertEquals(l,r[0]/r[1],1e-12);assertEquals(m,r[2]/r[3],1e-12);
        }
    }
    @Test void simpleConfigurationPreservesRequestedMeanAndBounds() {
        for(int k:new int[]{4,8}) {
            var generated=StudyGraphs.scaleFree(1000,k,new SplittableRandom(123+k));
            generated.graph().validateSimple();assertEquals(k,generated.graph().meanDegree());
            for(int u=0;u<1000;u++){assertTrue(generated.graph().degree(u)>=k/2);assertTrue(generated.graph().degree(u)<=31);}
            var other=StudyGraphs.scaleFree(1000,k,new SplittableRandom(123+k));
            for(int u=0;u<1000;u++)for(int arc=generated.graph().arcStart(u);arc<generated.graph().arcEnd(u);arc++)
                assertEquals(generated.graph().neighborAtArc(arc),other.graph().neighborAtArc(arc));
        }
    }
    @Test void asymmetricNoObserverProcessMatchesAnalyticEdgeProbability() {
        var graph=CompactGraph.fromEdges(2,new int[]{0},new int[]{1},1);var sim=new ComparisonSimulator(graph);
        double[] rates=MatchedRates.rates(.6,2,3);double sum=0;
        for(int seed=0;seed<20000;seed++)sum+=sim.simulate(true,new boolean[2],ComparisonSimulator.Policy.NONE,
                rates[0],rates[1],rates[2],rates[3],1,seed,null).recovered();
        assertEquals(1.6,sum/20000,.012);
    }
    @Test void zeroRateMultipleSeedsAndQuarantineRemainSeparateFromHealth() {
        var graph=CompactGraph.fromEdges(4,new int[]{0,1,2},new int[]{1,2,3},3);var sim=new ComparisonSimulator(graph);
        boolean[] obs={false,true,false,false};
        for(var policy:ComparisonSimulator.Policy.values())for(boolean spir:new boolean[]{false,true}) {
            var result=sim.simulate(spir,obs,policy,0,0,.5,1.5,2,7,null);
            assertEquals(2,result.recovered());assertEquals(0,result.transmissions());
            assertFalse(Arrays.stream(result.initialNodes()).anyMatch(i->obs[i]));
        }
        sim.simulate(false,obs,ComparisonSimulator.Policy.QUARANTINE,0,0,1,1,3,5,null);
        assertEquals(0,sim.stateAt(1));assertTrue(sim.quarantined(1));
    }
    @Test void selfOnsetAlwaysQuarantinesAndAdviceStacksPerRecognition() {
        var graph=CompactGraph.fromEdges(4,new int[]{0,1,1},new int[]{1,2,3},3);var sim=new ComparisonSimulator(graph);
        boolean[] obs={false,true,false,false};boolean selfFound=false,multipleFound=false;
        for(long seed=0;seed<2000;seed++) {
            var result=sim.simulate(true,obs,ComparisonSimulator.Policy.ADVICE,10,2,.5,1.5,1,seed,null);
            if(result.selfDetections()>0){selfFound=true;assertTrue(sim.quarantined(1));}
            if(sim.adviceCount(0)>=2||sim.adviceCount(2)>=2||sim.adviceCount(3)>=2)multipleFound=true;
            assertEquals(result.recovered(),1+result.transmissions());
        }
        assertTrue(selfFound);assertTrue(multipleFound);
    }
    @Test void allPoliciesAgreeWithIndependentSmallSystemCtmc() {
        var graph=CompactGraph.fromEdges(4,new int[]{0,1,2,3},new int[]{1,2,3,0},4);
        boolean[] obs={false,true,false,false};
        for(var policy:ComparisonSimulator.Policy.values()) {
            boolean[] observers=policy==ComparisonSimulator.Policy.NONE?new boolean[4]:obs;
            var exact=new Reference(graph,observers,policy,1.4,.7,1.5,.5);
            double expected=0;int eligible=0;
            for(int seed=0;seed<4;seed++)if(!observers[seed]) {
                int[] health=new int[4];health[seed]=1;
                expected+=exact.solve(new RefState(health,0,new int[4]));eligible++;
            }
            expected/=eligible;var sim=new ComparisonSimulator(graph);double measured=0;
            for(int seed=0;seed<30000;seed++)measured+=sim.simulate(true,observers,policy,1.4,.7,1.5,.5,1,seed,null).recovered();
            assertEquals(expected,measured/30000,.035,policy.toString());
        }
    }
    @Test void twoObserversAndSirAlsoAgreeWithIndependentCtmc() {
        var graph=CompactGraph.fromEdges(4,new int[]{0,0,1,2,3},new int[]{1,2,2,3,0},5);
        for(boolean spir:new boolean[]{false,true})for(var policy:ComparisonSimulator.Policy.values()) {
            boolean[] obs=policy==ComparisonSimulator.Policy.NONE?new boolean[4]:new boolean[]{false,true,true,false};
            var ref=new Reference(graph,obs,policy,1.4,.7,1.5,.5);ref.spir=spir;
            double expected=0;int available=0;
            for(int u=0;u<4;u++)if(!obs[u]){int[] h=new int[4];h[u]=spir?1:2;RefState s=new RefState(h,0,new int[4]);
                expected+=spir?ref.solve(s):ref.recognize(s,u);available++;}
            expected/=available;var sim=new ComparisonSimulator(graph);double sum=0;
            for(int seed=0;seed<25000;seed++)sum+=sim.simulate(spir,obs,policy,1.4,.7,1.5,.5,1,seed,null).recovered();
            assertEquals(expected,sum/25000,.035,spir+" "+policy);
        }
    }
    @Test void fullBookkeepingScanAfterEveryEventAndAcrossReuse() {
        var graph=CompactGraph.fromEdges(5,new int[]{0,0,1,1,2,3,4},new int[]{1,2,2,3,3,4,0},7);
        boolean[] obs={false,true,true,false,false};var sim=new ComparisonSimulator(graph);
        var listener=new ComparisonSimulator.Listener(){@Override public void afterEvent(double time){sim.verifyBookkeeping();}};
        for(var policy:ComparisonSimulator.Policy.values())for(boolean spir:new boolean[]{false,true})
            for(int initial:new int[]{1,3})for(int seed=0;seed<40;seed++) {
                double[] r=MatchedRates.rates(seed%2==0?.99:.2,2,3);
                sim.simulate(spir,obs,policy,r[0],r[1],r[2],r[3],initial,seed,listener);
                sim.simulate(spir,obs,policy,0,0,1,1,initial,seed,listener);
            }
    }
    @Test void clusteredMotifConfigurationAchievesAuditedDegreeAndClustering() {
        for(int k:new int[]{4,8}) {
            var graph=CliqueConfiguration.generate(10000,k,734+k);graph.validateSimple();
            assertTrue(graph.isConnected());assertEquals(k,graph.meanDegree());
            assertEquals(.5,graph.clusteringCoefficient(),.001);
        }
    }
    private record RefState(int[] h,int q,int[] a) {
        RefState copy(){return new RefState(h.clone(),q,a.clone());}
        String key(){return Arrays.toString(h)+q+Arrays.toString(a);}
    }
    /** Independent CTMC scans every source/target pair, branching explicitly over 50% quarantine. */
    private static final class Reference {
        final CompactGraph g;final boolean[] obs;final ComparisonSimulator.Policy policy;
        final double l1,l2,m1,m2;final Map<String,Double> cache=new HashMap<>();
        boolean spir=true;
        Reference(CompactGraph g,boolean[] obs,ComparisonSimulator.Policy policy,double l1,double l2,double m1,double m2) {
            this.g=g;this.obs=obs;this.policy=policy;this.l1=l1;this.l2=l2;this.m1=m1;this.m2=m2;
        }
        double solve(RefState s) {
            String key=s.key();if(cache.containsKey(key))return cache.get(key);double rate=0,sum=0;
            for(int u=0;u<4;u++) {
                if((s.h[u]==1||s.h[u]==2)&&(s.q&(1<<u))==0)for(int v=0;v<4;v++)
                    if(g.hasEdge(u,v)&&s.h[v]==0&&(s.q&(1<<v))==0) {
                        double r=(s.h[u]==1?l1:l2)*Math.pow(.5,s.a[v]);RefState t=s.copy();t.h[v]=spir?1:2;rate+=r;sum+=r*(spir?solve(t):recognize(t,v));
                    }
                if(s.h[u]==1) {
                    RefState t=s.copy();t.h[u]=2;
                    rate+=m1;sum+=m1*recognize(t,u);
                } else if(s.h[u]==2){RefState t=s.copy();t.h[u]=3;rate+=m2;sum+=m2*solve(t);}
            }
            double value=rate==0?Arrays.stream(s.h).filter(x->x==3).count():sum/rate;cache.put(key,value);return value;
        }
        double recognize(RefState s,int u) {
            List<int[]> acts=new ArrayList<>();
            if(policy!=ComparisonSimulator.Policy.NONE){if(obs[u])acts.add(new int[]{u,-1});
                for(int v=0;v<4;v++)if(g.hasEdge(u,v)&&obs[v])acts.add(new int[]{v,u});}
            return actions(s,acts,0);
        }
        double actions(RefState s,List<int[]> acts,int index) {
            if(index==acts.size())return solve(s);int o=acts.get(index)[0],trigger=acts.get(index)[1];
            RefState t=new RefState(s.h.clone(),s.q|(1<<o),s.a.clone());
            List<Integer> targets=new ArrayList<>();for(int v=0;v<4;v++)if(g.hasEdge(o,v)&&v!=trigger)targets.add(v);
            return targets(t,acts,index,targets,0);
        }
        double targets(RefState s,List<int[]> acts,int index,List<Integer> targets,int at) {
            if(at==targets.size())return actions(s,acts,index+1);int v=targets.get(at);
            if(policy==ComparisonSimulator.Policy.ADVICE){RefState t=s.copy();t.a[v]++;return targets(t,acts,index,targets,at+1);}
            RefState t=new RefState(s.h.clone(),s.q|(1<<v),s.a.clone());
            if(policy==ComparisonSimulator.Policy.QUARANTINE)return targets(t,acts,index,targets,at+1);
            return .5*targets(t,acts,index,targets,at+1)+.5*targets(s,acts,index,targets,at+1);
        }
    }
}
