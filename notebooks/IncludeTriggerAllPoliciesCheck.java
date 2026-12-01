package observermodel.comparison;
import observermodel.spir.network.CompactGraph;
import java.util.*;
import java.nio.file.*;
import java.io.*;
public class IncludeTriggerAllPoliciesCheck {
    private record RefState(int[] h,int q,int[] a) {
        RefState copy(){return new RefState(h.clone(),q,a.clone());}
        String key(){return Arrays.toString(h)+q+Arrays.toString(a);}
    }
    /** Independent CTMC scans every source/target pair, branching explicitly over 50% quarantine. */
    private static final class Reference {
        final CompactGraph g;final boolean[] obs;final IncludeTriggerSimulator.Policy policy;
        final double l1,l2,m1,m2;final Map<String,Double> cache=new HashMap<>();
        boolean spir=true;
        Reference(CompactGraph g,boolean[] obs,IncludeTriggerSimulator.Policy policy,double l1,double l2,double m1,double m2) {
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
            if(policy!=IncludeTriggerSimulator.Policy.NONE){if(obs[u])acts.add(new int[]{u,-1});
                for(int v=0;v<4;v++)if(g.hasEdge(u,v)&&obs[v])acts.add(new int[]{v,u});}
            return actions(s,acts,0);
        }
        double actions(RefState s,List<int[]> acts,int index) {
            if(index==acts.size())return solve(s);int o=acts.get(index)[0],trigger=acts.get(index)[1];
            RefState t=new RefState(s.h.clone(),s.q|(1<<o),s.a.clone());
            List<Integer> targets=new ArrayList<>();for(int v=0;v<4;v++)if(g.hasEdge(o,v))targets.add(v);
            return targets(t,acts,index,targets,0);
        }
        double targets(RefState s,List<int[]> acts,int index,List<Integer> targets,int at) {
            if(at==targets.size())return actions(s,acts,index+1);int v=targets.get(at);
            if(policy==IncludeTriggerSimulator.Policy.ADVICE){RefState t=s.copy();t.a[v]++;return targets(t,acts,index,targets,at+1);}
            RefState t=new RefState(s.h.clone(),s.q|(1<<v),s.a.clone());
            if(policy==IncludeTriggerSimulator.Policy.QUARANTINE)return targets(t,acts,index,targets,at+1);
            return .5*targets(t,acts,index,targets,at+1)+.5*targets(s,acts,index,targets,at+1);
        }
    }
public static void main(String[] args)throws Exception {
 var g=CompactGraph.fromEdges(4,new int[]{0,1,2,3},new int[]{1,2,3,0},4);boolean[] obs={false,true,false,false};
 try(var out=new PrintWriter(Files.newBufferedWriter(Path.of(args[0])))) {
 out.println("policy,spir,P,exactMean,sampleMean,SE,runs");
 for(var policy:new IncludeTriggerSimulator.Policy[]{IncludeTriggerSimulator.Policy.QUARANTINE,IncludeTriggerSimulator.Policy.HALF_QUARANTINE,IncludeTriggerSimulator.Policy.ADVICE})for(boolean spir:new boolean[]{false,true})for(double p:new double[]{.4,.8}) {
 double[] r=spir?MatchedRates.rates(p,2,3):new double[]{p/(1-p),p/(1-p),1,1};
 var ref=new Reference(g,obs,policy,r[0],r[1],r[2],r[3]);ref.spir=spir;
 double expected=0;int available=0;
 for(int u=0;u<4;u++)if(!obs[u]){int[] h=new int[4];h[u]=spir?1:2;var state=new RefState(h,0,new int[4]);expected+=spir?ref.solve(state):ref.recognize(state,u);available++;}
 expected/=available;var sim=new IncludeTriggerSimulator(g);double sum=0,sum2=0;
 for(int run=0;run<20000;run++){double x=sim.simulate(spir,obs,policy,r[0],r[1],r[2],r[3],1,run,null).recovered();sum+=x;sum2+=x*x;}
 double mean=sum/20000,se=Math.sqrt(Math.max(0,(sum2-20000*mean*mean)/19999)/20000);
 if(Math.abs(mean-expected)>6*se+.01)throw new AssertionError(policy+" reference mismatch");
 out.printf(java.util.Locale.ROOT,"%s,%s,%.2f,%.12f,%.12f,%.12f,20000%n",policy,spir,p,expected,mean,se);
 }
 }
}
}
