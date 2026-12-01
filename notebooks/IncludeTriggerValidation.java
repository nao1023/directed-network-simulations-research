package observermodel.comparison;
import observermodel.spir.network.CompactGraph;
import java.nio.file.*;
import java.io.*;
import java.util.*;
public final class IncludeTriggerValidation {
    static final class Reference {
        final CompactGraph g;final boolean[] obs;final boolean on,spir,initialP;final double[] r;final int n;
        final Map<Long,Double> cache=new HashMap<>();
        Reference(CompactGraph g,boolean[] obs,boolean on,String mode,double[] r){this.g=g;this.obs=obs;this.on=on;this.r=r;n=g.size();spir=!mode.equals("SIR_I");initialP=mode.equals("SPIR_P");}
        int detect(int q,int u){if(!on)return q;if(obs[u]){q|=1<<u;for(int v=0;v<n;v++)if(g.hasEdge(u,v))q|=1<<v;}
            for(int o=0;o<n;o++)if(obs[o]&&g.hasEdge(o,u)){q|=1<<o;for(int v=0;v<n;v++)if(g.hasEdge(o,v))q|=1<<v;}return q;}
        double initialMean(int k){double[] sum={0,0};initials(new int[n],0,k,sum);return sum[0]/sum[1];}
        void initials(int[] h,int start,int remaining,double[] sum){if(remaining==0){int q=0;if(!initialP)for(int u=0;u<n;u++)if(h[u]==2)q=detect(q,u);sum[0]+=solve(h,q);sum[1]++;return;}
            for(int u=start;u<n;u++)if(!obs[u]){h[u]=initialP?1:2;initials(h,u+1,remaining-1,sum);h[u]=0;}}
        double solve(int[] h,int q){long key=q;for(int v:h)key=(key<<2)|v;if(cache.containsKey(key))return cache.get(key);double rate=0,sum=0;
            for(int u=0;u<n;u++){
                if((h[u]==1||h[u]==2)&&(q&(1<<u))==0)for(int v=0;v<n;v++)if(h[v]==0&&(q&(1<<v))==0&&g.hasEdge(u,v)){
                    double z=r[h[u]==1?0:1];if(z==0)continue;int[] next=h.clone();next[v]=spir?1:2;rate+=z;sum+=z*solve(next,spir?q:detect(q,v));}
                if(h[u]==1){int[] next=h.clone();next[u]=2;rate+=r[2];sum+=r[2]*solve(next,detect(q,u));}
                if(h[u]==2){int[] next=h.clone();next[u]=3;rate+=r[3];sum+=r[3]*solve(next,q);}}
            double value=rate==0?Arrays.stream(h).filter(x->x==3).count():sum/rate;cache.put(key,value);return value;}
    }

    public static void main(String[] args)throws Exception {
        Locale.setDefault(Locale.ROOT);Path out=Path.of(args[0]);
        var graph=CompactGraph.fromEdges(5,new int[]{0,0,1,2,2},new int[]{1,2,2,3,4},5);graph.validateSimple();
        try(var csv=new PrintWriter(Files.newBufferedWriter(out.resolve("independent_validation.csv")))) {
            csv.println("P,model,lambdaRatio,muRatio,initial,observers,exactMean,sampleMean,SE,runs");
            for(boolean[] obs:new boolean[][]{{false,true,false,false,false},{false,true,false,false,true}})
            for(double p:new double[]{0,.4,.8,.99})for(int model=0;model<7;model++)for(int k:new int[]{1,2}) {
                boolean spir=model>0;int lr=spir?(model-1)/3+1:1,mr=spir?(model-1)%3+1:1;
                double[] rates=spir?MatchedRates.rates(p,lr,mr):new double[]{p/(1-p),p/(1-p),1,1};
                var exact=new Reference(graph,obs,true,spir?"SPIR_P":"SIR_I",rates);
                double expected=exact.initialMean(k);var sim=new IncludeTriggerSimulator(graph);double sum=0,sum2=0;
                var listener=new IncludeTriggerSimulator.Listener(){public void afterEvent(double time){
                    sim.verifyBookkeeping();
                    for(int u=0;u<graph.size();u++)if(sim.stateAt(u)==2){
                        boolean adjacent=obs[u];for(int a=graph.arcStart(u);a<graph.arcEnd(u);a++)adjacent|=obs[graph.neighborAtArc(a)];
                        if(adjacent&&!sim.quarantined(u))throw new AssertionError("triggering I not isolated");
                    }
                }};
                for(int run=0;run<20000;run++){
                    double x=sim.simulate(spir,obs,IncludeTriggerSimulator.Policy.QUARANTINE,rates[0],rates[1],rates[2],rates[3],k,run,run<100?listener:null).recovered();sum+=x;sum2+=x*x;
                }
                double mean=sum/20000,se=Math.sqrt(Math.max(0,(sum2-20000*mean*mean)/19999)/20000);
                if(Math.abs(mean-expected)>6*se+.003)throw new AssertionError("independent CTMC mismatch");
                csv.printf("%.2f,%s,%d,%d,%d,%d,%.12f,%.12f,%.12f,20000%n",p,spir?"SPIR":"SIR",lr,mr,k,obs[4]?2:1,expected,mean,se);
            }
        }
        // No intervention: the isolated fork must be bit-for-bit identical to the archived engine.
        boolean[] obs={false,true,false,false,false};var old=new ComparisonSimulator(graph);var newer=new IncludeTriggerSimulator(graph);
        for(boolean spir:new boolean[]{false,true})for(int run=0;run<100;run++){
            var a=old.simulate(spir,obs,ComparisonSimulator.Policy.NONE,1.4,.7,1.5,.5,2,run,null);
            var b=newer.simulate(spir,obs,IncludeTriggerSimulator.Policy.NONE,1.4,.7,1.5,.5,2,run,null);
            if(a.recovered()!=b.recovered()||a.duration()!=b.duration()||!Arrays.equals(a.initialNodes(),b.initialNodes()))throw new AssertionError("NONE regression");
        }
        Files.writeString(out.resolve("VALIDATED"),"112 CTMC cases x20000; trigger-I isolation and per-event invariant checks; 200 NONE bitwise regressions\n");
    }
}
