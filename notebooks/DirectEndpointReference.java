package observermodel.comparison;

import observermodel.spir.network.CompactGraph;
import observermodel.spir.ObserverSampler;
import observermodel.experiment.SeedDerivation;
import java.nio.file.*;
import java.io.*;
import java.util.*;

/** Direct Gillespie reference: rebuild all event rates at every step, no mutable arc bookkeeping. */
public final class DirectEndpointReference {
    static void detect(CompactGraph g,boolean[] obs,boolean[] q,int u) {
        if(obs[u]) {q[u]=true;for(int a=g.arcStart(u);a<g.arcEnd(u);a++)q[g.neighborAtArc(a)]=true;}
        for(int a=g.arcStart(u);a<g.arcEnd(u);a++) {
            int o=g.neighborAtArc(a);if(!obs[o])continue;q[o]=true;
            for(int b=g.arcStart(o);b<g.arcEnd(o);b++){int v=g.neighborAtArc(b);if(v!=u)q[v]=true;}
        }
    }
    static int simulate(CompactGraph g,boolean[] obs,boolean spir,double l1,double l2,double m1,double m2,long seed) {
        int n=g.size();int[] h=new int[n];boolean[] q=new boolean[n];var rng=new SplittableRandom(seed);
        int initial=2,infected=0;
        while(infected<initial){int u=rng.nextInt(n);if(obs[u]||h[u]!=0)continue;h[u]=spir?1:2;infected++;}
        if(!spir)for(int u=0;u<n;u++)if(h[u]==2)detect(g,obs,q,u);
        int active=initial,recovered=0;
        while(active>0) {
            double total=0;
            for(int u=0;u<n;u++) {
                if(h[u]==1)total+=m1;else if(h[u]==2)total+=m2;else continue;
                if(q[u])continue;double l=h[u]==1?l1:l2;
                for(int a=g.arcStart(u);a<g.arcEnd(u);a++){int v=g.neighborAtArc(a);if(h[v]==0&&!q[v])total+=l;}
            }
            if(!(total>0))throw new AssertionError("event rate");
            rng.nextDouble(); // Independent exponential holding time need not be stored for final size.
            double choice=rng.nextDouble()*total;boolean done=false;
            search:for(int u=0;u<n;u++) {
                if(h[u]!=1&&h[u]!=2)continue;
                double progression=h[u]==1?m1:m2;
                choice-=progression;
                if(choice<0){if(h[u]==1){h[u]=2;detect(g,obs,q,u);}else{h[u]=3;active--;recovered++;}done=true;break;}
                if(q[u])continue;double l=h[u]==1?l1:l2;
                for(int a=g.arcStart(u);a<g.arcEnd(u);a++) {
                    int v=g.neighborAtArc(a);if(h[v]!=0||q[v])continue;choice-=l;
                    if(choice<0){h[v]=spir?1:2;infected++;active++;if(!spir)detect(g,obs,q,v);done=true;break search;}
                }
            }
            if(!done)throw new AssertionError("event selection rounding");
        }
        if(infected!=recovered)throw new AssertionError("conservation");
        return recovered;
    }
    public static void main(String[] args)throws Exception {
        Locale.setDefault(Locale.ROOT);Path out=Path.of(args[0]);
        if(!Files.exists(out.resolve("reference_predictions.json")))throw new IllegalStateException("missing prediction");
        var tiny=CompactGraph.fromEdges(4,new int[]{0,0,1,2},new int[]{1,2,2,3},4);
        boolean[] tinyObs={false,true,false,false};
        try(var v=new PrintWriter(Files.newBufferedWriter(out.resolve("direct_reference_validation.csv")))) {
            v.println("P,spir,exactMeanRecovered,sampleMeanRecovered,standardError,runs");
            for(double p:new double[]{.55,.67})for(boolean spir:new boolean[]{false,true}) {
                double l=spir?Math.sqrt(1+.75*p/(1-p))-1:p/(1-p);
                double[] rates={l,l,spir?1.5:1,spir?.5:1};
                var exact=new EndpointSmallStudy.Exact(tiny,tinyObs,true,rates,spir);
                double expected=0;int count=0;
                for(int a=0;a<4;a++)for(int b=a+1;b<4;b++)if(!tinyObs[a]&&!tinyObs[b]) {
                    int[] h=new int[4];h[a]=h[b]=spir?1:2;int q=0;
                    if(!spir){q=exact.recognize(h,q,a);q=exact.recognize(h,q,b);}
                    expected+=exact.solve(h,q);count++;
                }
                expected/=count;double sum=0,sum2=0;
                for(int run=0;run<20000;run++){double r=simulate(tiny,tinyObs,spir,l,l,rates[2],rates[3],run);sum+=r;sum2+=r*r;}
                double mean=sum/20000,se=Math.sqrt(Math.max(0,(sum2-20000*mean*mean)/19999)/20000);
                if(Math.abs(mean-expected)>6*se+.003)throw new AssertionError("direct reference CTMC mismatch");
                v.printf("%.2f,%s,%.12f,%.12f,%.12f,20000%n",p,spir,expected,mean,se);
            }
        }
        try(var w=new PrintWriter(Files.newBufferedWriter(out.resolve("direct_reference.csv"),StandardOpenOption.CREATE_NEW))) {
            w.println("graph,initial,P,model,run,randomSeed,recovered");
            for(int j=0;j<3;j++) {
                var g=StudyGraphs.read(out.resolve("networks/ER4_"+j+".bin"));
                var obs=new ObserverSampler(g.size()).sample(.3,new SplittableRandom(EndpointSmallStudy.seed(SeedDerivation.OBSERVER,j)));
                for(double p:new double[]{.55,.67})for(boolean spir:new boolean[]{false,true}) {
                    // Independently invert equal lambda with mu1=1.5, mu2=.5.
                    double l=spir?Math.sqrt(1+.75*p/(1-p))-1:p/(1-p);
                    for(int run=0;run<200;run++) {
                        long rs=EndpointSmallStudy.seed(991,j,Double.doubleToLongBits(p),run);
                        int r=simulate(g,obs,spir,l,l,spir?1.5:1,spir?.5:1,rs);
                        w.printf("ER4_%d,2,%.2f,%s,%d,%d,%d%n",j,p,spir?"SPIR_a0.5_m3":"SIR",run,rs,r);
                    }
                    w.flush();if(w.checkError())throw new IOException("raw reference");
                    System.out.printf("Direct reference ER4_%d P=%.2f %s 200 complete%n",j,p,spir?"SPIR":"SIR");
                }
            }
        }
    }
}
