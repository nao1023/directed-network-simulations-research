package observermodel.replication;

import observermodel.experiment.SeedDerivation;
import observermodel.network.Graph;
import observermodel.observer.RandomObserverPlacement;
import observermodel.spir.ModelType;
import observermodel.spir.SpirResult;
import observermodel.spir.SpirSimulator;
import observermodel.spir.network.CompactGraph;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;
import java.util.SplittableRandom;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.IntStream;

/** 原論文Fig.2(a-c): power-law configuration model, gamma=3, k_min=2。 */
public final class Figure2ReplicationMain {
    public static void main(String[] args) throws Exception {
        int n=integer(args,"n",10_000),parallelism=integer(args,"parallelism",8);
        int aInstances=integer(args,"aInstances",10), aRuns=integer(args,"aRuns",1_000);
        int bInstances=integer(args,"bInstances",100), bRuns=integer(args,"bRuns",100);
        int cRuns=integer(args,"cRuns",1_000);
        boolean onlyC=Boolean.parseBoolean(value(args,"onlyC","false"));
        boolean onlyB=Boolean.parseBoolean(value(args,"onlyB","false"));
        boolean quiet=Boolean.parseBoolean(value(args,"quiet","false"));
        long seed=Long.parseLong(value(args,"seed","20140711"));
        Path directory=Path.of(value(args,"output","copy/paper_exact/data"));Files.createDirectories(directory);
        // Fig.2(a): paper figure spans the full treated fraction 0 <= phi <= 1.
        if(!onlyC && !onlyB) runAB(n,aInstances,aRuns,0.05,1.00,seed,parallelism,directory.resolve("figure2a_summary.csv"),false,quiet);
        // Fig.2(b): 100 networks x 100 seeds = 10,000 seeds per phi, also 0 <= phi <= 1.
        if(!onlyC) runAB(n,bInstances,bRuns,0.01,1.00,seed+1,parallelism,directory.resolve("figure2b_summary.csv"),true,quiet);
        if(!onlyB) runC(n,cRuns,seed+2,directory.resolve("figure2c_degree.csv"));
    }

    private static void runAB(int n,int instances,int runs,double step,double end,long seed,int parallelism,
            Path output,boolean interventionMetrics,boolean quiet)throws Exception{
        try(PrintWriter w=new PrintWriter(Files.newBufferedWriter(output));ForkJoinPool pool=new ForkJoinPool(parallelism)){
            w.println("networkInstance,phi,treatment,runs,meanRinf,sdRinf,meanActivatedObserverFraction,meanImmunizedFraction,meanEffectiveVaccinatedFraction");
            for(int instance=0;instance<instances;instance++){
                final int ni=instance;
                Graph mutable=new PowerLawConfigurationGenerator().generate(n,2,3,100_000,
                        new SplittableRandom(SeedDerivation.derive(seed,SeedDerivation.NETWORK,instance)));
                CompactGraph graph=GraphAnalysis.compact(mutable);
                ThreadLocal<SpirSimulator> simulators=ThreadLocal.withInitial(()->new SpirSimulator(graph));
                int phiCount=(int)Math.round(end/step);
                for(int pi=0;pi<=phiCount;pi++){
                    double phi=Math.rint(pi*step*1e12)/1e12; final int pIndex=pi;
                    boolean[] treated=new RandomObserverPlacement().place(mutable,phi,new SplittableRandom(
                            SeedDerivation.derive(seed,SeedDerivation.OBSERVER,instance,pi)));
                    for(int treatment=0;treatment<2;treatment++){
                        final int tr=treatment;SpirResult[] results=new SpirResult[runs];
                        pool.submit(()->IntStream.range(0,runs).parallel().forEach(run->{
                            long rs=SeedDerivation.derive(seed,SeedDerivation.EPIDEMIC,ni,pIndex,tr,run);
                            results[run]=tr==0?simulators.get().simulateSirVaccination(treated,1,1,rs)
                                    :simulators.get().simulate(ModelType.SIR,treated,1,1,1,rs);
                        })).join();
                        double mean=0,m2=0,activated=0,immunized=0;int count=0;
                        for(SpirResult r:results){count++;double d=r.finalRecoveredFraction()-mean;mean+=d/count;m2+=d*(r.finalRecoveredFraction()-mean);activated+=r.activatedObserverCount()/(double)n;immunized+=r.immunizedCount()/(double)n;}
                        double sd=count>1?Math.sqrt(m2/(count-1)):0;
                        w.printf(Locale.ROOT,"%d,%.12f,%s,%d,%.12f,%.12f,%.12f,%.12f,%.12f%n",
                                instance,phi,tr==0?"VACCINATION":"OBSERVER",runs,mean,sd,activated/runs,
                                immunized/runs,(activated+immunized)/runs);w.flush();
                    }
                    if(!quiet && (!interventionMetrics||pi%10==0))System.out.printf("Fig2%s instance=%d phi=%.3f complete%n",interventionMetrics?"b":"a",instance,phi);
                }
            }
        }
    }

    private static void runC(int n,int runs,long seed,Path output)throws Exception{
        Graph mutable=new PowerLawConfigurationGenerator().generate(n,2,3,100_000,new SplittableRandom(seed));
        CompactGraph graph=GraphAnalysis.compact(mutable);boolean[] observers=new RandomObserverPlacement().place(mutable,.1,new SplittableRandom(seed+1));
        long[] total=new long[n],recovered=new long[n],immunized=new long[n];SpirSimulator simulator=new SpirSimulator(graph);
        for(int run=0;run<runs;run++){
            simulator.simulate(ModelType.SIR,observers,1,1,1,SeedDerivation.derive(seed,SeedDerivation.EPIDEMIC,run));
            for(int node=0;node<n;node++){total[node]++;byte state=simulator.stateAt(node);if(state==SpirSimulator.RECOVERED)recovered[node]++;if(state==SpirSimulator.IMMUNIZED)immunized[node]++;}
        }
        int max=0;for(int i=0;i<n;i++)max=Math.max(max,graph.degree(i));
        try(PrintWriter w=new PrintWriter(Files.newBufferedWriter(output))){w.println("degree,nodeCount,recoveredFraction,immunizedFraction");
            for(int k=0;k<=max;k++){long nodes=0,r=0,im=0;for(int i=0;i<n;i++)if(graph.degree(i)==k){nodes++;r+=recovered[i];im+=immunized[i];}if(nodes>0)w.printf(Locale.ROOT,"%d,%d,%.12f,%.12f%n",k,nodes,r/(double)(nodes*runs),im/(double)(nodes*runs));}
        }
    }
    private static String value(String[] a,String k,String f){String p="--"+k+"=";for(String s:a)if(s.startsWith(p))return s.substring(p.length());return f;}
    private static int integer(String[] a,String k,int f){return Integer.parseInt(value(a,k,Integer.toString(f)));}
}
