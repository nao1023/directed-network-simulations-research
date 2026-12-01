package observermodel.spir.experiment;

import observermodel.network.RandomRegularGenerator;
import observermodel.experiment.SeedDerivation;
import observermodel.replication.GraphAnalysis;
import observermodel.spir.*;
import observermodel.spir.network.*;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;
import java.util.SplittableRandom;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.IntStream;

/** Compare SIR with protected and infectable observers across transmission probabilities. */
public final class SirObserverComparisonMain {
    private enum Condition {
        SIR_OBSERVER_PROTECTED, SIR_OBSERVER_INFECTABLE,
        LEGACY_INFECTABLE, INFECTABLE_COMMON_SEEDS
    }
    private record Summary(double meanR, double sdR, double meanImmunized, double meanActivated, double meanDuration) {}

    public static void main(String[] args) throws Exception {
        int n=integer(args,"n",10_000), runs=integer(args,"runs",1_000), parallelism=integer(args,"parallelism",8);
        double phi=decimal(args,"phi",.10), mu=decimal(args,"mu",1), alpha=1;
        double step=decimal(args,"pStep",.01), maxP=decimal(args,"pMax",.99);
        if (n < 4 || runs < 2 || parallelism < 1 || !Double.isFinite(mu) || mu <= 0
                || !Double.isFinite(phi) || phi < 0 || phi >= 1
                || !Double.isFinite(step) || step <= 0 || !Double.isFinite(maxP) || maxP < 0 || maxP >= 1) {
            throw new IllegalArgumentException("require n>=4, runs>=2, positive mu/step, 0<=phi<1, 0<=pMax<1");
        }
        Condition[] conditions=Boolean.parseBoolean(value(args,"audit","false"))
                ? Condition.values() : new Condition[] {Condition.SIR_OBSERVER_PROTECTED, Condition.SIR_OBSERVER_INFECTABLE};
        long master=Long.parseLong(value(args,"seed","20261026"));
        Path output=Path.of(value(args,"output","out/sir_observer_p_corrected/results.csv"));
        Files.createDirectories(output.getParent());
        try(PrintWriter w=new PrintWriter(Files.newBufferedWriter(output))) {
            w.println("networkType,condition,P,phi,observerCount,N,edges,meanDegree,clusteringCoefficient,runs,lambda,mu,alpha,meanRinf,sdRinf,meanImmunizedFraction,meanActivatedObserverFraction,meanDuration");
            for(int network=0;network<3;network++) {
                CompactGraph graph=generate(network,n,master);
                System.out.printf(Locale.ROOT,"network=%s N=%d edges=%d meanDegree=%.5f C=%.5f%n",
                        label(network),graph.size(),graph.numberOfEdges(),graph.meanDegree(),graph.clusteringCoefficient());
                try(ForkJoinPool pool=new ForkJoinPool(parallelism)) {
                    ThreadLocal<SpirSimulator> simulators=ThreadLocal.withInitial(()->new SpirSimulator(graph));
                    ObserverSampler sampler=new ObserverSampler(n);
                    boolean[] observers=sampler.sample(phi,new SplittableRandom(SeedDerivation.derive(master,7,network)));
                    int pCount=(int)Math.floor(maxP/step+1e-9);
                    for(int pi=0;pi<=pCount;pi++) {
                        double probability=Math.rint(pi*step*1e12)/1e12;
                        double lambda=mu*probability/(1-probability);
                        for(Condition condition:conditions) {
                            Summary s=run(condition,graph,observers,simulators,pool,runs,n,lambda,mu,alpha,
                                    SeedDerivation.derive(master,8,network,pi));
                            w.printf(Locale.ROOT,"%s,%s,%.12f,%.12f,%d,%d,%d,%.12f,%.12f,%d,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",
                                    label(network),condition,probability,phi,(int)Math.round(phi*n),n,graph.numberOfEdges(),graph.meanDegree(),graph.clusteringCoefficient(),runs,
                                    lambda,mu,alpha,s.meanR,s.sdR,s.meanImmunized,s.meanActivated,s.meanDuration);
                        }
                        w.flush();
                        System.out.printf(Locale.ROOT,"%s P=%.2f complete%n",label(network),probability);
                    }
                }
            }
        }
        System.out.println(output.toAbsolutePath());
    }

    private static Summary run(Condition condition,CompactGraph graph,boolean[] observers,
            ThreadLocal<SpirSimulator> simulators,ForkJoinPool pool,int runs,int n,double lambda,double mu,double alpha,long seed) {
        SpirResult[] results=new SpirResult[runs];
        pool.submit(()-> IntStream.range(0,runs).parallel().forEach(run->{
            boolean infectable=condition!=Condition.SIR_OBSERVER_PROTECTED;
            boolean selfProtection=condition==Condition.SIR_OBSERVER_INFECTABLE;
            boolean excludeObserverSeeds=condition!=Condition.LEGACY_INFECTABLE;
            results[run]=simulators.get().simulateSirObserverVariant(observers,lambda,mu,
                    SeedDerivation.derive(seed,run),infectable,selfProtection,excludeObserverSeeds);
        })).join();
        double mean=0,m2=0,im=0,act=0,dur=0; int count=0;
        for(SpirResult r:results){count++;double d=r.finalRecoveredFraction()-mean;mean+=d/count;m2+=d*(r.finalRecoveredFraction()-mean);im+=r.immunizedCount()/(double)n;act+=r.activatedObserverCount()/(double)n;dur+=r.duration();}
        return new Summary(mean,count>1?Math.sqrt(m2/(count-1)):0,im/runs,act/runs,dur/runs);
    }

    private static CompactGraph generate(int network,int n,long seed) {
        SplittableRandom r=new SplittableRandom(SeedDerivation.derive(seed,1,network));
        return switch(network) {
            case 0 -> new LargeERGenerator(n,4).generate(r);
            case 1 -> GraphAnalysis.compact(new RandomRegularGenerator(n,4).generate(r));
            case 2 -> new LargeBAGenerator(n,2).generate(r);
            default -> throw new AssertionError();
        };
    }
    private static String label(int i){return switch(i){case 0->"ER";case 1->"RR";case 2->"BA";default->"?";};}
    private static int integer(String[] a,String k,int f){return Integer.parseInt(value(a,k,Integer.toString(f)));}
    private static double decimal(String[] a,String k,double f){return Double.parseDouble(value(a,k,Double.toString(f)));}
    private static String value(String[] a,String k,String f){String p="--"+k+"=";for(String s:a)if(s.startsWith(p))return s.substring(p.length());return f;}
}
