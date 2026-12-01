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

/** R_infty versus lambda for the three observer models on ER/RR/BA. */
public final class ObserverLambdaSweepMain {
    private enum Condition { SIR_OBSERVER_PROTECTED, SPIR_OBSERVER_PROTECTED, SPIR_OBSERVER_INFECTABLE }
    public static void main(String[] args) throws Exception {
        int n=integer(args,"n",10_000), runs=integer(args,"runs",1_000), parallelism=integer(args,"parallelism",8);
        double phi=decimal(args,"phi",.10), mu=decimal(args,"mu",1), alpha=decimal(args,"alpha",1);
        double step=decimal(args,"lambdaStep",.10), max=decimal(args,"lambdaMax",2);
        long master=Long.parseLong(value(args,"seed","20261027"));
        Path out=Path.of(value(args,"output","copy/observer_three_model/lambda_sweep.csv")); Files.createDirectories(out.getParent());
        try(PrintWriter w=new PrintWriter(Files.newBufferedWriter(out))) {
            w.println("networkType,condition,lambda,phi,N,edges,meanDegree,clusteringCoefficient,runs,mu,alpha,meanRinf,sdRinf,ci95Lower,ci95Upper,meanImmunizedFraction,meanActivatedObserverFraction,meanDuration");
            for(int network=0;network<3;network++) {
                CompactGraph graph=generate(network,n,master); boolean[] observers=new ObserverSampler(n).sample(phi,new SplittableRandom(SeedDerivation.derive(master,7,network)));
                System.out.printf(Locale.ROOT,"network=%s N=%d edges=%d meanDegree=%.5f C=%.5f%n",label(network),n,graph.numberOfEdges(),graph.meanDegree(),graph.clusteringCoefficient());
                try(ForkJoinPool pool=new ForkJoinPool(parallelism)) {
                    ThreadLocal<SpirSimulator> sims=ThreadLocal.withInitial(()->new SpirSimulator(graph));
                    int count=(int)Math.round(max/step);
                    for(int li=0;li<=count;li++) { final int lambdaIndex=li, networkIndex=network; final double lambda=Math.rint(li*step*1e12)/1e12;
                        for(Condition c:Condition.values()) { SpirResult[] rs=new SpirResult[runs];
                            pool.submit(()->IntStream.range(0,runs).parallel().forEach(run->{
                                boolean infectable=c==Condition.SPIR_OBSERVER_INFECTABLE; ModelType model=c==Condition.SIR_OBSERVER_PROTECTED?ModelType.SIR:ModelType.SPIR;
                                rs[run]=sims.get().simulate(model,observers,lambda,mu,alpha,SeedDerivation.derive(master,8,networkIndex,lambdaIndex,c.ordinal(),run),1,infectable);
                            })).join();
                            double mean=0,m2=0,im=0,act=0,dur=0; for(int i=0;i<runs;i++){SpirResult r=rs[i];double d=r.finalRecoveredFraction()-mean;mean+=d/(i+1);m2+=d*(r.finalRecoveredFraction()-mean);im+=r.immunizedCount()/(double)n;act+=r.activatedObserverCount()/(double)n;dur+=r.duration();}
                            double sd=Math.sqrt(m2/(runs-1)), half=1.96*sd/Math.sqrt(runs);
                            w.printf(Locale.ROOT,"%s,%s,%.12f,%.12f,%d,%d,%.12f,%.12f,%d,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",label(network),c,lambda,phi,n,graph.numberOfEdges(),graph.meanDegree(),graph.clusteringCoefficient(),runs,mu,alpha,mean,sd,mean-half,mean+half,im/runs,act/runs,dur/runs);
                        }
                        System.out.printf(Locale.ROOT,"%s lambda=%.2f complete%n",label(network),lambda);
                    }
                }
            }
        }
        System.out.println(out.toAbsolutePath());
    }
    private static CompactGraph generate(int network,int n,long seed){SplittableRandom r=new SplittableRandom(SeedDerivation.derive(seed,1,network));return switch(network){case 0->new LargeERGenerator(n,4).generate(r);case 1->GraphAnalysis.compact(new RandomRegularGenerator(n,4).generate(r));case 2->new LargeBAGenerator(n,2).generate(r);default->throw new AssertionError();};}
    private static String label(int i){return switch(i){case 0->"ER";case 1->"RR";case 2->"BA";default->"?";};}
    private static int integer(String[] a,String k,int f){return Integer.parseInt(value(a,k,Integer.toString(f)));}
    private static double decimal(String[] a,String k,double f){return Double.parseDouble(value(a,k,Double.toString(f)));}
    private static String value(String[] a,String k,String f){String p="--"+k+"=";for(String s:a)if(s.startsWith(p))return s.substring(p.length());return f;}
}
