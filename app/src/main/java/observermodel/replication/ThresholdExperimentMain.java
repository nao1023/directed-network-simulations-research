package observermodel.replication;

import observermodel.experiment.SeedDerivation;
import observermodel.spir.ModelType;
import observermodel.spir.SpirResult;
import observermodel.spir.SpirSimulator;
import observermodel.spir.network.CompactGraph;
import observermodel.spir.network.LargeERGenerator;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;
import java.util.SplittableRandom;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.IntStream;

/** susceptibility peakで有限NのSIR転移点を数値推定する。 */
public final class ThresholdExperimentMain {
    public static void main(String[] args) throws Exception {
        int n = integer(args,"n",100_000), runs=integer(args,"runs",1_000);
        int parallelism=integer(args,"parallelism",8);
        double meanDegree=decimal(args,"meanDegree",4), mu=decimal(args,"mu",1);
        double start=decimal(args,"start",0.20), end=decimal(args,"end",0.50), step=decimal(args,"step",0.005);
        long seed=Long.parseLong(value(args,"seed","20261009"));
        Path output=Path.of(value(args,"output","copy/transition_analysis/er_threshold_scan.csv"));
        Files.createDirectories(output.getParent());
        CompactGraph graph=new LargeERGenerator(n,meanDegree).generate(new SplittableRandom(seed));
        boolean[] none=new boolean[n];
        ThreadLocal<SpirSimulator> simulators=ThreadLocal.withInitial(()->new SpirSimulator(graph));
        try(PrintWriter writer=new PrintWriter(Files.newBufferedWriter(output));
            ForkJoinPool pool=new ForkJoinPool(parallelism)) {
            writer.println("lambda,mu,N,edges,meanDegree,runs,meanRinf,sdRinf,meanRinfSquared,unconditionalSusceptibility,largeOutbreakProbability,finiteRuns,meanFiniteOutbreakCount,finiteOutbreakSusceptibility");
            int count=(int)Math.round((end-start)/step);
            for(int index=0;index<=count;index++) {
                double lambda=Math.rint((start+index*step)*1e12)/1e12; final int li=index;
                SpirResult[] results=new SpirResult[runs];
                pool.submit(()->IntStream.range(0,runs).parallel().forEach(run->{
                    long rs=SeedDerivation.derive(seed,SeedDerivation.EPIDEMIC,li,run);
                    results[run]=simulators.get().simulate(ModelType.SIR,none,lambda,mu,1,rs);
                })).join();
                double sum=0,sum2=0,finiteSum=0,finiteSum2=0; int large=0,finite=0;
                for(SpirResult result:results){double r=result.finalRecoveredFraction();sum+=r;sum2+=r*r;if(r>=0.01)large++;else{double s=result.finalRecoveredCount();finite++;finiteSum+=s;finiteSum2+=s*s;}}
                double mean=sum/runs, mean2=sum2/runs;
                double variance=runs>1?(sum2-runs*mean*mean)/(runs-1):0;
                double sd=Math.sqrt(Math.max(0,variance));
                double susceptibility=mean>0?n*(mean2-mean*mean)/mean:0;
                double finiteMean=finite>0?finiteSum/finite:0;
                double finiteChi=finiteSum>0?finiteSum2/finiteSum-finiteMean:0;
                writer.printf(Locale.ROOT,"%.12f,%.12f,%d,%d,%.12f,%d,%.12f,%.12f,%.12f,%.12f,%.12f,%d,%.12f,%.12f%n",
                        lambda,mu,n,graph.numberOfEdges(),graph.meanDegree(),runs,mean,sd,mean2,
                        susceptibility,large/(double)runs,finite,finiteMean,finiteChi);
                writer.flush(); System.out.printf("threshold lambda=%.3f complete%n",lambda);
            }
        }
    }
    private static String value(String[] args,String key,String fallback){String p="--"+key+"=";for(String a:args)if(a.startsWith(p))return a.substring(p.length());return fallback;}
    private static int integer(String[] a,String k,int f){return Integer.parseInt(value(a,k,Integer.toString(f)));}
    private static double decimal(String[] a,String k,double f){return Double.parseDouble(value(a,k,Double.toString(f)));}
}
