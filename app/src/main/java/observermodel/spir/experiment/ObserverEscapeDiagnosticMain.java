package observermodel.spir.experiment;

import observermodel.experiment.SeedDerivation;
import observermodel.network.RandomRegularGenerator;
import observermodel.replication.GraphAnalysis;
import observermodel.spir.*;
import observermodel.spir.network.*;
import java.io.PrintWriter;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.IntStream;
import java.util.zip.GZIPOutputStream;

/** Infection-tree diagnostics with a counterfactual disabling observer outgoing transmission. */
public final class ObserverEscapeDiagnosticMain {
    private static final long MASTER = 20261023;
    private static final String[] METRICS = {"infectedObservers","observerInfectionsFromP",
            "forwardingObservers","locallyContainedForwardingObservers","escapingObservers",
            "escapingBeforeDetection","escapingBeforeInfectorOnset","directThreeHopBeforeDetection",
            "observerDescendantCases","observerTransmissionEvents","transmissionEvents"};
    private record Point(String network,double phi,double probability) {}
    private record Sample(SpirResult result, ObserverTransmissionTrace.Summary trace) {}
    private record Worker(SpirSimulator simulator, ObserverTransmissionTrace trace, boolean[] observers) {}

    public static void main(String[] args) throws Exception {
        int n=Integer.parseInt(value(args,"n","10000"));
        int runs=Integer.parseInt(value(args,"runs","1000"));
        int parallelism=Integer.parseInt(value(args,"parallelism","8"));
        Path out=Path.of(value(args,"outputDir","out/observer_escape_diagnostics_n10000"));
        Path plan=Path.of(value(args,"plan",out.resolve("plan.csv").toString()));
        List<Point> points=Files.readAllLines(plan).stream().skip(1).filter(s->!s.isBlank()).map(s->{
            String[] a=s.split(",");return new Point(a[0],Double.parseDouble(a[1]),Double.parseDouble(a[2]));
        }).toList();
        Files.createDirectories(out);
        try(PrintWriter csv=new PrintWriter(Files.newBufferedWriter(out.resolve("summary.csv"),StandardOpenOption.CREATE_NEW));
                PrintWriter raw=new PrintWriter(new GZIPOutputStream(Files.newOutputStream(out.resolve("raw_runs.csv.gz"),StandardOpenOption.CREATE_NEW)))) {
            String base="networkType,phi,P,model,mu1,mu2,condition,N,runs";
            csv.print(base+",meanRinf,sdRinf,majorRuns,majorOutbreakProbability,meanRinfGivenMajor,meanCasesGivenFinite");
            for(String metric:METRICS)csv.print(",sum_"+metric+",runsWith_"+metric);
            csv.println();
            raw.println("networkType,phi,P,model,mu1,mu2,condition,run,randomSeed,initialSeed,recoveredCount,"+String.join(",",METRICS));
            for(String network:new String[]{"ER","RR","BA"}) {
                int code=switch(network){case "ER"->0;case "BA"->1;default->2;};
                SplittableRandom random=new SplittableRandom(SeedDerivation.derive(MASTER,SeedDerivation.NETWORK,code));
                CompactGraph graph=switch(network){case "ER"->new LargeERGenerator(n,4).generate(random);
                    case "BA"->new LargeBAGenerator(n,2).generate(random);
                    default->GraphAnalysis.compact(new RandomRegularGenerator(n,4).generate(random));};
                try(ForkJoinPool pool=new ForkJoinPool(parallelism)) {
                    for(double phi:new double[]{.05,.1,.3}) {
                        boolean[] observers=new ObserverSampler(n).sample(phi,new SplittableRandom(
                                SeedDerivation.derive(MASTER,SeedDerivation.OBSERVER,code,Double.doubleToLongBits(phi))));
                        ThreadLocal<Worker> workers=ThreadLocal.withInitial(()->new Worker(new SpirSimulator(graph),new ObserverTransmissionTrace(graph,observers),observers));
                        for(Point point:points) {
                            if(!point.network.equals(network)||Math.abs(point.phi-phi)>1e-9)continue;
                            long baseSeed=SeedDerivation.derive(MASTER,SeedDerivation.EPIDEMIC,code,
                                    Double.doubleToLongBits(phi),Double.doubleToLongBits(point.probability));
                            run(csv,raw,point,ModelType.SIR,1,1,true,n,runs,baseSeed,workers,pool);
                            for(double onset:new double[]{.25,.5,1,1.5}) {
                                run(csv,raw,point,ModelType.SPIR,onset,2-onset,true,n,runs,baseSeed,workers,pool);
                                run(csv,raw,point,ModelType.SPIR,onset,2-onset,false,n,runs,baseSeed,workers,pool);
                            }
                            csv.flush(); raw.flush();
                            if(csv.checkError()||raw.checkError())throw new IllegalStateException("write error");
                            System.out.printf(Locale.ROOT,"%s phi=%.2f P=%.2f traced and ablated%n",network,phi,point.probability);
                        }
                    }
                }
            }
        }
    }

    private static void run(PrintWriter csv,PrintWriter raw,Point point,ModelType model,double onset,
            double recovery,boolean forwarding,int n,int runs,long baseSeed,ThreadLocal<Worker> workers,ForkJoinPool pool) {
        double lambda=model==ModelType.SIR?TransmissionProbability.sirLambda(point.probability,1)
                :TransmissionProbability.spirLambda(point.probability,onset,recovery);
        Sample[] samples=new Sample[runs];
        pool.submit(()->IntStream.range(0,runs).parallel().forEach(run->{
            Worker worker=workers.get();worker.trace.reset();
            SpirResult result=worker.simulator.simulateReactiveObserversDiagnostic(model,
                    // Trace and simulator share the immutable placement.
                    worker.observers,lambda,recovery,onset,
                    SeedDerivation.derive(baseSeed,run),worker.trace,forwarding);
            samples[run]=new Sample(result,worker.trace.finish());
        })).join();
        String condition=forwarding?"NORMAL":"BLOCK_OBSERVER_OUTGOING";
        String prefix=String.format(Locale.ROOT,"%s,%.2f,%.2f,%s,%.2f,%.2f,%s",
                point.network,point.phi,point.probability,model,onset,recovery,condition);
        double mean=0,m2=0,majorSum=0,finiteSum=0;int major=0;
        long[] totals=new long[METRICS.length];int[] with=new int[METRICS.length];
        for(int i=0;i<runs;i++) {
            Sample sample=samples[i];SpirResult r=sample.result;
            double delta=r.finalRecoveredFraction()-mean;
            mean+=delta/(i+1);m2+=delta*(r.finalRecoveredFraction()-mean);
            if(r.finalRecoveredFraction()>=.01){major++;majorSum+=r.finalRecoveredFraction();}
            else finiteSum+=r.finalRecoveredCount();
            int[] values=values(sample.trace);
            raw.printf(Locale.ROOT,"%s,%d,%d,%d,%d",prefix,i,r.randomSeed(),r.initialSeed(),r.finalRecoveredCount());
            for(int j=0;j<values.length;j++){totals[j]+=values[j];if(values[j]>0)with[j]++;raw.print(","+values[j]);}
            raw.println();
        }
        csv.printf(Locale.ROOT,"%s,%d,%d,%.12f,%.12f,%d,%.12f,%.12f,%.12f",prefix,n,runs,mean,
                Math.sqrt(m2/(runs-1)),major,major/(double)runs,major==0?0:majorSum/major,
                major==runs?0:finiteSum/(runs-major));
        for(int j=0;j<METRICS.length;j++)csv.print(","+totals[j]+","+with[j]);
        csv.println();
    }

    private static int[] values(ObserverTransmissionTrace.Summary s) {
        return new int[]{s.infectedObservers(),s.observerInfectionsFromP(),s.forwardingObservers(),
                s.locallyContainedForwardingObservers(),s.escapingObservers(),s.escapingBeforeDetection(),
                s.escapingBeforeInfectorOnset(),s.directThreeHopBeforeDetection(),s.observerDescendantCases(),
                s.observerTransmissionEvents(),s.transmissionEvents()};
    }
    private static String value(String[] args,String key,String fallback){String p="--"+key+"=";for(String a:args)if(a.startsWith(p))return a.substring(p.length());return fallback;}
}
