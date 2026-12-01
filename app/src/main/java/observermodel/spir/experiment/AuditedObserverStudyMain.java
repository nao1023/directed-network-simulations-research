package observermodel.spir.experiment;

import observermodel.experiment.SeedDerivation;
import observermodel.spir.*;
import observermodel.spir.network.CompactGraph;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.IntStream;
import java.util.zip.*;

/** Audited ER/BA study; plans and atomic per-condition files allow reproducible continuation. */
public final class AuditedObserverStudyMain {
    private static final long MASTER=20261027;
    private record Point(String network,double phi,String axis,double value,ModelType model,double mu1,double mu2,String id) {}
    private record Worker(SpirSimulator simulator,ObserverOutcomeClassifier classifier) {}
    private record Sample(long seed,int initial,int recovered,ObserverOutcomeClassifier.Counts counts) {}
    private static final String HEADER="id,networkType,phi,axis,value,model,mu1,mu2,lambda,lambda1,lambda2,P,N,runs,observerCount,meanRinf,sdRinf,ci95Lower,ci95Upper,majorRuns,majorOutbreakProbability,meanRinfGivenMajor,meanCasesGivenFinite,sumInfectedObservers,sumCategory1,sumCategory2,sumCategory3,sumPreDetection,sumPostDetection,sumPostOnly,infectedObserverFraction,category1AllObservers,category2AllObservers,category3AllObservers,category1GivenInfected,category2GivenInfected,category3GivenInfected";

    public static void main(String[] args) throws Exception {
        Path out=Path.of(value(args,"out","out/audited_observer_er_ba_n100000"));
        if(value(args,"stage","run").equals("preflight")) {
            AuditedStudyNetworks.preflight(out,Integer.parseInt(value(args,"n","100000")),MASTER);return;
        }
        Path plan=Path.of(value(args,"plan",out.resolve("plan_coarse.csv").toString()));
        int runs=Integer.parseInt(value(args,"runs","1000"));
        int parallelism=Integer.parseInt(value(args,"parallelism","8"));
        if(runs<2||parallelism<1)throw new IllegalArgumentException("invalid run count");
        List<Point> points=Files.readAllLines(plan).stream().skip(1).filter(s->!s.isBlank()).map(line->{
            String[] f=line.split(",");return new Point(f[0],Double.parseDouble(f[1]),f[2],Double.parseDouble(f[3]),ModelType.valueOf(f[4]),Double.parseDouble(f[5]),Double.parseDouble(f[6]),f[7]);
        }).toList();
        if(points.stream().map(Point::id).distinct().count()!=points.size())throw new IllegalArgumentException("duplicate point ids");
        for (Point point : points) {
            if (!Double.isFinite(point.phi) || point.phi < 0 || point.phi >= 1)
                throw new IllegalArgumentException("observer fraction must be in [0,1)");
            if (!Set.of("ER", "BA").contains(point.network) || !Set.of("P", "LAMBDA").contains(point.axis))
                throw new IllegalArgumentException("unsupported network or axis");
            if (!Double.isFinite(point.value) || point.value < 0 || (point.axis.equals("P") && point.value >= 1))
                throw new IllegalArgumentException("invalid sweep value");
        }
        Path cache=out.resolve("points_r"+runs);Files.createDirectories(cache);
        Path summary=out.resolve("summary_"+plan.getFileName().toString().replace(".csv","")+"_r"+runs+".csv");
        try(PrintWriter csv=new PrintWriter(Files.newBufferedWriter(summary))) {
            csv.println(HEADER);
            for(String network:new String[]{"ER","BA"}) {
                CompactGraph graph=AuditedStudyNetworks.load(out,network);graph.validateSimple();
                var audit=AuditedStudyNetworks.audit(network,graph,0);
                if(Math.abs(graph.meanDegree()-4)>.03)throw new IllegalStateException("preflight degree check failed");
                int networkCode=network.equals("ER")?0:1;
                try(ForkJoinPool pool=new ForkJoinPool(parallelism)) {
                    for(double phi:points.stream().filter(p->p.network.equals(network)).mapToDouble(Point::phi).distinct().sorted().toArray()) {
                        boolean[] observers=new ObserverSampler(graph.size()).sample(phi,new SplittableRandom(
                                SeedDerivation.derive(MASTER,SeedDerivation.OBSERVER,networkCode,Double.doubleToLongBits(phi))));
                        ThreadLocal<Worker> workers=ThreadLocal.withInitial(()->new Worker(new SpirSimulator(graph),new ObserverOutcomeClassifier(observers)));
                        for(Point point:points) {
                            if(!point.network.equals(network)||Math.abs(point.phi-phi)>1e-9)continue;
                            if(!Double.isFinite(point.mu1)||!Double.isFinite(point.mu2)||point.mu1<=0||point.mu2<=0
                                    ||!Double.isFinite(point.value)||point.value<0)throw new IllegalArgumentException("invalid rates");
                            double lambda=point.axis.equals("LAMBDA")?point.value
                                    :point.model==ModelType.SIR?TransmissionProbability.sirLambda(point.value,1)
                                    :TransmissionProbability.spirLambda(point.value,point.mu1,point.mu2);
                            double probability=point.model==ModelType.SIR?TransmissionProbability.sir(lambda,1)
                                    :TransmissionProbability.spir(lambda,point.mu1,point.mu2);
                            Path file=cache.resolve(point.id+".csv.gz");
                            Sample[] samples;
                            if(Files.exists(file)) samples=read(file,runs);
                            else {
                                samples=new Sample[runs];
                                long base=SeedDerivation.derive(MASTER,SeedDerivation.EPIDEMIC,networkCode,
                                        Double.doubleToLongBits(phi),point.axis.equals("P")?1:0,Double.doubleToLongBits(point.value));
                                pool.submit(()->IntStream.range(0,runs).parallel().forEach(run->{
                                    Worker w=workers.get();w.classifier.reset();long seed=SeedDerivation.derive(base,run);
                                    var result=w.simulator.simulateReactiveObserversDiagnostic(point.model,observers,lambda,
                                            point.mu2,point.mu1,seed,w.classifier,true);
                                    var counts=w.classifier.finish();
                                    if(observers[result.initialSeed()])throw new IllegalStateException("observer initial seed");
                                    if(result.finalRecoveredCount()>audit.giantSize())throw new IllegalStateException("epidemic exceeds graph component bound");
                                    if(w.simulator.recoveredObserverCount()!=counts.infectedObservers())throw new IllegalStateException("observer count mismatch");
                                    if(point.model==ModelType.SIR&&counts.infectedObservers()!=0)throw new IllegalStateException("SIR observer infection");
                                    if(lambda==0&&result.finalRecoveredCount()!=1)throw new IllegalStateException("zero-rate prediction failed");
                                    samples[run]=new Sample(seed,result.initialSeed(),result.finalRecoveredCount(),counts);
                                })).join();
                                write(file,samples);
                            }
                            summarize(csv,point,lambda,probability,graph.size(),runs,samples);
                            csv.flush();if(csv.checkError())throw new IOException("summary write error");
                            System.out.printf(Locale.ROOT,"%s phi=%.1f %s=%.4f %s mu1=%.1f completed %d%n",network,phi,point.axis,point.value,point.model,point.mu1,runs);
                        }
                    }
                }
            }
        }
        System.out.println(summary.toAbsolutePath());
    }

    private static void write(Path file,Sample[] samples) throws IOException {
        Path temporary=Path.of(file+".tmp");
        try(PrintWriter raw=new PrintWriter(new GZIPOutputStream(Files.newOutputStream(temporary)))) {
            raw.println("run,randomSeed,initialSeed,recoveredCount,infectedObservers,category1,category2,category3,preDetection,postDetection,postOnly");
            for(int i=0;i<samples.length;i++) {
                Sample s=samples[i];var c=s.counts;
                raw.printf(Locale.ROOT,"%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d%n",i,s.seed,s.initial,s.recovered,
                        c.infectedObservers(),c.noTransmission(),c.childrenDidNotTransmit(),c.childrenTransmitted(),
                        c.childTransmissionBeforeDetection(),c.childTransmissionAfterDetection(),c.afterDetectionOnly());
            }
            if(raw.checkError())throw new IOException("raw write error");
        }
        Files.move(temporary,file,StandardCopyOption.ATOMIC_MOVE);
    }

    private static Sample[] read(Path file,int expected) throws IOException {
        List<Sample> samples=new ArrayList<>();
        try(BufferedReader reader=new BufferedReader(new InputStreamReader(new GZIPInputStream(Files.newInputStream(file))))) {
            reader.readLine();String line;
            while((line=reader.readLine())!=null) {
                String[] a=line.split(",");if(Integer.parseInt(a[0])!=samples.size())throw new IOException("invalid run order");
                samples.add(new Sample(Long.parseLong(a[1]),Integer.parseInt(a[2]),Integer.parseInt(a[3]),
                        new ObserverOutcomeClassifier.Counts(Integer.parseInt(a[4]),Integer.parseInt(a[5]),Integer.parseInt(a[6]),Integer.parseInt(a[7]),Integer.parseInt(a[8]),Integer.parseInt(a[9]),Integer.parseInt(a[10]))));
            }
        }
        if(samples.size()!=expected)throw new IOException("incomplete condition");
        return samples.toArray(Sample[]::new);
    }

    private static void summarize(PrintWriter csv,Point p,double lambda,double probability,int n,int runs,Sample[] samples) {
        double mean=0,m2=0,majorSum=0,finiteSum=0;int major=0;long[] counts=new long[7];
        for(int i=0;i<samples.length;i++) {
            Sample s=samples[i];double fraction=s.recovered/(double)n,d=fraction-mean;mean+=d/(i+1);m2+=d*(fraction-mean);
            if(fraction>=.01){major++;majorSum+=fraction;}else finiteSum+=s.recovered;
            var c=s.counts;int[] a={c.infectedObservers(),c.noTransmission(),c.childrenDidNotTransmit(),c.childrenTransmitted(),c.childTransmissionBeforeDetection(),c.childTransmissionAfterDetection(),c.afterDetectionOnly()};
            for(int j=0;j<a.length;j++)counts[j]+=a[j];
        }
        if(counts[0]!=counts[1]+counts[2]+counts[3])throw new IllegalStateException("partition sum");
        double sd=Math.sqrt(m2/(runs-1)),half=1.96*sd/Math.sqrt(runs);int observerCount=(int)Math.round(p.phi*n);
        csv.printf(Locale.ROOT,"%s,%s,%.1f,%s,%.8f,%s,%.8f,%.8f,%.12f,%.12f,%.12f,%.12f,%d,%d,%d,%.12f,%.12f,%.12f,%.12f,%d,%.12f,%.12f,%.12f",
                p.id,p.network,p.phi,p.axis,p.value,p.model,p.mu1,p.mu2,lambda,lambda,lambda,probability,n,runs,observerCount,
                mean,sd,Math.max(0,mean-half),Math.min(1,mean+half),major,major/(double)runs,major==0?0:majorSum/major,major==runs?0:finiteSum/(runs-major));
        for(long c:counts)csv.print(","+c);
        for(int j=0;j<4;j++)csv.printf(Locale.ROOT,",%.12f",counts[j]/(double)(runs*(long)observerCount));
        for(int j=1;j<4;j++)csv.printf(Locale.ROOT,",%.12f",counts[0]==0?Double.NaN:counts[j]/(double)counts[0]);
        csv.println();
    }
    private static String value(String[] args,String key,String fallback){String prefix="--"+key+"=";for(String a:args)if(a.startsWith(prefix))return a.substring(prefix.length());return fallback;}
}
