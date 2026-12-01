package observermodel.comparison;

import observermodel.spir.ObserverSampler;
import observermodel.spir.network.*;
import observermodel.spir.experiment.AuditedStudyNetworks;
import observermodel.experiment.SeedDerivation;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.IntStream;
import java.util.zip.*;

/** Plans are preregistered by phase_plane_study.py; uses unchanged audited kernels. */
public final class PhasePlaneStudy {
    static final long MASTER=2026110407L;
    static long seed(long domain,long... values){return SeedDerivation.derive(MASTER,domain,values);}
    record Point(String id,int n,String graph,int replica,double phi,double p,String policy,
                 String model,double lr,double mr,int initial,int runs,String rule) {}
    record Row(long seed,int recovered,int transmissions,int infectedObservers,int detections,
               int selfDetections,int activated,int warned,int quarantined,int peak,double duration,int[] initials) {}
    public static void main(String[] args)throws Exception {
        Locale.setDefault(Locale.ROOT);Path out=Path.of(args[0]);Files.createDirectories(out);
        if(args[1].equals("prepare")){prepare(out);return;}
        Path plan=Path.of(args[2]);String stage=plan.getFileName().toString().replace(".csv","");
        List<Point> points=Files.readAllLines(plan).stream().skip(1).filter(s->!s.isBlank()).map(s->{
            String[] f=s.split(",");return new Point(f[0],Integer.parseInt(f[1]),f[2],Integer.parseInt(f[3]),
                Double.parseDouble(f[4]),Double.parseDouble(f[5]),f[6],f[7],Double.parseDouble(f[8]),Double.parseDouble(f[9]),
                Integer.parseInt(f[10]),Integer.parseInt(f[11]),f[12]);}).toList();
        if(points.stream().map(Point::id).distinct().count()!=points.size())throw new IllegalArgumentException("duplicate plan IDs");
        Path cache=out.resolve(stage+"_raw");Files.createDirectories(cache);
        try(var summary=new PrintWriter(Files.newBufferedWriter(out.resolve(stage+"_summary.csv")))) {
            summary.println("id,N,graph,replica,phi,P,policy,model,lambdaRatio,muRatio,initial,runs,rule,lambda1,lambda2,mu1,mu2,meanRinf,sdRinf,major1,major5,major10,conditionalR5,infectedObserverFraction,meanPeakFraction");
            String current="";CompactGraph graph=null;boolean[] obs=null;double phi=-1;
            ThreadLocal<IncludeTriggerSimulator> workers=null;ThreadLocal<ComparisonSimulator> oldWorkers=null;
            try(var pool=new ForkJoinPool(2)) {
                for(Point p:points) {
                    if(!Set.of("SIR","SPIR").contains(p.model)||p.p<0||p.p>=1||p.phi<0||p.phi>=1||p.runs<2
                       ||!Set.of("include","exclude").contains(p.rule)||!Set.of(1.,2.).contains(p.lr)||!Set.of(1.,2.,3.).contains(p.mr)
                       ||p.initial<1||p.initial>p.n-Math.round(p.phi*p.n)
                       ||p.policy.equals("NONE")!=(p.phi==0))throw new IllegalArgumentException("invalid plan "+p);
                    String key=p.n+"_"+p.graph+"_"+p.replica;
                    if(!key.equals(current)) {
                        graph=StudyGraphs.read(out.resolve("networks/"+key+".bin"));graph.validateSimple();
                        CompactGraph fixed=graph;workers=ThreadLocal.withInitial(()->new IncludeTriggerSimulator(fixed));
                        oldWorkers=ThreadLocal.withInitial(()->new ComparisonSimulator(fixed));current=key;phi=-1;
                    }
                    if(p.phi!=phi){obs=observers(p.n,p.graph,p.replica,p.phi);phi=p.phi;}
                    double[] rates=p.model.equals("SPIR")?MatchedRates.rates(p.p,p.lr,p.mr):new double[]{p.p/(1-p.p),p.p/(1-p.p),1,1};
                    double computed=p.model.equals("SPIR")?MatchedRates.probability(rates[0],rates[1],rates[2],rates[3]):rates[1]/(1+rates[1]);
                    if(Math.abs(computed-p.p)>1e-12)throw new AssertionError("P conversion");
                    Path file=cache.resolve(p.id+".csv.gz");Row[] samples;
                    if(Files.exists(file))samples=read(file,p.runs,p.initial);
                    else {
                        samples=new Row[p.runs];boolean[] mask=obs;
                        var sims=workers;var olds=oldWorkers;
                        long base=seed(SeedDerivation.EPIDEMIC,p.n,p.graph.hashCode(),p.replica,Double.doubleToLongBits(p.phi),Double.doubleToLongBits(p.p),p.initial);
                        pool.submit(()->IntStream.range(0,p.runs).parallel().forEach(run->{
                            long rs=SeedDerivation.derive(base,run);Row r;
                            if(p.rule.equals("include")) {
                                var a=sims.get().simulate(p.model.equals("SPIR"),mask,IncludeTriggerSimulator.Policy.valueOf(p.policy),
                                    rates[0],rates[1],rates[2],rates[3],p.initial,rs,null);
                                r=new Row(rs,a.recovered(),a.transmissions(),a.infectedObservers(),a.detections(),a.selfDetections(),a.uniqueActivated(),a.warned(),a.quarantineCount(),a.peak(),a.duration(),a.initialNodes());
                            } else {
                                var a=olds.get().simulate(p.model.equals("SPIR"),mask,ComparisonSimulator.Policy.valueOf(p.policy),
                                    rates[0],rates[1],rates[2],rates[3],p.initial,rs,null);
                                r=new Row(rs,a.recovered(),a.transmissions(),a.infectedObservers(),a.detections(),a.selfDetections(),a.uniqueActivated(),a.warned(),a.quarantineCount(),a.peak(),a.duration(),a.initialNodes());
                            }
                            if(r.recovered!=p.initial+r.transmissions||r.recovered>p.n||r.selfDetections!=r.infectedObservers
                               ||(p.model.equals("SIR")&&r.infectedObservers!=0)||(p.p==0&&r.recovered!=p.initial))throw new AssertionError("run invariant");
                            for(int u:r.initials)if(mask[u])throw new AssertionError("observer initial");
                            samples[run]=r;
                        })).join();write(file,samples);
                    }
                    double mean=0,m2=0,cond=0,io=0,peak=0;int n1=0,n5=0,n10=0;
                    for(int j=0;j<samples.length;j++) {
                        Row r=samples[j];double v=r.recovered/(double)p.n,d=v-mean;mean+=d/(j+1);m2+=d*(v-mean);
                        if(r.recovered>=Math.ceil(.01*p.n))n1++;
                        if(r.recovered>=Math.ceil(.05*p.n)){n5++;cond+=v;}
                        if(r.recovered>=Math.ceil(.10*p.n))n10++;
                        io+=r.infectedObservers;peak+=r.peak/(double)p.n;
                    }
                    summary.printf("%s,%d,%s,%d,%.4f,%.6f,%s,%s,%.0f,%.0f,%d,%d,%s,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",
                        p.id,p.n,p.graph,p.replica,p.phi,p.p,p.policy,p.model,p.lr,p.mr,p.initial,p.runs,p.rule,
                        rates[0],rates[1],rates[2],rates[3],mean,Math.sqrt(m2/(p.runs-1)),n1/(double)p.runs,n5/(double)p.runs,n10/(double)p.runs,
                        n5==0?Double.NaN:cond/n5,p.phi==0?Double.NaN:io/(p.runs*Math.round(p.phi*p.n)),peak/p.runs);
                    summary.flush();if(summary.checkError())throw new IOException("summary write");System.out.println(p.id+" "+p.runs+" complete");
                }
            }
        }
    }
    static boolean[] observers(int n,String graph,int replica,double phi) {
        // Same random permutation at every phi: observer sets are nested.
        return new ObserverSampler(n).sample(phi,new SplittableRandom(seed(SeedDerivation.OBSERVER,n,graph.hashCode(),replica)));
    }
    static void prepare(Path out)throws Exception {
        Files.createDirectories(out.resolve("networks"));
        try(var w=new PrintWriter(Files.newBufferedWriter(out.resolve("network_audit.csv")))) {
            w.println("N,graph,replica,edges,meanDegree,giantSize,giantFraction,components,isolates,maxDegree,meanDegreeSquared,clustering,degreeAdjustments,repairs,swapAttempts,acceptedSwaps,graphSeed");
            for(int n:new int[]{1000,2000,8000})for(String name:List.of("ER4","SF4","ER8","SF8"))for(int j=0;j<3;j++) {
                String key=n+"_"+name+"_"+j;long rs=seed(SeedDerivation.NETWORK,n,name.hashCode(),j);Path file=out.resolve("networks/"+key+".bin");
                if(Files.exists(file))throw new IllegalStateException("Do not regenerate networks");
                int k=Integer.parseInt(name.substring(2));var rng=new SplittableRandom(rs);
                StudyGraphs.Generated generated=name.startsWith("SF")?StudyGraphs.scaleFree(n,k,rng):null;
                var g=generated==null?new LargeERGenerator(n,k).generate(rng):generated.graph();g.validateSimple();
                StudyGraphs.write(file,g);var a=AuditedStudyNetworks.audit(name,g,rs);double k2=0;
                for(int u=0;u<n;u++)k2+=(double)g.degree(u)*g.degree(u);
                if(Math.abs(g.meanDegree()-k)>.5)throw new AssertionError("mean degree audit");
                w.printf("%d,%s,%d,%d,%.12f,%d,%.12f,%d,%d,%d,%.12f,%.12f,%d,%d,%d,%d,%d%n",n,name,j,a.edges(),a.meanDegree(),a.giantSize(),a.giantFraction(),a.components(),a.isolates(),a.maxDegree(),k2/n,g.clusteringCoefficient(),
                    generated==null?0:generated.degreeAdjustments(),generated==null?0:generated.repairs(),generated==null?0:generated.swapAttempts(),generated==null?0:generated.acceptedSwaps(),rs);
                for(int fi=0;fi<=9;fi++) {
                    boolean[] mask=observers(n,name,j,fi/10.);byte[] bytes=new byte[n];for(int u=0;u<n;u++)if(mask[u])bytes[u]=1;
                    Files.write(out.resolve("networks/obs_"+key+"_"+fi+".bin"),bytes);
                }
            }
        }
    }
    static void write(Path file,Row[] rows)throws Exception {
        Path temp=Path.of(file+".tmp");
        try(var w=new PrintWriter(new GZIPOutputStream(Files.newOutputStream(temp)))) {
            w.println("run,randomSeed,recovered,transmissions,infectedObservers,detections,selfDetections,activated,warned,quarantined,peak,duration,initialNodes");
            for(int j=0;j<rows.length;j++){Row r=rows[j];w.printf("%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%.12f,%s%n",j,r.seed,r.recovered,r.transmissions,r.infectedObservers,r.detections,r.selfDetections,r.activated,r.warned,r.quarantined,r.peak,r.duration,String.join(";",Arrays.stream(r.initials).mapToObj(Integer::toString).toList()));}
            if(w.checkError())throw new IOException("raw write");
        }
        Files.move(temp,file,StandardCopyOption.ATOMIC_MOVE);
    }
    static Row[] read(Path file,int runs,int initial)throws Exception {
        List<Row> rows=new ArrayList<>();
        try(var r=new BufferedReader(new InputStreamReader(new GZIPInputStream(Files.newInputStream(file))))) {
            r.readLine();String line;while((line=r.readLine())!=null){String[] f=line.split(",");if(Integer.parseInt(f[0])!=rows.size())throw new IOException("run index");
                int[] seeds=Arrays.stream(f[12].split(";")).mapToInt(Integer::parseInt).toArray();if(seeds.length!=initial)throw new IOException("initial count");
                rows.add(new Row(Long.parseLong(f[1]),Integer.parseInt(f[2]),Integer.parseInt(f[3]),Integer.parseInt(f[4]),Integer.parseInt(f[5]),Integer.parseInt(f[6]),Integer.parseInt(f[7]),Integer.parseInt(f[8]),Integer.parseInt(f[9]),Integer.parseInt(f[10]),Double.parseDouble(f[11]),seeds));}
        }
        if(rows.size()!=runs)throw new IOException("incomplete raw");return rows.toArray(Row[]::new);
    }
}
