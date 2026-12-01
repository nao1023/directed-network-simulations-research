package observermodel.comparison;

import observermodel.spir.network.*;
import observermodel.spir.ObserverSampler;
import observermodel.spir.experiment.AuditedStudyNetworks;
import observermodel.experiment.SeedDerivation;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.IntStream;
import java.util.zip.*;

public final class IncludeTriggerStudyMain {
    private static final long MASTER=20261029;
    private record Point(String graph,double phi,IncludeTriggerSimulator.Policy policy,boolean spir,double lr,double mr,double p,String id) {}
    private record Sample(long seed,IncludeTriggerSimulator.Result result) {}
    public static void main(String[] args)throws Exception {
        Locale.setDefault(Locale.ROOT);
        Path out=Path.of(value(args,"out","out/include_trigger_quarantine_page14_20261103"));Files.createDirectories(out);
        if(value(args,"stage","run").equals("networks")){networks(out);return;}
        int runs=Integer.parseInt(value(args,"runs","100")),initial=Integer.parseInt(value(args,"initial","100"));
        int parallel=Integer.parseInt(value(args,"parallelism","8"));if(runs<2||initial<1||parallel<1)throw new IllegalArgumentException();
        Path plan=Path.of(value(args,"plan",out.resolve("plan_all.csv").toString()));
        List<Point> points=Files.readAllLines(plan).stream().skip(1).filter(x->!x.isBlank()).map(line->{
            String[] f=line.split(",");if(!Set.of("SIR","SPIR").contains(f[3]))throw new IllegalArgumentException("unknown model");
            return new Point(f[0],Double.parseDouble(f[1]),IncludeTriggerSimulator.Policy.valueOf(f[2]),
                f[3].equals("SPIR"),Double.parseDouble(f[4]),Double.parseDouble(f[5]),Double.parseDouble(f[6]),f[7]);}).toList();
        if(points.stream().map(Point::id).distinct().count()!=points.size())throw new IllegalArgumentException("duplicate points");
        for(Point p:points)if(!p.graph.matches("(ER|SF|CL)(4|8)")||!Set.of(0.,.1,.3,.5).contains(p.phi)
                ||!Double.isFinite(p.p)||p.p<0||p.p>=1||!Set.of(1.,2.).contains(p.lr)||!Set.of(1.,2.,3.).contains(p.mr)
                ||(p.policy==IncludeTriggerSimulator.Policy.NONE)!=(p.phi==0))throw new IllegalArgumentException("invalid plan");
        Path cache=out.resolve("points_r"+runs);Files.createDirectories(cache);
        String name="summary_"+plan.getFileName().toString().replace(".csv","")+"_r"+runs+".csv";
        try(var summary=new PrintWriter(Files.newBufferedWriter(out.resolve(name)))) {
            summary.println("id,graph,phi,policy,model,lambdaRatio,muRatio,P,lambda1,lambda2,mu1,mu2,N,initial,runs,meanRinf,sdRinf,ci95Lower,ci95Upper,majorProbability,meanRinfGivenMajor,meanPeakFraction,meanDuration,infectedObserverFraction,meanDetections,meanSelfDetections,meanActivated,meanWarned,meanQuarantined");
            for(String graphName:points.stream().map(Point::graph).distinct().toList()) {
                CompactGraph graph=StudyGraphs.read(out.resolve("networks/"+graphName+".bin"));graph.validateSimple();
                String seedGraph=graphName.startsWith("CL")?"SF"+graphName.substring(2):graphName;
                for(double phi:new double[]{0,.1,.3,.5}) {
                    boolean[] observers=new ObserverSampler(graph.size()).sample(phi,new SplittableRandom(
                        SeedDerivation.derive(MASTER,SeedDerivation.OBSERVER,seedGraph.hashCode(),Double.doubleToLongBits(phi))));
                    try(var pool=new ForkJoinPool(parallel)) {
                        ThreadLocal<IncludeTriggerSimulator> workers=ThreadLocal.withInitial(()->new IncludeTriggerSimulator(graph));
                        for(Point p:points) {
                            if(!p.graph.equals(graphName)||p.phi!=phi)continue;
                            double[] rates=p.spir?MatchedRates.rates(p.p,p.lr,p.mr):new double[]{p.p/(1-p.p),p.p/(1-p.p),1,1};
                            Path file=cache.resolve(p.id+".csv.gz");Sample[] samples;
                            if(Files.exists(file))samples=read(file,runs,initial);
                            else {
                                samples=new Sample[runs];long base=SeedDerivation.derive(MASTER,SeedDerivation.EPIDEMIC,
                                    seedGraph.hashCode(),Double.doubleToLongBits(phi),Double.doubleToLongBits(p.p));
                                pool.submit(()->IntStream.range(0,runs).parallel().forEach(run->{
                                    long seed=SeedDerivation.derive(base,run);var result=workers.get().simulate(p.spir,observers,p.policy,
                                        rates[0],rates[1],rates[2],rates[3],initial,seed,null);
                                    if(result.recovered()<initial||result.recovered()>graph.size()||result.recovered()!=initial+result.transmissions()
                                            ||(!p.spir&&result.infectedObservers()!=0)||(p.p==0&&result.recovered()!=initial))
                                        throw new IllegalStateException("prediction invariant failed");
                                    for(int u:result.initialNodes())if(observers[u])throw new IllegalStateException("observer seed");
                                    samples[run]=new Sample(seed,result);
                                })).join();write(file,samples);
                            }
                            double mean=0,m2=0,majorSum=0,peak=0,duration=0,obs=0,detect=0,self=0,activated=0,warned=0,q=0;int major=0;
                            for(int j=0;j<runs;j++) {
                                var r=samples[j].result;double fraction=r.recovered()/(double)graph.size(),delta=fraction-mean;
                                mean+=delta/(j+1);m2+=delta*(fraction-mean);if(fraction>=.01){major++;majorSum+=fraction;}
                                peak+=r.peak()/(double)graph.size();duration+=r.duration();obs+=r.infectedObservers();detect+=r.detections();
                                self+=r.selfDetections();activated+=r.uniqueActivated();warned+=r.warned();q+=r.quarantineCount();
                            }
                            double sd=Math.sqrt(m2/(runs-1)),half=1.96*sd/Math.sqrt(runs),obsDen=runs*Math.round(phi*graph.size());
                            summary.printf("%s,%s,%.1f,%s,%s,%.0f,%.0f,%.8f,%.12f,%.12f,%.12f,%.12f,%d,%d,%d,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",
                                p.id,p.graph,phi,p.policy,p.spir?"SPIR":"SIR",p.lr,p.mr,p.p,rates[0],rates[1],rates[2],rates[3],graph.size(),initial,runs,
                                mean,sd,Math.max(0,mean-half),Math.min(1,mean+half),major/(double)runs,major==0?Double.NaN:majorSum/major,
                                peak/runs,duration/runs,obsDen==0?Double.NaN:obs/obsDen,detect/runs,self/runs,activated/runs,warned/runs,q/runs);
                            summary.flush();if(summary.checkError())throw new IOException("summary write failed");
                            System.out.printf("%s phi=%.1f %s %s lr=%.0f mr=%.0f P=%.3f %d complete%n",graphName,phi,p.policy,p.spir?"SPIR":"SIR",p.lr,p.mr,p.p,runs);
                        }
                    }
                }
            }
        }
    }
    private static void write(Path file,Sample[] samples)throws IOException {
        Path temp=Path.of(file+".tmp");
        try(var w=new PrintWriter(new GZIPOutputStream(Files.newOutputStream(temp)))) {
            w.println("run,randomSeed,recovered,transmissions,infectedObservers,detections,selfDetections,activated,warned,quarantined,peak,duration,initialNodes");
            for(int j=0;j<samples.length;j++){var s=samples[j];var r=s.result;
                String initial=String.join(";",Arrays.stream(r.initialNodes()).mapToObj(Integer::toString).toList());
                w.printf("%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%.12f,%s%n",j,s.seed,r.recovered(),r.transmissions(),r.infectedObservers(),
                    r.detections(),r.selfDetections(),r.uniqueActivated(),r.warned(),r.quarantineCount(),r.peak(),r.duration(),initial);
            }
            if(w.checkError())throw new IOException("raw write failed");
        }
        Files.move(temp,file,StandardCopyOption.ATOMIC_MOVE);
    }
    private static Sample[] read(Path file,int runs,int initial)throws IOException {
        List<Sample> rows=new ArrayList<>();
        try(var r=new BufferedReader(new InputStreamReader(new GZIPInputStream(Files.newInputStream(file))))) {
            r.readLine();String line;while((line=r.readLine())!=null){String[] f=line.split(",");
                if(Integer.parseInt(f[0])!=rows.size())throw new IOException("raw order");
                int[] nodes=Arrays.stream(f[12].split(";")).mapToInt(Integer::parseInt).toArray();if(nodes.length!=initial)throw new IOException("seed count mismatch");
                rows.add(new Sample(Long.parseLong(f[1]),new IncludeTriggerSimulator.Result(Integer.parseInt(f[2]),Integer.parseInt(f[3]),Integer.parseInt(f[4]),
                    Integer.parseInt(f[5]),Integer.parseInt(f[6]),Integer.parseInt(f[7]),Integer.parseInt(f[8]),Integer.parseInt(f[9]),Integer.parseInt(f[10]),Double.parseDouble(f[11]),nodes)));}
        }
        if(rows.size()!=runs)throw new IOException("incomplete point");return rows.toArray(Sample[]::new);
    }
    private static void networks(Path out)throws Exception {
        Files.createDirectories(out.resolve("networks"));
        try(var w=new PrintWriter(Files.newBufferedWriter(out.resolve("network_audit.csv")))) {
            w.println("graph,N,edges,meanDegree,meanDegreeSquared,maxDegree,minimumDegree,giantSize,giantFraction,components,isolates,assortativity,clusteringSampleMean,clusteringSampleSE,degreeAdjustments,repairs,swapAttempts,acceptedSwaps,seed");
            for(int k:new int[]{4,8})for(String type:List.of("ER","SF")) {
                String name=type+k;long seed=SeedDerivation.derive(MASTER,SeedDerivation.NETWORK,name.hashCode());var random=new SplittableRandom(seed);
                StudyGraphs.Generated generated=type.equals("SF")?StudyGraphs.scaleFree(100000,k,random):null;
                CompactGraph g=generated==null?new LargeERGenerator(100000,k).generate(random):generated.graph();g.validateSimple();
                if(Math.abs(g.meanDegree()-k)>.05)throw new IllegalStateException("mean degree preflight");
                StudyGraphs.write(out.resolve("networks/"+name+".bin"),g);
                var a=AuditedStudyNetworks.audit(name,g,seed);double sum2=0,sum3=0,pair=0;int min=Integer.MAX_VALUE;
                for(int u=0;u<g.size();u++){double d=g.degree(u);sum2+=d*d;sum3+=d*d*d;min=Math.min(min,(int)d);
                    for(int arc=g.arcStart(u);arc<g.arcEnd(u);arc++)pair+=d*g.degree(g.neighborAtArc(arc));}
                double endpoint=sum2/g.numberOfArcs(),assort=(pair/g.numberOfArcs()-endpoint*endpoint)/(sum3/g.numberOfArcs()-endpoint*endpoint);
                double cm=0,cs=0;int count=10000;
                for(int j=0;j<count;j++) {int u=random.nextInt(g.size()),d=g.degree(u),tri=0;
                    for(int x=g.arcStart(u);x<g.arcEnd(u);x++)for(int y=x+1;y<g.arcEnd(u);y++)if(g.hasEdge(g.neighborAtArc(x),g.neighborAtArc(y)))tri++;
                    double c=d<2?0:2.*tri/(d*(d-1));cm+=c;cs+=c*c;}
                double cmean=cm/count,cse=Math.sqrt(Math.max(0,(cs-count*cmean*cmean)/(count-1)/count));
                w.printf("%s,%d,%d,%.12f,%.12f,%d,%d,%d,%.12f,%d,%d,%.12f,%.12f,%.12f,%d,%d,%d,%d,%d%n",
                    name,g.size(),g.numberOfEdges(),g.meanDegree(),sum2/g.size(),a.maxDegree(),min,a.giantSize(),a.giantFraction(),a.components(),a.isolates(),assort,cmean,cse,
                    generated==null?0:generated.degreeAdjustments(),generated==null?0:generated.repairs(),generated==null?0:generated.swapAttempts(),generated==null?0:generated.acceptedSwaps(),seed);
                w.flush();if(w.checkError())throw new IOException("audit write");
                System.out.printf("NETWORK PASS %s N=%d mean=%.6f giant=%.6f maxDegree=%d assort=%.5f%n",name,g.size(),g.meanDegree(),a.giantFraction(),a.maxDegree(),assort);
            }
        }
    }
    private static String value(String[] args,String key,String fallback){String prefix="--"+key+"=";for(String s:args)if(s.startsWith(prefix))return s.substring(prefix.length());return fallback;}
}
