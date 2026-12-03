package observermodel.macstudio;

import observermodel.comparison.MultigraphSimulator;
import observermodel.comparison.MultigraphSimulator.Policy;
import observermodel.comparison.MultigraphSimulator.Result;
import observermodel.experiment.SeedDerivation;
import observermodel.spir.TransmissionProbability;
import observermodel.spir.network.CompactGraph;
import observermodel.spir.network.LargeERGenerator;

import java.io.BufferedInputStream;
import java.io.BufferedOutputStream;
import java.io.DataInputStream;
import java.io.DataOutputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.nio.channels.FileChannel;
import java.nio.channels.FileLock;
import java.nio.channels.OverlappingFileLockException;
import java.nio.file.StandardOpenOption;
import java.security.MessageDigest;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HexFormat;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.SplittableRandom;
import java.util.WeakHashMap;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.IntStream;

/** Standalone, resumable ER drivers for the three Mac Studio studies. */
public final class MacStudioERJobs {
    private static final long MASTER = 202612010941L;
    private static final String KERNEL_ORIGIN_SHA = "1169704e6e60034eb6056f289c35a583bd5129b1f23301343f40667ee5bd0216";
    private static final int CHUNK = 1000;
    private static String SOURCE_FINGERPRINT;
    private static final Path LEGACY_ROOT = Path.of("results/mac-studio");
    private static final String LEGACY_FINGERPRINT =
            "e503f41f615c0af3175bbb2898b4055e995989656776adaf7d370c360db9cc3c:"
            + "256a6f9aee3436a22d0c30d971bbfd9568ff45524f6ce800a3060c62b3f9c74d";
    private static final Map<CompactGraph,String> GRAPH_HASH_CACHE = new WeakHashMap<>();
    private static final Map<boolean[],String> MASK_HASH_CACHE = java.util.Collections.synchronizedMap(new java.util.IdentityHashMap<>());
    private static final int[] TF_F = java.util.stream.IntStream.rangeClosed(0, 18).map(i -> i * 5).toArray();
    private static final double[] TF_T = java.util.stream.DoubleStream.concat(
            java.util.stream.IntStream.rangeClosed(0, 39).mapToDouble(i -> i / 40.0),
            java.util.stream.DoubleStream.of(.99)).toArray();
    private static final int[] FIG2_F = {10,30};
    private static final Model[] MODELS = {new Model("SIR", 1, Double.NaN),
            new Model("SPIR_A2", .5, 2), new Model("SPIR_A0_5", 2, .5)};
    private record Model(String key, double onset, double publicAlpha) {
        boolean spir() { return !Double.isNaN(publicAlpha); }
    }
    private record Cell(String job, int n, int degree, int rep, int phi, Model model, double t, int runs) {}
    private record Sample(int total, int nonQ) {}

    private MacStudioERJobs() {}

    public static void main(String[] args) throws Exception {
        String job = arg(args, "job", "");
        String stage = arg(args, "stage", "all");
        int workers = Integer.parseInt(arg(args, "workers", "8"));
        Path output = Path.of(arg(args, "output", "results/mac-studio"));
        if (!List.of("tf", "fig2", "scaling").contains(job))
            throw new IllegalArgumentException("--job must be tf, fig2, or scaling");
        if (!List.of("pilot", "production", "all").contains(stage))
            throw new IllegalArgumentException("--stage must be pilot, production, or all");
        if (workers < 1 || workers > 14) throw new IllegalArgumentException("workers must be 1..14");
        Path root = output.resolve(job);
        Files.createDirectories(root);
        writeSettings(root, job, workers);
        try (FileChannel channel = FileChannel.open(root.resolve("study.lock"),
                StandardOpenOption.CREATE, StandardOpenOption.WRITE)) {
            FileLock acquired;
            try { acquired = channel.tryLock(); }
            catch (OverlappingFileLockException ex) { acquired = null; }
            if (acquired == null) throw new IllegalStateException("this study is already running: " + root);
            try (FileLock lock = acquired) {
                if (stage.equals("pilot") || stage.equals("all")) pilot(root, job, workers);
                if (stage.equals("production") || stage.equals("all")) {
                    requirePilot(root);
                    if (job.equals("tf")) runTf(root, workers);
                    else if (job.equals("fig2")) runFig2(root, workers);
                    else runScaling(root, workers);
                    aggregate(root, job);
                }
            }
        }
    }

    private static void pilot(Path root, String job, int workers) throws Exception {
        Path gate = root.resolve("validation/PILOT_VERIFIED.json");
        if (Files.exists(gate)) { System.out.println("Pilot already verified: " + gate); return; }
        Path dir = root.resolve("validation"); Files.createDirectories(dir);
        List<String> evidence = new ArrayList<>();
        int[] ns = job.equals("tf") ? new int[]{600,100000}
                : job.equals("fig2") ? new int[]{600,100000} : new int[]{600,10000,20000,40000,80000};
        for (int n : ns) for(int k : (job.equals("fig2")?new int[]{4,8}:new int[]{4})) {
            long graphSeed = seed(job, n, k, 99, 0, 0, 0);
            CompactGraph graph = new LargeERGenerator(n, k).generate(new SplittableRandom(graphSeed));
            GraphAudit audit = audit(graph);
            if (n >= 10000 && audit.giantFraction < .90) throw new IllegalStateException("pilot giant component < 0.90: " + audit);
            int[] phis=job.equals("scaling")?new int[]{10,30}:new int[]{10,30};
            boolean[][] observerMasks=masks(n,phis,observerSeed(job,n,k,99));
            Model[] pilotModels=job.equals("scaling")?new Model[]{MODELS[1]}:MODELS;
            for(int fi=0;fi<phis.length;fi++)for(Model model:pilotModels){
                int phi=phis[fi];double t=job.equals("scaling")?(phi==10?.315:.46774583):.5;
                Cell cell=new Cell(job,n,k,99,phi,model,t,64);
                Sample[] serial=simulate(cell,graph,observerMasks[fi],1,false);
                Sample[] parallel=simulate(cell,graph,observerMasks[fi],workers,false);
                if(!Arrays.equals(serial,parallel))throw new IllegalStateException("worker-count output mismatch, N="+n+", k="+k+", f="+phi+", model="+model.key);
                Sample[] zero=simulate(new Cell(job,n,k,99,phi,model,0,8),graph,observerMasks[fi],1,false);
                for(Sample s:zero)if(s.total!=1||s.nonQ<0||s.nonQ>1)throw new IllegalStateException("T=0 invariant failed");
                evidence.add("N="+n+",k="+k+",f="+phi+",model="+model.key+",graphSHA="+graphSha(graph)+",meanDegree="+graph.meanDegree()
                        +",giantFraction="+audit.giantFraction+",trials=64,workers=1/"+workers+",exactMatch=true");
            }
            System.out.println("PILOT PASS job=" + job + " N=" + n + " k="+k+" " + audit);
        }
        double twoNodeMaxError=twoNodeReference(job,workers);
        evidence.add("independent_two_node_CTMC_reference=T=0.4,20,000 trials/model,max_absolute_error="+twoNodeMaxError);
        String json = "{\n  \"passed\": true,\n  \"job\": \"" + job + "\",\n  \"source_fingerprint\": \""+sourceFingerprint()+"\",\n  \"pilot_only\": true,\n"
                + "  \"production_trials_included\": false,\n  \"kernel\": \"MultigraphSimulator QUARANTINE\",\n"
                + "  \"worker_output_equality\": true,\n  \"evidence\": [\n    \""
                + String.join("\",\n    \"", evidence) + "\"\n  ]\n}\n";
        atomicWrite(gate, json);
    }

    private static double twoNodeReference(String job,int workers)throws Exception {
        CompactGraph graph=CompactGraph.fromEdges(2,new int[]{0},new int[]{1},1);
        boolean[] noObservers={false,false};double t=.4;int runs=20000;double maximum=0;
        for(Model model:MODELS) {
            Cell cell=new Cell(job,2,1,77,0,model,t,runs);
            Sample[] samples=simulate(cell,graph,noObservers,Math.min(workers,4),false);
            int infected=0;for(Sample sample:samples){if(sample.total<1||sample.total>2||sample.nonQ!=sample.total)throw new IllegalStateException("two-node terminal census failed");if(sample.total==2)infected++;}
            double observed=infected/(double)runs,error=Math.abs(observed-t),limit=6*Math.sqrt(t*(1-t)/runs)+2.0/runs;
            if(error>limit)throw new IllegalStateException("two-node exact-CTMC reference failed: "+model.key+" observed="+observed+" expected="+t+" tolerance="+limit);
            maximum=Math.max(maximum,error);
        }
        return maximum;
    }

    private static void requirePilot(Path root) throws Exception {
        Path gate = root.resolve("validation/PILOT_VERIFIED.json");
        if (!Files.exists(gate) || !Files.readString(gate).contains("\"passed\": true")
                || !Files.readString(gate).contains("\"source_fingerprint\": \""+sourceFingerprint()+"\""))
            throw new IllegalStateException("production is gated: run and pass the pilot first: " + gate);
    }

    private static void runTf(Path root, int workers) throws Exception {
        int n=100000, runs=10000, graphs=10, k=4;
        writePredictions(root, "tf", n, graphs, runs);
        for (int rep=0; rep<graphs; rep++) {
            CompactGraph graph = graph(root, n, k, rep, "tf");
            boolean[][] observerMasks = savedMasks(root,n,k,rep,"tf",TF_F);
            for (int f=0; f<TF_F.length; f++) for (Model model: MODELS) for (double t: TF_T) {
                Cell cell = new Cell("tf",n,k,rep,TF_F[f],model,t,runs);
                runCell(root,cell,graph,observerMasks[f],workers);
            }
            System.out.printf(Locale.ROOT,"TF graph %d/%d done%n",rep+1,graphs);
        }
        refineTf(root,workers);
    }

    private static void refineTf(Path root, int workers) throws Exception {
        Path plan=root.resolve("REFINEMENT_PLAN.csv");
        if(Files.exists(plan)) return;
        List<String> lines=new ArrayList<>();lines.add("f,model,T_coarse_peak,T_refined");
        for(int phi:TF_F) for(Model model:MODELS) {
            List<Metric> points=new ArrayList<>();
            for(double t:TF_T) { Metric m=pooledMetric(root,"tf",100000,4,phi,model,t,10); if(m!=null)points.add(m); }
            Metric peak=null;
            for(int i=1;i+1<points.size();i++) if(points.get(i).delta>=points.get(i-1).delta&&points.get(i).delta>=points.get(i+1).delta
                    &&points.get(i).largeRuns>0&&(peak==null||points.get(i).delta>peak.delta)) peak=points.get(i);
            if(peak==null) { lines.add(phi+",\""+model.key+"\",,"); continue; }
            List<String> tValues=new ArrayList<>();
            for(int j=-5;j<=5;j++) { double t=Math.rint((peak.t+j*.005)*1000)/1000.0; if(t>0&&t<.99&&!contains(TF_T,t))tValues.add(String.format(Locale.ROOT,"%.3f",t)); }
            lines.add(phi+",\""+model.key+"\","+peak.t+",\""+String.join(";",tValues)+"\"");
            for(int rep=0;rep<10;rep++) {
                CompactGraph graph=graph(root,100000,4,rep,"tf");boolean[][] masks=savedMasks(root,100000,4,rep,"tf",TF_F);
                for(String v:tValues){double t=Double.parseDouble(v);runCell(root,new Cell("tf",100000,4,rep,phi,model,t,10000),graph,masks[phi/5],workers);}
            }
        }
        atomicWrite(plan, String.join("\n",lines)+"\n");
    }

    private static void runFig2(Path root,int workers)throws Exception {
        int n=100000,runs=100000;
        writePredictions(root,"fig2",n,1,runs);
        for(int k:new int[]{4,8}) {
            CompactGraph graph=graph(root,n,k,0,"fig2");boolean[][] obs=savedMasks(root,n,k,0,"fig2",FIG2_F);
            for(int f=0;f<FIG2_F.length;f++) for(Model model:MODELS) {
                List<Double> ts=fig2Grid(k,FIG2_F[f],model);
                for(double t:ts)runCell(root,new Cell("fig2",n,k,0,FIG2_F[f],model,t,runs),graph,obs[f],workers);
            }
        }
    }

    private static List<Double> fig2Grid(int k,int phi,Model model) {
        List<Double> t=new ArrayList<>();for(int i=0;i<=99;i++)t.add(i/100.0);
        if(model.spir()) {
            double center;
            if(k==4) center=phi==10?(model.publicAlpha==2?.300:.340):(model.publicAlpha==2?.460:.600);
            else center=phi==10?(model.publicAlpha==2?.170:.210):(model.publicAlpha==2?.240:.410);
            for(int j=-9;j<=9;j++)if(j!=0)t.add(Math.rint((center+j*.001)*1000)/1000.0);
        }
        return t.stream().distinct().sorted().toList();
    }

    private static void runScaling(Path root,int workers)throws Exception {
        int[] ns={10000,20000,40000,80000};int graphs=100,runs=10000;Model model=MODELS[1];
        writePredictions(root,"scaling",0,graphs,runs);
        double[] tc={.315,.46774583};
        for(int ni=0;ni<ns.length;ni++)for(int rep=0;rep<graphs;rep++) {
            int n=ns[ni];CompactGraph graph=graph(root,n,4,rep,"scaling");
            boolean[][] obs=savedMasks(root,n,4,rep,"scaling",new int[]{10,30});
            for(int f=0;f<2;f++)runCell(root,new Cell("scaling",n,4,rep,(f==0?10:30),model,tc[f],runs),graph,obs[f],workers);
            if((rep+1)%10==0)System.out.printf(Locale.ROOT,"Scaling N=%d graphs=%d/%d done%n",n,rep+1,graphs);
        }
    }

    private static void runCell(Path root,Cell cell,CompactGraph graph,boolean[] observers,int workers)throws Exception {
        Path dir=cellDir(root,cell);Files.createDirectories(dir);
        Path legacy = reusableLegacyCell(cell, graph, observers);
        for(int offset=0;offset<cell.runs;offset+=CHUNK) {
            int count=Math.min(CHUNK,cell.runs-offset);Path chunk=dir.resolve(String.format(Locale.ROOT,"trials_%06d.bin",offset));
            Path sha=Path.of(chunk+".sha256");
            if(Files.exists(sha)) {
                if(!Files.exists(chunk)||Files.size(chunk)!=count*8L)
                    throw new IOException("checkpoint checksum/size mismatch: "+chunk);
                String[] proof=Files.readString(sha).split("\\R");
                if(proof.length<2||!sha256(chunk).equals(proof[0])||!sourceFingerprint().equals(proof[1]))
                    throw new IOException("checkpoint checksum/source mismatch: "+chunk);
                continue;
            }
            if (legacy != null && importLegacyChunk(legacy, chunk, count)) continue;
            Sample[] samples=simulate(new Cell(cell.job,cell.n,cell.degree,cell.rep,cell.phi,cell.model,cell.t,count),graph,observers,workers,true,offset);
            Path tmp=Files.createTempFile(dir,"chunk-",".tmp");
            try(DataOutputStream out=new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(tmp)))) {
                for(Sample sample:samples){out.writeInt(sample.total);out.writeInt(sample.nonQ);}
            }
            Files.move(tmp,chunk,StandardCopyOption.ATOMIC_MOVE,StandardCopyOption.REPLACE_EXISTING);
            atomicWrite(sha,sha256(chunk)+"\n"+sourceFingerprint()+"\n");
        }
        summarizeCell(root,cell,graph,observers);
        System.out.printf(Locale.ROOT,"CELL complete %s N=%d k=%d rep=%d f=%.2f model=%s T=%.6f/%d%n",
                cell.job,cell.n,cell.degree,cell.rep,cell.phi/100.0,cell.model.key,cell.t,cell.runs);
    }

    private static Path reusableLegacyCell(Cell cell, CompactGraph graph, boolean[] observers) throws Exception {
        if (!sourceFingerprint().endsWith(LEGACY_FINGERPRINT.substring(64))) return null;
        Path dir = cellDir(LEGACY_ROOT.resolve(cell.job), cell);
        Path marker = dir.resolve("CELL_VERIFIED.json");
        if (!Files.isRegularFile(marker)) return null;
        String proof = Files.readString(marker);
        if (!proof.contains("\"source_fingerprint\": \"" + LEGACY_FINGERPRINT + "\"")
                || !proof.contains("\"graphSHA\": \"" + graphSha(graph) + "\"")) return null;
        Path summary = dir.resolve("summary.csv");
        if (!Files.isRegularFile(summary)
                || !proof.contains("\"summarySHA\": \"" + sha256(summary) + "\"")) return null;
        List<String> lines = Files.readAllLines(summary);
        if (lines.size() != 3) return null;
        String[] row = lines.get(1).split(",");
        if (row.length != 19 || !maskSha(observers).equals(row[18])
                || !cell.model.key.equals(row[8]) || !Double.toString(cell.model.publicAlpha).equals(row[9])
                   && !(Double.isNaN(cell.model.publicAlpha) && row[9].isEmpty())
                || Double.doubleToLongBits(cell.t) != Double.doubleToLongBits(Double.parseDouble(row[10]))) return null;
        return dir;
    }

    private static boolean importLegacyChunk(Path legacy, Path destination, int count) throws Exception {
        Path source = legacy.resolve(destination.getFileName());
        Path proofFile = Path.of(source + ".sha256");
        if (!Files.isRegularFile(source) || !Files.isRegularFile(proofFile) || Files.size(source) != count * 8L) return false;
        String[] proof = Files.readString(proofFile).split("\\R");
        if (proof.length < 2 || !LEGACY_FINGERPRINT.equals(proof[1]) || !sha256(source).equals(proof[0])) return false;
        Path tmp = Files.createTempFile(destination.getParent(), "import-", ".tmp");
        Files.copy(source, tmp, StandardCopyOption.REPLACE_EXISTING);
        Files.move(tmp, destination, StandardCopyOption.ATOMIC_MOVE, StandardCopyOption.REPLACE_EXISTING);
        atomicWrite(Path.of(destination + ".sha256"), proof[0] + "\n" + sourceFingerprint() + "\n");
        atomicWrite(Path.of(destination + ".origin"), source + "\n" + LEGACY_FINGERPRINT + "\n");
        return true;
    }

    private static Sample[] simulate(Cell c,CompactGraph graph,boolean[] observers,int workers,boolean progress)throws Exception {
        return simulate(c,graph,observers,workers,progress,0);
    }
    private static Sample[] simulate(Cell c,CompactGraph graph,boolean[] observers,int workers,boolean progress,int offset)throws Exception {
        Sample[] result=new Sample[c.runs];
        double muI=1.0,muP=c.model.onset;
        double lambda=c.model.spir()?TransmissionProbability.spirLambda(c.t,muP,muI):TransmissionProbability.sirLambda(c.t,muI);
        try(ForkJoinPool pool=new ForkJoinPool(workers)) {
            ThreadLocal<MultigraphSimulator> sims=ThreadLocal.withInitial(()->new MultigraphSimulator(graph));
            pool.submit(()->IntStream.range(0,c.runs).parallel().forEach(i->{
                long s=SeedDerivation.derive(MASTER,SeedDerivation.EPIDEMIC,jobCode(c.job),c.n,c.degree,c.rep,
                        modelCode(c.model),c.phi,Double.doubleToLongBits(c.t),offset+i);
                Result r=sims.get().simulate(c.model.spir(),observers,Policy.QUARANTINE,lambda,lambda,
                        muP,muI,1,s,null);
                result[i]=new Sample(r.recovered(),r.nonQuarantinedRecovered());
            })).join();
        }
        return result;
    }

    private record Metric(double t,double meanR,double pLarge,double rLarge,double delta,long largeRuns,long nRuns){}
    private static void summarizeCell(Path root,Cell c,CompactGraph graph,boolean[] observers)throws Exception {
        Path dir=cellDir(root,c),marker=dir.resolve("CELL_VERIFIED.json");
        long[] total=new long[c.n+1],nonq=new long[c.n+1];long trials=0;
        for(int offset=0;offset<c.runs;offset+=CHUNK) {
            int count=Math.min(CHUNK,c.runs-offset);Path file=dir.resolve(String.format(Locale.ROOT,"trials_%06d.bin",offset));
            if(Files.size(file)!=count*8L)throw new IOException("trial chunk size mismatch: "+file);
            try(DataInputStream in=new DataInputStream(new BufferedInputStream(Files.newInputStream(file)))) {
                for(int j=0;j<count;j++){int r=in.readInt(),q=in.readInt();if(r<1||r>c.n||q<0||q>r)throw new IOException("invalid epidemic count");total[r]++;nonq[q]++;trials++;}
            }
        }
        if(trials!=c.runs)throw new IOException("trial count mismatch");
        Metric mt=metrics(total,c.n,c.t),mn=metrics(nonq,c.n,c.t);
        String csv="definition,job,N,degree,meanDegree,rep,phi,model,publicAlpha,T,lambda,runs,largeRuns,pLarge,Rlarge,meanR,Delta_R,graphSHA,observerSHA\n"
                +line("total",c,graph,observers,mt)+line("nonQ",c,graph,observers,mn);
        atomicWrite(dir.resolve("summary.csv"),csv);
        atomicWrite(marker,"{\n  \"verified\": true,\n  \"source_fingerprint\": \""+sourceFingerprint()+"\",\n  \"job\": \""+c.job+"\",\n  \"N\": "+c.n+",\n  \"degree\": "+c.degree+",\n  \"rep\": "+c.rep+",\n  \"f\": "+(c.phi/100.0)+",\n  \"model\": \""+c.model.key+"\",\n  \"T\": "+c.t+",\n  \"run_index_start\": 0,\n  \"run_index_end_exclusive\": "+trials+",\n  \"trials\": "+trials+",\n  \"graphSHA\": \""+graphSha(graph)+"\",\n  \"summarySHA\": \""+sha256(dir.resolve("summary.csv"))+"\"\n}\n");
    }
    private static Metric metrics(long[] hist,int n,double t) {
        long runs=0,large=0;double sum=0,sq=0,largeSum=0;
        for(int r=0;r<hist.length;r++){long x=hist[r];runs+=x;sum+=x*r;sq+=x*(double)r*r;if(r>Math.sqrt(n)){large+=x;largeSum+=x*r;}}
        double mean=sum/runs,variance=Math.max(0,sq/runs-mean*mean),delta=mean==0?Double.NaN:Math.sqrt(variance)/mean;
        return new Metric(t,mean,large/(double)runs,large==0?Double.NaN:largeSum/(large*n),delta,large,runs);
    }
    private static String line(String def,Cell c,CompactGraph g,boolean[] mask,Metric m)throws Exception {
        double lambda=c.model.spir()?TransmissionProbability.spirLambda(c.t,c.model.onset,1):TransmissionProbability.sirLambda(c.t,1);
        return String.format(Locale.ROOT,"%s,%s,%d,%d,%.12f,%d,%.3f,%s,%s,%.9f,%.12g,%d,%d,%.12g,%s,%.12g,%.12g,%s,%s%n",
                def,c.job,c.n,c.degree,g.meanDegree(),c.rep,c.phi/100.0,c.model.key,
                c.model.spir()?Double.toString(c.model.publicAlpha):"",c.t,lambda,m.nRuns,m.largeRuns,m.pLarge,
                Double.isNaN(m.rLarge)?"":String.format(Locale.ROOT,"%.12g",m.rLarge),m.meanR,m.delta,graphSha(g),maskSha(mask));
    }

    private static CompactGraph graph(Path root,int n,int k,int rep,String job)throws Exception {
        Path d=inputDir(root,n,k,rep);Files.createDirectories(d);
        Path edges=d.resolve("edges.bin"),meta=d.resolve("GRAPH_VERIFIED.json");
        if(Files.exists(edges)&&Files.exists(meta)) {
            String expected=Files.readString(meta);if(!expected.contains("\"verified\": true")||!expected.contains("\"edgesSHA\": \""+sha256(edges)+"\""))throw new IOException("graph provenance mismatch: "+d);
            CompactGraph loaded=readGraph(edges,n);loaded.validateSimple();return loaded;
        }
        long s=seed(job,n,k,rep,0,0,0);CompactGraph g=new LargeERGenerator(n,k).generate(new SplittableRandom(s));g.validateSimple();GraphAudit a=audit(g);
        if(n>=10000&&a.giantFraction<.90)throw new IllegalStateException("ER giant component below 0.90");
        writeGraph(edges,g);String proof="{\n  \"verified\": true,\n  \"kind\": \"ER G(N,p)\",\n  \"N\": "+n+",\n  \"meanDegreeTarget\": "+k+",\n  \"p\": "+(k/(n-1.0))+",\n  \"rep\": "+rep+",\n  \"seed\": "+s+",\n  \"edges\": "+g.numberOfEdges()+",\n  \"meanDegreeActual\": "+g.meanDegree()+",\n  \"giantFraction\": "+a.giantFraction+",\n  \"selfLoops\": 0,\n  \"parallelEdges\": 0,\n  \"edgesSHA\": \""+sha256(edges)+"\"\n}\n";
        atomicWrite(meta,proof);return g;
    }
    private static void writeGraph(Path file,CompactGraph g)throws IOException {
        Path tmp=Files.createTempFile(file.getParent(),"edges-",".tmp");int m=g.numberOfEdges();
        try(DataOutputStream out=new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(tmp)))){out.writeInt(g.size());out.writeInt(m);for(int u=0;u<g.size();u++)for(int a=g.arcStart(u);a<g.arcEnd(u);a++){int v=g.neighborAtArc(a);if(u<v){out.writeInt(u);out.writeInt(v);}}}
        Files.move(tmp,file,StandardCopyOption.ATOMIC_MOVE,StandardCopyOption.REPLACE_EXISTING);
    }
    private static CompactGraph readGraph(Path file,int n)throws IOException {
        try(DataInputStream in=new DataInputStream(new BufferedInputStream(Files.newInputStream(file)))){if(in.readInt()!=n)throw new IOException("graph N mismatch");int m=in.readInt();int[] u=new int[m],v=new int[m];for(int i=0;i<m;i++){u[i]=in.readInt();v[i]=in.readInt();}if(in.read()!=-1)throw new IOException("extra graph bytes");return CompactGraph.fromEdges(n,u,v,m);}
    }
    private record GraphAudit(double giantFraction,int components){}
    private static GraphAudit audit(CompactGraph g) {
        int n=g.size(),giant=0,components=0;boolean[] seen=new boolean[n];int[] q=new int[n];
        for(int s=0;s<n;s++)if(!seen[s]){components++;int h=0,t=0;seen[s]=true;q[t++]=s;while(h<t){int u=q[h++];for(int a=g.arcStart(u);a<g.arcEnd(u);a++){int v=g.neighborAtArc(a);if(!seen[v]){seen[v]=true;q[t++]=v;}}}giant=Math.max(giant,t);}
        return new GraphAudit(giant/(double)n,components);
    }
    private static boolean[][] masks(int n,int[] fractions,long seed) {
        int[] order=new int[n];for(int i=0;i<n;i++)order[i]=i;SplittableRandom r=new SplittableRandom(seed);
        for(int i=n-1;i>0;i--){int j=r.nextInt(i+1),x=order[i];order[i]=order[j];order[j]=x;}
        boolean[][] masks=new boolean[fractions.length][n];
        for(int f=0;f<fractions.length;f++){int count=(int)Math.round(n*fractions[f]/100.0);for(int i=0;i<count;i++)masks[f][order[i]]=true;}
        for(int f=1;f<masks.length;f++)for(int i=0;i<n;i++)if(masks[f-1][i]&&!masks[f][i])throw new IllegalStateException("observer masks not nested");
        return masks;
    }
    private static boolean[][] savedMasks(Path root,int n,int k,int rep,String job,int[] fractions)throws Exception {
        Path d=inputDir(root,n,k,rep),proof=d.resolve("MASKS_VERIFIED.json");Files.createDirectories(d);
        if(Files.exists(proof)) {
            String metadata=Files.readString(proof);boolean[][] loaded=new boolean[fractions.length][n];
            for(int f=0;f<fractions.length;f++) {
                Path file=d.resolve("observers_"+fractions[f]+".bin");String sha=sha256(file);
                if(!metadata.contains("\"sha_"+fractions[f]+"\": \""+sha+"\""))throw new IOException("observer mask SHA mismatch: "+file);
                byte[] bytes=Files.readAllBytes(file);if(bytes.length!=n)throw new IOException("observer mask length mismatch: "+file);
                int count=0;for(int i=0;i<n;i++){if(bytes[i]!=0&&bytes[i]!=1)throw new IOException("invalid mask byte");loaded[f][i]=bytes[i]==1;if(loaded[f][i])count++;}
                if(count!=Math.round(n*fractions[f]/100.0))throw new IOException("observer count mismatch: "+file);
            }
            for(int f=1;f<loaded.length;f++)for(int i=0;i<n;i++)if(loaded[f-1][i]&&!loaded[f][i])throw new IOException("observer masks are not nested");
            return loaded;
        }
        boolean[][] generated=masks(n,fractions,observerSeed(job,n,k,rep));
        StringBuilder meta=new StringBuilder("{\n  \"verified\": true,\n  \"N\": "+n+",\n  \"job\": \""+job+"\",\n  \"graphRep\": "+rep+",\n  \"seed\": "+observerSeed(job,n,k,rep)+",\n  \"rule\": \"one deterministic random permutation, exact-size nested prefixes\",\n");
        for(int f=0;f<fractions.length;f++) {
            byte[] bytes=new byte[n];for(int i=0;i<n;i++)bytes[i]=(byte)(generated[f][i]?1:0);
            Path file=d.resolve("observers_"+fractions[f]+".bin"),tmp=Files.createTempFile(d,"mask-",".tmp");
            Files.write(tmp,bytes);Files.move(tmp,file,StandardCopyOption.ATOMIC_MOVE,StandardCopyOption.REPLACE_EXISTING);
            meta.append("  \"sha_").append(fractions[f]).append("\": \"").append(sha256(file)).append("\"");
            meta.append(f+1<fractions.length?",\n":"\n");
        }
        meta.append("}\n");atomicWrite(proof,meta.toString());return generated;
    }
    private static Path inputDir(Path root,int n,int k,int rep) {
        return root.resolve("inputs/N"+n+"/ER"+k+"_rep"+String.format(Locale.ROOT,"%03d",rep));
    }
    private static Path cellDir(Path root,Cell c) {
        return root.resolve("raw/N"+c.n+"/ER"+c.degree+"_rep"+String.format(Locale.ROOT,"%03d",c.rep)
                +"/f"+String.format(Locale.ROOT,"%02d",c.phi)+"/"+c.model.key+"/T"+String.format(Locale.ROOT,"%.6f",c.t));
    }
    private static String graphSha(CompactGraph g) throws Exception {
        synchronized(GRAPH_HASH_CACHE){String cached=GRAPH_HASH_CACHE.get(g);if(cached!=null)return cached;}
        MessageDigest md=MessageDigest.getInstance("SHA-256");
        for(int u=0;u<g.size();u++){
            int degree=g.degree(u);int[] neighbors=new int[degree];
            for(int j=0;j<degree;j++)neighbors[j]=g.neighborAtArc(g.arcStart(u)+j);
            Arrays.sort(neighbors);
            for(int v:neighbors)if(u<v){md.update((byte)(u>>>24));md.update((byte)(u>>>16));md.update((byte)(u>>>8));md.update((byte)u);md.update((byte)(v>>>24));md.update((byte)(v>>>16));md.update((byte)(v>>>8));md.update((byte)v);}
        }
        String value=HexFormat.of().formatHex(md.digest());synchronized(GRAPH_HASH_CACHE){GRAPH_HASH_CACHE.put(g,value);}return value;
    }
    private static String maskSha(boolean[] mask)throws Exception {String cached=MASK_HASH_CACHE.get(mask);if(cached!=null)return cached;MessageDigest md=MessageDigest.getInstance("SHA-256");for(boolean x:mask)md.update((byte)(x?1:0));String value=HexFormat.of().formatHex(md.digest());MASK_HASH_CACHE.put(mask,value);return value;}
    private static long seed(String job,int n,int k,int rep,int f,int model,long extra){return SeedDerivation.derive(MASTER,SeedDerivation.NETWORK,jobCode(job),n,k,rep,f,model,extra);}
    private static long observerSeed(String job,int n,int k,int rep){return SeedDerivation.derive(MASTER,SeedDerivation.OBSERVER,jobCode(job),n,k,rep);}
    private static long jobCode(String job){return switch(job){case "tf"->0x54465f4552L;case "fig2"->0x464947325f4552L;case "scaling"->0x5343414c455f4552L;default->throw new IllegalArgumentException(job);};}
    private static long modelCode(Model m){return m.key.hashCode();}
    private static boolean contains(double[] xs,double x){for(double v:xs)if(Math.abs(v-x)<1e-12)return true;return false;}
    private static String arg(String[] args,String name,String fallback){String prefix="--"+name+"=";for(String a:args)if(a.startsWith(prefix))return a.substring(prefix.length());return fallback;}
    private static void atomicWrite(Path path,String text)throws IOException {Files.createDirectories(path.getParent());Path tmp=Files.createTempFile(path.getParent(),"write-",".tmp");Files.writeString(tmp,text);Files.move(tmp,path,StandardCopyOption.ATOMIC_MOVE,StandardCopyOption.REPLACE_EXISTING);}
    private static String sha256(Path p)throws Exception {MessageDigest md=MessageDigest.getInstance("SHA-256");try(var in=Files.newInputStream(p)){byte[] b=new byte[1<<16];for(int n;(n=in.read(b))>=0;)if(n>0)md.update(b,0,n);}return HexFormat.of().formatHex(md.digest());}
    private static synchronized String sourceFingerprint()throws Exception {
        if(SOURCE_FINGERPRINT==null)SOURCE_FINGERPRINT=sha256(Path.of("app/src/main/java/observermodel/macstudio/MacStudioERJobs.java"))+":"+sha256(Path.of("app/src/main/java/observermodel/comparison/MultigraphSimulator.java"));
        return SOURCE_FINGERPRINT;
    }
    private static void writeSettings(Path root,String job,int workers)throws Exception {
        Path p=root.resolve("SETTINGS.json");if(Files.exists(p)){
            if(!Files.readString(p).contains("\"source_fingerprint\": \""+sourceFingerprint()+"\""))throw new IOException("source changed; use a new results directory rather than mixing study versions");
            return;
        }
        String kernelSha=sha256(Path.of("app/src/main/java/observermodel/comparison/MultigraphSimulator.java"));
        String driverSha=sha256(Path.of("app/src/main/java/observermodel/macstudio/MacStudioERJobs.java"));
        String model="QUARANTINE observer-triggered full permanent quarantine; SPIR P→I and I→R clocks continue; alpha is mean P duration divided by mean I duration; SPIR alpha 2 uses mu_P=.5 and mu_I=1, alpha .5 uses mu_P=2 and mu_I=1; initial seed uniformly non-observer; exact CTMC event simulation";
        String details=switch(job){case "tf"->"N=100000; ER mean degree 4; 10 independent graphs; f=0.00..0.90 step 0.05; T=0..0.975 step .025 plus .99; 10000 trials per graph/cell; SIR and SPIR public alpha 2 and 0.5; R>sqrt(N) operational large-event criterion; peak refinement +/-0.025 in .005 increments";
            case "fig2"->"N=100000; ER mean degree 4 and 8; f=.10,.30; SIR and SPIR public alpha 2 and .5; SIR T grid 0..0.99 by .01; SPIR same plus 18 measured points around each previously selected visual center; 100000 trials per parameter point; report nonQ and total ever-infected definitions";
            default->"ER mean degree 4; SPIR public alpha 2 (onset rate .5, recovery rate 1); f=.10 Tc=.315 and f=.30 Tc=.46774583; N=10000,20000,40000,80000; 100 graph replicates per size; 10000 trials per graph and condition; 1,000,000 trials per (N,f); ordinary unconditional R_total histogram";};
        String json="{\n  \"job\": \""+job+"\",\n  \"status\": \"configured, awaiting Mac Studio pilot\",\n  \"source_fingerprint\": \""+sourceFingerprint()+"\",\n  \"driver_source_sha256\": \""+driverSha+"\",\n  \"model_and_event_rules\": \""+model+"\",\n  \"study\": \""+details+"\",\n  \"master_seed\": "+MASTER+",\n  \"seed_policy\": \"SeedDerivation.EPIDEMIC(master,job,N,k,rep,model,f,T_bits,global_run_index); separate NETWORK and OBSERVER domains\",\n  \"worker_cap\": "+workers+",\n  \"checkpoint_unit\": "+CHUNK+",\n  \"kernel_origin_sha256\": \""+KERNEL_ORIGIN_SHA+"\",\n  \"kernel_source_sha256\": \""+kernelSha+"\",\n  \"output_root\": \"results/mac-studio-er-v2/"+job+"\",\n  \"uses_external_out_directory\": false\n}\n";
        atomicWrite(p,json);
    }
    private static void writePredictions(Path root,String job,int n,int graphs,int runs)throws Exception {
        Path p=root.resolve("PREDICTIONS.json");if(Files.exists(p)){
            if(!Files.readString(p).contains("\"source_fingerprint\": \""+sourceFingerprint()+"\""))throw new IOException("prediction record belongs to another code version");
            return;
        }
        atomicWrite(p,"{\n  \"saved_before_production\": true,\n  \"source_fingerprint\": \""+sourceFingerprint()+"\",\n  \"job\": \""+job+"\",\n  \"exact_invariants\": [\"R_total = initial infections + transmission count\", \"0 <= R_nonQ <= R_total <= N\", \"T=0 leaves exactly the initial seed infected\", \"every graph has no loops or parallel edges\", \"observer masks have exact counts and are nested\", \"all trial indices have deterministic seeds and verified checkpoints\"],\n  \"empirical_hypotheses\": [\"The measured finite-size threshold locations may differ across models and observer fractions\", \"No threshold or scaling collapse is forced when measurements do not support it\"],\n  \"N\": "+n+",\n  \"graph_replicates\": "+graphs+",\n  \"trials_per_graph_cell\": "+runs+"\n}\n");
    }
    private static Metric pooledMetric(Path root,String job,int n,int k,int phi,Model model,double t,int reps)throws Exception {
        long[] hist=new long[n+1];long seen=0;
        for(int rep=0;rep<reps;rep++){Cell c=new Cell(job,n,k,rep,phi,model,t,10000);Path dir=cellDir(root,c);if(!Files.exists(dir.resolve("CELL_VERIFIED.json")))return null;
            for(int offset=0;offset<c.runs;offset+=CHUNK){Path file=dir.resolve(String.format(Locale.ROOT,"trials_%06d.bin",offset));try(DataInputStream in=new DataInputStream(new BufferedInputStream(Files.newInputStream(file)))){for(int j=0;j<CHUNK;j++){hist[in.readInt()]++;in.readInt();seen++;}}}}
        return metrics(hist,n,t);
    }
    private static void aggregate(Path root,String job)throws Exception {
        List<Path> markers;try(var walk=Files.walk(root.resolve("raw"))){markers=walk.filter(p->p.getFileName().toString().equals("CELL_VERIFIED.json")).sorted().toList();}
        StringBuilder all=new StringBuilder("definition,job,N,degree,meanDegree,rep,phi,model,publicAlpha,T,lambda,runs,largeRuns,pLarge,Rlarge,meanR,Delta_R,graphSHA,observerSHA\n");
        int minimum=job.equals("fig2")?1344:job.equals("scaling")?800:23370;
        if(markers.size()<minimum)throw new IOException("incomplete study: verified cells="+markers.size()+", expected at least="+minimum);
        long memberships=0;
        for(Path p:markers){Path csv=p.getParent().resolve("summary.csv");String text=Files.readString(csv);String[] lines=text.split("\n");if(lines.length<3)throw new IOException("incomplete cell summary: "+csv);String marker=Files.readString(p);String expected=marker.replaceAll("(?s).*\\\"summarySHA\\\"\\s*:\\s*\\\"([0-9a-f]{64})\\\".*","$1");if(!marker.contains("\"source_fingerprint\": \""+sourceFingerprint()+"\"")||!sha256(csv).equals(expected))throw new IOException("summary SHA/source mismatch: "+csv);memberships+=Long.parseLong(lines[1].split(",")[11]);all.append(lines[1]).append('\n').append(lines[2]).append('\n');}
        atomicWrite(root.resolve("summary.csv"),all.toString());
        atomicWrite(root.resolve("RUN_STATUS.json"),"{\n  \"job\": \""+job+"\",\n  \"source_fingerprint\": \""+sourceFingerprint()+"\",\n  \"verified_cells\": "+markers.size()+",\n  \"verified_trial_memberships\": "+memberships+",\n  \"last_aggregate\": \""+java.time.Instant.now()+"\",\n  \"data_root\": \"raw/\"\n}\n");
    }
}
