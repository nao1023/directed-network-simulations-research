package observermodel.comparison;

import observermodel.spir.network.*;
import observermodel.spir.ObserverSampler;
import observermodel.spir.experiment.AuditedStudyNetworks;
import observermodel.experiment.SeedDerivation;
import java.nio.file.*;
import java.io.*;
import java.util.*;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.IntStream;
import java.util.zip.GZIPOutputStream;

/** Preregistered replication of SIR > SPIR, with initial-state and size controls. */
public final class ReversalVerification {
    static final long MASTER=2026110302L;
    static long seed(long domain,long... c){return SeedDerivation.derive(MASTER,domain,c);}
    static Path graphPath(Path out,int n,int g){return out.resolve("networks/ER4_N"+n+"_g"+g+".bin");}
    static Path maskPath(Path out,int n,int g){return out.resolve("networks/obs_N"+n+"_g"+g+".bin");}
    static double[] rates(String mode,double p){double l=mode.equals("SIR_I")?p/(1-p):1/Math.sqrt(1-p)-1;return new double[]{l,l,1,1};}
    public static void main(String[] args)throws Exception {
        Locale.setDefault(Locale.ROOT);Path out=Path.of(args[0]);Files.createDirectories(out);
        switch(args[1]) {
            case "prepare" -> prepare(out);
            case "validate" -> validate(out);
            case "run" -> run(out,Path.of(args[2]));
            case "exact-search" -> exactSearch(out);
            default -> throw new IllegalArgumentException();
        }
    }
    static void prepare(Path out)throws Exception {
        Files.createDirectories(out.resolve("networks"));
        try(var w=new PrintWriter(Files.newBufferedWriter(out.resolve("network_audit.csv")))) {
            w.println("N,graph,edges,meanDegree,giantSize,giantFraction,components,isolates,maxDegree,graphSeed,observerSeed");
            for(int n:new int[]{10000,100000,300000})for(int j=0;j<8;j++) {
                long gs=seed(SeedDerivation.NETWORK,n,j),os=seed(SeedDerivation.OBSERVER,n,j);
                Path path=graphPath(out,n,j);
                if(!Files.exists(path))StudyGraphs.write(path,new LargeERGenerator(n,4).generate(new SplittableRandom(gs)));
                var g=StudyGraphs.read(path);g.validateSimple();var a=AuditedStudyNetworks.audit("ER4",g,gs);
                if(Math.abs(a.meanDegree()-4)>.12||a.giantFraction()<.96||a.giantFraction()>.995)throw new AssertionError("network audit");
                var obs=new ObserverSampler(n).sample(.3,new SplittableRandom(os));
                Path mask=maskPath(out,n,j);
                if(!Files.exists(mask))try(var b=new DataOutputStream(Files.newOutputStream(mask))){for(boolean v:obs)b.writeBoolean(v);}
                w.printf("%d,%d,%d,%.12f,%d,%.12f,%d,%d,%d,%d,%d%n",n,j,a.edges(),a.meanDegree(),a.giantSize(),a.giantFraction(),a.components(),a.isolates(),a.maxDegree(),gs,os);
            }
        }
    }
    static void validate(Path out)throws Exception {
        var g=CompactGraph.fromEdges(5,new int[]{0,0,1,2,2},new int[]{1,2,2,3,4},5);
        boolean[] obs={false,true,false,false,true};
        try(var w=new PrintWriter(Files.newBufferedWriter(out.resolve("validation.csv")))) {
            w.println("P,mode,initial,intervention,exactMean,weightedMean,weightedSE,thinningMean,thinningSE,runs");
            for(double p:new double[]{.4,.5,.7})for(String mode:new String[]{"SIR_I","SPIR_P","SPIR_I"})for(int k:new int[]{1,2})for(boolean on:new boolean[]{false,true}) {
                double[] r=rates(mode,p);var ref=new Exact(g,obs,on,mode,r);double expected=ref.initialMean(k);
                var sim=new Engine(g,obs,on);var old=new ComparisonSimulator(g);double sum=0,sum2=0,os=0,os2=0;
                for(int run=0;run<20000;run++) {
                    long rs=seed(77,run);var v=sim.simulate(mode,k,r,rs,run<100);sum+=v.recovered;sum2+=(double)v.recovered*v.recovered;
                    if(!mode.equals("SPIR_I")){var v2=old.simulate(mode.equals("SPIR_P"),obs,on?ComparisonSimulator.Policy.QUARANTINE:ComparisonSimulator.Policy.NONE,r[0],r[1],1,1,k,rs,null);os+=v2.recovered();os2+=(double)v2.recovered()*v2.recovered();}
                }
                double mean=sum/20000,se=Math.sqrt(Math.max(0,(sum2-20000*mean*mean)/19999)/20000);
                if(Math.abs(mean-expected)>6*se+.003)throw new AssertionError("exact mismatch "+mode);
                double om=os/20000,ose=Math.sqrt(Math.max(0,(os2-20000*om*om)/19999)/20000);
                if(!mode.equals("SPIR_I")&&Math.abs(om-expected)>6*ose+.003)throw new AssertionError("thinning mismatch");
                w.printf("%.2f,%s,%d,%s,%.12f,%.12f,%.12f,%s,%s,20000%n",p,mode,k,on,expected,mean,se,mode.equals("SPIR_I")?"":Double.toString(om),mode.equals("SPIR_I")?"":Double.toString(ose));
            }
        }
        Files.writeString(out.resolve("VALIDATED"),"36 exact CTMC conditions x20000; thinning independent cross-check; every-event invariants\n");
    }
    static void run(Path out,Path plan)throws Exception {
        if(!Files.exists(out.resolve("VALIDATED"))||!Files.exists(out.resolve("predictions.json")))throw new IllegalStateException("preflight missing");
        Files.createDirectories(out.resolve("points"));
        List<String> lines=Files.readAllLines(plan).stream().skip(1).toList();
        for(int n:new int[]{10000,100000,300000})for(int j=0;j<8;j++) {
            var g=StudyGraphs.read(graphPath(out,n,j));g.validateSimple();byte[] bits=Files.readAllBytes(maskPath(out,n,j));boolean[] mask=new boolean[n];for(int u=0;u<n;u++)mask[u]=bits[u]!=0;
            final int graphId=j;
            try(var pool=new ForkJoinPool(8)) {
                Map<Boolean,ThreadLocal<Engine>> engines=new HashMap<>();
                for(boolean on:new boolean[]{false,true}){boolean[] obs=on?mask:new boolean[n];engines.put(on,ThreadLocal.withInitial(()->new Engine(g,obs,on)));}
                for(String line:lines) {
                    String[] c=line.split(",");String id=c[0];if(Integer.parseInt(c[1])!=n||Integer.parseInt(c[2])!=j)continue;
                    double p=Double.parseDouble(c[3]);int initial=Integer.parseInt(c[4]);String mode=c[5];boolean on=Boolean.parseBoolean(c[6]);int runs=Integer.parseInt(c[7]);
                    Path path=out.resolve("points/"+id+".csv.gz");
                    if(Files.exists(path))throw new IllegalStateException("refuse overwrite "+path);
                    double[] rates=rates(mode,p);Sample[] samples=new Sample[runs];
                    pool.submit(()->IntStream.range(0,runs).parallel().forEach(run->{
                        long rs=seed(SeedDerivation.EPIDEMIC,n,graphId,Double.doubleToLongBits(p),initial,on?1:0,run);
                        samples[run]=new Sample(rs,engines.get(on).get().simulate(mode,initial,rates,rs,false));
                    })).join();
                    Path tmp=Path.of(path+".tmp");
                    try(var w=new PrintWriter(new GZIPOutputStream(Files.newOutputStream(tmp)))) {
                        w.println("run,randomSeed,recovered,transmissions,infectedObservers,quarantinedP,quarantined,detections,selfDetections,peak,duration,initialNodes");
                        for(int run=0;run<runs;run++){var s=samples[run];var a=s.result;
                            w.printf("%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%.12f,%s%n",run,s.seed,a.recovered,a.transmissions,a.infectedObs,a.qP,a.qCount,a.detections,a.self,a.peak,a.time,String.join(";",Arrays.stream(a.initial).mapToObj(Integer::toString).toList()));}
                        if(w.checkError())throw new IOException("raw write");
                    }
                    Files.move(tmp,path,StandardCopyOption.ATOMIC_MOVE);System.out.println(id+" "+runs+" complete");System.out.flush();
                }
            }
        }
        Files.writeString(out.resolve("SIMULATION_COMPLETE"),"all planned conditions completed\n");
    }
    record Sample(long seed,Result result){}
    record Result(int recovered,int transmissions,int infectedObs,int qP,int qCount,int detections,int self,int peak,double time,int[] initial){}
    static final class Engine {
        final CompactGraph g;final boolean[] obs,q;final boolean on;final int[] h;
        final TransitionSmallStudy.Bag ps,is,ap,ai;
        int recovered,transmissions,infectedObs,qP,qCount,detections,self,peak;
        Engine(CompactGraph g,boolean[] obs,boolean on){this.g=g;this.obs=obs;this.on=on;q=new boolean[g.size()];h=new int[g.size()];ps=new TransitionSmallStudy.Bag(g.size());is=new TransitionSmallStudy.Bag(g.size());ap=new TransitionSmallStudy.Bag(g.numberOfArcs());ai=new TransitionSmallStudy.Bag(g.numberOfArcs());}
        void removeArc(int a){ap.remove(a);ai.remove(a);}
        void infect(int u,int health){h[u]=health;if(health==1)ps.add(u);else is.add(u);if(obs[u])infectedObs++;
            for(int a=g.arcStart(u);a<g.arcEnd(u);a++){removeArc(g.reverseArc(a));int v=g.neighborAtArc(a);if(h[v]==0&&!q[v]){if(health==1)ap.add(a);else ai.add(a);}}}
        void isolate(int u){if(q[u])return;q[u]=true;qCount++;if(h[u]==1)qP++;for(int a=g.arcStart(u);a<g.arcEnd(u);a++){removeArc(a);removeArc(g.reverseArc(a));}}
        void intervene(int o,int trigger){detections++;if(trigger<0)self++;isolate(o);for(int a=g.arcStart(o);a<g.arcEnd(o);a++){int v=g.neighborAtArc(a);if(v!=trigger)isolate(v);}}
        void detect(int u){if(!on)return;if(obs[u])intervene(u,-1);for(int a=g.arcStart(u);a<g.arcEnd(u);a++){int o=g.neighborAtArc(a);if(obs[o])intervene(o,u);}}
        Result simulate(String mode,int initialCount,double[] r,long seed,boolean check){
            Arrays.fill(h,0);Arrays.fill(q,false);ps.clear();is.clear();ap.clear();ai.clear();recovered=transmissions=infectedObs=qP=qCount=detections=self=0;
            boolean spir=!mode.equals("SIR_I"),initialP=mode.equals("SPIR_P");var rng=new SplittableRandom(seed);int[] initial=new int[initialCount];
            for(int k=0;k<initialCount;){int u=rng.nextInt(g.size());if(obs[u]||h[u]!=0)continue;initial[k++]=u;infect(u,initialP?1:2);}
            if(!initialP)for(int u:initial)detect(u);peak=initialCount;double time=0;if(check)verify();
            while(ps.size+is.size>0){double a=r[0]*ap.size,b=r[1]*ai.size,c=r[2]*ps.size,d=r[3]*is.size,total=a+b+c+d;
                if(!(total>0)||!Double.isFinite(total))throw new AssertionError("rate");time+=-Math.log1p(-rng.nextDouble())/total;double x=rng.nextDouble()*total;
                if(x<a+b){var bag=x<a?ap:ai;int edge=bag.data[rng.nextInt(bag.size)],v=g.neighborAtArc(edge);if(h[v]!=0||q[v])throw new AssertionError("infection");infect(v,spir?1:2);transmissions++;if(!spir)detect(v);}
                else if(x<a+b+c){int u=ps.data[rng.nextInt(ps.size)];ps.remove(u);h[u]=2;is.add(u);for(int e=g.arcStart(u);e<g.arcEnd(u);e++)if(ap.has(e)){ap.remove(e);ai.add(e);}detect(u);}
                else{int u=is.data[rng.nextInt(is.size)];is.remove(u);h[u]=3;recovered++;for(int e=g.arcStart(u);e<g.arcEnd(u);e++)removeArc(e);}
                peak=Math.max(peak,ps.size+is.size);if(check)verify();
            }
            if(recovered!=initialCount+transmissions||ap.size+ai.size!=0||(on&&self!=infectedObs)||(on&&!spir&&infectedObs!=0))throw new AssertionError("counts");
            return new Result(recovered,transmissions,infectedObs,qP,qCount,detections,self,peak,time,initial);
        }
        void verify(){int nr=0,ep=0,ei=0;for(int u=0;u<g.size();u++){
            if((h[u]==1)!=ps.has(u)||(h[u]==2)!=is.has(u))throw new AssertionError("state bags");if(h[u]==3)nr++;
            for(int a=g.arcStart(u);a<g.arcEnd(u);a++){int v=g.neighborAtArc(a);boolean ok=!q[u]&&!q[v]&&h[v]==0,p=ok&&h[u]==1,i=ok&&h[u]==2;
                if(ap.has(a)!=p||ai.has(a)!=i)throw new AssertionError("arcs");if(p)ep++;if(i)ei++;}}
            if(nr!=recovered||ep!=ap.size||ei!=ai.size)throw new AssertionError("bookkeeping");}
    }
    /** Independent all-pairs acyclic CTMC, arbitrary small n and uniform initial subsets. */
    static final class Exact {
        final CompactGraph g;final boolean[] obs;final boolean on,spir,initialP;final double[] r;final int n;
        final Map<Long,Double> cache=new HashMap<>();
        Exact(CompactGraph g,boolean[] obs,boolean on,String mode,double[] r){this.g=g;this.obs=obs;this.on=on;this.r=r;n=g.size();spir=!mode.equals("SIR_I");initialP=mode.equals("SPIR_P");}
        int detect(int q,int u){if(!on)return q;if(obs[u]){q|=1<<u;for(int v=0;v<n;v++)if(g.hasEdge(u,v))q|=1<<v;}
            for(int o=0;o<n;o++)if(obs[o]&&g.hasEdge(o,u)){q|=1<<o;for(int v=0;v<n;v++)if(v!=u&&g.hasEdge(o,v))q|=1<<v;}return q;}
        double initialMean(int k){double[] sum={0,0};initials(new int[n],0,k,sum);return sum[0]/sum[1];}
        void initials(int[] h,int start,int remaining,double[] sum){if(remaining==0){int q=0;if(!initialP)for(int u=0;u<n;u++)if(h[u]==2)q=detect(q,u);sum[0]+=solve(h,q);sum[1]++;return;}
            for(int u=start;u<n;u++)if(!obs[u]){h[u]=initialP?1:2;initials(h,u+1,remaining-1,sum);h[u]=0;}}
        double solve(int[] h,int q){long key=q;for(int v:h)key=(key<<2)|v;if(cache.containsKey(key))return cache.get(key);double rate=0,sum=0;
            for(int u=0;u<n;u++){
                if((h[u]==1||h[u]==2)&&(q&(1<<u))==0)for(int v=0;v<n;v++)if(h[v]==0&&(q&(1<<v))==0&&g.hasEdge(u,v)){
                    double z=r[h[u]==1?0:1];if(z==0)continue;int[] next=h.clone();next[v]=spir?1:2;rate+=z;sum+=z*solve(next,spir?q:detect(q,v));}
                if(h[u]==1){int[] next=h.clone();next[u]=2;rate+=r[2];sum+=r[2]*solve(next,detect(q,u));}
                if(h[u]==2){int[] next=h.clone();next[u]=3;rate+=r[3];sum+=r[3]*solve(next,q);}}
            double value=rate==0?Arrays.stream(h).filter(x->x==3).count():sum/rate;cache.put(key,value);return value;}
    }
    static void exactSearch(Path out)throws Exception {
        try(var w=new PrintWriter(Files.newBufferedWriter(out.resolve("exact_search.csv")))) {
            w.println("candidate,N,edges,observerMask,initial,P,spirLambda,SIRmean,SPIRmean,difference,edgeList");
            for(int candidate=0;candidate<60;candidate++) {
                int n=candidate<30?6:7;var rng=new SplittableRandom(seed(991,candidate));
                ArrayList<Integer> aa=new ArrayList<>(),bb=new ArrayList<>();
                for(int u=0;u<n;u++)for(int v=u+1;v<n;v++)if(rng.nextDouble()<4.0/(n-1)){aa.add(u);bb.add(v);}
                int[] a=aa.stream().mapToInt(Integer::intValue).toArray(),b=bb.stream().mapToInt(Integer::intValue).toArray();var g=CompactGraph.fromEdges(n,a,b,a.length);g.validateSimple();
                var obs=new ObserverSampler(n).sample(2.0/n,rng);int mask=0;for(int u=0;u<n;u++)if(obs[u])mask|=1<<u;
                String edges=String.join(";",IntStream.range(0,a.length).mapToObj(i->a[i]+"-"+b[i]).toList());
                for(double l:new double[]{.25,1.0/3,.5})for(int k:new int[]{1,2}){
                    double p=1-1/((1+l)*(1+l)),sir=l*(l+2);
                    double x=new Exact(g,obs,true,"SIR_I",new double[]{sir,sir,1,1}).initialMean(k);
                    double y=new Exact(g,obs,true,"SPIR_P",new double[]{l,l,1,1}).initialMean(k);
                    w.printf("%d,%d,%d,%d,%d,%.12f,%.12f,%.15f,%.15f,%.15f,%s%n",candidate,n,a.length,mask,k,p,l,x,y,x-y,edges);
                    w.flush();
                }
            }
        }
    }
}
