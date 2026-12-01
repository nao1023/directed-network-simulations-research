package observermodel.comparison;

import observermodel.spir.ObserverSampler;
import observermodel.spir.network.*;
import observermodel.spir.experiment.AuditedStudyNetworks;
import observermodel.experiment.SeedDerivation;
import java.nio.file.*;
import java.io.*;
import java.util.*;

/** Endpoint pilot. Does not alter the production epidemic kernel. */
public final class EndpointSmallStudy {
    static final long MASTER = 2026103101L;
    static final double[] PS = {.4, .55, .67, .8};
    static final double[] ALPHAS = {0, .25, .5, .75, 1};
    record Setting(String label, boolean spir, double alpha, int mr) {}
    static List<Setting> settings() {
        var list = new ArrayList<Setting>();
        list.add(new Setting("SIR", false, -1, 1));
        for (int mr : new int[]{1, 3}) for (double a : ALPHAS)
            list.add(new Setting("SPIR_a"+a+"_m"+mr, true, a, mr));
        return list;
    }
    static double[] rates(Setting s, double p) {
        if (!s.spir) return new double[]{p/(1-p), p/(1-p), 1, 1};
        double m2=2.0/(1+s.mr), m1=s.mr*m2, a=s.alpha;
        double b=a*m2+(1-a)*m1, c=m1*m2*p/(1-p);
        double t=2*c/(b+Math.sqrt(b*b+4*a*(1-a)*c));
        double[] r={a*t,(1-a)*t,m1,m2};
        if (Math.abs(MatchedRates.probability(r[0],r[1],r[2],r[3])-p)>1e-12)
            throw new AssertionError("P inversion");
        return r;
    }
    static long seed(long domain, long... coords) { return SeedDerivation.derive(MASTER,domain,coords); }
    public static void main(String[] args) throws Exception {
        Locale.setDefault(Locale.ROOT);
        Path out=Path.of(args[0]); Files.createDirectories(out);
        switch(args[1]) {
            case "prepare" -> prepare(out);
            case "validate" -> validate(out);
            case "run" -> run(out);
            default -> throw new IllegalArgumentException();
        }
    }
    static void prepare(Path out) throws Exception {
        Files.createDirectories(out.resolve("networks"));
        try(var csv=new PrintWriter(Files.newBufferedWriter(out.resolve("network_audit.csv")))) {
            csv.println("graph,N,edges,meanDegree,giantSize,giantFraction,components,isolates,maxDegree,graphSeed,observerSeed");
            for(int j=0;j<3;j++) {
                long gs=seed(SeedDerivation.NETWORK,j), os=seed(SeedDerivation.OBSERVER,j);
                Path file=out.resolve("networks/ER4_"+j+".bin");
                if(!Files.exists(file)) StudyGraphs.write(file,new LargeERGenerator(2000,4).generate(new SplittableRandom(gs)));
                var g=StudyGraphs.read(file); g.validateSimple();
                var a=AuditedStudyNetworks.audit("ER4_"+j,g,gs);
                if(Math.abs(a.meanDegree()-4)>.15 || a.giantFraction()<.95) throw new AssertionError("graph preflight");
                var obs=new ObserverSampler(g.size()).sample(.3,new SplittableRandom(os));
                try(var w=new PrintWriter(Files.newBufferedWriter(out.resolve("networks/observers_"+j+".csv")))) {
                    w.println("node,observer"); for(int u=0;u<g.size();u++) w.println(u+","+(obs[u]?1:0));
                }
                csv.printf("%s,%d,%d,%.12f,%d,%.12f,%d,%d,%d,%d,%d%n", "ER4_"+j,g.size(),a.edges(),a.meanDegree(),a.giantSize(),a.giantFraction(),a.components(),a.isolates(),a.maxDegree(),gs,os);
            }
        }
    }
    static void validate(Path out) throws Exception {
        var g=CompactGraph.fromEdges(4,new int[]{0,0,1,2},new int[]{1,2,2,3},4);
        boolean[] obs={false,true,false,false};
        try(var w=new PrintWriter(Files.newBufferedWriter(out.resolve("independent_ctmc.csv")))) {
            w.println("model,alpha,muRatio,P,intervention,exactMeanRecovered,sampleMeanRecovered,standardError,runs");
            for(double p:new double[]{.4,.67,.8}) for(boolean intervention:new boolean[]{false,true}) for(var s:settings()) {
                double[] r=rates(s,p); var exact=new Exact(g,obs,intervention,r,s.spir);
                double expected=0; int eligible=0;
                for(int u=0;u<4;u++) if(!obs[u]) {
                    int[] h=new int[4];h[u]=s.spir?1:2;
                    int q=s.spir?0:exact.recognize(h,0,u);
                    expected+=exact.solve(h,q); eligible++;
                }
                expected/=eligible;
                var sim=new ComparisonSimulator(g); double sum=0,sum2=0;
                var listener=new ComparisonSimulator.Listener(){public void afterEvent(double t){sim.verifyBookkeeping();}};
                for(int run=0;run<10000;run++) {
                    double x=sim.simulate(s.spir,obs,intervention?ComparisonSimulator.Policy.QUARANTINE:ComparisonSimulator.Policy.NONE,
                        r[0],r[1],r[2],r[3],1,seed(777,run),run<100?listener:null).recovered();
                    sum+=x;sum2+=x*x;
                }
                double mean=sum/10000,se=Math.sqrt(Math.max(0,(sum2-10000*mean*mean)/9999)/10000);
                if(Math.abs(mean-expected)>6*se+.003)throw new AssertionError("independent CTMC mismatch "+s+" "+p);
                w.printf("%s,%.2f,%d,%.2f,%s,%.12f,%.12f,%.12f,10000%n",s.label,s.alpha,s.mr,p,intervention,expected,mean,se);
            }
        }
        // Independent endpoint inversion, zero-rate conservation and reuse checks.
        for(var s:settings()) {
            double[] r=rates(s,0);var sim=new ComparisonSimulator(g);
            if(sim.simulate(s.spir,obs,ComparisonSimulator.Policy.QUARANTINE,r[0],r[1],r[2],r[3],2,1,null).recovered()!=2)
                throw new AssertionError("zero P");
        }
        Files.writeString(out.resolve("VALIDATED"),"66 conditions x 10000 samples; independent exact CTMC; per-event bookkeeping; zero P\n");
    }
    static void run(Path out) throws Exception {
        if(!Files.exists(out.resolve("VALIDATED")) || !Files.exists(out.resolve("predictions.json")))
            throw new IllegalStateException("pre-production audit missing");
        Path raw=out.resolve("raw.csv");
        if(Files.exists(raw))throw new IllegalStateException("refuse overwrite production");
        try(var w=new PrintWriter(Files.newBufferedWriter(raw,StandardOpenOption.CREATE_NEW))) {
            w.println("graph,initial,P,intervention,model,alpha,muRatio,lambda1,lambda2,mu1,mu2,run,randomSeed,recovered,transmissions,infectedObservers,detections,selfDetections,activated,quarantined,peak,duration,quarantinedPEvents,initialNodes");
            for(int j=0;j<3;j++) {
                var g=StudyGraphs.read(out.resolve("networks/ER4_"+j+".bin"));g.validateSimple();
                var obs=new ObserverSampler(g.size()).sample(.3,new SplittableRandom(seed(SeedDerivation.OBSERVER,j)));
                var sim=new ComparisonSimulator(g);
                for(int initial:new int[]{2,100}) for(double p:PS) for(boolean intervention:new boolean[]{false,true}) for(var s:settings()) {
                    double[] r=rates(s,p);
                    for(int run=0;run<100;run++) {
                        long rs=seed(SeedDerivation.EPIDEMIC,j,initial,Double.doubleToLongBits(p),run);
                        int[] qp={0};var listener=new ComparisonSimulator.Listener(){
                            public void quarantine(int node,int health,double time){if(health==1)qp[0]++;}
                        };
                        var result=sim.simulate(s.spir,obs,intervention?ComparisonSimulator.Policy.QUARANTINE:ComparisonSimulator.Policy.NONE,
                            r[0],r[1],r[2],r[3],initial,rs,listener);
                        if(result.recovered()!=initial+result.transmissions())throw new AssertionError("counts");
                        for(int u:result.initialNodes()) if(obs[u])throw new AssertionError("observer seed");
                        if(!s.spir && result.infectedObservers()!=0 && intervention)throw new AssertionError("SIR observer infected");
                        String ids=String.join(";",Arrays.stream(result.initialNodes()).mapToObj(Integer::toString).toList());
                        w.printf("ER4_%d,%d,%.2f,%s,%s,%.2f,%d,%.12f,%.12f,%.12f,%.12f,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%.12f,%d,%s%n",
                            j,initial,p,intervention,s.label,s.alpha,s.mr,r[0],r[1],r[2],r[3],run,rs,result.recovered(),result.transmissions(),
                            result.infectedObservers(),result.detections(),result.selfDetections(),result.uniqueActivated(),result.quarantineCount(),result.peak(),result.duration(),qp[0],ids);
                    }
                    w.flush();if(w.checkError())throw new IOException("raw output");
                    System.out.printf("ER4_%d initial=%d P=%.2f intervention=%s %s 100 complete%n",j,initial,p,intervention,s.label);
                }
            }
        }
        Files.writeString(out.resolve("SIMULATION_COMPLETE"),"52800 production runs completed\n");
    }
    /** Independent acyclic CTMC: scans all pairs and solves expected terminal R, no arc lists or thinning. */
    static final class Exact {
        final CompactGraph g;final boolean[] obs;final boolean on,spir;final double[] r;
        final Map<Long,Double> memo=new HashMap<>();
        Exact(CompactGraph g,boolean[] obs,boolean on,double[] r,boolean spir){this.g=g;this.obs=obs;this.on=on;this.r=r;this.spir=spir;}
        int recognize(int[] h,int q,int u) {
            if(!on)return q;
            if(obs[u]) {q|=1<<u;for(int v=0;v<4;v++)if(g.hasEdge(u,v))q|=1<<v;}
            for(int o=0;o<4;o++)if(obs[o]&&g.hasEdge(o,u)) {
                q|=1<<o;for(int v=0;v<4;v++)if(v!=u&&g.hasEdge(o,v))q|=1<<v;
            }
            return q;
        }
        double solve(int[] h,int q) {
            long key=q;for(int x:h)key=key*4+x;
            if(memo.containsKey(key))return memo.get(key);
            double rate=0,sum=0;
            for(int u=0;u<4;u++) {
                if((h[u]==1||h[u]==2)&&(q&(1<<u))==0)for(int v=0;v<4;v++)
                    if(h[v]==0&&(q&(1<<v))==0&&g.hasEdge(u,v)) {
                        double x=r[h[u]==1?0:1];if(x==0)continue;
                        int[] next=h.clone();next[v]=spir?1:2;
                        int nq=spir?q:recognize(next,q,v);rate+=x;sum+=x*solve(next,nq);
                    }
                if(h[u]==1){int[] next=h.clone();next[u]=2;rate+=r[2];sum+=r[2]*solve(next,recognize(next,q,u));}
                if(h[u]==2){int[] next=h.clone();next[u]=3;rate+=r[3];sum+=r[3]*solve(next,q);}
            }
            double value=rate==0?Arrays.stream(h).filter(x->x==3).count():sum/rate;
            memo.put(key,value);return value;
        }
    }
}
