package observermodel.comparison;

import observermodel.spir.ObserverSampler;
import observermodel.spir.network.*;
import observermodel.spir.experiment.AuditedStudyNetworks;
import observermodel.experiment.SeedDerivation;
import java.nio.file.*;
import java.io.*;
import java.util.*;

/** Model-1 pilot with exact source-stage-weighted Gillespie sampling, no rejection thinning. */
public final class TransitionSmallStudy {
    static final long MASTER=2026103102L;
    static long seed(long domain,long... c){return SeedDerivation.derive(MASTER,domain,c);}
    public static double[] rates(boolean spir,double p,double m,double f) {
        double q=p*f;
        return spir?new double[]{m*q/(1-q),(p-q)/(1-p),m,1}:new double[]{0,p/(1-p),1,1};
    }
    public static void main(String[] args)throws Exception {
        Locale.setDefault(Locale.ROOT);Path out=Path.of(args[0]);Files.createDirectories(out);
        switch(args[1]) {
            case "prepare" -> prepare(out);
            case "validate" -> validate(out);
            case "run" -> run(out,Path.of(args[2]));
            default -> throw new IllegalArgumentException();
        }
    }
    static void prepare(Path out)throws Exception {
        Files.createDirectories(out.resolve("networks"));
        try(var w=new PrintWriter(Files.newBufferedWriter(out.resolve("network_audit.csv")))) {
            w.println("N,graph,edges,meanDegree,giantSize,giantFraction,components,isolates,maxDegree,graphSeed");
            for(int n:new int[]{2000,8000})for(int j=0;j<3;j++) {
                Path file=out.resolve("networks/ER4_N"+n+"_g"+j+".bin");long rs=seed(SeedDerivation.NETWORK,n,j);
                if(!Files.exists(file))StudyGraphs.write(file,new LargeERGenerator(n,4).generate(new SplittableRandom(rs)));
                var g=StudyGraphs.read(file);g.validateSimple();var a=AuditedStudyNetworks.audit("ER4",g,rs);
                if(Math.abs(a.meanDegree()-4)>.2||a.giantFraction()<.95)throw new AssertionError("graph audit");
                w.printf("%d,%d,%d,%.12f,%d,%.12f,%d,%d,%d,%d%n",n,j,a.edges(),a.meanDegree(),a.giantSize(),a.giantFraction(),a.components(),a.isolates(),a.maxDegree(),rs);
                for(double phi:new double[]{.1,.3,.5}) {
                    boolean[] obs=observers(n,j,phi);
                    try(var b=new DataOutputStream(Files.newOutputStream(out.resolve("networks/obs_N"+n+"_g"+j+"_f"+phi+".bin")))) {
                        for(boolean value:obs)b.writeBoolean(value);
                    }
                }
            }
        }
    }
    static boolean[] observers(int n,int j,double phi){return new ObserverSampler(n).sample(phi,new SplittableRandom(seed(SeedDerivation.OBSERVER,n,j,Double.doubleToLongBits(phi))));}
    static void validate(Path out)throws Exception {
        var g=CompactGraph.fromEdges(4,new int[]{0,0,1,2},new int[]{1,2,2,3},4);g.validateSimple();boolean[] obs={false,true,false,false};
        try(var w=new PrintWriter(Files.newBufferedWriter(out.resolve("weighted_validation.csv")))) {
            w.println("model,P,mu1,f,exactMean,sampleMean,standardError,runs");
            for(double p:new double[]{.35,.8})for(boolean spir:new boolean[]{false,true})for(double m:spir?new double[]{.01,1,100}:new double[]{1})for(double f:spir?new double[]{0,.25,.75,1}:new double[]{0}) {
                double[] r=rates(spir,p,m,f);
                if(Math.abs(MatchedRates.probability(r[0],r[1],r[2],r[3])-p)>1e-12)throw new AssertionError("rate inversion");
                var exact=new EndpointSmallStudy.Exact(g,obs,true,r,spir);double expected=0;int eligible=0;
                for(int u=0;u<4;u++)if(!obs[u]) {int[] h=new int[4];h[u]=spir?1:2;int q=spir?0:exact.recognize(h,0,u);expected+=exact.solve(h,q);eligible++;}
                expected/=eligible;var sim=new Weighted(g,obs);double sum=0,sum2=0;
                for(int run=0;run<10000;run++){int value=sim.simulate(spir,r,seed(77,run),run<100).recovered;sum+=value;sum2+=(double)value*value;}
                double mean=sum/10000,se=Math.sqrt(Math.max(0,(sum2-10000*mean*mean)/9999)/10000);
                if(Math.abs(mean-expected)>6*se+.003)throw new AssertionError("independent CTMC mismatch");
                w.printf("%s,%.2f,%.3f,%.2f,%.12f,%.12f,%.12f,10000%n",spir?"SPIR":"SIR",p,m,f,expected,mean,se);
            }
        }
        var sim=new Weighted(g,obs);
        for(boolean spir:new boolean[]{false,true})if(sim.simulate(spir,rates(spir,0,1,0),8,true).recovered!=1)throw new AssertionError("zero P");
        Files.writeString(out.resolve("VALIDATED"),"26 exact CTMC conditions x10000 runs, per-event arc/health audit, zero P, reused simulator\n");
    }
    static void run(Path out,Path plan)throws Exception {
        if(!Files.exists(out.resolve("VALIDATED"))||!Files.exists(out.resolve("predictions.json")))throw new IllegalStateException("missing preflight");
        String stage=plan.getFileName().toString().replace(".csv","");
        Path raw=out.resolve(stage+"_raw.csv");
        try(var w=new PrintWriter(Files.newBufferedWriter(raw,StandardOpenOption.CREATE_NEW))) {
            w.println("id,N,graph,phi,P,model,mu1,f,q,lambda1,lambda2,mu2,run,randomSeed,initialNode,recovered,Sfinal,Pfinal,Ifinal,infectedObservers,quarantinedP,quarantined,detections,selfDetections,duration");
            Map<String,Weighted> sims=new HashMap<>();
            for(String line:Files.readAllLines(plan).stream().skip(1).toList()) {
                String[] c=line.split(",");String id=c[0];int n=Integer.parseInt(c[1]),j=Integer.parseInt(c[2]);double phi=Double.parseDouble(c[3]),p=Double.parseDouble(c[4]);boolean spir=c[5].equals("SPIR");double m=Double.parseDouble(c[6]),f=Double.parseDouble(c[7]);int runs=Integer.parseInt(c[8]);
                String key=n+"_"+j+"_"+phi;
                Weighted sim=sims.get(key);
                if(sim==null){var g=StudyGraphs.read(out.resolve("networks/ER4_N"+n+"_g"+j+".bin"));g.validateSimple();sim=new Weighted(g,observers(n,j,phi));sims.put(key,sim);}
                double[] r=rates(spir,p,m,f);
                if(Math.abs(MatchedRates.probability(r[0],r[1],r[2],r[3])-p)>1e-12)throw new AssertionError("P");
                for(int run=0;run<runs;run++) {
                    long rs=seed(SeedDerivation.EPIDEMIC,n,j,Double.doubleToLongBits(phi),Double.doubleToLongBits(p),run);
                    Result a=sim.simulate(spir,r,rs,false);
                    w.printf("%s,%d,%d,%.2f,%.6f,%s,%.6f,%.6f,%.6f,%.12f,%.12f,1,%d,%d,%d,%d,%d,0,0,%d,%d,%d,%d,%d,%.12f%n",id,n,j,phi,p,spir?"SPIR":"SIR",r[2],f,p*f,r[0],r[1],run,rs,a.initial,a.recovered,n-a.recovered,a.infectedObs,a.qP,a.qCount,a.detections,a.selfDetections,a.time);
                }
                w.flush();if(w.checkError())throw new IOException("raw write");System.out.println(id+" "+runs+" complete");
            }
        }
        Files.writeString(out.resolve(stage+"_COMPLETE"),"complete\n");
    }
    record Result(int initial,int recovered,int infectedObs,int qP,int qCount,int detections,int selfDetections,double time){}
    static final class Bag {
        final int[] data,pos;int size;
        Bag(int n){data=new int[n];pos=new int[n];Arrays.fill(pos,-1);}
        void clear(){for(int i=0;i<size;i++)pos[data[i]]=-1;size=0;}
        void add(int x){if(pos[x]>=0)throw new AssertionError("duplicate bag");pos[x]=size;data[size++]=x;}
        void remove(int x){int i=pos[x];if(i<0)return;int last=data[--size];data[i]=last;pos[last]=i;pos[x]=-1;}
        boolean has(int x){return pos[x]>=0;}
    }
    static final class Weighted {
        final CompactGraph g;final boolean[] obs,q;final int[] h;final Bag ps,is,ap,ai;
        int recovered,infectedObs,qP,qCount,detections,selfDetections,transmissions;
        Weighted(CompactGraph g,boolean[] obs){this.g=g;this.obs=obs;q=new boolean[g.size()];h=new int[g.size()];ps=new Bag(g.size());is=new Bag(g.size());ap=new Bag(g.numberOfArcs());ai=new Bag(g.numberOfArcs());}
        void removeArc(int a){ap.remove(a);ai.remove(a);}
        void infect(int u,boolean spir){h[u]=spir?1:2;if(spir)ps.add(u);else is.add(u);if(obs[u])infectedObs++;
            for(int a=g.arcStart(u);a<g.arcEnd(u);a++){removeArc(g.reverseArc(a));int v=g.neighborAtArc(a);if(h[v]==0&&!q[v]){if(spir)ap.add(a);else ai.add(a);}}}
        void isolate(int u){if(q[u])return;q[u]=true;qCount++;if(h[u]==1)qP++;
            for(int a=g.arcStart(u);a<g.arcEnd(u);a++){removeArc(a);removeArc(g.reverseArc(a));}}
        void intervene(int o,int trigger){detections++;if(trigger<0)selfDetections++;isolate(o);
            for(int a=g.arcStart(o);a<g.arcEnd(o);a++){int v=g.neighborAtArc(a);if(v!=trigger)isolate(v);}}
        void detect(int u){if(obs[u])intervene(u,-1);for(int a=g.arcStart(u);a<g.arcEnd(u);a++){int o=g.neighborAtArc(a);if(obs[o])intervene(o,u);}}
        Result simulate(boolean spir,double[] r,long seed,boolean verify) {
            Arrays.fill(h,0);Arrays.fill(q,false);ps.clear();is.clear();ap.clear();ai.clear();
            recovered=infectedObs=qP=qCount=detections=selfDetections=transmissions=0;
            var rng=new SplittableRandom(seed);int initial;do{initial=rng.nextInt(g.size());}while(obs[initial]);
            infect(initial,spir);if(!spir)detect(initial);double time=0;
            if(verify)verify();
            while(ps.size+is.size>0) {
                double a=r[0]*ap.size,b=r[1]*ai.size,c=r[2]*ps.size,d=r[3]*is.size,total=a+b+c+d;
                if(!(total>0)||!Double.isFinite(total))throw new AssertionError("rate");
                time+=-Math.log1p(-rng.nextDouble())/total;double x=rng.nextDouble()*total;
                if(x<a+b){Bag bag=x<a?ap:ai;int edge=bag.data[rng.nextInt(bag.size)],v=g.neighborAtArc(edge);
                    if(q[v]||h[v]!=0)throw new AssertionError("infection eligibility");infect(v,spir);transmissions++;if(!spir)detect(v);
                } else if(x<a+b+c) {
                    int u=ps.data[rng.nextInt(ps.size)];ps.remove(u);h[u]=2;is.add(u);
                    for(int edge=g.arcStart(u);edge<g.arcEnd(u);edge++)if(ap.has(edge)){ap.remove(edge);ai.add(edge);}
                    detect(u);
                } else {
                    int u=is.data[rng.nextInt(is.size)];is.remove(u);h[u]=3;recovered++;
                    for(int edge=g.arcStart(u);edge<g.arcEnd(u);edge++)removeArc(edge);
                }
                if(verify)verify();
            }
            if(ap.size+ai.size!=0||recovered!=1+transmissions||selfDetections!=infectedObs||(!spir&&infectedObs!=0))throw new AssertionError("final invariants");
            return new Result(initial,recovered,infectedObs,qP,qCount,detections,selfDetections,time);
        }
        void verify(){int np=0,ni=0,nr=0,ep=0,ei=0;
            for(int u=0;u<g.size();u++){
                if((h[u]==1)!=ps.has(u)||(h[u]==2)!=is.has(u))throw new AssertionError("health bag");
                if(h[u]==1)np++;if(h[u]==2)ni++;if(h[u]==3)nr++;
                for(int a=g.arcStart(u);a<g.arcEnd(u);a++){int v=g.neighborAtArc(a);boolean eligible=!q[u]&&!q[v]&&h[v]==0;
                    boolean p=eligible&&h[u]==1,i=eligible&&h[u]==2;
                    if(ap.has(a)!=p||ai.has(a)!=i)throw new AssertionError("arc bag");if(p)ep++;if(i)ei++;}
            }
            if(np!=ps.size||ni!=is.size||nr!=recovered||ep!=ap.size||ei!=ai.size)throw new AssertionError("counts");
        }
    }
}
