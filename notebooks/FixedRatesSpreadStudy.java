package observermodel.comparison;

import observermodel.spir.network.*;
import observermodel.spir.ObserverSampler;
import observermodel.spir.experiment.AuditedStudyNetworks;
import observermodel.experiment.SeedDerivation;
import java.nio.file.*;
import java.io.*;
import java.util.*;

/** Direct lambda1/mu1 replication using the independently validated weighted kernel. */
public final class FixedRatesSpreadStudy {
    static final long MASTER=2026110301L;
    static long seed(long domain,long... x){return SeedDerivation.derive(MASTER,domain,x);}
    static Path graph(Path out,int n,int j){return out.resolve("networks/ER4_N"+n+"_g"+j+".bin");}
    static Path mask(Path out,int n,int j,double phi){return out.resolve("networks/obs_N"+n+"_g"+j+"_f"+phi+".bin");}
    public static void main(String[] args)throws Exception {
        Locale.setDefault(Locale.ROOT);Path out=Path.of(args[0]);Files.createDirectories(out.resolve("networks"));
        if(args[1].equals("prepare")){prepare(out);return;}
        if(!Files.exists(out.resolve("predictions.json"))||!Files.exists(out.resolve("VALIDATED")))throw new IllegalStateException("preflight missing");
        try(var w=new PrintWriter(Files.newBufferedWriter(out.resolve("raw.csv"),StandardOpenOption.CREATE_NEW))) {
            w.println("id,N,graph,phi,P,model,mu1,lambda1,lambda2,run,randomSeed,initialNode,recovered,Sfinal,Pfinal,Ifinal,infectedObservers,quarantinedP,duration");
            Map<String,TransitionSmallStudy.Weighted> sims=new HashMap<>();
            for(String line:Files.readAllLines(out.resolve("plan.csv")).stream().skip(1).toList()) {
                String[] x=line.split(",");String id=x[0];int n=Integer.parseInt(x[1]),j=Integer.parseInt(x[2]);double phi=Double.parseDouble(x[3]),p=Double.parseDouble(x[4]);boolean spir=x[5].equals("SPIR");double mu=Double.parseDouble(x[6]),l1=Double.parseDouble(x[7]);int runs=Integer.parseInt(x[8]);
                double q=l1/(l1+mu),l2=spir?(p-q)/(1-p):p/(1-p);
                if(l2< -1e-10)throw new IllegalArgumentException("infeasible lambda1,mu1");l2=Math.max(0,l2);
                double[] rates={l1,l2,mu,1};if(Math.abs(MatchedRates.probability(l1,l2,mu,1)-p)>1e-11)throw new AssertionError("P reconstruction");
                String key=n+"_"+j+"_"+phi;var sim=sims.get(key);
                if(sim==null){byte[] bits=Files.readAllBytes(mask(out,n,j,phi));boolean[] obs=new boolean[n];for(int u=0;u<n;u++)obs[u]=bits[u]!=0;
                    sim=new TransitionSmallStudy.Weighted(StudyGraphs.read(graph(out,n,j)),obs);sims.put(key,sim);}
                for(int run=0;run<runs;run++) {
                    long rs=seed(SeedDerivation.EPIDEMIC,n,j,Double.doubleToLongBits(phi),Double.doubleToLongBits(p),run);
                    var a=sim.simulate(spir,rates,rs,false);
                    w.printf("%s,%d,%d,%.2f,%.6f,%s,%.12g,%.12g,%.12g,%d,%d,%d,%d,%d,0,0,%d,%d,%.12g%n",id,n,j,phi,p,spir?"SPIR":"SIR",mu,l1,l2,run,rs,a.initial(),a.recovered(),n-a.recovered(),a.infectedObs(),a.qP(),a.time());
                }
                w.flush();if(w.checkError())throw new IOException("raw output");System.out.println(id+" "+runs+" complete");
            }
        }
        Files.writeString(out.resolve("COMPLETE"),"simulation complete\n");
    }
    static void prepare(Path out)throws Exception {
        Path old=Path.of("out/transition_fixedP_pilot_20261031/networks");
        try(var w=new PrintWriter(Files.newBufferedWriter(out.resolve("network_audit.csv")))) {
            w.println("N,graph,edges,meanDegree,giantSize,giantFraction,components,isolates,maxDegree,source");
            for(int n:new int[]{2000,8000,32000})for(int j=0;j<3;j++) {
                Path target=graph(out,n,j);
                if(n<32000)Files.copy(old.resolve(target.getFileName()),target);
                else StudyGraphs.write(target,new LargeERGenerator(n,4).generate(new SplittableRandom(seed(SeedDerivation.NETWORK,n,j))));
                var g=StudyGraphs.read(target);g.validateSimple();var a=AuditedStudyNetworks.audit("ER4",g,0);
                if(Math.abs(a.meanDegree()-4)>.2||a.giantFraction()<.95)throw new AssertionError("graph preflight");
                w.printf("%d,%d,%d,%.12f,%d,%.12f,%d,%d,%d,%s%n",n,j,a.edges(),a.meanDegree(),a.giantSize(),a.giantFraction(),a.components(),a.isolates(),a.maxDegree(),n<32000?"prior immutable graph":"master2026110301-N-graph");
                for(double phi:new double[]{.3,.5}) {
                    Path m=mask(out,n,j,phi);
                    if(n<32000)Files.copy(old.resolve(m.getFileName()),m);
                    else {boolean[] obs=new ObserverSampler(n).sample(phi,new SplittableRandom(seed(SeedDerivation.OBSERVER,n,j,Double.doubleToLongBits(phi))));
                        try(var b=new DataOutputStream(Files.newOutputStream(m))){for(boolean value:obs)b.writeBoolean(value);}}
                }
            }
        }
    }
}
