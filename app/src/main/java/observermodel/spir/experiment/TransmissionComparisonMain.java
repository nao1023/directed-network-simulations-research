package observermodel.spir.experiment;

import observermodel.experiment.NetworkType;
import observermodel.experiment.SeedDerivation;
import observermodel.network.RandomRegularGenerator;
import observermodel.replication.GraphAnalysis;
import observermodel.spir.*;
import observermodel.spir.network.*;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;
import java.util.SplittableRandom;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.IntStream;

/** 共通の1辺感染確率Pを横軸として、SIR/SPIRをobserver割合別に比較する。 */
public final class TransmissionComparisonMain {
    private static int n=10_000, runs=1_000, parallelism=8;
    private static final double MU=1.0;
    private static double pStep=.05;
    private static double pStart=0,pMax=.90;
    private static double[] phis={0.0};
    private static int initialInfectedCount=1;
    private static boolean observerCanBeInfected=false;
    private static boolean quiet=false;
    // SPIRのP→I率 μ1。μ=(μ1+μ2)/2 を保つため、μ2=2μ-μ1とする。
    private static double[] onsetRates={1.0};
    private static final long MASTER=20261023L;

    public static void main(String[] args) throws Exception {
        n=integer(args,"n",10_000);runs=integer(args,"runs",1_000);
        initialInfectedCount=integer(args,"initialInfected",1);
        observerCanBeInfected=Boolean.parseBoolean(value(args,"observerCanBeInfected","false"));
        quiet=Boolean.parseBoolean(value(args,"quiet","false"));
        parallelism=integer(args,"parallelism",8);
        pStart=decimal(args,"pStart",0);pMax=decimal(args,"pMax",.90);
        pStep=decimal(args,"pStep",.05);
        if(pStep<=0)throw new IllegalArgumentException("pStep must be positive");
        phis=decimals(value(args,"phis","0"));
        onsetRates=positiveDecimals(value(args,"onsetRates","1"));
        String selected=value(args,"networks","ER,RR,BA").toUpperCase(Locale.ROOT);
        Path out=Path.of(value(args,"output","copy/psir_pspir_comparison/results.csv"));
        Files.createDirectories(out.getParent());
        try(PrintWriter csv=new PrintWriter(Files.newBufferedWriter(out))) {
            csv.println("networkType,model,phi,observerCount,P,lambda,mu1,mu2,N,edges,meanDegree,clusteringCoefficient,runs,meanRinf,sdRinf,ci95Lower,ci95Upper,majorOutbreakProbability,meanImmunizedFraction,meanActivatedObserverFraction,meanDuration");
            for(NetworkType network:new NetworkType[]{NetworkType.ER,NetworkType.BA}) {
                if(!selected.contains(network.name()))continue;
                CompactGraph graph=generate(network);
                try(ForkJoinPool pool=new ForkJoinPool(parallelism)) { runNetwork(network,graph,pool,csv); }
                System.gc();
            }
            if(selected.contains("RR")) {
                CompactGraph rr=GraphAnalysis.compact(new RandomRegularGenerator(n,4).generate(
                        new SplittableRandom(SeedDerivation.derive(MASTER,SeedDerivation.NETWORK,2))));
                try(ForkJoinPool pool=new ForkJoinPool(parallelism)) { runNetworkLabel("RR",2,rr,pool,csv); }
                System.gc();
            }
        }
        System.out.println(out.toAbsolutePath());
    }

    private static CompactGraph generate(NetworkType type) {
        SplittableRandom random=new SplittableRandom(
                SeedDerivation.derive(MASTER,SeedDerivation.NETWORK,type.ordinal()));
        return switch(type) {
            case ER->new LargeERGenerator(n,4).generate(random);
            case BA->new LargeBAGenerator(n,2).generate(random);
            default->throw new IllegalArgumentException();
        };
    }

    private static void runNetwork(NetworkType type,CompactGraph graph,ForkJoinPool pool,PrintWriter csv) {
        runNetworkLabel(type.name(),type.ordinal(),graph,pool,csv);
    }

    private static void runNetworkLabel(String label,int networkCode,CompactGraph graph,
            ForkJoinPool pool,PrintWriter csv) {
        ThreadLocal<SpirSimulator> simulators=ThreadLocal.withInitial(()->new SpirSimulator(graph));
        int edges=graph.numberOfEdges();double meanDegree=graph.meanDegree();
        double clustering=graph.clusteringCoefficient();
        int first=(int)Math.round(pStart/pStep),last=(int)Math.round(pMax/pStep);
        ObserverSampler sampler=new ObserverSampler(n);
        for(int phiIndex=0;phiIndex<phis.length;phiIndex++) {
            double phi=phis[phiIndex];
            boolean[] observers=sampler.sample(phi,new SplittableRandom(SeedDerivation.derive(
                    MASTER,SeedDerivation.OBSERVER,networkCode,phiIndex,Double.doubleToLongBits(phi))));
            int observerCount=(int)Math.round(phi*n);
            for(int onsetIndex=0;onsetIndex<onsetRates.length;onsetIndex++) {
                double onset=onsetRates[onsetIndex];
                double recovery=2.0*MU-onset;
                if(recovery<=0) throw new IllegalArgumentException(
                        "mu1 must be smaller than 2*mu so that mu2=2*mu-mu1 is positive: " + onset);
                for(int index=first;index<=last;index++) {
                    double probability=Math.rint(index*pStep*1e12)/1e12;
                    // SIRはμ1の比較対象ではないため一度だけ出力する。
                    if (onsetIndex == 0) {
                        runCondition(label,networkCode,ModelType.SIR,phi,phiIndex,onset,onsetIndex,
                                observerCount,probability,TransmissionProbability.sirLambda(probability,MU),
                                MU,MU,
                                graph,observers,simulators,pool,csv,index,edges,meanDegree,clustering);
                    }
                    runCondition(label,networkCode,ModelType.SPIR,phi,phiIndex,onset,onsetIndex,
                            observerCount,probability,TransmissionProbability.spirLambda(probability,onset,recovery),
                            recovery,onset,
                            graph,observers,simulators,pool,csv,index,edges,meanDegree,clustering);
                    if (!quiet) System.out.printf(Locale.ROOT,
                            "%s phi=%.2f onset=%.2f P=%.2f completed %d runs/model%n",
                            label,phi,onset,probability,runs);
                    csv.flush();
                    if (!quiet) System.gc();
                }
            }
        }
    }

    private static void runCondition(String label,int networkCode,ModelType model,double phi,int phiIndex,
            double onset,int onsetIndex,int observerCount,double probability,
            double lambda,double mu2,double mu1,CompactGraph graph,boolean[] observers,ThreadLocal<SpirSimulator> simulators,
            ForkJoinPool pool,PrintWriter csv,int probabilityIndex,int edges,double meanDegree,
            double clustering) {
        SpirResult[] results=new SpirResult[runs];
        pool.submit(()->IntStream.range(0,runs).parallel().forEach(run->{
            long seed=SeedDerivation.derive(MASTER,SeedDerivation.EPIDEMIC,
                    networkCode,model.ordinal(),phiIndex,Double.doubleToLongBits(phi),
                    model==ModelType.SIR?0:onsetIndex,probabilityIndex,run);
                    results[run]=simulators.get().simulate(model,observers,lambda,mu2,
                            model==ModelType.SIR?1.0:mu1,seed,initialInfectedCount,observerCanBeInfected);
        })).join();
        Stats rinf=new Stats(),immunized=new Stats(),activated=new Stats(),duration=new Stats();int major=0;
        for(SpirResult result:results){
            rinf.add(result.finalRecoveredFraction());duration.add(result.duration());
            immunized.add(result.immunizedCount()/(double)n);
            activated.add(observerCount==0?0.0:result.activatedObserverCount()/(double)observerCount);
            if(result.finalRecoveredFraction()>=.01)major++;
        }
        double half=1.96*rinf.sd()/Math.sqrt(runs);
        csv.printf(Locale.ROOT,"%s,%s,%.12f,%d,%.12f,%.12f,%.6f,%.6f,%d,%d,%.12f,%.12f,%d,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",
                label,model,phi,observerCount,probability,lambda,
                model==ModelType.SIR?MU:mu1,model==ModelType.SIR?MU:mu2,n,edges,meanDegree,
                clustering,runs,rinf.mean,rinf.sd(),rinf.mean-half,rinf.mean+half,
                major/(double)runs,immunized.mean,activated.mean,duration.mean);
    }

    private static int integer(String[] args,String key,int fallback){return Integer.parseInt(value(args,key,Integer.toString(fallback)));}
    private static double decimal(String[] args,String key,double fallback){return Double.parseDouble(value(args,key,Double.toString(fallback)));}
    private static double[] decimals(String csv){
        String[] fields=csv.split(",");double[] values=new double[fields.length];
        for(int i=0;i<fields.length;i++){
            values[i]=Double.parseDouble(fields[i]);
            if(values[i]<0||values[i]>1)throw new IllegalArgumentException("phi must be in [0,1]");
        }
        return values;
    }
    private static double[] positiveDecimals(String csv){
        String[] fields=csv.split(",");double[] values=new double[fields.length];
        for(int i=0;i<fields.length;i++){
            values[i]=Double.parseDouble(fields[i]);
            if(values[i]<=0)throw new IllegalArgumentException("rates must be positive");
        }
        return values;
    }
    private static String value(String[] args,String key,String fallback){
        String prefix="--"+key+"=";for(String arg:args)if(arg.startsWith(prefix))return arg.substring(prefix.length());return fallback;
    }

    private static final class Stats {
        int n;double mean,m2;
        void add(double x){n++;double d=x-mean;mean+=d/n;m2+=d*(x-mean);}
        double sd(){return n>1?Math.sqrt(m2/(n-1)):0;}
    }
}
