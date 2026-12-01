package observermodel.spir.experiment;

import observermodel.experiment.SeedDerivation;
import observermodel.spir.*;
import observermodel.spir.network.*;

import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.SplittableRandom;

/** BAでの高次数配置効果を、独立なnetwork instance間で確認する予備追試。 */
public final class BaPlacementRobustnessMain {
    private static final int N=10_000, INSTANCES=10, RUNS=200;
    private static final double PHI=.02;
    private static final long MASTER=20261021L;

    public static void main(String[] args) throws IOException {
        Path out=Path.of("copy/weekly_presentation/research_expansion/data/ba_placement_robustness.csv");
        Files.createDirectories(out.getParent());
        try(PrintWriter csv=new PrintWriter(Files.newBufferedWriter(out))){
            csv.println("networkInstance,placement,model,N,phi,runs,meanRinf,sdRinf,ci95Lower,ci95Upper,meanObserverDegree,observerStubFraction");
            for(int instance=0;instance<INSTANCES;instance++) runInstance(instance,csv);
        }
        System.out.println(out.toAbsolutePath());
    }

    private static void runInstance(int instance,PrintWriter csv){
        CompactGraph graph=new LargeBAGenerator(N,2).generate(new SplittableRandom(
                SeedDerivation.derive(MASTER,SeedDerivation.NETWORK,instance)));
        ObserverSampler sampler=new ObserverSampler(N);
        SpirSimulator simulator=new SpirSimulator(graph);
        boolean[] none=new boolean[N];
        run(instance,"NONE",ModelType.SIR,1,0,1,none,simulator,0,0,99,csv);
        run(instance,"NONE",ModelType.SPIR,Math.sqrt(8)-2,2,2,none,simulator,0,0,99,csv);
        for(int strategy=0;strategy<6;strategy++){
            String name=switch(strategy){case 0->"RANDOM";case 1->"ACQUAINTANCE";
                case 2->"NOISY_25";case 3->"NOISY_50";case 4->"NOISY_75";default->"HIGH_DEGREE";};
            SplittableRandom placementRandom=new SplittableRandom(
                    SeedDerivation.derive(MASTER,SeedDerivation.OBSERVER,instance,strategy));
            boolean[] observers=switch(strategy){
                case 0->sampler.sample(PHI,placementRandom);
                case 1->sampler.sampleAcquaintance(graph,PHI,placementRandom);
                case 2->sampler.sampleNoisyHighDegree(graph,PHI,.25,placementRandom);
                case 3->sampler.sampleNoisyHighDegree(graph,PHI,.50,placementRandom);
                case 4->sampler.sampleNoisyHighDegree(graph,PHI,.75,placementRandom);
                default->sampler.sampleHighDegree(graph,PHI,placementRandom);
            };
            double observerDegree=0,totalDegree=0;int count=0;
            for(int node=0;node<N;node++){
                totalDegree+=graph.degree(node);
                if(observers[node]){observerDegree+=graph.degree(node);count++;}
            }
            run(instance,name,ModelType.SIR,1,0,1,observers,simulator,
                    observerDegree/count,observerDegree/totalDegree,strategy,csv);
            run(instance,name,ModelType.SPIR,Math.sqrt(8)-2,2,2,observers,simulator,
                    observerDegree/count,observerDegree/totalDegree,strategy,csv);
        }
        System.out.printf("BA network instance %d/%d completed%n",instance+1,INSTANCES);
    }

    private static void run(int instance,String placement,ModelType model,double lambda,
            double alpha,double mu,boolean[] observers,SpirSimulator simulator,
            double meanObserverDegree,double stubFraction,int strategy,PrintWriter csv){
        Stats stats=new Stats();
        for(int run=0;run<RUNS;run++){
            long seed=SeedDerivation.derive(MASTER,SeedDerivation.EPIDEMIC,
                    instance,strategy,model.ordinal(),run);
            stats.add(simulator.simulate(model,observers,lambda,mu,
                    model==ModelType.SPIR?alpha:1,seed).finalRecoveredFraction());
        }
        double half=1.96*stats.sd()/Math.sqrt(RUNS);
        csv.printf("%d,%s,%s,%d,%.6f,%d,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",
                instance,placement,model,N,PHI,RUNS,stats.mean,stats.sd(),
                stats.mean-half,stats.mean+half,meanObserverDegree,stubFraction);
    }

    private static final class Stats{
        int n;double mean,m2;
        void add(double x){n++;double d=x-mean;mean+=d/n;m2+=d*(x-mean);}
        double sd(){return n>1?Math.sqrt(m2/(n-1)):0;}
    }
}
