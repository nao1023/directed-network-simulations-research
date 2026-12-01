package observermodel.comparison;

import java.nio.file.*;
import java.io.*;
import java.util.*;

/** Production-size independent-algorithm check, separate from the primary replication. */
public final class ReversalLargeCrosscheck {
    public static void main(String[] args)throws Exception {
        Locale.setDefault(Locale.ROOT);Path out=Path.of(args[0]);
        if(!Files.exists(out.resolve("large_crosscheck_prediction.json")))throw new IllegalStateException("missing prediction");
        var g=StudyGraphs.read(out.resolve("networks/ER4_N100000_g0.bin"));g.validateSimple();
        byte[] bits=Files.readAllBytes(out.resolve("networks/obs_N100000_g0.bin"));boolean[] obs=new boolean[g.size()];for(int u=0;u<obs.length;u++)obs[u]=bits[u]!=0;
        var old=new ComparisonSimulator(g);var weighted=new ReversalVerification.Engine(g,obs,true);
        try(var w=new PrintWriter(Files.newBufferedWriter(out.resolve("large_algorithm_crosscheck.csv"),StandardOpenOption.CREATE_NEW))) {
            w.println("P,mode,run,randomSeed,weightedRecovered,thinningRecovered,weightedInitial,thinningInitial");
            for(double p:new double[]{.4,.5})for(String mode:new String[]{"SIR_I","SPIR_P"}) {
                double[] rates=ReversalVerification.rates(mode,p);
                for(int run=0;run<2000;run++) {
                    long seed=ReversalVerification.seed(445566,Double.doubleToLongBits(p),run);
                    var a=weighted.simulate(mode,100,rates,seed,false);
                    var b=old.simulate(mode.equals("SPIR_P"),obs,ComparisonSimulator.Policy.QUARANTINE,rates[0],rates[1],1,1,100,seed,null);
                    if(!Arrays.equals(a.initial(),b.initialNodes()))throw new AssertionError("seed mismatch");
                    String ids=String.join(";",Arrays.stream(a.initial()).mapToObj(Integer::toString).toList());
                    w.printf("%.2f,%s,%d,%d,%d,%d,%s,%s%n",p,mode,run,seed,a.recovered(),b.recovered(),ids,ids);
                }
                w.flush();if(w.checkError())throw new IOException("crosscheck output");
                System.out.println(p+" "+mode+" 2000 algorithm pairs complete");
            }
        }
    }
}
