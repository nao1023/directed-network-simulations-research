package observermodel.comparison;

import observermodel.spir.network.CompactGraph;
import java.nio.file.*;
import java.io.*;
import java.util.*;
import java.util.stream.IntStream;

/** Independent full-state and Monte Carlo checks of the rational star counterexamples. */
public final class ReversalStarCheck {
    public static void main(String[] args)throws Exception {
        Locale.setDefault(Locale.ROOT);Path out=Path.of(args[0]);
        if(!Files.exists(out.resolve("star_prediction.json")))throw new IllegalStateException();
        try(var audit=new PrintWriter(Files.newBufferedWriter(out.resolve("star_network_audit.csv")))) {
            audit.println("N,m,k,edges,meanDegree,giantFraction");
            for(int[] mk:new int[][]{{7,1},{13,6}}) {
                int m=mk[0],k=mk[1],n=m+k+1;var g=CompactGraph.fromEdges(n,new int[n-1],IntStream.range(1,n).toArray(),n-1);g.validateSimple();
                if(!g.isConnected())throw new AssertionError();
                audit.printf("%d,%d,%d,%d,%.12f,1%n",n,m,k,n-1,g.meanDegree());
                StudyGraphs.write(out.resolve("networks/star_N"+n+".bin"),g);
            }
        }
        try(var sums=new PrintWriter(Files.newBufferedWriter(out.resolve("star_checks.csv")))) {
            sums.println("N,m,k,mode,analyticMean,fullStateMean,sampleMean,SE,runs");
            for(int[] mk:new int[][]{{7,1},{13,6}}) {
                int m=mk[0],k=mk[1],n=m+k+1;var g=StudyGraphs.read(out.resolve("networks/star_N"+n+".bin"));
                boolean[] obs=new boolean[n];for(int u=m+1;u<n;u++)obs[u]=true;
                for(String mode:new String[]{"SIR_I","SPIR_P"}) {
                    double l=mode.equals("SIR_I")?7.0/9:1.0/3;double[] rates={l,l,1,1};
                    double expected=n==9?(mode.equals("SIR_I")?2837.0/1024:49269.0/17920):(mode.equals("SIR_I")?505.0/128:719205254741.0/203946975232.0);
                    double full=n==9?new ReversalVerification.Exact(g,obs,true,mode,rates).initialMean(1):Double.NaN;
                    if(n==9&&Math.abs(full-expected)>1e-10)throw new AssertionError("rational vs full CTMC");
                    var sim=new ReversalVerification.Engine(g,obs,true);double sum=0,sum2=0;
                    Path file=out.resolve("star_N"+n+"_"+mode+"_samples.csv");
                    try(var w=new PrintWriter(Files.newBufferedWriter(file,StandardOpenOption.CREATE_NEW))) {
                        w.println("run,randomSeed,initialNode,recovered");
                        for(int run=0;run<100000;run++) {
                            long seed=ReversalVerification.seed(8877,n,run);var a=sim.simulate(mode,1,rates,seed,run<100);
                            sum+=a.recovered();sum2+=(double)a.recovered()*a.recovered();w.printf("%d,%d,%d,%d%n",run,seed,a.initial()[0],a.recovered());
                        }
                        if(w.checkError())throw new IOException("star samples");
                    }
                    double mean=sum/100000,se=Math.sqrt((sum2-100000*mean*mean)/99999/100000);
                    if(Math.abs(mean-expected)>6*se+.001)throw new AssertionError("star sampling mismatch");
                    sums.printf("%d,%d,%d,%s,%.15f,%s,%.12f,%.12f,100000%n",n,m,k,mode,expected,n==9?Double.toString(full):"",mean,se);
                    sums.flush();System.out.println(n+" "+mode+" exact and sampling checks passed");
                }
            }
        }
    }
}
