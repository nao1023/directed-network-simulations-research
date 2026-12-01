package observermodel.replication;

import java.util.SplittableRandom;

/** One-off audit of the power-law configuration-model approximation. */
public final class PowerLawStatsMain {
    public static void main(String[] args) {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 10_000;
        var g = new PowerLawConfigurationGenerator().generate(n, 2, 3, 100_000,
                new SplittableRandom(20140711));
        int min = Integer.MAX_VALUE, max = 0; double k2 = 0;
        for (int i = 0; i < n; i++) { int k=g.degree(i); min=Math.min(min,k); max=Math.max(max,k); k2 += (double)k*k; }
        System.out.printf("N=%d edges=%d meanDegree=%.6f secondMoment=%.6f minDegree=%d maxDegree=%d LCC=%d%n",
                n,g.numberOfEdges(),g.meanDegree(),k2/n,min,max,GraphAnalysis.largestConnectedComponent(g));
    }
}
