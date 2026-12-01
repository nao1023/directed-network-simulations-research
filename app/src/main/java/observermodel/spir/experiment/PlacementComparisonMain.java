package observermodel.spir.experiment;

import observermodel.experiment.SeedDerivation;
import observermodel.experiment.NetworkType;
import observermodel.spir.*;
import observermodel.spir.network.*;

import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.SplittableRandom;

/** random配置とhigh-degree配置を同一network・同一run数で比較する短時間実験。 */
public final class PlacementComparisonMain {
    private static final long MASTER = 20261020L;
    private static final double[] PHIS = {0.02, 0.05, 0.10, 0.15};
    private static final int N = 10_000, RUNS = 300;

    public static void main(String[] args) throws IOException {
        Path output = Path.of(args.length == 0
                ? "copy/weekly_presentation/research_expansion/data/placement_comparison.csv" : args[0]);
        Files.createDirectories(output.getParent());
        try (PrintWriter csv = new PrintWriter(Files.newBufferedWriter(output))) {
            csv.println("networkType,placement,model,phi,lambda,alpha,mu,runs,meanRinf,sdRinf,ci95Lower,ci95Upper,meanImmunizedFraction,meanActivatedObserverFraction,meanObserverDegree,observerStubFraction");
            for (NetworkType type : NetworkType.values()) runNetwork(type, csv);
        }
        System.out.println(output.toAbsolutePath());
    }

    private static void runNetwork(NetworkType type, PrintWriter csv) {
        CompactGraph graph = generator(type).generate(new SplittableRandom(
                SeedDerivation.derive(MASTER, SeedDerivation.NETWORK, type.ordinal())));
        ObserverSampler sampler = new ObserverSampler(N);
        SpirSimulator simulator = new SpirSimulator(graph);
        for (int p = 0; p < PHIS.length; p++) for (int strategy = 0; strategy < 2; strategy++) {
            double phi = PHIS[p]; String placement = strategy == 0 ? "RANDOM" : "HIGH_DEGREE";
            long placementSeed = SeedDerivation.derive(MASTER, SeedDerivation.OBSERVER, type.ordinal(), p, strategy);
            boolean[] observers = strategy == 0
                    ? sampler.sample(phi, new SplittableRandom(placementSeed))
                    : sampler.sampleHighDegree(graph, phi, new SplittableRandom(placementSeed));
            double degreeSum = 0, observerDegreeSum = 0;
            int observerCount = 0;
            for (int node = 0; node < N; node++) {
                degreeSum += graph.degree(node);
                if (observers[node]) { observerDegreeSum += graph.degree(node); observerCount++; }
            }
            double meanObserverDegree = observerDegreeSum / observerCount;
            double observerStubFraction = observerDegreeSum / degreeSum;
            // SIR: lambda=mu=1. SPIR: E[P]+E[I]=1かつT=1/2となるalpha=muI=2, lambda=sqrt(8)-2。
            simulate(type, placement, ModelType.SIR, phi, 1.0, 0.0, 1.0, observers, simulator,
                    p, strategy, meanObserverDegree, observerStubFraction, csv);
            simulate(type, placement, ModelType.SPIR, phi, Math.sqrt(8.0)-2.0, 2.0, 2.0,
                    observers, simulator, p, strategy, meanObserverDegree, observerStubFraction, csv);
        }
    }

    private static void simulate(NetworkType network, String placement, ModelType model,
            double phi, double lambda, double alpha, double mu, boolean[] observers,
            SpirSimulator simulator, int phiIndex, int strategy, double meanObserverDegree,
            double observerStubFraction, PrintWriter csv) {
        Stats r = new Stats(), immunized = new Stats(), activated = new Stats();
        for (int run = 0; run < RUNS; run++) {
            long seed = SeedDerivation.derive(MASTER, SeedDerivation.EPIDEMIC,
                    network.ordinal(), model.ordinal(), phiIndex, strategy, run);
            SpirResult result = simulator.simulate(model, observers, lambda, mu,
                    model == ModelType.SPIR ? alpha : 1.0, seed);
            r.add(result.finalRecoveredFraction());
            immunized.add((double) result.immunizedCount() / N);
            activated.add((double) result.activatedObserverCount() / N);
        }
        double half = 1.96 * r.sd() / Math.sqrt(RUNS);
        csv.printf("%s,%s,%s,%.6f,%.12f,%.6f,%.6f,%d,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",
                network, placement, model, phi, lambda, alpha, mu, RUNS, r.mean(), r.sd(),
                r.mean()-half, r.mean()+half, immunized.mean(), activated.mean(),
                meanObserverDegree, observerStubFraction);
        System.out.printf("%s %s %s phi=%.2f done%n", network, placement, model, phi);
    }

    private static LargeNetworkGenerator generator(NetworkType type) {
        return switch (type) {
            case ER -> new LargeERGenerator(N, 4);
            case BA -> new LargeBAGenerator(N, 2);
            case CLUSTERED -> new RewiredClusteredGenerator(N, 0.3, 30_000_000L);
        };
    }

    private static final class Stats {
        int n; double mean, m2;
        void add(double x) { n++; double d=x-mean; mean+=d/n; m2+=d*(x-mean); }
        double mean() { return mean; }
        double sd() { return n>1 ? Math.sqrt(m2/(n-1)) : 0; }
    }
}
