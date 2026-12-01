package observermodel.replication;

import observermodel.experiment.SeedDerivation;
import observermodel.network.ClusteredGenerator;
import observermodel.network.Graph;
import observermodel.network.RandomRegularGenerator;
import observermodel.observer.RandomObserverPlacement;
import observermodel.spir.ModelType;
import observermodel.spir.SpirResult;
import observermodel.spir.SpirSimulator;
import observermodel.spir.network.CompactGraph;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;
import java.util.SplittableRandom;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.IntStream;

/** 原論文Fig.3と、ER起点N=100000変更版を同じ確率過程で計算する。 */
public final class Figure3ReplicationMain {
    private enum Treatment { NONE, VACCINATION, OBSERVER }
    private record Stats(double mean, double sd) {}

    public static void main(String[] args) throws Exception {
        String mode = value(args, "mode", "exact");
        boolean exact = mode.equalsIgnoreCase("exact");
        int n = integer(args, "n", exact ? 10_000 : 100_000);
        int instances = integer(args, "instances", exact ? 10 : 1);
        int runs = integer(args, "runs", 1_000);
        int parallelism = integer(args, "parallelism", 8);
        long seed = Long.parseLong(value(args, "seed", exact ? "20140711" : "20261009"));
        long attempts = Long.parseLong(value(args, "maxAttempts", exact ? "200000000" : "500000000"));
        String onlyC = value(args, "onlyC", "both");
        Path output = Path.of(value(args, "output", exact
                ? "copy/paper_exact/data/figure3_summary.csv"
                : "copy/requested_variant/data/figure3_summary.csv"));
        Files.createDirectories(output.getParent());
        try (PrintWriter writer = new PrintWriter(Files.newBufferedWriter(output));
             ForkJoinPool pool = new ForkJoinPool(parallelism)) {
            writer.println("mode,networkInstance,targetC,actualC,treatment,phi,lambda,mu,runs,N,edges,meanDegree,meanRinf,sdRinf,ci95Lower,ci95Upper");
            for (int instance = 0; instance < instances; instance++) {
                double[] targets = onlyC.equals("0") ? new double[]{0.0}
                        : onlyC.equals("0.5") ? new double[]{0.5} : new double[]{0.0, 0.5};
                for (double targetC : targets) {
                    long networkSeed = SeedDerivation.derive(seed, SeedDerivation.NETWORK, instance,
                            targetC == 0 ? 0 : 1);
                    Graph mutable;
                    if (exact) {
                        mutable = targetC == 0
                                ? new RandomRegularGenerator(n, 4).generate(new SplittableRandom(networkSeed))
                                : new ClusteredGenerator(n, 4, targetC, attempts)
                                        .generate(new SplittableRandom(networkSeed));
                    } else {
                        mutable = new ErClusteredGenerator().generate(n, 4, targetC, attempts,
                                new SplittableRandom(networkSeed)).graph();
                    }
                    CompactGraph graph = GraphAnalysis.compact(mutable);
                    if (!graph.isConnected()) throw new IllegalStateException("Fig.3 network is disconnected");
                    double actualC = graph.clusteringCoefficient();
                    boolean[] treated = new RandomObserverPlacement().place(mutable, 0.1,
                            new SplittableRandom(SeedDerivation.derive(seed, SeedDerivation.OBSERVER,
                                    instance, targetC == 0 ? 0 : 1)));
                    boolean[] noTreatment = new boolean[n];
                    ThreadLocal<SpirSimulator> simulators = ThreadLocal.withInitial(() -> new SpirSimulator(graph));
                    int lambdaPoints = targetC == 0 ? 19 : 19;
                    double lambdaStep = targetC == 0 ? 0.1 : 0.2;
                    for (int lambdaIndex = 1; lambdaIndex <= lambdaPoints; lambdaIndex++) {
                        double lambda = lambdaIndex * lambdaStep;
                        for (Treatment treatment : Treatment.values()) {
                            final int li = lambdaIndex;
                            final int networkInstance = instance;
                            final int clusteringIndex = targetC == 0 ? 0 : 1;
                            SpirResult[] results = new SpirResult[runs];
                            pool.submit(() -> IntStream.range(0, runs).parallel().forEach(run -> {
                                long dynamicsSeed = SeedDerivation.derive(seed, SeedDerivation.EPIDEMIC,
                                        networkInstance, clusteringIndex, li, treatment.ordinal(), run);
                                SpirSimulator simulator = simulators.get();
                                results[run] = switch (treatment) {
                                    case NONE -> simulator.simulate(ModelType.SIR, noTreatment, lambda, 1, 1,
                                            dynamicsSeed);
                                    case VACCINATION -> simulator.simulateSirVaccination(treated, lambda, 1,
                                            dynamicsSeed);
                                    case OBSERVER -> simulator.simulate(ModelType.SIR, treated, lambda, 1, 1,
                                            dynamicsSeed);
                                };
                            })).join();
                            Stats stats = stats(results);
                            double half = 1.96 * stats.sd / Math.sqrt(runs);
                            writer.printf(Locale.ROOT,
                                    "%s,%d,%.6f,%.12f,%s,%.6f,%.6f,1.000000,%d,%d,%d,%.12f,%.12f,%.12f,%.12f,%.12f%n",
                                    mode, instance, targetC, actualC, treatment, treatment == Treatment.NONE ? 0 : 0.1,
                                    lambda, runs, n, graph.numberOfEdges(), graph.meanDegree(), stats.mean, stats.sd,
                                    Math.max(0, stats.mean-half), Math.min(1, stats.mean+half));
                            writer.flush();
                        }
                        System.out.printf("%s instance=%d C=%.3f lambda=%.1f complete%n",
                                mode, instance, actualC, lambda);
                    }
                }
            }
        }
    }

    private static Stats stats(SpirResult[] values) {
        double mean = 0, m2 = 0; int count = 0;
        for (SpirResult value : values) {
            count++; double delta = value.finalRecoveredFraction()-mean;
            mean += delta/count; m2 += delta*(value.finalRecoveredFraction()-mean);
        }
        return new Stats(mean, count > 1 ? Math.sqrt(m2/(count-1)) : 0);
    }
    private static String value(String[] args, String key, String fallback) {
        String prefix = "--" + key + "=";
        for (String arg : args) if (arg.startsWith(prefix)) return arg.substring(prefix.length());
        return fallback;
    }
    private static int integer(String[] args, String key, int fallback) {
        return Integer.parseInt(value(args, key, Integer.toString(fallback)));
    }
}
