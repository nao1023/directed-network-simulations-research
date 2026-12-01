package observermodel.replication;

import observermodel.experiment.SeedDerivation;
import observermodel.network.Graph;
import observermodel.network.RandomRegularGenerator;
import observermodel.spir.ModelType;
import observermodel.spir.SpirResult;
import observermodel.spir.SpirSimulator;
import observermodel.spir.network.CompactGraph;
import observermodel.spir.network.LargeBAGenerator;
import observermodel.spir.network.LargeERGenerator;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;
import java.util.SplittableRandom;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.IntStream;

/**
 * Observerなしの通常SIRをER/RR/BAで比較し、次数モーメントから得た理論転移点と照合する。
 * ネットワークは各種類につき一度だけ生成し、lambdaだけを変えて同じグラフ上で繰り返す。
 */
public final class OrdinarySirNetworkValidationMain {
    private record NetworkStats(String name, CompactGraph graph, double meanDegree,
                                double secondMoment, double kappa, double tc, double lambdaC) {}

    public static void main(String[] args) throws Exception {
        int n = integer(args, "n", 10_000);
        int runs = integer(args, "runs", 1_000);
        int degree = integer(args, "degree", 4);
        int baM = integer(args, "baM", 2);
        int parallelism = integer(args, "parallelism", 8);
        double mu = decimal(args, "mu", 1.0);
        double start = decimal(args, "lambdaStart", 0.0);
        double end = decimal(args, "lambdaEnd", 1.5);
        double step = decimal(args, "lambdaStep", 0.05);
        long seed = Long.parseLong(value(args, "seed", "20261024"));
        Path output = Path.of(value(args, "output", "copy/ordinary_sir_network_validation/results.csv"));
        Files.createDirectories(output.toAbsolutePath().getParent());

        NetworkStats[] networks = new NetworkStats[] {
                build("ER", new LargeERGenerator(n, degree).generate(new SplittableRandom(
                        SeedDerivation.derive(seed, SeedDerivation.NETWORK, 0))), mu),
                build("RR", GraphAnalysis.compact(new RandomRegularGenerator(n, degree).generate(new SplittableRandom(
                        SeedDerivation.derive(seed, SeedDerivation.NETWORK, 1)))), mu),
                build("BA", new LargeBAGenerator(n, baM).generate(new SplittableRandom(
                        SeedDerivation.derive(seed, SeedDerivation.NETWORK, 2))), mu)
        };

        try (PrintWriter writer = new PrintWriter(Files.newBufferedWriter(output));
             ForkJoinPool pool = new ForkJoinPool(parallelism)) {
            writer.println("network,lambda,mu,N,edges,meanDegree,secondMoment,kappa,theoryTc,theoryLambdaC,transmissibility,runs,meanRinf,sdRinf,outbreakProbability");
            int count = (int) Math.floor((end - start) / step + 1e-9);
            for (int ni = 0; ni < networks.length; ni++) {
                NetworkStats stats = networks[ni];
                System.out.printf(Locale.ROOT,
                        "%s N=%d edges=%d meanDegree=%.6f <k2>=%.6f kappa=%.6f theoryLambdaC=%.6f%n",
                        stats.name, n, stats.graph.numberOfEdges(), stats.meanDegree,
                        stats.secondMoment, stats.kappa, stats.lambdaC);
                boolean[] noObservers = new boolean[n];
                ThreadLocal<SpirSimulator> simulators = ThreadLocal.withInitial(() -> new SpirSimulator(stats.graph));
                for (int li = 0; li <= count; li++) {
                    double lambda = Math.rint((start + li * step) * 1e12) / 1e12;
                    SpirResult[] results = new SpirResult[runs];
                    final int networkIndex = ni, lambdaIndex = li;
                    pool.submit(() -> IntStream.range(0, runs).parallel().forEach(run -> {
                        long runSeed = SeedDerivation.derive(seed, SeedDerivation.EPIDEMIC,
                                networkIndex, lambdaIndex, run);
                        results[run] = simulators.get().simulate(ModelType.SIR, noObservers,
                                lambda, mu, 1.0, runSeed);
                    })).join();
                    double sum = 0.0, sum2 = 0.0;
                    int largeOutbreaks = 0;
                    for (SpirResult result : results) {
                        double r = result.finalRecoveredFraction();
                        sum += r;
                        sum2 += r * r;
                        if (r >= 0.01) largeOutbreaks++;
                    }
                    double mean = sum / runs;
                    double variance = runs > 1 ? (sum2 - runs * mean * mean) / (runs - 1) : 0.0;
                    double sd = Math.sqrt(Math.max(0.0, variance));
                    double transmissibility = lambda / (lambda + mu);
                    writer.printf(Locale.ROOT,
                            "%s,%.12f,%.12f,%d,%d,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%d,%.12f,%.12f,%.12f%n",
                            stats.name, lambda, mu, n, stats.graph.numberOfEdges(), stats.meanDegree,
                            stats.secondMoment, stats.kappa, stats.tc, stats.lambdaC,
                            transmissibility, runs, mean, sd, largeOutbreaks / (double) runs);
                    writer.flush();
                    System.out.printf(Locale.ROOT, "%s lambda=%.3f completed %d/%d runs%n",
                            stats.name, lambda, runs, runs);
                }
            }
        }
        System.out.println("Wrote " + output.toAbsolutePath());
    }

    private static NetworkStats build(String name, CompactGraph graph, double mu) {
        graph.validateSimple();
        double mean = graph.meanDegree();
        double second = 0.0;
        for (int node = 0; node < graph.size(); node++) {
            double k = graph.degree(node);
            second += k * k;
        }
        second /= graph.size();
        double kappa = (second - mean) / mean;
        double tc = kappa > 0.0 ? 1.0 / kappa : Double.POSITIVE_INFINITY;
        double lambdaC = tc < 1.0 ? mu * tc / (1.0 - tc) : Double.POSITIVE_INFINITY;
        return new NetworkStats(name, graph, mean, second, kappa, tc, lambdaC);
    }

    private static String value(String[] args, String key, String fallback) {
        String prefix = "--" + key + "=";
        for (String arg : args) if (arg.startsWith(prefix)) return arg.substring(prefix.length());
        return fallback;
    }
    private static int integer(String[] args, String key, int fallback) {
        return Integer.parseInt(value(args, key, Integer.toString(fallback)));
    }
    private static double decimal(String[] args, String key, double fallback) {
        return Double.parseDouble(value(args, key, Double.toString(fallback)));
    }
}
