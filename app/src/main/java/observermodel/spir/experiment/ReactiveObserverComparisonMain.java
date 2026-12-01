package observermodel.spir.experiment;

import observermodel.experiment.SeedDerivation;
import observermodel.network.RandomRegularGenerator;
import observermodel.replication.GraphAnalysis;
import observermodel.spir.ModelType;
import observermodel.spir.ObserverSampler;
import observermodel.spir.SpirResult;
import observermodel.spir.SpirSimulator;
import observermodel.spir.TransmissionProbability;
import observermodel.spir.network.CompactGraph;
import observermodel.spir.network.LargeBAGenerator;
import observermodel.spir.network.LargeERGenerator;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Arrays;
import java.util.Locale;
import java.util.Properties;
import java.util.Set;
import java.util.SplittableRandom;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.IntStream;

/** SIR/SPIR at matched edge transmissibility with reactive self-protection and P quarantine. */
public final class ReactiveObserverComparisonMain {
    private static final String RULE = "REACTIVE_SELF_PROTECTION_QUARANTINE_P_I";
    private record RunResult(SpirResult epidemic, int quarantined, int observerRecovered) {}

    private record Config(int n, int runs, int parallelism, double mu, double pStep,
            double pMax, double[] phis, double[] onsetRates, long seed, Path outputDir) {
        static Config read(String[] args) throws Exception {
            Properties properties = new Properties();
            for (String arg : args) {
                if (arg.startsWith("--config=")) {
                    try (var reader = Files.newBufferedReader(Path.of(arg.substring(9)))) {
                        properties.load(reader);
                    }
                }
            }
            for (String arg : args) {
                if (arg.startsWith("--config=")) continue;
                if (!arg.startsWith("--") || !arg.contains("=")) {
                    throw new IllegalArgumentException("expected --name=value: " + arg);
                }
                int equals = arg.indexOf('=');
                properties.setProperty(arg.substring(2, equals), arg.substring(equals + 1));
            }
            Set<String> known = Set.of("n", "runs", "parallelism", "mu", "pStep", "pMax",
                    "phis", "onsetRates", "seed", "outputDir");
            for (String key : properties.stringPropertyNames()) {
                if (!known.contains(key)) throw new IllegalArgumentException("unknown setting: " + key);
            }
            Config config = new Config(
                    Integer.parseInt(properties.getProperty("n", "10000")),
                    Integer.parseInt(properties.getProperty("runs", "1000")),
                    Integer.parseInt(properties.getProperty("parallelism", "8")),
                    Double.parseDouble(properties.getProperty("mu", "1")),
                    Double.parseDouble(properties.getProperty("pStep", "0.01")),
                    Double.parseDouble(properties.getProperty("pMax", "0.90")),
                    doubles(properties.getProperty("phis", "0.05,0.10,0.30")),
                    doubles(properties.getProperty("onsetRates", "0.25,0.5,1.0,1.5")),
                    Long.parseLong(properties.getProperty("seed", "20261023")),
                    Path.of(properties.getProperty("outputDir", "out/reactive_observer_sir_spir_n10000")));
            config.validate();
            return config;
        }

        private static double[] doubles(String value) {
            return Arrays.stream(value.split(",")).mapToDouble(Double::parseDouble).toArray();
        }

        private void validate() {
            if (n < 5 || (n & 1) != 0 || runs < 2 || parallelism < 1
                    || !Double.isFinite(mu) || mu <= 0 || !Double.isFinite(pStep) || pStep <= 0
                    || !Double.isFinite(pMax) || pMax < 0 || pMax >= 1
                    || Math.abs(pMax / pStep - Math.rint(pMax / pStep)) > 1e-8) {
                throw new IllegalArgumentException("invalid n/runs/parallelism/mu/P grid");
            }
            for (double phi : phis) {
                if (!Double.isFinite(phi) || phi < 0 || phi >= 1 || Math.round(phi * n) >= n) {
                    throw new IllegalArgumentException("phi must leave a non-observer seed");
                }
            }
            for (double onset : onsetRates) {
                if (!Double.isFinite(onset) || onset <= 0 || onset >= 2 * mu) {
                    throw new IllegalArgumentException("require 0 < mu1 < 2*mu");
                }
            }
            if (Arrays.stream(phis).distinct().count() != phis.length
                    || Arrays.stream(onsetRates).distinct().count() != onsetRates.length) {
                throw new IllegalArgumentException("duplicate phi or mu1");
            }
        }
    }

    public static void main(String[] args) throws Exception {
        Config config = Config.read(args);
        Files.createDirectories(config.outputDir);
        Path csvPath = config.outputDir.resolve("results.csv");
        try (PrintWriter csv = new PrintWriter(Files.newBufferedWriter(csvPath,
                StandardOpenOption.CREATE_NEW, StandardOpenOption.WRITE))) {
            writeSettings(config);
            csv.println("networkType,model,observerRule,phi,observerCount,P,lambda,mu1,mu2,N,edges,meanDegree,clusteringCoefficient,networkInstances,runs,initialInfected,initialSeedPolicy,masterSeed,networkSeed,observerSeed,meanRinf,sdRinf,ci95Lower,ci95Upper,majorOutbreakProbability,meanImmunizedFraction,meanQuarantinedInfectedFraction,meanRecoveredObserverFraction,meanActivatedObserverFraction,meanDuration");
            for (String network : new String[] {"ER", "RR", "BA"}) {
                int networkCode = code(network);
                long networkSeed = SeedDerivation.derive(config.seed, SeedDerivation.NETWORK, networkCode);
                CompactGraph graph = generate(network, config.n, networkSeed);
                graph.validateSimple();
                double clustering = graph.clusteringCoefficient();
                System.out.printf(Locale.ROOT, "%s N=%d <k>=%.6f C=%.6f%n",
                        network, config.n, graph.meanDegree(), clustering);
                try (ForkJoinPool pool = new ForkJoinPool(config.parallelism)) {
                    ThreadLocal<SpirSimulator> simulators = ThreadLocal.withInitial(() -> new SpirSimulator(graph));
                    for (double phi : config.phis) {
                        long observerSeed = SeedDerivation.derive(config.seed, SeedDerivation.OBSERVER,
                                networkCode, Double.doubleToLongBits(phi));
                        boolean[] observers = new ObserverSampler(config.n).sample(phi, new SplittableRandom(observerSeed));
                        int count = (int) Math.round(config.pMax / config.pStep);
                        for (int index = 0; index <= count; index++) {
                            double probability = Math.rint(index * config.pStep * 1e12) / 1e12;
                            long epidemicSeed = SeedDerivation.derive(config.seed, SeedDerivation.EPIDEMIC,
                                    networkCode, Double.doubleToLongBits(phi), Double.doubleToLongBits(probability));
                            run(csv, config, graph, clustering, network, networkSeed, observerSeed,
                                    ModelType.SIR, observers, phi, probability,
                                    TransmissionProbability.sirLambda(probability, config.mu),
                                    config.mu, config.mu, epidemicSeed, simulators, pool);
                            for (double onset : config.onsetRates) {
                                double recovery = 2 * config.mu - onset;
                                run(csv, config, graph, clustering, network, networkSeed, observerSeed,
                                        ModelType.SPIR, observers, phi, probability,
                                        TransmissionProbability.spirLambda(probability, onset, recovery),
                                        onset, recovery, epidemicSeed, simulators, pool);
                            }
                            csv.flush();
                            if (csv.checkError()) throw new IllegalStateException("CSV write failed");
                            System.out.printf(Locale.ROOT, "%s phi=%.2f P=%.2f complete%n", network, phi, probability);
                        }
                    }
                }
            }
        }
        System.out.println(csvPath.toAbsolutePath());
    }

    private static void run(PrintWriter csv, Config config, CompactGraph graph, double clustering,
            String network, long networkSeed, long observerSeed, ModelType model, boolean[] observers,
            double phi, double probability, double lambda, double onset, double recovery,
            long epidemicSeed, ThreadLocal<SpirSimulator> simulators, ForkJoinPool pool) {
        RunResult[] results = new RunResult[config.runs];
        pool.submit(() -> IntStream.range(0, config.runs).parallel().forEach(run -> {
            SpirSimulator simulator = simulators.get();
            long seed = SeedDerivation.derive(epidemicSeed, run);
            SpirResult result = simulator.simulateReactiveObservers(model, observers, lambda,
                    recovery, onset, seed);
            if (model == ModelType.SIR && simulator.recoveredObserverCount() != 0) {
                throw new IllegalStateException("SIR observer became infected");
            }
            results[run] = new RunResult(result, simulator.quarantinedInfectedCount(),
                    simulator.recoveredObserverCount());
        })).join();
        double mean = 0, m2 = 0, immunized = 0, quarantined = 0, observerRecovered = 0;
        double activated = 0, duration = 0;
        int major = 0;
        for (int i = 0; i < results.length; i++) {
            RunResult result = results[i];
            double fraction = result.epidemic.finalRecoveredFraction();
            double delta = fraction - mean;
            mean += delta / (i + 1);
            m2 += delta * (fraction - mean);
            immunized += result.epidemic.immunizedCount() / (double) config.n;
            quarantined += result.quarantined / (double) config.n;
            observerRecovered += result.observerRecovered / (double) config.n;
            activated += result.epidemic.activatedObserverCount();
            duration += result.epidemic.duration();
            if (fraction >= .01) major++;
        }
        double sd = Math.sqrt(m2 / (config.runs - 1));
        double half = 1.96 * sd / Math.sqrt(config.runs);
        int observerCount = (int) Math.round(phi * config.n);
        csv.printf(Locale.ROOT,
                "%s,%s,%s,%.12f,%d,%.12f,%.12f,%.12f,%.12f,%d,%d,%.12f,%.12f,1,%d,1,NON_OBSERVER,%d,%d,%d,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",
                network, model, RULE, phi, observerCount, probability, lambda, onset, recovery,
                config.n, graph.numberOfEdges(), graph.meanDegree(), clustering, config.runs,
                config.seed, networkSeed, observerSeed, mean, sd, Math.max(0, mean - half),
                Math.min(1, mean + half), major / (double) config.runs,
                immunized / config.runs, quarantined / config.runs, observerRecovered / config.runs,
                observerCount == 0 ? 0 : activated / config.runs / observerCount, duration / config.runs);
    }

    private static int code(String network) {
        return switch (network) { case "ER" -> 0; case "BA" -> 1; case "RR" -> 2;
            default -> throw new IllegalArgumentException(network); };
    }

    private static CompactGraph generate(String network, int n, long seed) {
        SplittableRandom random = new SplittableRandom(seed);
        return switch (network) {
            case "ER" -> new LargeERGenerator(n, 4).generate(random);
            case "BA" -> new LargeBAGenerator(n, 2).generate(random);
            case "RR" -> GraphAnalysis.compact(new RandomRegularGenerator(n, 4).generate(random));
            default -> throw new IllegalArgumentException(network);
        };
    }

    private static void writeSettings(Config config) throws Exception {
        String settings = "n=" + config.n + "\nruns=" + config.runs + "\nparallelism=" + config.parallelism
                + "\nmu=" + config.mu + "\npStep=" + config.pStep + "\npMax=" + config.pMax
                + "\nphis=" + join(config.phis) + "\nonsetRates=" + join(config.onsetRates)
                + "\nseed=" + config.seed + "\noutputDir=" + config.outputDir + "\n";
        Files.writeString(config.outputDir.resolve("resolved.properties"), settings,
                StandardOpenOption.CREATE_NEW, StandardOpenOption.WRITE);
    }

    private static String join(double[] values) {
        return String.join(",", Arrays.stream(values).mapToObj(Double::toString).toList());
    }
}
