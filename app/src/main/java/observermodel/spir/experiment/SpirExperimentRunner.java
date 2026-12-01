package observermodel.spir.experiment;

import observermodel.experiment.NetworkType;
import observermodel.experiment.SeedDerivation;
import observermodel.spir.ModelType;
import observermodel.spir.ObserverSampler;
import observermodel.spir.SpirResult;
import observermodel.spir.SpirSimulator;
import observermodel.spir.network.ClusteredRingGenerator;
import observermodel.spir.network.CompactGraph;
import observermodel.spir.network.LargeBAGenerator;
import observermodel.spir.network.LargeERGenerator;
import observermodel.spir.network.LargeNetworkGenerator;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.util.Locale;
import java.util.SplittableRandom;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.IntStream;

public final class SpirExperimentRunner {
    private static final long PHI_PLACEMENT = 0x504849504c414345L;
    private static final long LAMBDA_PLACEMENT = 0x4c414d504c414345L;
    private static final long PHI_DYNAMICS = 0x50484944594e414dL;
    private static final long LAMBDA_DYNAMICS = 0x4c414d44594e414dL;
    private static final long ALPHA_PLACEMENT = 0x414c504c414345L;
    private static final long ALPHA_DYNAMICS = 0x414c50484144594eL;
    private final SpirExperimentConfig config;

    public SpirExperimentRunner(SpirExperimentConfig config) { this.config = config; }

    public void run() throws IOException {
        Files.createDirectories(config.outputDirectory());
        try (PrintWriter raw = new PrintWriter(Files.newBufferedWriter(
                    config.outputDirectory().resolve("raw_results.csv")));
             PrintWriter phiSummary = new PrintWriter(Files.newBufferedWriter(
                    config.outputDirectory().resolve("phi_sweep_summary.csv")));
             PrintWriter lambdaSummary = new PrintWriter(Files.newBufferedWriter(
                    config.outputDirectory().resolve("lambda_sweep_summary.csv")));
             PrintWriter alphaSummary = new PrintWriter(Files.newBufferedWriter(
                    config.outputDirectory().resolve("alpha_sweep_summary.csv")))) {
            raw.println("experiment,networkType,model,phi,lambda,run,N,edgeCount,meanDegree,clusteringCoefficient,mu,alpha,finalRecoveredCount,finalRecoveredFraction,peakActiveCount,immunizedCount,activatedObserverCount,duration,initialSeed,randomSeed");
            String summaryHeader = "networkType,model,phi,lambda,alpha,infectedRecoveryRate,runs,meanFinalRecoveredFraction,sdFinalRecoveredFraction,ci95Lower,ci95Upper,meanPeakActiveFraction,meanImmunizedFraction,meanDuration";
            phiSummary.println(summaryHeader); lambdaSummary.println(summaryHeader); alphaSummary.println(summaryHeader);

            for (NetworkType network : config.networks()) {
                long networkSeed = SeedDerivation.derive(config.masterSeed(), SeedDerivation.NETWORK, network.ordinal());
                CompactGraph graph = generator(network).generate(new SplittableRandom(networkSeed));
                graph.validateSimple();
                double clustering = graph.clusteringCoefficient();
                System.out.printf("Network=%s N=%d E=%d meanDegree=%.6f C=%.6f%n",
                        network, graph.size(), graph.numberOfEdges(), graph.meanDegree(), clustering);
                ObserverSampler sampler = new ObserverSampler(graph.size());
                // 各workerは固有の疫学状態配列を持つ。共有するgraphは読み取り専用。
                ThreadLocal<SpirSimulator> simulators = ThreadLocal.withInitial(() -> new SpirSimulator(graph));
                try (ForkJoinPool pool = new ForkJoinPool(config.parallelism())) {
                    runPhiSweep(network, graph, clustering, simulators, pool, sampler, raw, phiSummary);
                    runLambdaSweep(network, graph, clustering, simulators, pool, sampler, raw, lambdaSummary);
                    if (config.runAlphaSweep()) {
                        runAlphaSweep(network, graph, clustering, simulators, pool, sampler, raw, alphaSummary);
                    }
                }
            }
        }
    }

    private void runPhiSweep(NetworkType network, CompactGraph graph, double clustering,
            ThreadLocal<SpirSimulator> simulators, ForkJoinPool pool,
            ObserverSampler sampler, PrintWriter raw, PrintWriter summary) {
        for (int phiIndex = 0; phiIndex < config.phiCount(); phiIndex++) {
            double phi = config.phiAt(phiIndex);
            long placementSeed = SeedDerivation.derive(config.masterSeed(), PHI_PLACEMENT,
                    network.ordinal(), phiIndex);
            boolean[] observers = sampler.sample(phi, new SplittableRandom(placementSeed));
            for (ModelType model : ModelType.values()) {
                double alpha = model == ModelType.SPIR ? config.baselineAlpha() : 0.0;
                double recoveryRate = model == ModelType.SPIR
                        ? config.spirRecoveryRate(alpha) : config.sirMu();
                runCondition("phi", network, model, phi, config.phiLambda(), phiIndex,
                        alpha, recoveryRate, graph, clustering, simulators, pool,
                        observers, PHI_DYNAMICS, raw, summary);
            }
            System.out.printf("%s phi=%.2f SIR+SPIR completed %d runs each%n", network, phi, config.runs());
        }
    }

    private void runLambdaSweep(NetworkType network, CompactGraph graph, double clustering,
            ThreadLocal<SpirSimulator> simulators, ForkJoinPool pool,
            ObserverSampler sampler, PrintWriter raw, PrintWriter summary) {
        for (int phiIndex = 0; phiIndex < config.lambdaSweepPhis().length; phiIndex++) {
            double phi = config.lambdaSweepPhis()[phiIndex];
            long placementSeed = SeedDerivation.derive(config.masterSeed(), LAMBDA_PLACEMENT,
                    network.ordinal(), phiIndex);
            boolean[] observers = sampler.sample(phi, new SplittableRandom(placementSeed));
            for (int lambdaIndex = 0; lambdaIndex < config.lambdaCount(); lambdaIndex++) {
                double lambda = config.lambdaAt(lambdaIndex);
                for (ModelType model : ModelType.values()) {
                    int condition = phiIndex * config.lambdaCount() + lambdaIndex;
                    double alpha = model == ModelType.SPIR ? config.baselineAlpha() : 0.0;
                    double recoveryRate = model == ModelType.SPIR
                            ? config.spirRecoveryRate(alpha) : config.sirMu();
                    runCondition("lambda", network, model, phi, lambda, condition,
                            alpha, recoveryRate, graph, clustering, simulators, pool,
                            observers, LAMBDA_DYNAMICS, raw, summary);
                }
                System.out.printf("%s phi=%.1f lambda=%.1f SIR+SPIR completed %d runs each%n",
                        network, phi, lambda, config.runs());
            }
        }
    }

    private void runAlphaSweep(NetworkType network, CompactGraph graph, double clustering,
            ThreadLocal<SpirSimulator> simulators, ForkJoinPool pool,
            ObserverSampler sampler, PrintWriter raw, PrintWriter summary) {
        for (int phiIndex = 0; phiIndex < config.alphaSweepPhis().length; phiIndex++) {
            double phi = config.alphaSweepPhis()[phiIndex];
            long placementSeed = SeedDerivation.derive(config.masterSeed(), ALPHA_PLACEMENT,
                    network.ordinal(), phiIndex);
            boolean[] observers = sampler.sample(phi, new SplittableRandom(placementSeed));
            for (int alphaIndex = 0; alphaIndex < config.alphaValues().length; alphaIndex++) {
                double alpha = config.alphaValues()[alphaIndex];
                double recoveryRate = config.spirRecoveryRate(alpha);
                double lambda = config.alphaSweepMatchTransmissibility()
                        ? config.spirLambdaMatchingSirTransmissibility(alpha)
                        : config.alphaSweepLambda();
                int condition = phiIndex * config.alphaValues().length + alphaIndex;
                runCondition(config.alphaSweepMatchTransmissibility() ? "alpha_matched_T" : "alpha",
                        network, ModelType.SPIR, phi, lambda, condition,
                        alpha, recoveryRate, graph, clustering, simulators, pool,
                        observers, ALPHA_DYNAMICS, raw, summary);
                System.out.printf("%s phi=%.1f alpha=%.3f lambda=%.6f SPIR completed %d runs%n",
                        network, phi, alpha, lambda, config.runs());
            }
        }
    }

    private void runCondition(String experiment, NetworkType network, ModelType model,
            double phi, double lambda, int conditionIndex, double alpha, double recoveryRate,
            CompactGraph graph, double clustering,
            ThreadLocal<SpirSimulator> simulators, ForkJoinPool pool,
            boolean[] observers, long domain, PrintWriter raw, PrintWriter summary) {
        OnlineStatistics finalSize = new OnlineStatistics();
        OnlineStatistics peak = new OnlineStatistics();
        OnlineStatistics immunized = new OnlineStatistics();
        OnlineStatistics duration = new OnlineStatistics();
        SpirResult[] results = new SpirResult[config.runs()];
        // runは条件付きで独立。seedはrun番号から決まり、worker割当や完了順に依存しない。
        pool.submit(() -> IntStream.range(0, config.runs()).parallel().forEach(run -> {
            long seed = SeedDerivation.derive(config.masterSeed(), domain, network.ordinal(), conditionIndex, run);
            results[run] = simulators.get().simulate(model, observers, lambda,
                    recoveryRate, model == ModelType.SPIR ? alpha : 1.0, seed);
        })).join();
        for (int run = 0; run < config.runs(); run++) {
            long seed = SeedDerivation.derive(config.masterSeed(), domain, network.ordinal(), conditionIndex, run);
            SpirResult result = results[run];
            finalSize.add(result.finalRecoveredFraction());
            peak.add(result.peakActiveInfectedCount() / (double) graph.size());
            immunized.add(result.immunizedCount() / (double) graph.size());
            duration.add(result.duration());
            raw.printf(Locale.ROOT,
                    "%s,%s,%s,%.12f,%.12f,%d,%d,%d,%.12f,%.12f,%.12f,%.12f,%d,%.12f,%d,%d,%d,%.12f,%d,%d%n",
                    experiment, network, model, phi, lambda, run, graph.size(), graph.numberOfEdges(),
                    graph.meanDegree(), clustering, recoveryRate, alpha, result.finalRecoveredCount(),
                    result.finalRecoveredFraction(), result.peakActiveInfectedCount(), result.immunizedCount(),
                    result.activatedObserverCount(), result.duration(), result.initialSeed(), result.randomSeed());
        }
        double half = finalSize.ciHalfWidth();
        summary.printf(Locale.ROOT,
                "%s,%s,%.12f,%.12f,%.12f,%.12f,%d,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",
                network, model, phi, lambda, alpha, recoveryRate,
                finalSize.count(), finalSize.mean(), finalSize.sd(),
                Math.max(0, finalSize.mean() - half), Math.min(1, finalSize.mean() + half),
                peak.mean(), immunized.mean(), duration.mean());
        raw.flush(); summary.flush();
    }

    private LargeNetworkGenerator generator(NetworkType network) {
        return switch (network) {
            case ER -> new LargeERGenerator(config.n(), config.meanDegree());
            case BA -> new LargeBAGenerator(config.n(), config.baM());
            case CLUSTERED -> new observermodel.spir.network.RewiredClusteredGenerator(
                    config.n(), config.clusteredC(), config.clusteredMaxAttempts());
        };
    }
}
