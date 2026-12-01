package observermodel.experiment;

import observermodel.epidemic.EpidemicSimulator;
import observermodel.epidemic.SimulationParameters;
import observermodel.network.BAGenerator;
import observermodel.network.ClusteredGenerator;
import observermodel.network.ERGenerator;
import observermodel.network.Graph;
import observermodel.network.NetworkGenerator;
import observermodel.network.NetworkMetrics;
import observermodel.observer.ObserverPlacementStrategy;
import observermodel.observer.RandomObserverPlacement;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.SplittableRandom;

public final class ExperimentRunner {
    private final ExperimentConfig config;
    private final ObserverPlacementStrategy placement = new RandomObserverPlacement();

    public ExperimentRunner(ExperimentConfig config) { this.config = config; }

    public List<RawResult> run() throws IOException {
        List<RawResult> rawResults = new ArrayList<>();
        List<Double> phiValues = config.phiValues();

        for (NetworkType type : config.networkTypes()) {
            for (int networkInstance = 0; networkInstance < config.networkInstances(); networkInstance++) {
                long networkSeed = SeedDerivation.derive(config.masterSeed(), SeedDerivation.NETWORK,
                        type.ordinal(), networkInstance);
                Graph graph = generator(type).generate(new SplittableRandom(networkSeed));
                NetworkMetrics.validateSimple(graph);
                if (type == NetworkType.CLUSTERED) {
                    NetworkMetrics.validateRegular(graph, config.regularDegree());
                }
                double meanDegree = graph.meanDegree();
                double clustering = graph.clusteringCoefficient();
                System.out.printf("Network=%s instance=%d N=%d Edges=%d Mean degree=%.6f Clustering=%.6f%n",
                        type, networkInstance, graph.size(), graph.numberOfEdges(), meanDegree, clustering);

                for (int phiIndex = 0; phiIndex < phiValues.size(); phiIndex++) {
                    double phi = phiValues.get(phiIndex);
                    long fixedObserverSeed = SeedDerivation.derive(config.masterSeed(), SeedDerivation.OBSERVER,
                            type.ordinal(), networkInstance, phiIndex, -1);
                    boolean[] fixedObservers = config.fixedObserversPerNetworkPhi()
                            ? placement.place(graph, phi, new SplittableRandom(fixedObserverSeed)) : null;

                    for (int run = 0; run < config.epidemicRunsPerNetwork(); run++) {
                        long observerSeed = config.fixedObserversPerNetworkPhi() ? fixedObserverSeed
                                : SeedDerivation.derive(config.masterSeed(), SeedDerivation.OBSERVER,
                                        type.ordinal(), networkInstance, phiIndex, run);
                        boolean[] observers = fixedObservers != null ? fixedObservers
                                : placement.place(graph, phi, new SplittableRandom(observerSeed));
                        long epidemicSeed = SeedDerivation.derive(config.masterSeed(), SeedDerivation.EPIDEMIC,
                                type.ordinal(), networkInstance, phiIndex, run);
                        var simulation = new EpidemicSimulator(graph,
                                new SimulationParameters(config.lambda(), config.mu()))
                                .simulate(observers, epidemicSeed);
                        rawResults.add(new RawResult(type, networkInstance, phi, run, graph.size(),
                                graph.numberOfEdges(), meanDegree, clustering, config.lambda(), config.mu(),
                                networkSeed, observerSeed, simulation));
                        if (config.verboseRuns()) {
                            System.out.printf("%s instance=%d phi=%.4f run=%d R_inf=%.6f%n",
                                    type, networkInstance, phi, run, simulation.finalEpidemicFraction());
                        }
                    }
                    System.out.printf("%s instance=%d phi=%.4f completed %d/%d%n", type,
                            networkInstance, phi, config.epidemicRunsPerNetwork(), config.epidemicRunsPerNetwork());
                }
            }
        }

        Path rawPath = config.outputDirectory().resolve("raw_results.csv");
        Path summaryPath = config.outputDirectory().resolve("summary_results.csv");
        CsvWriter.writeRaw(rawPath, rawResults);
        CsvWriter.writeSummary(summaryPath, ResultAggregator.aggregate(rawResults));
        System.out.println("Raw CSV: " + rawPath.toAbsolutePath());
        System.out.println("Summary CSV: " + summaryPath.toAbsolutePath());
        return rawResults;
    }

    private NetworkGenerator generator(NetworkType type) {
        return switch (type) {
            case ER -> new ERGenerator(config.n(), config.erMeanDegree());
            case BA -> new BAGenerator(config.n(), config.baM());
            case CLUSTERED -> new ClusteredGenerator(config.n(), config.regularDegree(),
                    config.targetClustering(), config.maxRewireAttempts());
        };
    }
}
