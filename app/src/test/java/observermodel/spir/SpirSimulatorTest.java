package observermodel.spir;

import observermodel.spir.network.ClusteredRingGenerator;
import observermodel.spir.network.CompactGraph;
import observermodel.spir.network.LargeBAGenerator;
import observermodel.spir.network.LargeERGenerator;
import observermodel.spir.network.RewiredClusteredGenerator;
import observermodel.spir.experiment.SpirExperimentConfig;
import org.junit.jupiter.api.Test;

import java.util.SplittableRandom;

import static org.junit.jupiter.api.Assertions.*;

class SpirSimulatorTest {
    @Test
    void clusteredRingHasDegreeFourAndClusteringOneHalf() {
        CompactGraph graph = new ClusteredRingGenerator(1_000).generate(new SplittableRandom(1));
        graph.validateSimple();
        for (int node = 0; node < graph.size(); node++) assertEquals(4, graph.degree(node));
        assertEquals(0.5, graph.clusteringCoefficient(), 1e-12);
    }

    @Test
    void rewiredClusteredNetworkReachesPointThreeWithoutChangingDegrees() {
        CompactGraph graph = new RewiredClusteredGenerator(2_000, 0.3, 2_000_000)
                .generate(new SplittableRandom(11));
        graph.validateSimple();
        assertTrue(graph.isConnected());
        for (int node = 0; node < graph.size(); node++) assertEquals(4, graph.degree(node));
        assertEquals(0.3, graph.clusteringCoefficient(), 1e-5);
    }

    @Test
    void spirMeanPAndITimeEqualsSirMeanInfectiousTime() {
        SpirExperimentConfig config = SpirExperimentConfig.fromArgs(new String[] {
                "--sirMu=1", "--baselineAlpha=2"
        });
        for (double alpha : new double[] {1.1, 1.25, 1.5, 2, 3, 5, 10, 20}) {
            double muI = config.spirRecoveryRate(alpha);
            assertEquals(1.0 / config.sirMu(), 1.0 / alpha + 1.0 / muI, 1e-12);
        }
    }

    @Test
    void matchedLambdaMakesSpirAndSirEdgeTransmissibilityEqual() {
        SpirExperimentConfig config = SpirExperimentConfig.fromArgs(new String[] {
                "--sirMu=1", "--alphaSweepLambda=1", "--alphaSweepMatchTransmissibility=true"
        });
        double sirT = 0.5;
        for (double alpha : new double[] {1.1, 1.25, 1.5, 2, 3, 5, 10, 20}) {
            double muI = config.spirRecoveryRate(alpha);
            double lambda = config.spirLambdaMatchingSirTransmissibility(alpha);
            double spirT = 1.0 - alpha / (alpha + lambda) * muI / (muI + lambda);
            assertEquals(sirT, spirT, 1e-12);
            assertTrue(lambda > 0);
        }
    }

    @Test
    void largeErAndBaAreSimpleAndHaveExpectedMeanDegree() {
        CompactGraph er = new LargeERGenerator(10_000, 4).generate(new SplittableRandom(2));
        er.validateSimple();
        assertEquals(4.0, er.meanDegree(), 0.15);
        CompactGraph ba = new LargeBAGenerator(10_000, 2).generate(new SplittableRandom(3));
        ba.validateSimple();
        assertEquals(4.0, ba.meanDegree(), 0.01);
    }

    @Test
    void highDegreePlacementSelectsTheHubAndExactCount() {
        CompactGraph graph = CompactGraph.fromEdges(5,
                new int[] {0, 0, 0, 0}, new int[] {1, 2, 3, 4}, 4);
        ObserverSampler sampler = new ObserverSampler(5);
        boolean[] observers = sampler.sampleHighDegree(graph, 0.4, new SplittableRandom(7));
        assertTrue(observers[0]);
        assertEquals(2, java.util.stream.IntStream.range(0, 5).filter(i -> observers[i]).count());
    }

    @Test
    void acquaintancePlacementHasExactCountAndIsReproducible() {
        CompactGraph graph = CompactGraph.fromEdges(5,
                new int[] {0, 0, 0, 0}, new int[] {1, 2, 3, 4}, 4);
        boolean[] first = new ObserverSampler(5).sampleAcquaintance(graph, 0.4, new SplittableRandom(9));
        boolean[] second = new ObserverSampler(5).sampleAcquaintance(graph, 0.4, new SplittableRandom(9));
        assertArrayEquals(first, second);
        assertEquals(2, java.util.stream.IntStream.range(0, 5).filter(i -> first[i]).count());
    }

    @Test
    void noisyDegreePlacementWithCompleteObservationSelectsHub() {
        CompactGraph graph = CompactGraph.fromEdges(5,
                new int[] {0, 0, 0, 0}, new int[] {1, 2, 3, 4}, 4);
        boolean[] observers = new ObserverSampler(5)
                .sampleNoisyHighDegree(graph, 0.4, 1.0, new SplittableRandom(13));
        assertTrue(observers[0]);
        assertEquals(2, java.util.stream.IntStream.range(0, 5).filter(i -> observers[i]).count());
    }

    @Test
    void inverseRatesRecoverTheRequestedTransmissionProbability() {
        for (double probability : new double[] {0, .05, .25, .5, .75, .9}) {
            double sirLambda = TransmissionProbability.sirLambda(probability, 1);
            double spirLambda = TransmissionProbability.spirLambda(probability, 1);
            assertEquals(probability, TransmissionProbability.sir(sirLambda, 1), 1e-12);
            assertEquals(probability, TransmissionProbability.spir(spirLambda, 1), 1e-12);
        }
    }

    @Test
    void unequalOnsetAndRecoveryInverseRecoversRequestedProbability() {
        for (double onset : new double[] {.4, .6, .8}) {
            for (double probability : new double[] {0, .05, .25, .5, .75, .9}) {
                double lambda = TransmissionProbability.spirLambda(probability, onset, 1.0);
                assertEquals(probability,
                        TransmissionProbability.spir(lambda, onset, 1.0), 1e-12);
                assertTrue(lambda >= 0);
            }
        }
    }

    @Test
    void pIsInvisibleUntilOnsetThenObserverImmunizesOnlySusceptibleNeighbors() {
        // 0(P seed)--1(observer)--2(S), observer--3(Pへの別経路はない)
        CompactGraph graph = CompactGraph.fromEdges(4,
                new int[] {0, 1, 1}, new int[] {1, 2, 3}, 3);
        boolean[] observers = {false, true, false, false};
        SpirSimulator simulator = new SpirSimulator(graph);
        SpirResult result = simulator.simulate(ModelType.SPIR, observers, 0, 1, 1, 4L);
        // λ=0なので初期PがIになった時点で2,3が免疫化され、本人0は最終的にR。
        assertEquals(SpirSimulator.RECOVERED, simulator.stateAt(result.initialSeed()));
        assertEquals(2, result.immunizedCount());
        assertEquals(1, result.activatedObserverCount());
        assertEquals(1, result.finalRecoveredCount());
    }

    @Test
    void observerNeverInfectedAndSameSeedIsReproducible() {
        CompactGraph graph = new ClusteredRingGenerator(100).generate(new SplittableRandom(5));
        boolean[] observers = new ObserverSampler(100).sample(0.2, new SplittableRandom(6));
        SpirResult first = new SpirSimulator(graph).simulate(ModelType.SPIR, observers, 1, 1, 1, 7L);
        SpirSimulator secondSimulator = new SpirSimulator(graph);
        SpirResult second = secondSimulator.simulate(ModelType.SPIR, observers, 1, 1, 1, 7L);
        assertEquals(first, second);
        for (int node = 0; node < graph.size(); node++) {
            if (observers[node]) assertEquals(SpirSimulator.SUSCEPTIBLE, secondSimulator.stateAt(node));
        }
    }

    @Test
    void allObserversEndsWithoutSeed() {
        CompactGraph graph = new ClusteredRingGenerator(10).generate(new SplittableRandom(8));
        boolean[] observers = new boolean[10];
        java.util.Arrays.fill(observers, true);
        SpirResult result = new SpirSimulator(graph).simulate(ModelType.SPIR, observers, 1, 1, 1, 9L);
        assertEquals(-1, result.initialSeed());
        assertEquals(0, result.finalRecoveredCount());
    }

    @Test
    void infectableObserverModeAllowsAnObserverToBeTheInitialSeed() {
        CompactGraph graph = new ClusteredRingGenerator(10).generate(new SplittableRandom(8));
        boolean[] observers = new boolean[10];
        java.util.Arrays.fill(observers, true);
        SpirSimulator simulator = new SpirSimulator(graph);
        SpirResult protectedResult = simulator.simulate(ModelType.SPIR, observers, 0, 1, 1, 9L);
        assertEquals(-1, protectedResult.initialSeed());
        SpirResult infectableResult = new SpirSimulator(graph).simulate(
                ModelType.SPIR, observers, 0, 1, 1, 9L, 1, true);
        assertTrue(infectableResult.initialSeed() >= 0);
        assertEquals(1, infectableResult.finalRecoveredCount());
    }
}
