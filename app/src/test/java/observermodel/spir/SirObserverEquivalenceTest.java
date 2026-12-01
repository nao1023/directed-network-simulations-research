package observermodel.spir;

import observermodel.spir.network.CompactGraph;
import observermodel.spir.network.LargeERGenerator;
import org.junit.jupiter.api.Test;

import java.util.SplittableRandom;

import static org.junit.jupiter.api.Assertions.*;

class SirObserverEquivalenceTest {
    private static final CompactGraph PATH = CompactGraph.fromEdges(3,
            new int[] {0, 1}, new int[] {1, 2}, 2);
    private static final boolean[] OBSERVERS = {false, true, false};

    @Test
    void legacyModeInfectsObserverAfterDetectionWithNonObserverSeed() {
        SpirSimulator simulator = new SpirSimulator(PATH);
        for (long seed = 0; seed < 100; seed++) {
            SpirResult result = simulator.simulateSirObserverVariant(
                    OBSERVERS, 1e6, 1, seed, true, false, true);
            assertNotEquals(1, result.initialSeed());
            assertEquals(2, result.finalRecoveredCount());
            assertEquals(SpirSimulator.RECOVERED, simulator.stateAt(1));
            assertEquals(1, result.immunizedCount());
        }
    }

    @Test
    void selfProtectionPreventsObserverInfectionButDoesNotRemoveDetectedCase() {
        SpirSimulator simulator = new SpirSimulator(PATH);
        for (long seed = 0; seed < 100; seed++) {
            SpirResult result = simulator.simulateSirObserverVariant(
                    OBSERVERS, 1e6, 1, seed, true, true, true);
            assertEquals(1, result.finalRecoveredCount());
            assertEquals(2, result.immunizedCount());
            assertEquals(SpirSimulator.IMMUNIZED, simulator.stateAt(1));
            assertEquals(SpirSimulator.RECOVERED, simulator.stateAt(result.initialSeed()));
        }
    }

    @Test
    void observerInitialSeedCanSpreadEvenWhenSelfProtectionIsEnabled() {
        SpirSimulator simulator = new SpirSimulator(PATH);
        boolean found = false;
        for (long seed = 0; seed < 100; seed++) {
            SpirResult result = simulator.simulateSirObserverVariant(
                    OBSERVERS, 1e6, 1, seed, true, true, false);
            if (result.initialSeed() == 1) {
                assertEquals(2, result.finalRecoveredCount());
                assertEquals(1, result.immunizedCount());
                found = true;
                break;
            }
        }
        assertTrue(found);
    }

    @Test
    void detectedInfectedNeighborCanStillInfectOutsideObserverNeighborhood() {
        // O(0)--I(1)--S(2). Node 2 is not a neighbor of observer 0.
        CompactGraph graph = CompactGraph.fromEdges(3,
                new int[] {0, 1}, new int[] {1, 2}, 2);
        boolean[] observers = {true, false, false};
        SpirSimulator simulator = new SpirSimulator(graph);
        boolean found = false;
        for (long seed = 0; seed < 100; seed++) {
            SpirResult result = simulator.simulateSirObserverVariant(
                    observers, 1e6, 1, seed, false, false, true);
            if (result.initialSeed() == 1) {
                assertEquals(1, result.activatedObserverCount());
                assertEquals(2, result.finalRecoveredCount());
                found = true;
                break;
            }
        }
        assertTrue(found);
    }

    @Test
    void threeNodePathMatchesExactExpectedFinalSizes() {
        // With a leaf seed, the unprotected observer is infected with probability
        // P=lambda/(lambda+mu). If the observer is the seed, its first transmission
        // precedes recovery with probability 2*lambda/(2*lambda+mu).
        int runs = 20_000;
        double legacy = 0, commonSeeds = 0, reactiveAllSeeds = 0;
        SpirSimulator simulator = new SpirSimulator(PATH);
        for (long seed = 0; seed < runs; seed++) {
            legacy += simulator.simulateSirObserverVariant(
                    OBSERVERS, 1, 1, seed, true, false, false).finalRecoveredCount();
            commonSeeds += simulator.simulateSirObserverVariant(
                    OBSERVERS, 1, 1, seed, true, false, true).finalRecoveredCount();
            reactiveAllSeeds += simulator.simulateSirObserverVariant(
                    OBSERVERS, 1, 1, seed, true, true, false).finalRecoveredCount();
        }
        assertEquals(1 + 2.0 / 3 * .5 + 1.0 / 3 * (2.0 / 3), legacy / runs, .02);
        assertEquals(1.5, commonSeeds / runs, .02);
        assertEquals(1 + 1.0 / 3 * (2.0 / 3), reactiveAllSeeds / runs, .02);
    }

    @Test
    void selfProtectedSirMatchesProtectedSirForEachRunAcrossRatesAndPlacements() {
        CompactGraph graph = new LargeERGenerator(200, 4).generate(new SplittableRandom(12));
        SpirSimulator protectedSimulator = new SpirSimulator(graph);
        SpirSimulator reactiveSimulator = new SpirSimulator(graph);
        for (double phi : new double[] {0, .1, .3, .8}) {
            boolean[] observers = new ObserverSampler(graph.size()).sample(phi, new SplittableRandom(45));
            for (double lambda : new double[] {0, .1, .5, 1, 4, 99}) {
                for (long seed = 0; seed < 100; seed++) {
                    SpirResult protectedResult = protectedSimulator.simulateSirObserverVariant(
                            observers, lambda, 1, seed, false, false, true);
                    SpirResult reactiveResult = reactiveSimulator.simulateSirObserverVariant(
                            observers, lambda, 1, seed, true, true, true);
                    assertEquals(protectedResult.initialSeed(), reactiveResult.initialSeed());
                    assertEquals(protectedResult.finalRecoveredCount(), reactiveResult.finalRecoveredCount());
                    assertEquals(protectedResult.duration(), reactiveResult.duration());
                    assertEquals(protectedResult.peakActiveInfectedCount(), reactiveResult.peakActiveInfectedCount());
                    for (int node = 0; node < graph.size(); node++) {
                        if (!observers[node]) {
                            assertEquals(protectedSimulator.stateAt(node), reactiveSimulator.stateAt(node));
                        } else {
                            assertNotEquals(SpirSimulator.RECOVERED, reactiveSimulator.stateAt(node));
                        }
                    }
                }
            }
        }
    }
}
