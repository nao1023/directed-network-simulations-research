package observermodel.spir;

import observermodel.spir.network.CompactGraph;
import observermodel.spir.network.LargeERGenerator;
import org.junit.jupiter.api.Test;

import java.util.HashMap;
import java.util.Map;
import java.util.SplittableRandom;

import static org.junit.jupiter.api.Assertions.*;

class ReactiveObserverTest {
    @Test
    void sirObserversNeverBecomeInfectedAndMatchImmediateSelfProtection() {
        CompactGraph graph = new LargeERGenerator(200, 4).generate(new SplittableRandom(7));
        boolean[] observers = new ObserverSampler(200).sample(.1, new SplittableRandom(8));
        SpirSimulator simulator = new SpirSimulator(graph);
        SpirSimulator reference = new SpirSimulator(graph);
        for (long seed = 0; seed < 200; seed++) {
            SpirResult actual = simulator.simulateReactiveObservers(ModelType.SIR, observers, 3, 1, 1, seed);
            SpirResult expected = reference.simulateSirObserverVariant(observers, 3, 1, seed, true, true, true);
            assertEquals(expected, actual);
            assertEquals(0, simulator.recoveredObserverCount());
            assertEquals(0, simulator.quarantinedInfectedCount());
        }
    }

    @Test
    void invisiblePresymptomaticInfectionCanReachObserverAndIsNotErasedByQuarantine() {
        CompactGraph graph = CompactGraph.fromEdges(3, new int[] {0, 1}, new int[] {1, 2}, 2);
        boolean[] observers = {false, true, false};
        SpirSimulator simulator = new SpirSimulator(graph);
        for (long seed = 0; seed < 100; seed++) {
            SpirResult result = simulator.simulateReactiveObservers(ModelType.SPIR, observers, 1e6, 1e-6, 1, seed);
            assertEquals(3, result.finalRecoveredCount());
            assertEquals(1, simulator.recoveredObserverCount());
            assertEquals(SpirSimulator.RECOVERED, simulator.stateAt(1));
            assertTrue(simulator.isQuarantined(1));
            assertTrue(simulator.quarantinedInfectedCount() >= 1);
        }
        // Reusing a simulator must clear quarantine flags and keep the detected I unquarantined.
        SpirResult isolated = simulator.simulateReactiveObservers(ModelType.SPIR, observers, 0, 1, 1, 10L);
        assertEquals(1, isolated.finalRecoveredCount());
        assertEquals(0, simulator.quarantinedInfectedCount());
        assertFalse(simulator.isQuarantined(isolated.initialSeed()));
        assertEquals(2, isolated.immunizedCount());
        assertEquals(SpirSimulator.IMMUNIZED, simulator.stateAt(1));
    }

    @Test
    void reactiveSpirAgreesWithExactFourNodeMarkovChainIncludingQuarantinedP() {
        // 0--O(1)--2--3: quarantining 2 must block its transmission towards 3.
        CompactGraph graph = CompactGraph.fromEdges(4, new int[] {0, 1, 2}, new int[] {1, 2, 3}, 3);
        boolean[] observers = {false, true, false, false};
        ExactReference reference = new ExactReference(graph, observers, 1, .5, 1.5);
        double exactRecovered = 0, exactObserverRecovered = 0;
        for (int seed : new int[] {0, 2, 3}) {
            byte[] state = new byte[4];
            state[seed] = SpirSimulator.PRESYMPTOMATIC;
            double[] expected = reference.solve(state, 0);
            exactRecovered += expected[0] / 3;
            exactObserverRecovered += expected[1] / 3;
        }
        SpirSimulator simulator = new SpirSimulator(graph);
        int runs = 40_000;
        double recovered = 0, observerRecovered = 0;
        for (long seed = 0; seed < runs; seed++) {
            SpirResult result = simulator.simulateReactiveObservers(ModelType.SPIR, observers, 1, 1.5, .5, seed);
            recovered += result.finalRecoveredCount();
            observerRecovered += simulator.recoveredObserverCount();
        }
        assertEquals(exactRecovered, recovered / runs, .025);
        assertEquals(exactObserverRecovered, observerRecovered / runs, .015);
    }

    /** Independent exhaustive CTMC solver; scans all edges and has no incremental SI bookkeeping. */
    private static final class ExactReference {
        private final CompactGraph graph;
        private final boolean[] observers;
        private final double lambda, onset, recovery;
        private final Map<Long, double[]> cache = new HashMap<>();

        ExactReference(CompactGraph graph, boolean[] observers, double lambda, double onset, double recovery) {
            this.graph = graph;
            this.observers = observers;
            this.lambda = lambda;
            this.onset = onset;
            this.recovery = recovery;
        }

        double[] solve(byte[] state, int quarantined) {
            long code = quarantined;
            for (byte value : state) code = code * 5 + value;
            double[] cached = cache.get(code);
            if (cached != null) return cached;
            double[] expected = new double[2];
            double total = 0;
            for (int node = 0; node < state.length; node++) {
                if ((state[node] == 1 || state[node] == 2) && (quarantined & (1 << node)) == 0) {
                    for (int arc = graph.arcStart(node); arc < graph.arcEnd(node); arc++) {
                        int target = graph.neighborAtArc(arc);
                        if (state[target] != 0) continue;
                        byte[] next = state.clone();
                        next[target] = 1;
                        add(expected, solve(next, quarantined), lambda);
                        total += lambda;
                    }
                }
                if (state[node] == 1) {
                    byte[] next = state.clone();
                    next[node] = 2;
                    int nextQuarantine = quarantined;
                    for (int arc = graph.arcStart(node); arc < graph.arcEnd(node); arc++) {
                        int observer = graph.neighborAtArc(arc);
                        if (!observers[observer]) continue;
                        nextQuarantine = isolate(next, observer, nextQuarantine);
                        for (int a = graph.arcStart(observer); a < graph.arcEnd(observer); a++) {
                            int candidate = graph.neighborAtArc(a);
                            if (candidate != node) nextQuarantine = isolate(next, candidate, nextQuarantine);
                        }
                    }
                    add(expected, solve(next, nextQuarantine), onset);
                    total += onset;
                } else if (state[node] == 2) {
                    byte[] next = state.clone();
                    next[node] = 3;
                    add(expected, solve(next, quarantined), recovery);
                    total += recovery;
                }
            }
            if (total == 0) {
                for (int node = 0; node < state.length; node++) {
                    if (state[node] == 3) {
                        expected[0]++;
                        if (observers[node]) expected[1]++;
                    }
                }
            } else {
                expected[0] /= total;
                expected[1] /= total;
            }
            cache.put(code, expected);
            return expected;
        }

        private int isolate(byte[] state, int node, int quarantined) {
            if (state[node] == 0) state[node] = 4;
            else if (state[node] == 1 || state[node] == 2) quarantined |= 1 << node;
            return quarantined;
        }

        private void add(double[] target, double[] values, double rate) {
            target[0] += rate * values[0];
            target[1] += rate * values[1];
        }
    }
}
