package observermodel.replication;

import observermodel.network.Graph;
import observermodel.spir.ModelType;
import observermodel.spir.SpirSimulator;
import org.junit.jupiter.api.Test;

import java.util.SplittableRandom;

import static org.junit.jupiter.api.Assertions.*;

class ReplicationComponentsTest {
    @Test
    void erClusteringRewiringPreservesEveryDegreeAndIncreasesC() {
        ErClusteredGenerator generator = new ErClusteredGenerator();
        var baseline = generator.generate(2_000, 4, 0, 0, new SplittableRandom(12));
        int[] degrees = new int[2_000];
        for (int i = 0; i < degrees.length; i++) degrees[i] = baseline.graph().degree(i);

        // 同じseedなら初期ERが同じなので、degree sequenceを直接比較できる。
        var clustered = generator.generate(2_000, 4, 0.03, 2_000_000, new SplittableRandom(12));
        assertTrue(clustered.clustering() >= 0.03);
        for (int i = 0; i < degrees.length; i++) assertEquals(degrees[i], clustered.graph().degree(i));
    }

    @Test
    void vaccinationProtectsNodesWithoutTriggeringObserverImmunization() {
        Graph graph = new Graph(3); graph.addEdge(0, 1); graph.addEdge(1, 2);
        boolean[] protectedNodes = {false, true, false};
        SpirSimulator simulator = new SpirSimulator(GraphAnalysis.compact(graph));
        var result = simulator.simulateSirVaccination(protectedNodes, 100, 1, 3L);
        assertEquals(0, result.immunizedCount());
        assertEquals(0, result.activatedObserverCount());
        assertTrue(result.finalRecoveredCount() <= 1);
    }
}
