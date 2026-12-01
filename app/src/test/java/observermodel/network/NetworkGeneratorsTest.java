package observermodel.network;

import org.junit.jupiter.api.Test;

import java.util.SplittableRandom;

import static org.junit.jupiter.api.Assertions.*;

class NetworkGeneratorsTest {
    @Test
    void graphRejectsSelfLoopsAndDuplicateEdges() {
        Graph graph = new Graph(3);
        assertThrows(IllegalArgumentException.class, () -> graph.addEdge(0, 0));
        assertTrue(graph.addEdge(0, 1));
        assertFalse(graph.addEdge(1, 0));
        assertEquals(1, graph.numberOfEdges());
    }

    @Test
    void erMeanDegreeIsCloseToRequestedValue() {
        Graph graph = new ERGenerator(4_000, 4.0).generate(new SplittableRandom(1));
        assertEquals(4.0, graph.meanDegree(), 0.20);
        NetworkMetrics.validateSimple(graph);
    }

    @Test
    void baIsSimple() {
        Graph graph = new BAGenerator(2_000, 2).generate(new SplittableRandom(2));
        NetworkMetrics.validateSimple(graph);
        assertEquals(2L * 3 / 2 + 2L * (2_000 - 3), graph.numberOfEdges());
    }

    @Test
    void randomRegularHasExactDegree() {
        Graph graph = new RandomRegularGenerator(1_000, 4).generate(new SplittableRandom(3));
        NetworkMetrics.validateSimple(graph);
        NetworkMetrics.validateRegular(graph, 4);
    }

    @Test
    void clusteringRewiringPreservesDegreeAndRaisesClustering() {
        Graph graph = new ClusteredGenerator(300, 4, 0.10, 2_000_000)
                .generate(new SplittableRandom(4));
        NetworkMetrics.validateSimple(graph);
        NetworkMetrics.validateRegular(graph, 4);
        assertTrue(graph.clusteringCoefficient() >= 0.10 - 1e-12);
    }
}
