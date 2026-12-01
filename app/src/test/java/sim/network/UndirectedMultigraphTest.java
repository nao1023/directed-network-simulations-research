package sim.network;

import org.junit.jupiter.api.Test;
import sim.network.topology.undirected.CM;

import static org.junit.jupiter.api.Assertions.*;

class UndirectedMultigraphTest {
    @Test
    void selfLoopOccupiesTwoSlotsWithoutLeavingDefaultNeighbor() {
        var graph = DirectedGraph.fromEdgeListWithUndirectedFlag("loops", 3,
                new int[]{2, 2, 1}, new int[]{2, 1, 2}, new boolean[]{true, true, true});
        assertEquals(6, graph.m);
        assertEquals(0, count(graph, 2, 0));
        assertEquals(2, count(graph, 2, 2));
        assertEquals(2, count(graph, 2, 1));
        assertEquals(2, count(graph, 1, 2));
        for (int arc = 0; arc < graph.m; arc++) {
            assertTrue(graph.isOutUndirected(arc));
        }
        graph.validate();
    }

    @Test
    void cmPreservesEveryStubEvenWhenAllEdgesAreLoops() {
        var graph = CM.generateFromDegreeSequence("one", new int[]{0}, new int[]{0}, new int[]{6}, 17);
        assertEquals(6, graph.m);
        assertEquals(6, count(graph, 0, 0));
        for (int arc = 0; arc < graph.m; arc++) {
            assertTrue(graph.isOutUndirected(arc));
        }
    }

    @Test
    void cmPreservesSpecifiedDegreesWithLoopsAndParallelEdges() {
        int[] degrees = {0, 2, 8, 14};
        for (long seed = 0; seed < 100; seed++) {
            var graph = CM.generateFromDegreeSequence("mixed", new int[4], new int[4], degrees, seed);
            assertEquals(24, graph.m);
            for (int node = 0; node < degrees.length; node++) {
                var range = graph.outNeighborRange(node);
                assertEquals(degrees[node], range.end - range.start);
                for (int arc = range.start; arc < range.end; arc++) {
                    assertTrue(graph.isOutUndirected(arc));
                    int target = graph.getOutNeighbor(arc);
                    assertEquals(count(graph, node, target), count(graph, target, node));
                }
            }
            graph.validate();
        }
    }

    private int count(DirectedGraph graph, int source, int target) {
        var range = graph.outNeighborRange(source);
        int count = 0;
        for (int arc = range.start; arc < range.end; arc++) {
            if (graph.getOutNeighbor(arc) == target) count++;
        }
        return count;
    }
}
