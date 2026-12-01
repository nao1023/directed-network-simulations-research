package sim.simulation;

import org.junit.jupiter.api.Test;
import sim.network.DirectedGraph;

import static org.junit.jupiter.api.Assertions.assertEquals;

class SIRQSimulatorTest {
    @Test
    void s2AndItsNeighborAreImmediatelyQuarantined() {
        // 0 -- 1、2 は孤立。監視者は 1。
        DirectedGraph graph = DirectedGraph.fromEdgeListWithUndirectedFlag(
                "test", 3, new int[] {0}, new int[] {1}, new boolean[] {true});
        boolean[] isS2 = {false, true, false};

        SIRQResult neighborResult = new SIRQSimulator(graph, 1, 1, 0, 10, isS2, 1)
                .run(new int[] {0});
        assertEquals(0, neighborResult.infected.get(0));
        assertEquals(1, neighborResult.quarantined.get(0));

        SIRQResult selfResult = new SIRQSimulator(graph, 1, 1, 0, 10, isS2, 1)
                .run(new int[] {1});
        assertEquals(0, selfResult.infected.get(0));
        assertEquals(1, selfResult.quarantined.get(0));

        SIRQResult ordinaryResult = new SIRQSimulator(graph, 1, 1, 0, 10, isS2, 1)
                .run(new int[] {2});
        assertEquals(1, ordinaryResult.infected.get(0));
        assertEquals(0, ordinaryResult.quarantined.get(0));
    }
}
