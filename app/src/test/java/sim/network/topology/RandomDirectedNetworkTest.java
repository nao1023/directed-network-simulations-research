package sim.network.topology;

import org.junit.jupiter.api.Test;
import sim.network.DirectedGraph;

import java.util.HashSet;
import java.util.Set;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

class RandomDirectedNetworkTest {
    @Test
    void generatesExactlyTwoNValidUniqueLinks() {
        int n = 100;
        int[][] links = RandomDirectedNetwork.generateLinks(n, 42L);

        assertEquals(2, links.length);
        assertEquals(2 * n, links[0].length);
        assertEquals(2 * n, links[1].length);

        Set<Long> edges = new HashSet<>();
        for (int e = 0; e < 2 * n; e++) {
            int source = links[0][e];
            int target = links[1][e];
            assertTrue(source >= 0 && source < n);
            assertTrue(target >= 0 && target < n);
            assertNotEquals(source, target);
            assertTrue(edges.add(((long) source << 32) | (target & 0xffffffffL)));
        }
    }

    @Test
    void sameSeedProducesSameLinks() {
        int[][] first = RandomDirectedNetwork.generateLinks(20, 7L);
        int[][] second = RandomDirectedNetwork.generateLinks(20, 7L);

        assertArrayEquals(first[0], second[0]);
        assertArrayEquals(first[1], second[1]);
    }

    @Test
    void buildsDirectedGraph() {
        DirectedGraph graph = RandomDirectedNetwork.generate(50, 42L);

        assertEquals(50, graph.n);
        assertEquals(100, graph.m);
    }

    @Test
    void rejectsTooFewNodes() {
        assertThrows(IllegalArgumentException.class,
                () -> RandomDirectedNetwork.generateLinks(2, 42L));
    }
}
