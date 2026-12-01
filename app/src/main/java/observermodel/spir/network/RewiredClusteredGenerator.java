package observermodel.spir.network;

import java.util.SplittableRandom;

/**
 * degree-4 ring lattice (C=0.5)からdegree-preserving random edge swapを行い、
 * 指定Cまで三角形を減らす。次数4と単純性を厳密に保存する。
 */
public final class RewiredClusteredGenerator implements LargeNetworkGenerator {
    private final int n;
    private final double targetC;
    private final long maxAttempts;

    public RewiredClusteredGenerator(int n, double targetC, long maxAttempts) {
        if (n <= 5 || targetC < 0 || targetC > 0.5) throw new IllegalArgumentException();
        this.n = n; this.targetC = targetC; this.maxAttempts = maxAttempts;
    }

    @Override
    public CompactGraph generate(SplittableRandom random) {
        int[] permutation = new int[n];
        for (int i = 0; i < n; i++) permutation[i] = i;
        for (int i = n - 1; i > 0; i--) {
            int j = random.nextInt(i + 1);
            int temporary = permutation[i]; permutation[i] = permutation[j]; permutation[j] = temporary;
        }
        int edgeCount = 2 * n;
        int[] u = new int[edgeCount], v = new int[edgeCount];
        int[] adjacency = new int[4 * n];
        int[] degree = new int[n];
        int edge = 0;
        for (int position = 0; position < n; position++) {
            edge = addInitialEdge(u, v, adjacency, degree, edge,
                    permutation[position], permutation[(position + 1) % n]);
            edge = addInitialEdge(u, v, adjacency, degree, edge,
                    permutation[position], permutation[(position + 2) % n]);
        }

        long triangles = n; // degree-4 ring latticeはC=.5なので T=C*N*4*3/6=N
        long targetTriangles = Math.round(targetC * n * 4 * 3 / 6.0);
        long attempts = 0;
        while (triangles != targetTriangles && attempts++ < maxAttempts) {
            int e1 = random.nextInt(edgeCount);
            int e2 = random.nextInt(edgeCount - 1);
            if (e2 >= e1) e2++;
            int a = u[e1], b = v[e1], c = u[e2], d = v[e2];
            if (a == c || a == d || b == c || b == d) continue;
            if (random.nextBoolean()) { int temporary = c; c = d; d = temporary; }
            if (hasNeighbor(adjacency, a, d) || hasNeighbor(adjacency, c, b)) continue;
            int removed = commonNeighbors(adjacency, a, b) + commonNeighbors(adjacency, c, d);
            replaceNeighbor(adjacency, a, b, d); replaceNeighbor(adjacency, b, a, c);
            replaceNeighbor(adjacency, c, d, b); replaceNeighbor(adjacency, d, c, a);
            int added = commonNeighbors(adjacency, a, d) + commonNeighbors(adjacency, c, b);
            long candidate = triangles - removed + added;
            // targetへの距離が縮まるswapだけを採択する。
            if (Math.abs(candidate - targetTriangles) < Math.abs(triangles - targetTriangles)) {
                u[e1] = a; v[e1] = d; u[e2] = c; v[e2] = b;
                triangles = candidate;
            } else {
                replaceNeighbor(adjacency, a, d, b); replaceNeighbor(adjacency, b, c, a);
                replaceNeighbor(adjacency, c, b, d); replaceNeighbor(adjacency, d, a, c);
            }
        }
        CompactGraph graph = CompactGraph.fromEdges(n, u, v, edgeCount);
        graph.validateSimple();
        for (int node = 0; node < n; node++) {
            if (graph.degree(node) != 4) throw new IllegalStateException("degree sequence changed");
        }
        if (!graph.isConnected()) throw new IllegalStateException("rewiring disconnected CN");
        double actual = graph.clusteringCoefficient();
        if (Math.abs(actual - targetC) > 1e-5) {
            throw new IllegalStateException("target C not reached: " + actual);
        }
        return graph;
    }

    private static int addInitialEdge(int[] u, int[] v, int[] adjacency, int[] degree,
            int edge, int a, int b) {
        u[edge] = a; v[edge] = b;
        adjacency[4 * a + degree[a]++] = b;
        adjacency[4 * b + degree[b]++] = a;
        return edge + 1;
    }
    private static boolean hasNeighbor(int[] adjacency, int node, int target) {
        for (int slot = 4 * node; slot < 4 * node + 4; slot++) if (adjacency[slot] == target) return true;
        return false;
    }
    private static int commonNeighbors(int[] adjacency, int a, int b) {
        int count = 0;
        for (int sa = 4 * a; sa < 4 * a + 4; sa++) {
            if (hasNeighbor(adjacency, b, adjacency[sa])) count++;
        }
        return count;
    }
    private static void replaceNeighbor(int[] adjacency, int node, int oldNeighbor, int newNeighbor) {
        for (int slot = 4 * node; slot < 4 * node + 4; slot++) {
            if (adjacency[slot] == oldNeighbor) { adjacency[slot] = newNeighbor; return; }
        }
        throw new IllegalStateException("missing adjacency");
    }
}
