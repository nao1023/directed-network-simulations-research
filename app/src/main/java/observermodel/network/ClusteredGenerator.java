package observermodel.network;

import java.util.ArrayList;
import java.util.List;
import java.util.SplittableRandom;

/** degree-preserving edge swapでregular graphのクラスタリングを増加させる。 */
public final class ClusteredGenerator implements NetworkGenerator {
    private final int n;
    private final int degree;
    private final double targetClustering;
    private final long maxAttempts;

    public ClusteredGenerator(int n, int degree, double targetClustering, long maxAttempts) {
        if (targetClustering < 0 || targetClustering > 1) {
            throw new IllegalArgumentException("targetClustering must be in [0,1]");
        }
        this.n = n;
        this.degree = degree;
        this.targetClustering = targetClustering;
        this.maxAttempts = maxAttempts;
    }

    @Override
    public Graph generate(SplittableRandom random) {
        Graph graph = new RandomRegularGenerator(n, degree).generate(random.split());
        List<Edge> edges = new ArrayList<>(graph.edges());
        double clustering = graph.clusteringCoefficient();

        for (long attempt = 0; attempt < maxAttempts && clustering < targetClustering; attempt++) {
            int firstIndex = random.nextInt(edges.size());
            int secondIndex = random.nextInt(edges.size() - 1);
            if (secondIndex >= firstIndex) secondIndex++;
            Edge first = edges.get(firstIndex);
            Edge second = edges.get(secondIndex);
            int a = first.u(), b = first.v(), c = second.u(), d = second.v();

            // 4頂点が異なる場合だけswapする。これで自己ループと次数の二重操作を避ける。
            if (a == c || a == d || b == c || b == d) continue;
            // 2通りを等確率で試し、特定の端点順序に依存する偏りを避ける。
            int newA = a;
            int newB = random.nextBoolean() ? d : c;
            int newC = newB == d ? c : d;
            int newD = b;
            if (newA == newB || newC == newD
                    || graph.hasEdge(newA, newB) || graph.hasEdge(newC, newD)) continue;

            int removedTriangles = NetworkMetrics.commonNeighborCount(graph, a, b)
                    + NetworkMetrics.commonNeighborCount(graph, c, d);
            graph.removeEdge(a, b); graph.removeEdge(c, d);
            graph.addEdge(newA, newB); graph.addEdge(newC, newD);
            int addedTriangles = NetworkMetrics.commonNeighborCount(graph, newA, newB)
                    + NetworkMetrics.commonNeighborCount(graph, newC, newD);

            if (addedTriangles > removedTriangles && isConnected(graph)) {
                edges.set(firstIndex, new Edge(newA, newB));
                edges.set(secondIndex, new Edge(newC, newD));
                // regular kでは C=6T/[N*k*(k-1)]。全体再走査なしで厳密に更新できる。
                clustering += 6.0 * (addedTriangles - removedTriangles)
                        / (n * degree * (degree - 1.0));
            } else {
                graph.removeEdge(newA, newB); graph.removeEdge(newC, newD);
                graph.addEdge(a, b); graph.addEdge(c, d);
            }
        }

        NetworkMetrics.validateRegular(graph, degree);
        double measured = graph.clusteringCoefficient();
        if (measured + 1e-12 < targetClustering) {
            System.err.printf("WARNING: target clustering %.6f was not reached; actual=%.6f, maxAttempts=%d%n",
                    targetClustering, measured, maxAttempts);
        }
        return graph;
    }

    /** 高C化でgraphをclique群へ分断すると流行規模を人工的に下げるため、swapごとに検証する。 */
    private static boolean isConnected(Graph graph) {
        boolean[] visited = new boolean[graph.size()];
        int[] queue = new int[graph.size()];
        int head = 0, tail = 0; visited[0] = true; queue[tail++] = 0;
        while (head < tail) {
            int node = queue[head++];
            for (int neighbor : graph.neighbors(node)) {
                if (!visited[neighbor]) { visited[neighbor] = true; queue[tail++] = neighbor; }
            }
        }
        return tail == graph.size();
    }
}
