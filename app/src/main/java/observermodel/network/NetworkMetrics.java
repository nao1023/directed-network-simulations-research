package observermodel.network;

/** ネットワーク構造の統計量。 */
public final class NetworkMetrics {
    private NetworkMetrics() {}

    /**
     * 論文と同じく、局所クラスタリング係数 2T_i/[k_i(k_i-1)] の全ノード平均。
     * degree < 2 のノードの局所係数は 0 とする。
     */
    public static double clusteringCoefficient(Graph graph) {
        double sum = 0.0;
        for (int node = 0; node < graph.size(); node++) {
            int degree = graph.degree(node);
            if (degree < 2) continue;
            int linkedNeighborPairs = 0;
            Integer[] neighbors = graph.neighbors(node).toArray(Integer[]::new);
            for (int i = 0; i < neighbors.length; i++) {
                for (int j = i + 1; j < neighbors.length; j++) {
                    if (graph.hasEdge(neighbors[i], neighbors[j])) linkedNeighborPairs++;
                }
            }
            sum += 2.0 * linkedNeighborPairs / (degree * (degree - 1.0));
        }
        return sum / graph.size();
    }

    public static int commonNeighborCount(Graph graph, int u, int v) {
        int count = 0;
        boolean useU = graph.degree(u) <= graph.degree(v);
        var smaller = useU ? graph.neighbors(u) : graph.neighbors(v);
        int other = useU ? v : u;
        for (int node : smaller) if (graph.hasEdge(other, node)) count++;
        return count;
    }

    public static int minDegree(Graph graph) {
        int min = Integer.MAX_VALUE;
        for (int i = 0; i < graph.size(); i++) min = Math.min(min, graph.degree(i));
        return min;
    }

    public static int maxDegree(Graph graph) {
        int max = Integer.MIN_VALUE;
        for (int i = 0; i < graph.size(); i++) max = Math.max(max, graph.degree(i));
        return max;
    }

    public static void validateSimple(Graph graph) {
        long degreeSum = 0;
        for (int u = 0; u < graph.size(); u++) {
            if (graph.hasEdge(u, u)) throw new IllegalStateException("self-loop at " + u);
            degreeSum += graph.degree(u);
            for (int v : graph.neighbors(u)) {
                if (!graph.hasEdge(v, u)) throw new IllegalStateException("asymmetric edge");
            }
        }
        if (degreeSum != 2L * graph.numberOfEdges()) {
            throw new IllegalStateException("degree sum does not equal 2E");
        }
    }

    public static void validateRegular(Graph graph, int degree) {
        for (int node = 0; node < graph.size(); node++) {
            if (graph.degree(node) != degree) {
                throw new IllegalStateException("node " + node + " has degree " + graph.degree(node)
                        + ", expected " + degree);
            }
        }
    }
}
