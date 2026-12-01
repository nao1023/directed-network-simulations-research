package observermodel.replication;

import observermodel.network.Edge;
import observermodel.network.Graph;
import observermodel.spir.network.CompactGraph;

import java.util.ArrayDeque;

/** 論文再現で共有するgraph変換と連結成分測定。 */
public final class GraphAnalysis {
    private GraphAnalysis() {}

    public static CompactGraph compact(Graph graph) {
        var edges = graph.edges();
        int[] u = new int[edges.size()], v = new int[edges.size()];
        for (int i = 0; i < edges.size(); i++) {
            Edge edge = edges.get(i); u[i] = edge.u(); v[i] = edge.v();
        }
        return CompactGraph.fromEdges(graph.size(), u, v, edges.size());
    }

    public static int largestConnectedComponent(Graph graph) {
        int n = graph.size(), largest = 0;
        boolean[] seen = new boolean[n];
        ArrayDeque<Integer> queue = new ArrayDeque<>();
        for (int root = 0; root < n; root++) {
            if (seen[root]) continue;
            int size = 0; seen[root] = true; queue.add(root);
            while (!queue.isEmpty()) {
                int node = queue.removeFirst(); size++;
                for (int neighbor : graph.neighbors(node)) {
                    if (!seen[neighbor]) { seen[neighbor] = true; queue.addLast(neighbor); }
                }
            }
            largest = Math.max(largest, size);
        }
        return largest;
    }
}
