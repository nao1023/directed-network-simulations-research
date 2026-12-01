package observermodel.network;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Set;
import java.util.TreeSet;

/** 自己ループと多重辺を許さない、無向単純グラフの隣接リスト実装。 */
public final class Graph {
    private final List<Set<Integer>> adjacency;
    private int edgeCount;

    public Graph(int numberOfNodes) {
        if (numberOfNodes <= 0) throw new IllegalArgumentException("numberOfNodes must be positive");
        adjacency = new ArrayList<>(numberOfNodes);
        for (int i = 0; i < numberOfNodes; i++) adjacency.add(new TreeSet<>());
    }

    /** 辺が新規に追加された場合だけ true。自己ループは例外とする。 */
    public boolean addEdge(int u, int v) {
        validateNode(u); validateNode(v);
        if (u == v) throw new IllegalArgumentException("self-loop is forbidden: " + u);
        if (!adjacency.get(u).add(v)) return false;
        adjacency.get(v).add(u);
        edgeCount++;
        return true;
    }

    public boolean removeEdge(int u, int v) {
        validateNode(u); validateNode(v);
        if (!adjacency.get(u).remove(v)) return false;
        adjacency.get(v).remove(u);
        edgeCount--;
        return true;
    }

    public boolean hasEdge(int u, int v) {
        validateNode(u); validateNode(v);
        return adjacency.get(u).contains(v);
    }

    /** 呼出側がグラフを破壊しないよう変更不能viewを返す。 */
    public Set<Integer> neighbors(int node) {
        validateNode(node);
        return Collections.unmodifiableSet(adjacency.get(node));
    }

    public int degree(int node) {
        validateNode(node);
        return adjacency.get(node).size();
    }

    public int size() { return adjacency.size(); }
    public int numberOfEdges() { return edgeCount; }
    public double meanDegree() { return 2.0 * edgeCount / size(); }
    public double clusteringCoefficient() { return NetworkMetrics.clusteringCoefficient(this); }

    /** 各無向辺を一度だけ列挙する。 */
    public List<Edge> edges() {
        List<Edge> result = new ArrayList<>(edgeCount);
        for (int u = 0; u < size(); u++) {
            for (int v : adjacency.get(u)) if (u < v) result.add(new Edge(u, v));
        }
        return result;
    }

    private void validateNode(int node) {
        if (node < 0 || node >= size()) throw new IndexOutOfBoundsException("node=" + node);
    }
}
