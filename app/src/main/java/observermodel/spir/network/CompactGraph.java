package observermodel.spir.network;

import java.util.Arrays;

/**
 * 100万node向けの無向単純グラフ。CSR配列だけを保持し、node/edge objectを作らない。
 * 各arcには逆向きarcのindexも保存し、状態遷移時のSI/SP辺更新をO(degree)で行える。
 */
public final class CompactGraph {
    private final int n;
    private final int edgeCount;
    private final int[] offsets;
    private final int[] neighbors;
    private final int[] reverseArc;

    private CompactGraph(int n, int edgeCount, int[] offsets, int[] neighbors, int[] reverseArc) {
        this.n = n;
        this.edgeCount = edgeCount;
        this.offsets = offsets;
        this.neighbors = neighbors;
        this.reverseArc = reverseArc;
    }

    public static CompactGraph fromEdges(int n, int[] sources, int[] targets, int edgeCount) {
        if (n <= 0 || edgeCount < 0 || edgeCount > sources.length || edgeCount > targets.length) {
            throw new IllegalArgumentException("invalid graph size");
        }
        int[] degree = new int[n];
        for (int edge = 0; edge < edgeCount; edge++) {
            int u = sources[edge], v = targets[edge];
            if (u < 0 || u >= n || v < 0 || v >= n || u == v) {
                throw new IllegalArgumentException("invalid edge " + u + "--" + v);
            }
            degree[u]++; degree[v]++;
        }
        int[] offsets = new int[n + 1];
        for (int node = 0; node < n; node++) offsets[node + 1] = offsets[node] + degree[node];
        int[] cursor = Arrays.copyOf(offsets, n);
        int[] neighbors = new int[2 * edgeCount];
        int[] reverse = new int[2 * edgeCount];
        for (int edge = 0; edge < edgeCount; edge++) {
            int u = sources[edge], v = targets[edge];
            int uv = cursor[u]++, vu = cursor[v]++;
            neighbors[uv] = v; neighbors[vu] = u;
            reverse[uv] = vu; reverse[vu] = uv;
        }
        return new CompactGraph(n, edgeCount, offsets, neighbors, reverse);
    }

    public int size() { return n; }
    public int numberOfEdges() { return edgeCount; }
    public int numberOfArcs() { return neighbors.length; }
    public int arcStart(int node) { return offsets[node]; }
    public int arcEnd(int node) { return offsets[node + 1]; }
    public int neighborAtArc(int arc) { return neighbors[arc]; }
    public int reverseArc(int arc) { return reverseArc[arc]; }
    public int degree(int node) { return offsets[node + 1] - offsets[node]; }
    public double meanDegree() { return 2.0 * edgeCount / n; }

    /** degreeが小さい疎グラフを想定した線形探索。 */
    public boolean hasEdge(int u, int v) {
        for (int arc = offsets[u]; arc < offsets[u + 1]; arc++) {
            if (neighbors[arc] == v) return true;
        }
        return false;
    }

    /** 平均局所クラスタリング係数。 */
    public double clusteringCoefficient() {
        double total = 0.0;
        for (int node = 0; node < n; node++) {
            int start = offsets[node], end = offsets[node + 1], degree = end - start;
            if (degree < 2) continue;
            int linkedPairs = 0;
            for (int first = start; first < end; first++) {
                for (int second = first + 1; second < end; second++) {
                    if (hasEdge(neighbors[first], neighbors[second])) linkedPairs++;
                }
            }
            total += 2.0 * linkedPairs / (degree * (degree - 1.0));
        }
        return total / n;
    }

    public void validateSimple() {
        long degreeSum = 0;
        for (int node = 0; node < n; node++) {
            degreeSum += degree(node);
            for (int first = offsets[node]; first < offsets[node + 1]; first++) {
                int neighbor = neighbors[first];
                if (neighbor == node) throw new IllegalStateException("self-loop");
                if (neighbors[reverseArc[first]] != node) throw new IllegalStateException("bad reverse arc");
                for (int second = first + 1; second < offsets[node + 1]; second++) {
                    if (neighbors[second] == neighbor) throw new IllegalStateException("duplicate edge");
                }
            }
        }
        if (degreeSum != 2L * edgeCount) throw new IllegalStateException("degree sum mismatch");
    }

    public boolean isConnected() {
        boolean[] visited = new boolean[n];
        int[] queue = new int[n];
        int head = 0, tail = 0;
        visited[0] = true; queue[tail++] = 0;
        while (head < tail) {
            int node = queue[head++];
            for (int arc = offsets[node]; arc < offsets[node + 1]; arc++) {
                int neighbor = neighbors[arc];
                if (!visited[neighbor]) { visited[neighbor] = true; queue[tail++] = neighbor; }
            }
        }
        return tail == n;
    }
}
