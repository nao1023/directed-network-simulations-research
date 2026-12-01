package observermodel.spir.network;

import java.util.SplittableRandom;

/** m=2を含むBA preferential attachment。degree urnをprimitive int配列で保持する。 */
public final class LargeBAGenerator implements LargeNetworkGenerator {
    private final int n;
    private final int m;

    public LargeBAGenerator(int n, int m) { this.n = n; this.m = m; }

    @Override
    public CompactGraph generate(SplittableRandom random) {
        if (m < 1 || n <= m) throw new IllegalArgumentException("require 1<=m<n");
        int initial = m + 1;
        int finalEdges = initial * (initial - 1) / 2 + m * (n - initial);
        int[] sources = new int[finalEdges];
        int[] targets = new int[finalEdges];
        int[] urn = new int[2 * finalEdges];
        int edgeCount = 0, urnSize = 0;
        for (int u = 0; u < initial; u++) {
            for (int v = u + 1; v < initial; v++) {
                sources[edgeCount] = u; targets[edgeCount++] = v;
                urn[urnSize++] = u; urn[urnSize++] = v;
            }
        }
        int[] selected = new int[m];
        for (int node = initial; node < n; node++) {
            int selectedCount = 0;
            while (selectedCount < m) {
                int candidate = urn[random.nextInt(urnSize)];
                boolean duplicate = false;
                for (int i = 0; i < selectedCount; i++) if (selected[i] == candidate) duplicate = true;
                if (!duplicate) selected[selectedCount++] = candidate;
            }
            for (int target : selected) {
                sources[edgeCount] = node; targets[edgeCount++] = target;
                urn[urnSize++] = node; urn[urnSize++] = target;
            }
        }
        return CompactGraph.fromEdges(n, sources, targets, edgeCount);
    }
}
