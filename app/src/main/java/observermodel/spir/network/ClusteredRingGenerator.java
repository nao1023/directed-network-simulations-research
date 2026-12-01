package observermodel.spir.network;

import java.util.SplittableRandom;

/**
 * 各nodeをring上の距離1・2のnodeへ結ぶ次数4のconnected lattice。
 * N>5では各nodeの近傍間に3辺あり、C_i=3/6=0.5となる。
 * node labelだけをseed付きで置換し、IDへの依存を除く。
 */
public final class ClusteredRingGenerator implements LargeNetworkGenerator {
    private final int n;

    public ClusteredRingGenerator(int n) {
        if (n <= 5) throw new IllegalArgumentException("n must be > 5");
        this.n = n;
    }

    @Override
    public CompactGraph generate(SplittableRandom random) {
        int[] permutation = new int[n];
        for (int i = 0; i < n; i++) permutation[i] = i;
        for (int i = n - 1; i > 0; i--) {
            int j = random.nextInt(i + 1);
            int temporary = permutation[i]; permutation[i] = permutation[j]; permutation[j] = temporary;
        }
        int[] sources = new int[2 * n];
        int[] targets = new int[2 * n];
        int edge = 0;
        for (int position = 0; position < n; position++) {
            sources[edge] = permutation[position];
            targets[edge++] = permutation[(position + 1) % n];
            sources[edge] = permutation[position];
            targets[edge++] = permutation[(position + 2) % n];
        }
        return CompactGraph.fromEdges(n, sources, targets, edge);
    }
}
