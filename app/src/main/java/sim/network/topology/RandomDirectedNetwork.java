package sim.network.topology;

import sim.network.DirectedGraph;

import java.util.HashSet;
import java.util.Random;
import java.util.Set;

/**
 * N 個のノードと 2N 本のランダムな有向リンクからなる単純グラフを生成する。
 */
public final class RandomDirectedNetwork {
    private RandomDirectedNetwork() {}

    /**
     * リンクを {@code links[0][e] = 始点}, {@code links[1][e] = 終点} の形式で返す。
     * 自己ループと同じ向きの重複リンクは生成しない。
     *
     * @param n ノード数（3以上）
     * @param seed 乱数シード
     * @return 大きさ {@code int[2][2 * n]} のリンク配列
     */
    public static int[][] generateLinks(int n, long seed) {
        if (n < 3) {
            throw new IllegalArgumentException("n must be at least 3");
        }
        if (n > Integer.MAX_VALUE / 2) {
            throw new IllegalArgumentException("2 * n must fit in an int");
        }

        int edgeCount = 2 * n;
        int[][] links = new int[2][edgeCount];
        Set<Long> used = new HashSet<>(edgeCount * 2);
        Random random = new Random(seed);

        int edge = 0;
        while (edge < edgeCount) {
            int source = random.nextInt(n);
            int target = random.nextInt(n);
            if (source == target) {
                continue;
            }

            long key = ((long) source << 32) | (target & 0xffffffffL);
            if (!used.add(key)) {
                continue;
            }

            links[0][edge] = source;
            links[1][edge] = target;
            edge++;
        }

        return links;
    }

    /** N ノード・2N リンクのネットワークを DirectedGraph として生成する。 */
    public static DirectedGraph generate(int n, long seed) {
        int[][] links = generateLinks(n, seed);
        boolean[] isUndirected = new boolean[links[0].length];
        return DirectedGraph.fromEdgeListWithUndirectedFlag(
                "RandomDirectedNetwork", n, links[0], links[1], isUndirected);
    }
}
