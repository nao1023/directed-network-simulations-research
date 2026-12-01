package sim;

import sim.network.topology.RandomDirectedNetwork;

/** N ノード・2N 本のランダム有向リンクを生成して表示する実行クラス。 */
public final class RandomDirectedNetworkApp {
    private static final int DEFAULT_NODE_COUNT = 10;
    private static final long DEFAULT_SEED = 42L;

    private RandomDirectedNetworkApp() {}

    public static void main(String[] args) {
        int n = args.length >= 1 ? parseNodeCount(args[0]) : DEFAULT_NODE_COUNT;
        long seed = args.length >= 2 ? parseSeed(args[1]) : DEFAULT_SEED;

        int[][] links = RandomDirectedNetwork.generateLinks(n, seed);

        System.out.printf("nodes=%d, links=%d, seed=%d%n", n, links[0].length, seed);
        System.out.println("source,target");
        for (int edge = 0; edge < links[0].length; edge++) {
            System.out.printf("%d,%d%n", links[0][edge], links[1][edge]);
        }
    }

    private static int parseNodeCount(String value) {
        try {
            int n = Integer.parseInt(value);
            if (n < 3) {
                throw new IllegalArgumentException("N must be at least 3");
            }
            return n;
        } catch (NumberFormatException e) {
            throw new IllegalArgumentException("N must be an integer: " + value, e);
        }
    }

    private static long parseSeed(String value) {
        try {
            return Long.parseLong(value);
        } catch (NumberFormatException e) {
            throw new IllegalArgumentException("seed must be an integer: " + value, e);
        }
    }
}
