package observermodel.network;

import java.util.SplittableRandom;

/** configuration modelをsimple graphになるまで再試行するrandom regular生成器。 */
public final class RandomRegularGenerator implements NetworkGenerator {
    private final int n;
    private final int degree;
    private final int maxRestarts;

    public RandomRegularGenerator(int n, int degree) {
        this(n, degree, 10_000);
    }

    public RandomRegularGenerator(int n, int degree, int maxRestarts) {
        if (n <= degree || degree < 0 || ((long) n * degree) % 2 != 0) {
            throw new IllegalArgumentException("require 0 <= degree < n and n*degree even");
        }
        this.n = n;
        this.degree = degree;
        this.maxRestarts = maxRestarts;
    }

    @Override
    public Graph generate(SplittableRandom random) {
        int[] stubs = new int[n * degree];
        for (int i = 0, p = 0; i < n; i++) {
            for (int j = 0; j < degree; j++) stubs[p++] = i;
        }

        // configuration modelをsimpleであることに条件付ける。失敗時に部分修正せず
        // 全stubを再shuffleすることで、恣意的な辺選択バイアスを入れない。
        for (int attempt = 0; attempt < maxRestarts; attempt++) {
            shuffle(stubs, random);
            Graph graph = new Graph(n);
            boolean valid = true;
            for (int i = 0; i < stubs.length; i += 2) {
                int u = stubs[i];
                int v = stubs[i + 1];
                if (u == v || graph.hasEdge(u, v)) {
                    valid = false;
                    break;
                }
                graph.addEdge(u, v);
            }
            if (valid) {
                NetworkMetrics.validateRegular(graph, degree);
                return graph;
            }
        }
        throw new IllegalStateException("failed to generate a simple random regular graph after "
                + maxRestarts + " restarts");
    }

    private static void shuffle(int[] values, SplittableRandom random) {
        for (int i = values.length - 1; i > 0; i--) {
            int j = random.nextInt(i + 1);
            int temporary = values[i]; values[i] = values[j]; values[j] = temporary;
        }
    }
}
