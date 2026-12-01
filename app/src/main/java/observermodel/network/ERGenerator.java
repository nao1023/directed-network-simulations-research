package observermodel.network;

import java.util.SplittableRandom;

/** G(N,p), p = desiredMeanDegree/(N-1) を生成する。 */
public final class ERGenerator implements NetworkGenerator {
    private final int n;
    private final double desiredMeanDegree;

    public ERGenerator(int n, double desiredMeanDegree) {
        if (n < 2) throw new IllegalArgumentException("n must be >= 2");
        if (desiredMeanDegree < 0 || desiredMeanDegree > n - 1) {
            throw new IllegalArgumentException("mean degree must be in [0,n-1]");
        }
        this.n = n;
        this.desiredMeanDegree = desiredMeanDegree;
    }

    @Override
    public Graph generate(SplittableRandom random) {
        Graph graph = new Graph(n);
        double p = desiredMeanDegree / (n - 1.0);
        if (p == 0.0) return graph;
        if (p == 1.0) {
            for (int u = 0; u < n; u++) {
                for (int v = u + 1; v < n; v++) graph.addEdge(u, v);
            }
            return graph;
        }

        /*
         * lower triangleの候補辺を一次元に並べ、Bernoulli(p)の成功間隔を
         * geometric distributionで飛び越す。各候補辺を個別試行するG(N,p)と
         * 確率分布は厳密に同じだが、計算量はO(N^2)でなく期待O(N+E)になる。
         * N=100,000、<k>=4のような疎グラフで特に重要である。
         */
        double logOneMinusP = Math.log1p(-p);
        int row = 1;
        long column = -1;
        while (row < n) {
            column += 1L + (long) Math.floor(Math.log1p(-random.nextDouble()) / logOneMinusP);
            while (column >= row && row < n) {
                column -= row;
                row++;
            }
            if (row < n) graph.addEdge(row, (int) column);
        }
        return graph;
    }
}
