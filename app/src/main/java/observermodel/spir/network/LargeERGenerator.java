package observermodel.spir.network;

import java.util.SplittableRandom;

/** geometric skippingによる厳密なG(N,p), p=<k>/(N-1)。 */
public final class LargeERGenerator implements LargeNetworkGenerator {
    private final int n;
    private final double meanDegree;

    public LargeERGenerator(int n, double meanDegree) {
        this.n = n; this.meanDegree = meanDegree;
    }

    @Override
    public CompactGraph generate(SplittableRandom random) {
        double p = meanDegree / (n - 1.0);
        EdgeBuffer edges = new EdgeBuffer((int) Math.ceil(n * meanDegree / 2.0 * 1.05));
        if (p <= 0) return edges.build(n);
        double logOneMinusP = Math.log1p(-p);
        int row = 1;
        long column = -1;
        while (row < n) {
            column += 1L + (long) Math.floor(Math.log1p(-random.nextDouble()) / logOneMinusP);
            while (column >= row && row < n) { column -= row; row++; }
            if (row < n) edges.add(row, (int) column);
        }
        return edges.build(n);
    }
}
