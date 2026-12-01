package observermodel.spir.experiment;

/** Welford法で全runを保存せず平均・不偏標準偏差を計算する。 */
final class OnlineStatistics {
    private long count;
    private double mean;
    private double m2;

    void add(double value) {
        count++;
        double delta = value - mean;
        mean += delta / count;
        m2 += delta * (value - mean);
    }
    long count() { return count; }
    double mean() { return mean; }
    double sd() { return count > 1 ? Math.sqrt(m2 / (count - 1)) : 0; }
    double ciHalfWidth() { return 1.96 * sd() / Math.sqrt(count); }
}
