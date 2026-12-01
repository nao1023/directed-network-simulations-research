package observermodel.spir;

import java.util.SplittableRandom;
import java.util.Arrays;
import observermodel.spir.network.CompactGraph;

/** round(phi*N) observerを復元なし一様抽出する。 */
public final class ObserverSampler {
    private final int[] pool;

    public ObserverSampler(int n) { pool = new int[n]; }

    public boolean[] sample(double phi, SplittableRandom random) {
        int n = pool.length;
        int count = (int) Math.round(phi * n);
        for (int i = 0; i < n; i++) pool[i] = i;
        for (int i = 0; i < count; i++) {
            int j = i + random.nextInt(n - i);
            int temporary = pool[i]; pool[i] = pool[j]; pool[j] = temporary;
        }
        boolean[] observers = new boolean[n];
        for (int i = 0; i < count; i++) observers[pool[i]] = true;
        return observers;
    }

    /**
     * 次数の高い順にobserverを置く。次数が同じnodeは先にshuffleしてから
     * stable sortするため、node IDではなく指定乱数seedで公平にtie breakする。
     */
    public boolean[] sampleHighDegree(CompactGraph graph, double phi, SplittableRandom random) {
        if (graph.size() != pool.length) throw new IllegalArgumentException("graph size mismatch");
        int n = pool.length, count = (int) Math.round(phi * n);
        for (int i = 0; i < n; i++) pool[i] = i;
        for (int i = n - 1; i > 0; i--) {
            int j = random.nextInt(i + 1);
            int temporary = pool[i]; pool[i] = pool[j]; pool[j] = temporary;
        }
        Integer[] order = new Integer[n];
        for (int i = 0; i < n; i++) order[i] = pool[i];
        Arrays.sort(order, (a, b) -> Integer.compare(graph.degree(b), graph.degree(a)));
        boolean[] observers = new boolean[n];
        for (int i = 0; i < count; i++) observers[order[i]] = true;
        return observers;
    }

    /**
     * Acquaintance配置：一様に選んだnodeの隣人をobserver候補にする。
     * 辺を経由して選ぶため高次数nodeが選ばれやすいが、全nodeの次数順位は不要。
     */
    public boolean[] sampleAcquaintance(CompactGraph graph, double phi, SplittableRandom random) {
        if (graph.size() != pool.length) throw new IllegalArgumentException("graph size mismatch");
        int n = pool.length, count = (int) Math.round(phi * n), selected = 0;
        boolean[] observers = new boolean[n];
        long attempts = 0, maxAttempts = Math.max(10_000L, 100L * n);
        while (selected < count && attempts++ < maxAttempts) {
            int ego = random.nextInt(n);
            int degree = graph.degree(ego);
            if (degree == 0) continue;
            int candidate = graph.neighborAtArc(graph.arcStart(ego) + random.nextInt(degree));
            if (!observers[candidate]) { observers[candidate] = true; selected++; }
        }
        // 極端に多数を選ぶ場合の重複停滞に備え、残りは一様に補う。
        if (selected < count) {
            for (int i = 0; i < n; i++) pool[i] = i;
            for (int i = n - 1; i > 0; i--) {
                int j = random.nextInt(i + 1);
                int temporary = pool[i]; pool[i] = pool[j]; pool[j] = temporary;
            }
            for (int node : pool) {
                if (selected == count) break;
                if (!observers[node]) { observers[node] = true; selected++; }
            }
        }
        return observers;
    }

    /**
     * 各接触を確率observationProbabilityで観測した推定次数に基づく配置。
     * 接触調査の欠測を単純化したモデルで、1なら完全なhigh-degree配置になる。
     */
    public boolean[] sampleNoisyHighDegree(CompactGraph graph, double phi,
            double observationProbability, SplittableRandom random) {
        if (graph.size() != pool.length || observationProbability < 0 || observationProbability > 1) {
            throw new IllegalArgumentException();
        }
        int n = pool.length, count = (int) Math.round(phi * n);
        int[] observedDegree = new int[n];
        for (int node = 0; node < n; node++) {
            for (int edge = 0; edge < graph.degree(node); edge++) {
                if (random.nextDouble() < observationProbability) observedDegree[node]++;
            }
            pool[node] = node;
        }
        for (int i = n - 1; i > 0; i--) {
            int j = random.nextInt(i + 1);
            int temporary = pool[i]; pool[i] = pool[j]; pool[j] = temporary;
        }
        Integer[] order = new Integer[n];
        for (int i = 0; i < n; i++) order[i] = pool[i];
        Arrays.sort(order, (a, b) -> Integer.compare(observedDegree[b], observedDegree[a]));
        boolean[] observers = new boolean[n];
        for (int i = 0; i < count; i++) observers[order[i]] = true;
        return observers;
    }
}
