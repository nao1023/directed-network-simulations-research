package observermodel.observer;

import observermodel.network.Graph;
import java.util.SplittableRandom;

/** round(phi*N) 個を復元抽出なしで一様ランダムに選ぶ。 */
public final class RandomObserverPlacement implements ObserverPlacementStrategy {
    @Override
    public boolean[] place(Graph graph, double fraction, SplittableRandom random) {
        if (fraction < 0 || fraction > 1) throw new IllegalArgumentException("phi must be in [0,1]");
        int n = graph.size();
        int numberOfObservers = (int) Math.round(fraction * n);
        int[] nodes = new int[n];
        for (int i = 0; i < n; i++) nodes[i] = i;
        // partial Fisher-Yates: 先頭の必要数だけを選べば重複なしの一様部分集合になる。
        for (int i = 0; i < numberOfObservers; i++) {
            int j = i + random.nextInt(n - i);
            int temporary = nodes[i]; nodes[i] = nodes[j]; nodes[j] = temporary;
        }
        boolean[] observers = new boolean[n];
        for (int i = 0; i < numberOfObservers; i++) observers[nodes[i]] = true;
        return observers;
    }

    @Override
    public String name() { return "random"; }
}
