package observermodel.network;

import java.util.ArrayList;
import java.util.LinkedHashSet;
import java.util.Set;
import java.util.SplittableRandom;

/** degree-proportional preferential attachment によるBAグラフ。 */
public final class BAGenerator implements NetworkGenerator {
    private final int n;
    private final int m;

    public BAGenerator(int n, int m) {
        if (m < 1 || n <= m) throw new IllegalArgumentException("require 1 <= m < n");
        this.n = n;
        this.m = m;
    }

    @Override
    public Graph generate(SplittableRandom random) {
        Graph graph = new Graph(n);
        int initialSize = m + 1;
        ArrayList<Integer> degreeUrn = new ArrayList<>();

        // m+1 の完全グラフから始め、全初期ノードの次数を正にする。
        for (int u = 0; u < initialSize; u++) {
            for (int v = u + 1; v < initialSize; v++) graph.addEdge(u, v);
        }
        for (int u = 0; u < initialSize; u++) {
            for (int copy = 0; copy < graph.degree(u); copy++) degreeUrn.add(u);
        }

        for (int newNode = initialSize; newNode < n; newNode++) {
            Set<Integer> targets = new LinkedHashSet<>();
            // urn中の出現数が現在次数なので、選択確率は厳密に次数比例。
            while (targets.size() < m) {
                targets.add(degreeUrn.get(random.nextInt(degreeUrn.size())));
            }
            for (int target : targets) {
                graph.addEdge(newNode, target);
                degreeUrn.add(target);  // target の次数が1増加
                degreeUrn.add(newNode); // newNode の各新規辺による次数
            }
        }
        return graph;
    }
}
