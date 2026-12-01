package observermodel.spir.network;

import java.util.Arrays;

final class EdgeBuffer {
    private int[] sources;
    private int[] targets;
    private int size;

    EdgeBuffer(int initialCapacity) {
        sources = new int[Math.max(1, initialCapacity)];
        targets = new int[sources.length];
    }

    void add(int source, int target) {
        if (size == sources.length) {
            int newLength = Math.multiplyExact(sources.length, 2);
            sources = Arrays.copyOf(sources, newLength);
            targets = Arrays.copyOf(targets, newLength);
        }
        sources[size] = source; targets[size] = target; size++;
    }

    CompactGraph build(int n) { return CompactGraph.fromEdges(n, sources, targets, size); }
}
