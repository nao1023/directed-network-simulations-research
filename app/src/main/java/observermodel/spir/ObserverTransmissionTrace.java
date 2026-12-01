package observermodel.spir;

import observermodel.spir.network.CompactGraph;
import java.util.Arrays;

/** Actual infection-tree analysis, relative to each infected observer's closed one-hop neighborhood. */
public final class ObserverTransmissionTrace implements EpidemicEventListener {
    public record Summary(int infectedObservers, int observerInfectionsFromP,
            int forwardingObservers, int locallyContainedForwardingObservers,
            int escapingObservers, int escapingBeforeDetection, int escapingBeforeInfectorOnset,
            int directThreeHopBeforeDetection, int observerDescendantCases,
            int observerTransmissionEvents, int transmissionEvents) {}

    private final CompactGraph graph;
    private final boolean[] observers;
    private final int[] parent, firstChild, nextSibling, infected, observed;
    private final int[] marker, tin, tout, stack, scratch;
    private final double[] infectionTime, onsetTime, firstDetection, rangeMin;
    private final boolean[] hasObserverAncestor, directEscape;
    private int episode, infectedSize, observedSize, seed, pToObserver, observerEvents, events;
    private int rangeBase;

    public ObserverTransmissionTrace(CompactGraph graph, boolean[] observers) {
        this.graph = graph;
        this.observers = observers;
        int n = graph.size();
        parent = new int[n]; firstChild = new int[n]; nextSibling = new int[n];
        infected = new int[n]; observed = new int[n]; marker = new int[n];
        tin = new int[n]; tout = new int[n]; stack = new int[2*n]; scratch = new int[n];
        infectionTime = new double[n]; onsetTime = new double[n]; firstDetection = new double[n];
        hasObserverAncestor = new boolean[n]; directEscape = new boolean[n];
        Arrays.fill(firstDetection, Double.POSITIVE_INFINITY);
        int base = 1;
        while (base < n) base <<= 1;
        rangeMin = new double[2*base];
    }

    public void reset() {
        for (int i = 0; i < observedSize; i++) firstDetection[observed[i]] = Double.POSITIVE_INFINITY;
        observedSize = infectedSize = pToObserver = observerEvents = events = 0;
        seed = -1;
        episode++;
    }

    private void register(int node, int source, double time) {
        marker[node] = episode;
        parent[node] = source;
        firstChild[node] = -1;
        nextSibling[node] = -1;
        infectionTime[node] = time;
        onsetTime[node] = Double.POSITIVE_INFINITY;
        hasObserverAncestor[node] = source >= 0 && (observers[source] || hasObserverAncestor[source]);
        directEscape[node] = false;
        infected[infectedSize++] = node;
        if (source >= 0) {
            nextSibling[node] = firstChild[source];
            firstChild[source] = node;
        }
    }

    @Override
    public void initialInfection(int node, byte state) {
        seed = node;
        register(node, -1, 0);
        if (state == SpirSimulator.INFECTED) onsetTime[node] = 0;
    }

    @Override
    public void transmission(int source, int target, byte sourceState, double time) {
        register(target, source, time);
        events++;
        if (observers[target] && sourceState == SpirSimulator.PRESYMPTOMATIC) pToObserver++;
        if (observers[source]) observerEvents++;
        int observer = parent[source];
        if (observer >= 0 && observers[observer] && target != observer
                && !graph.hasEdge(observer, target) && time < firstDetection[observer]) {
            directEscape[observer] = true;
        }
    }

    @Override
    public void onset(int node, double time) { onsetTime[node] = time; }

    @Override
    public void detection(int observer, int detectedCase, double time) {
        if (firstDetection[observer] == Double.POSITIVE_INFINITY) {
            firstDetection[observer] = time;
            observed[observedSize++] = observer;
        }
    }

    public Summary finish() {
        if (seed < 0) return new Summary(0,0,0,0,0,0,0,0,0,0,0);
        rangeBase = 1;
        while (rangeBase < infectedSize) rangeBase <<= 1;
        Arrays.fill(rangeMin, 0, 2*rangeBase, Double.POSITIVE_INFINITY);
        int stackSize = 0, cursor = 0;
        stack[stackSize++] = seed;
        while (stackSize > 0) {
            int node = stack[--stackSize];
            if (node < 0) {
                tout[~node] = cursor;
                continue;
            }
            tin[node] = cursor;
            rangeMin[rangeBase+cursor++] = infectionTime[node];
            stack[stackSize++] = ~node;
            for (int child = firstChild[node]; child >= 0; child = nextSibling[child]) stack[stackSize++] = child;
        }
        if (cursor != infectedSize) throw new IllegalStateException("broken infection tree");
        for (int i = rangeBase-1; i > 0; i--) rangeMin[i] = Math.min(rangeMin[2*i], rangeMin[2*i+1]);
        int infectedObservers = 0, forwarding = 0, contained = 0, escaping = 0;
        int preDetection = 0, preOnset = 0, direct = 0, descendantCases = 0;
        for (int i = 0; i < infectedSize; i++) {
            int node = infected[i];
            if (hasObserverAncestor[node]) descendantCases++;
            if (!observers[node]) continue;
            infectedObservers++;
            if (firstChild[node] < 0) continue;
            forwarding++;
            int within = 0;
            for (int arc = graph.arcStart(node); arc < graph.arcEnd(node); arc++) {
                int neighbor = graph.neighborAtArc(arc);
                if (marker[neighbor] == episode && tin[neighbor] > tin[node] && tin[neighbor] < tout[node]) {
                    scratch[within++] = tin[neighbor];
                }
            }
            int descendantCount = tout[node]-tin[node]-1;
            if (descendantCount == within) {
                contained++;
                continue;
            }
            escaping++;
            Arrays.sort(scratch, 0, within);
            double firstOutside = Double.POSITIVE_INFINITY;
            int left = tin[node]+1;
            for (int k = 0; k < within; k++) {
                firstOutside = Math.min(firstOutside, minimum(left, scratch[k]));
                left = scratch[k]+1;
            }
            firstOutside = Math.min(firstOutside, minimum(left, tout[node]));
            if (!Double.isFinite(firstOutside)) throw new IllegalStateException("missing escape time");
            if (firstOutside < firstDetection[node]) preDetection++;
            if (parent[node] >= 0 && firstOutside < onsetTime[parent[node]]) preOnset++;
            if (directEscape[node]) direct++;
        }
        return new Summary(infectedObservers, pToObserver, forwarding, contained, escaping,
                preDetection, preOnset, direct, descendantCases, observerEvents, events);
    }

    private double minimum(int left, int right) {
        double result = Double.POSITIVE_INFINITY;
        for (left += rangeBase, right += rangeBase; left < right; left >>= 1, right >>= 1) {
            if ((left & 1) != 0) result = Math.min(result, rangeMin[left++]);
            if ((right & 1) != 0) result = Math.min(result, rangeMin[--right]);
        }
        return result;
    }
}
