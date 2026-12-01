package sim.simulation;

import sim.network.DirectedGraph;
import sim.network.DirectedGraph.IntRange;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.PriorityQueue;
import java.util.Random;

/**
 * 監視感受者 S2 を含む SIRQ モデル。
 *
 * <p>S2 は感染前だけの属性であり、感染が成立した瞬間に監視が働く。感染者本人が
 * S2、または感染者の入隣接・出隣接に S2 が一人でもいれば、その感染者を即座に Q
 * へ移す。Q は感染を伝播せず、回復率 mu で R へ移る。</p>
 */
public final class SIRQSimulator {
    public enum Status { S1, S2, I, Q, R }

    private enum EventType { INFECTION, RECOVERY }

    private record Event(double time, EventType type, int source, int target, long sequence) {}

    private final DirectedGraph graph;
    private final double lambdaDirected;
    private final double lambdaUndirected;
    private final double mu;
    private final double tMax;
    private final Random random;
    private final Status[] status;
    private final boolean[] monitor; // 初期状態で誰を S2 にするかを保持する。

    private final ArrayList<Double> times = new ArrayList<>();
    private final ArrayList<Integer> s1History = new ArrayList<>();
    private final ArrayList<Integer> s2History = new ArrayList<>();
    private final ArrayList<Integer> iHistory = new ArrayList<>();
    private final ArrayList<Integer> qHistory = new ArrayList<>();
    private final ArrayList<Integer> rHistory = new ArrayList<>();
    private int s1Count;
    private int s2Count;
    private int iCount;
    private int qCount;
    private int rCount;
    private long nextSequence;

    public SIRQSimulator(DirectedGraph graph, double lambdaDirected, double lambdaUndirected,
            double mu, double tMax, boolean[] isS2, long seed) {
        if (graph == null) throw new IllegalArgumentException("graph must not be null");
        if (lambdaDirected < 0 || lambdaUndirected < 0 || mu < 0) {
            throw new IllegalArgumentException("lambda and mu must be non-negative");
        }
        if (tMax <= 0) throw new IllegalArgumentException("tMax must be positive");
        if (isS2 == null || isS2.length != graph.n) {
            throw new IllegalArgumentException("isS2 must have graph.n elements");
        }
        this.graph = graph;
        this.lambdaDirected = lambdaDirected;
        this.lambdaUndirected = lambdaUndirected;
        this.mu = mu;
        this.tMax = tMax;
        this.random = new Random(seed);
        this.status = new Status[graph.n];
        this.monitor = Arrays.copyOf(isS2, isS2.length);
    }

    /** 初期感染者を投入し、イベントが尽きるか tMax に達するまで実行する。 */
    public SIRQResult run(int[] initialInfected) {
        reset();
        PriorityQueue<Event> events = new PriorityQueue<>(Comparator
                .comparingDouble(Event::time).thenComparingLong(Event::sequence));

        boolean[] alreadySelected = new boolean[graph.n];
        for (int node : initialInfected) {
            validateNode(node);
            if (!alreadySelected[node]) {
                alreadySelected[node] = true;
                infect(node, 0.0, events);
            }
        }
        record(0.0);

        while (!events.isEmpty()) {
            Event event = events.poll();
            if (event.time >= tMax) break;

            if (event.type == EventType.INFECTION) {
                // 予約後に感染源が隔離・回復していたら、この伝播は成立しない。
                if (status[event.source] == Status.I && isSusceptible(event.target)) {
                    infect(event.target, event.time, events);
                    record(event.time);
                }
            } else if (status[event.target] == Status.I || status[event.target] == Status.Q) {
                recover(event.target);
                record(event.time);
            }
        }
        return new SIRQResult(times, s1History, s2History, iHistory, qHistory, rHistory);
    }

    private void reset() {
        times.clear();
        s1History.clear(); s2History.clear(); iHistory.clear(); qHistory.clear(); rHistory.clear();
        s1Count = s2Count = iCount = qCount = rCount = 0;
        nextSequence = 0;
        for (int node = 0; node < graph.n; node++) {
            status[node] = monitor[node] ? Status.S2 : Status.S1;
            if (monitor[node]) s2Count++; else s1Count++;
        }
    }

    private void infect(int node, double time, PriorityQueue<Event> events) {
        if (!isSusceptible(node)) return;
        if (status[node] == Status.S2) s2Count--; else s1Count--;

        // S2 本人、または S2 と直接つながる人は、感染と同時に発見される。
        boolean detected = monitor[node] || hasMonitoringNeighbor(node);
        status[node] = detected ? Status.Q : Status.I;
        if (detected) qCount++; else iCount++;

        double recoveryTime = time + exponential(mu);
        if (recoveryTime < tMax) {
            events.add(new Event(recoveryTime, EventType.RECOVERY, node, node, nextSequence++));
        }
        if (!detected) scheduleTransmissions(node, time, events);
    }

    private void scheduleTransmissions(int source, double time, PriorityQueue<Event> events) {
        IntRange range = graph.outNeighborRange(source);
        for (int edge = range.start; edge < range.end; edge++) {
            int target = graph.getOutNeighbor(edge);
            double rate = graph.isOutUndirected(edge) ? lambdaUndirected : lambdaDirected;
            double infectionTime = time + exponential(rate);
            if (infectionTime < tMax) {
                events.add(new Event(infectionTime, EventType.INFECTION,
                        source, target, nextSequence++));
            }
        }
    }

    /** 有向グラフでも「周り」を一方向に限定しないため、入辺と出辺の両方を見る。 */
    private boolean hasMonitoringNeighbor(int node) {
        IntRange out = graph.outNeighborRange(node);
        for (int edge = out.start; edge < out.end; edge++) {
            if (status[graph.getOutNeighbor(edge)] == Status.S2) return true;
        }
        IntRange in = graph.inNeighborRange(node);
        for (int edge = in.start; edge < in.end; edge++) {
            if (status[graph.getInNeighbor(edge)] == Status.S2) return true;
        }
        return false;
    }

    private void recover(int node) {
        if (status[node] == Status.I) iCount--; else qCount--;
        status[node] = Status.R;
        rCount++;
    }

    private boolean isSusceptible(int node) {
        return status[node] == Status.S1 || status[node] == Status.S2;
    }

    private double exponential(double rate) {
        if (rate == 0) return Double.POSITIVE_INFINITY;
        return -Math.log(1.0 - random.nextDouble()) / rate;
    }

    private void validateNode(int node) {
        if (node < 0 || node >= graph.n) {
            throw new IllegalArgumentException("invalid node: " + node);
        }
    }

    private void record(double time) {
        times.add(time);
        s1History.add(s1Count); s2History.add(s2Count); iHistory.add(iCount);
        qHistory.add(qCount); rHistory.add(rCount);
    }
}
