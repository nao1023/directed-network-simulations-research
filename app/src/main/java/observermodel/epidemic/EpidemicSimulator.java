package observermodel.epidemic;

import observermodel.network.Graph;
import observermodel.observer.ObserverIntervention;
import observermodel.observer.TakaguchiObserverIntervention;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.Map;
import java.util.SplittableRandom;

/** SI辺を増分管理する、exact continuous-time Markov SIRシミュレータ。 */
public final class EpidemicSimulator {
    private record SIEdge(int infected, int susceptible) {}

    /** SI辺集合から一様抽出しつつ、追加・削除をO(1)で行う。 */
    private static final class SIEdgeSet {
        private final ArrayList<SIEdge> edges = new ArrayList<>();
        private final Map<Long, Integer> positions = new HashMap<>();

        int size() { return edges.size(); }
        void clear() { edges.clear(); positions.clear(); }
        SIEdge random(SplittableRandom random) { return edges.get(random.nextInt(edges.size())); }

        void add(int infected, int susceptible) {
            long key = key(infected, susceptible);
            if (positions.containsKey(key)) return;
            positions.put(key, edges.size());
            edges.add(new SIEdge(infected, susceptible));
        }

        void remove(int infected, int susceptible) {
            long key = key(infected, susceptible);
            Integer index = positions.remove(key);
            if (index == null) return;
            int lastIndex = edges.size() - 1;
            SIEdge last = edges.remove(lastIndex);
            if (index != lastIndex) {
                edges.set(index, last);
                positions.put(key(last.infected, last.susceptible), index);
            }
        }

        private static long key(int infected, int susceptible) {
            return ((long) infected << 32) ^ (susceptible & 0xffffffffL);
        }
    }

    private final Graph graph;
    private final SimulationParameters parameters;
    private final ObserverIntervention intervention;
    private final Node[] nodes;
    private final ArrayList<Integer> infectedNodes = new ArrayList<>();
    private final int[] infectedPositions;
    private final SIEdgeSet siEdges = new SIEdgeSet();
    private SplittableRandom random;
    private int recoveredCount;
    private int immunizedCount;
    private int infectionEvents;
    private int peakInfected;

    public EpidemicSimulator(Graph graph, SimulationParameters parameters) {
        this(graph, parameters, new TakaguchiObserverIntervention());
    }

    public EpidemicSimulator(Graph graph, SimulationParameters parameters,
            ObserverIntervention intervention) {
        this.graph = graph;
        this.parameters = parameters;
        this.intervention = intervention;
        this.nodes = new Node[graph.size()];
        this.infectedPositions = new int[graph.size()];
        for (int i = 0; i < graph.size(); i++) nodes[i] = new Node(i);
    }

    public SimulationResult simulate(boolean[] observers, long randomSeed) {
        return simulateInternal(observers, randomSeed, null);
    }

    /** 小規模手計算・テスト用に初期感染者を明示する。通常実験ではsimulateを使う。 */
    public SimulationResult simulateWithInitialSeed(boolean[] observers, long randomSeed, int initialSeed) {
        return simulateInternal(observers, randomSeed, initialSeed);
    }

    private SimulationResult simulateInternal(boolean[] observers, long randomSeed, Integer forcedInitialSeed) {
        if (observers.length != graph.size()) throw new IllegalArgumentException("observer array length mismatch");
        reset(observers, randomSeed);
        int observerCount = 0;
        for (boolean observer : observers) if (observer) observerCount++;

        int initialSeed = forcedInitialSeed == null ? chooseInitialSeed(observers) : forcedInitialSeed;
        if (forcedInitialSeed != null && (initialSeed < 0 || initialSeed >= graph.size()
                || observers[initialSeed])) {
            throw new IllegalArgumentException("initial seed must be a non-observer node");
        }
        if (initialSeed < 0) {
            // phi=1等。感染可能者がいないのでイベントなしで安全に終了する。
            return result(observerCount, -1, randomSeed, 0.0);
        }

        infect(initialSeed, true);
        peakInfected = 1;
        double time = 0.0;
        debug("initial infection", time);

        while (!infectedNodes.isEmpty()) {
            int numberInfected = infectedNodes.size();
            int numberSI = siEdges.size();
            double infectionRate = parameters.lambda() * numberSI;
            double recoveryRate = parameters.mu() * numberInfected;
            double totalRate = infectionRate + recoveryRate;
            if (totalRate == 0.0) break; // λ=μ=0 の退化ケース

            // Uは[0,1)なので1-Uは(0,1]。log(0)を避けつつ指数待ち時間を厳密生成する。
            time += -Math.log(1.0 - random.nextDouble()) / totalRate;
            if (random.nextDouble() * totalRate < infectionRate) {
                // 各SI辺のrateは同じλなので、全SI辺から一様に1本選ぶことが正しい。
                SIEdge selected = siEdges.random(random);
                infect(selected.susceptible, false);
                debug("infection " + selected.infected + "->" + selected.susceptible, time);
            } else {
                // 各Iノードのrateは同じμなので、I集合から一様に1人選ぶ。
                int recovered = infectedNodes.get(random.nextInt(infectedNodes.size()));
                recover(recovered);
                debug("recovery " + recovered, time);
            }
            peakInfected = Math.max(peakInfected, infectedNodes.size());
        }
        return result(observerCount, initialSeed, randomSeed, time);
    }

    private void reset(boolean[] observers, long randomSeed) {
        random = new SplittableRandom(randomSeed);
        infectedNodes.clear();
        // simulatorはrunごとに生成する運用だが、再利用時にも残存SI辺を防ぐ。
        siEdges.clear();
        recoveredCount = immunizedCount = infectionEvents = peakInfected = 0;
        for (int i = 0; i < nodes.length; i++) {
            nodes[i].reset(observers[i]);
            infectedPositions[i] = -1;
        }
    }

    private int chooseInitialSeed(boolean[] observers) {
        int eligible = 0;
        for (boolean observer : observers) if (!observer) eligible++;
        if (eligible == 0) return -1;
        int selectedRank = random.nextInt(eligible);
        for (int node = 0; node < observers.length; node++) {
            if (!observers[node] && selectedRank-- == 0) return node;
        }
        throw new AssertionError("unreachable");
    }

    private void infect(int node, boolean initial) {
        Node target = nodes[node];
        if (target.observer() || target.state() != State.SUSCEPTIBLE) {
            throw new IllegalStateException("invalid infection target " + node);
        }

        target.setState(State.INFECTED);
        infectedPositions[node] = infectedNodes.size();
        infectedNodes.add(node);
        if (!initial) infectionEvents++; // 初期seedは伝播イベント数に含めない。

        // S->Iで、I-neighborとの旧SI辺を消し、S-neighborへの新SI辺を作る。
        for (int neighbor : graph.neighbors(node)) {
            Node other = nodes[neighbor];
            if (other.state() == State.INFECTED) siEdges.remove(neighbor, node);
            else if (isInfectableSusceptible(other)) siEdges.add(node, neighbor);
        }

        // 同一時刻・同一イベント内でobserverを発動する。ここで免疫化された標的への
        // SI辺も即座に消すので、次のGillespie rateは介入後の状態から計算される。
        intervention.onNewInfection(node, graph, nodes, this::immunize);
    }

    private void immunize(int node) {
        Node target = nodes[node];
        if (target.observer() || target.state() != State.SUSCEPTIBLE) return;
        target.setState(State.IMMUNIZED);
        immunizedCount++;
        for (int neighbor : graph.neighbors(node)) {
            if (nodes[neighbor].state() == State.INFECTED) siEdges.remove(neighbor, node);
        }
    }

    private void recover(int node) {
        Node target = nodes[node];
        if (target.state() != State.INFECTED) throw new IllegalStateException("recovering non-I node");
        for (int neighbor : graph.neighbors(node)) {
            if (isInfectableSusceptible(nodes[neighbor])) siEdges.remove(node, neighbor);
        }
        removeInfected(node);
        target.setState(State.RECOVERED);
        recoveredCount++;
    }

    private void removeInfected(int node) {
        int index = infectedPositions[node];
        int lastIndex = infectedNodes.size() - 1;
        int lastNode = infectedNodes.remove(lastIndex);
        if (index != lastIndex) {
            infectedNodes.set(index, lastNode);
            infectedPositions[lastNode] = index;
        }
        infectedPositions[node] = -1;
    }

    private boolean isInfectableSusceptible(Node node) {
        return !node.observer() && node.state() == State.SUSCEPTIBLE;
    }

    private SimulationResult result(int observerCount, int initialSeed, long randomSeed, double duration) {
        int n = graph.size();
        if (!infectedNodes.isEmpty() || siEdges.size() != 0) {
            throw new IllegalStateException("simulation ended with active infected nodes or SI edges");
        }
        int expectedRecovered = initialSeed < 0 ? 0 : infectionEvents + 1;
        if (recoveredCount != expectedRecovered) {
            throw new IllegalStateException("R count does not match infection-event count");
        }
        int countedImmunized = 0;
        for (Node node : nodes) {
            if (node.state() == State.IMMUNIZED) countedImmunized++;
            if (node.observer() && node.state() != State.SUSCEPTIBLE) {
                throw new IllegalStateException("observer entered epidemic state: " + node.id());
            }
        }
        if (countedImmunized != immunizedCount) {
            throw new IllegalStateException("immunized count mismatch");
        }
        return new SimulationResult(recoveredCount, recoveredCount / (double) n,
                peakInfected, peakInfected / (double) n, immunizedCount, duration,
                observerCount, infectionEvents, initialSeed, randomSeed);
    }

    private void debug(String event, double time) {
        if (!parameters.debug()) return;
        StringBuilder states = new StringBuilder();
        for (Node node : nodes) {
            if (states.length() > 0) states.append(' ');
            states.append(node.id()).append(':').append(node.observer() ? "O/" : "")
                    .append(node.state());
        }
        System.out.printf("t=%.6f %-20s %s%n", time, event, states);
    }

    /** テスト・手計算確認用。simulate終了後の状態を返す。 */
    public Node node(int id) { return nodes[id]; }
}
