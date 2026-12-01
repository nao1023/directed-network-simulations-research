package observermodel;

import observermodel.epidemic.EpidemicSimulator;
import observermodel.epidemic.SimulationParameters;
import observermodel.network.Graph;

/** A--O--B と O--C の手計算例を状態表示付きで実行する。 */
public final class ObserverRuleDebugExample {
    private ObserverRuleDebugExample() {}

    public static void main(String[] args) {
        Graph graph = new Graph(4);
        int a = 0, observer = 1, b = 2, c = 3;
        graph.addEdge(a, observer);
        graph.addEdge(observer, b);
        graph.addEdge(observer, c);
        boolean[] observers = new boolean[4];
        observers[observer] = true;

        System.out.println("期待: Aが感染した直後、A=INFECTED, O=observer, B/C=IMMUNIZED");
        EpidemicSimulator simulator = new EpidemicSimulator(
                graph, new SimulationParameters(1.0, 1.0, true));
        simulator.simulateWithInitialSeed(observers, 123L, a);
    }
}
