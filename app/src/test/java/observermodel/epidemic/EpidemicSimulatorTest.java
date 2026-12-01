package observermodel.epidemic;

import observermodel.network.Graph;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class EpidemicSimulatorTest {
    @Test
    void observerRuleImmunizesOtherSusceptibleNeighborsButNotNewlyInfectedNode() {
        // A(0) -- O(1) -- B(2), O(1) -- C(3)
        Graph graph = new Graph(4);
        graph.addEdge(0, 1); graph.addEdge(1, 2); graph.addEdge(1, 3);
        boolean[] observers = {false, true, false, false};
        EpidemicSimulator simulator = new EpidemicSimulator(graph, new SimulationParameters(1, 1));

        SimulationResult result = simulator.simulateWithInitialSeed(observers, 10L, 0);

        assertEquals(State.RECOVERED, simulator.node(0).state()); // Aは免疫化されずIを経てR
        assertTrue(simulator.node(1).observer());
        assertNotEquals(State.INFECTED, simulator.node(1).state());
        assertEquals(State.IMMUNIZED, simulator.node(2).state());
        assertEquals(State.IMMUNIZED, simulator.node(3).state());
        assertEquals(2, result.immunizedCount());
        assertEquals(1, result.finalRecoveredCount());
        assertEquals(0, result.numberOfInfectionEvents());
    }

    @Test
    void immunizedNodeNeverBecomesInfectedAndEpidemicTerminates() {
        Graph graph = new Graph(5);
        graph.addEdge(0, 1); graph.addEdge(1, 2); graph.addEdge(1, 3);
        graph.addEdge(0, 4); graph.addEdge(4, 2); // Bには別感染経路もある
        boolean[] observers = {false, true, false, false, false};
        EpidemicSimulator simulator = new EpidemicSimulator(graph, new SimulationParameters(100, 1));
        simulator.simulateWithInitialSeed(observers, 20L, 0);
        assertEquals(State.IMMUNIZED, simulator.node(2).state());
        for (int i = 0; i < graph.size(); i++) assertNotEquals(State.INFECTED, simulator.node(i).state());
    }

    @Test
    void allObserversProducesNoInitialInfection() {
        Graph graph = new Graph(2);
        graph.addEdge(0, 1);
        EpidemicSimulator simulator = new EpidemicSimulator(graph, new SimulationParameters(1, 1));
        SimulationResult result = simulator.simulate(new boolean[] {true, true}, 30L);
        assertEquals(-1, result.initialSeed());
        assertEquals(0, result.finalRecoveredCount());
        assertEquals(0.0, result.epidemicDuration());
    }

    @Test
    void sameSeedProducesIdenticalResult() {
        Graph graph = new Graph(6);
        for (int i = 0; i < 6; i++) graph.addEdge(i, (i + 1) % 6);
        boolean[] observers = {false, false, true, false, false, false};
        SimulationParameters parameters = new SimulationParameters(1, 1);
        SimulationResult first = new EpidemicSimulator(graph, parameters).simulate(observers, 9876L);
        SimulationResult second = new EpidemicSimulator(graph, parameters).simulate(observers, 9876L);
        assertEquals(first, second);
    }
}
