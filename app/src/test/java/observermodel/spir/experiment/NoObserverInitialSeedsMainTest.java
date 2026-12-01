package observermodel.spir.experiment;

import observermodel.spir.*;
import observermodel.spir.network.CompactGraph;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

import static org.junit.jupiter.api.Assertions.*;

class NoObserverInitialSeedsMainTest {
    @TempDir Path directory;

    @Test
    void twoSimultaneousSeedsAgreeWithIndependentDisjointEdgeExpectation() {
        CompactGraph graph = CompactGraph.fromEdges(4, new int[] {0, 2}, new int[] {1, 3}, 2);
        boolean[] observers = new boolean[4];
        var simulator = new SpirSimulator(graph);
        for (ModelType model : ModelType.values()) {
            double lambda = model == ModelType.SIR ? TransmissionProbability.sirLambda(.5, 1)
                    : TransmissionProbability.spirLambda(.5, .5, 1.5);
            double recovered = 0;
            for (long seed = 0; seed < 20_000; seed++) {
                var selected = new ArrayList<Integer>();
                EpidemicEventListener listener = new EpidemicEventListener() {
                    @Override public void initialInfection(int node, byte state) {
                        assertEquals(model == ModelType.SIR ? SpirSimulator.INFECTED : SpirSimulator.PRESYMPTOMATIC, state);
                        selected.add(node);
                    }
                };
                var result = simulator.simulateReactiveObserversDiagnostic(model, observers,
                        lambda, model == ModelType.SIR ? 1 : 1.5, .5, seed, listener, true, 2);
                assertEquals(2, new HashSet<>(selected).size());
                recovered += result.finalRecoveredCount();
            }
            // A uniformly selected pair crosses each edge with probability 2/3.
            // Each of the two edges then infects one additional node with P=1/2.
            assertEquals(2 + 2 * (2.0 / 3) * .5, recovered / 20_000, .02);
        }
    }

    @Test
    void diagnosticsPreserveMultipleSeedProcessAndReuseResetsAllStates() {
        CompactGraph graph = CompactGraph.fromEdges(5,
                new int[] {0, 0, 1, 2, 3, 1}, new int[] {1, 2, 2, 3, 4, 4}, 6);
        boolean[] observers = new boolean[5];
        var instrumented = new SpirSimulator(graph);
        var ordinary = new SpirSimulator(graph);
        for (ModelType model : ModelType.values()) for (int initial : new int[] {1, 3, 5}) {
            for (long seed = 0; seed < 50; seed++) {
                var selected = new HashSet<Integer>();
                EpidemicEventListener listener = new EpidemicEventListener() {
                    @Override public void initialInfection(int node, byte state) { assertTrue(selected.add(node)); }
                };
                var result = instrumented.simulateReactiveObserversDiagnostic(model, observers,
                        2, 1.5, .5, seed, listener, true, initial);
                assertEquals(initial, selected.size());
                assertEquals(ordinary.simulate(model, observers, 2, 1.5, .5, seed, initial), result);
                var zero = instrumented.simulateReactiveObserversDiagnostic(model, observers,
                        0, 1.5, .5, seed, null, true, initial);
                assertEquals(initial, zero.finalRecoveredCount());
                assertEquals(0, zero.immunizedCount());
                assertEquals(0, zero.activatedObserverCount());
            }
        }
    }

    @Test
    void runnerRecordsEverySeedAndExactlyTheRequestedRuns() throws Exception {
        Files.createDirectories(directory.resolve("networks"));
        for (String network : List.of("ER", "BA")) {
            try (var output = new DataOutputStream(Files.newOutputStream(directory.resolve("networks/" + network + ".bin")))) {
                output.writeInt(5); output.writeInt(10);
                for (int u = 0; u < 5; u++) for (int v = u + 1; v < 5; v++) {
                    output.writeInt(u); output.writeInt(v);
                }
            }
        }
        Path plan = directory.resolve("plan.csv"), out = directory.resolve("result");
        Files.writeString(plan, "networkType,phi,axis,value,model,mu1,mu2,id\n"
                + "ER,0,P,0,SIR,1,1,er_sir\nBA,0,P,0,SPIR,0.5,1.5,ba_spir\n");
        String[] args = {"--graphs=" + directory, "--plan=" + plan, "--out=" + out,
                "--runs=4", "--initial=3", "--n=5", "--parallelism=2"};
        NoObserverInitialSeedsMain.main(args);
        try (var reader = new BufferedReader(new InputStreamReader(new GZIPInputStream(
                Files.newInputStream(out.resolve("raw_plan_k3_r4.csv.gz")))))) {
            List<String> lines = reader.lines().toList();
            assertEquals(9, lines.size());
            for (String line : lines.subList(1, lines.size())) {
                String[] fields = line.split(",");
                assertEquals("3", fields[3]);
                assertEquals(3, new HashSet<>(Arrays.asList(fields[4].split(";"))).size());
                assertEquals("3", fields[5]);
            }
        }
        assertEquals(3, Files.readAllLines(out.resolve("summary_plan_k3_r4.csv")).size());
        assertThrows(FileAlreadyExistsException.class, () -> NoObserverInitialSeedsMain.main(args));
    }
}
