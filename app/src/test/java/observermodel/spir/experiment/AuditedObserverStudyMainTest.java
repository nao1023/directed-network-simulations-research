package observermodel.spir.experiment;

import observermodel.spir.*;
import observermodel.spir.network.CompactGraph;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.DataOutputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;
import java.util.stream.IntStream;

import static org.junit.jupiter.api.Assertions.*;

class AuditedObserverStudyMainTest {
    @TempDir Path directory;

    @Test
    void zeroObserverPlanProducesRowsAndUndefinedObserverFractionsAndCanResume() throws Exception {
        Files.createDirectories(directory.resolve("networks"));
        for (String network : List.of("ER", "BA")) {
            try (var output = new DataOutputStream(Files.newOutputStream(directory.resolve("networks/" + network + ".bin")))) {
                output.writeInt(5);
                output.writeInt(10);
                for (int u = 0; u < 5; u++) for (int v = u + 1; v < 5; v++) {
                    output.writeInt(u);
                    output.writeInt(v);
                }
            }
        }
        Path plan = directory.resolve("plan.csv");
        Files.writeString(plan, "networkType,phi,axis,value,model,mu1,mu2,id\n"
                + "ER,0,P,0,SIR,1,1,er_sir\n"
                + "BA,0,P,0,SPIR,0.5,1.5,ba_spir\n");
        String[] args = {"--out=" + directory, "--plan=" + plan, "--runs=4", "--parallelism=1"};
        AuditedObserverStudyMain.main(args);
        Path summary = directory.resolve("summary_plan_r4.csv");
        String first = Files.readString(summary);
        var lines = Files.readAllLines(summary);
        assertEquals(3, lines.size(), "Phi=0 must not be silently omitted");
        String[] columns = lines.getFirst().split(",");
        for (String line : lines.subList(1, lines.size())) {
            String[] values = line.split(",");
            Map<String, String> row = IntStream.range(0, columns.length).boxed()
                    .collect(Collectors.toMap(i -> columns[i], i -> values[i]));
            assertEquals("0", row.get("observerCount"));
            assertEquals(0.2, Double.parseDouble(row.get("meanRinf")));
            assertEquals("0", row.get("sumInfectedObservers"));
            assertEquals("NaN", row.get("infectedObserverFraction"));
            assertEquals("NaN", row.get("category1GivenInfected"));
        }
        AuditedObserverStudyMain.main(args);
        assertEquals(first, Files.readString(summary));
    }

    @Test
    void absentObserversLeaveDiagnosticAndOrdinaryEpidemicsIdentical() {
        CompactGraph graph = CompactGraph.fromEdges(5,
                new int[] {0, 0, 1, 2, 3, 1}, new int[] {1, 2, 2, 3, 4, 4}, 6);
        boolean[] observers = new boolean[5];
        var ordinary = new SpirSimulator(graph);
        var diagnostic = new SpirSimulator(graph);
        var classifier = new ObserverOutcomeClassifier(observers);
        for (ModelType model : ModelType.values()) {
            for (double p : new double[] {0, .2, .5, .9}) for (long seed = 0; seed < 100; seed++) {
                double lambda = model == ModelType.SIR ? TransmissionProbability.sirLambda(p, 1)
                        : TransmissionProbability.spirLambda(p, .5, 1.5);
                classifier.reset();
                var actual = diagnostic.simulateReactiveObserversDiagnostic(model, observers,
                        lambda, 1.5, .5, seed, classifier, true);
                var expected = ordinary.simulate(model, observers, lambda, 1.5, .5, seed);
                assertEquals(expected, actual);
                assertEquals(0, classifier.finish().infectedObservers());
                assertEquals(0, actual.activatedObserverCount());
                assertEquals(0, diagnostic.quarantinedInfectedCount());
            }
        }
    }

    @Test
    void noObserverHubExtinctionAgreesWithIndependentLaplaceTransform() {
        CompactGraph graph = CompactGraph.fromEdges(3, new int[] {0, 0}, new int[] {1, 2}, 2);
        boolean[] observers = new boolean[3];
        var simulator = new SpirSimulator(graph);
        for (ModelType model : ModelType.values()) for (double mu1 : new double[] {.5, 1}) {
            double mu2 = model == ModelType.SIR ? 1 : 2 - mu1;
            double lambda = model == ModelType.SIR ? TransmissionProbability.sirLambda(.5, 1)
                    : TransmissionProbability.spirLambda(.5, mu1, mu2);
            int hubSeeds = 0, extinctions = 0;
            for (long seed = 0; seed < 30_000; seed++) {
                var result = simulator.simulateReactiveObservers(model, observers, lambda, mu2, mu1, seed);
                if (result.initialSeed() == 0) {
                    hubSeeds++;
                    if (result.finalRecoveredCount() == 1) extinctions++;
                }
            }
            // Both contacts must fail before recovery: E[exp(-2 lambda L)].
            double expected = model == ModelType.SIR ? 1 / (1 + 2 * lambda)
                    : mu1 / (mu1 + 2 * lambda) * mu2 / (mu2 + 2 * lambda);
            assertEquals(expected, extinctions / (double) hubSeeds, .015);
        }
    }
}
