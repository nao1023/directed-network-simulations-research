package observermodel.experiment;

import observermodel.epidemic.SimulationResult;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.EnumSet;
import java.util.List;

import static org.junit.jupiter.api.Assertions.*;

class ExperimentTest {
    @TempDir Path temporaryDirectory;

    @Test
    void seedDerivationIsStableAndDomainSeparated() {
        long first = SeedDerivation.derive(123, SeedDerivation.NETWORK, 1, 2, 3);
        assertEquals(first, SeedDerivation.derive(123, SeedDerivation.NETWORK, 1, 2, 3));
        assertNotEquals(first, SeedDerivation.derive(123, SeedDerivation.OBSERVER, 1, 2, 3));
        assertNotEquals(first, SeedDerivation.derive(123, SeedDerivation.NETWORK, 1, 2, 4));
    }

    @Test
    void aggregatorUsesSampleStandardDeviationAndNAsFractionDenominator() {
        SimulationResult a = new SimulationResult(2, 0.2, 1, 0.1, 3, 2, 1, 1, 0, 1);
        SimulationResult b = new SimulationResult(6, 0.6, 2, 0.2, 1, 4, 1, 5, 1, 2);
        List<RawResult> raw = List.of(
                new RawResult(NetworkType.ER, 0, 0.1, 0, 10, 5, 1, 0, 1, 1, 1, 2, a),
                new RawResult(NetworkType.ER, 0, 0.1, 1, 10, 5, 1, 0, 1, 1, 1, 2, b));
        SummaryResult summary = ResultAggregator.aggregate(raw).get(0);
        assertEquals(0.4, summary.meanFinalEpidemicFraction(), 1e-12);
        assertEquals(2, summary.ciIndependentUnits());
        assertEquals(Math.sqrt(0.08), summary.sdFinalEpidemicFraction(), 1e-12);
        assertEquals(0.2, summary.meanImmunizedFraction(), 1e-12);
        assertEquals(3.0, summary.meanDuration(), 1e-12);
    }

    @Test
    void tinyExperimentWritesRawAndSummaryCsvForAllNetworks() throws Exception {
        ExperimentConfig config = new ExperimentConfig(
                100, 4, 2, 4, 0.05, 1_000_000,
                1, 1, 0, 0.1, 0.1, 1, 2, 12345,
                true, false, temporaryDirectory, EnumSet.allOf(NetworkType.class));
        List<RawResult> raw = new ExperimentRunner(config).run();
        assertEquals(3 * 2 * 2, raw.size());
        assertTrue(Files.size(temporaryDirectory.resolve("raw_results.csv")) > 0);
        assertTrue(Files.size(temporaryDirectory.resolve("summary_results.csv")) > 0);
    }
}
