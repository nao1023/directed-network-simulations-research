package observermodel.experiment;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Locale;

/** Localeに依存しない小数点でraw/summary CSVを書く。 */
public final class CsvWriter {
    private CsvWriter() {}

    public static void writeRaw(Path path, List<RawResult> results) throws IOException {
        createParent(path);
        try (BufferedWriter writer = Files.newBufferedWriter(path); PrintWriter out = new PrintWriter(writer)) {
            out.println("networkType,networkInstance,phi,run,N,edgeCount,meanDegree,clusteringCoefficient,lambda,mu,observerCount,initialSeed,finalRecoveredCount,finalEpidemicFraction,peakInfectedCount,peakInfectedFraction,immunizedCount,epidemicDuration,infectionEvents,randomSeed,networkSeed,observerSeed");
            for (RawResult raw : results) {
                var s = raw.simulation();
                out.printf(Locale.ROOT,
                        "%s,%d,%.12f,%d,%d,%d,%.12f,%.12f,%.12f,%.12f,%d,%d,%d,%.12f,%d,%.12f,%d,%.12f,%d,%d,%d,%d%n",
                        raw.networkType(), raw.networkInstance(), raw.phi(), raw.run(), raw.n(), raw.edgeCount(),
                        raw.meanDegree(), raw.clusteringCoefficient(), raw.lambda(), raw.mu(), s.observerCount(),
                        s.initialSeed(), s.finalRecoveredCount(), s.finalEpidemicFraction(), s.peakInfectedCount(),
                        s.peakInfectedFraction(), s.immunizedCount(), s.epidemicDuration(),
                        s.numberOfInfectionEvents(), s.randomSeed(), raw.networkSeed(), raw.observerSeed());
            }
        }
    }

    public static void writeSummary(Path path, List<SummaryResult> results) throws IOException {
        createParent(path);
        try (BufferedWriter writer = Files.newBufferedWriter(path); PrintWriter out = new PrintWriter(writer)) {
            out.println("networkType,phi,runs,ciIndependentUnits,meanFinalEpidemicFraction,sdFinalEpidemicFraction,ci95LowerFinalEpidemicFraction,ci95UpperFinalEpidemicFraction,meanPeakInfectedFraction,meanImmunizedFraction,meanDuration");
            for (SummaryResult s : results) {
                out.printf(Locale.ROOT, "%s,%.12f,%d,%d,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",
                        s.networkType(), s.phi(), s.runs(), s.ciIndependentUnits(), s.meanFinalEpidemicFraction(),
                        s.sdFinalEpidemicFraction(), s.ci95LowerFinalEpidemicFraction(),
                        s.ci95UpperFinalEpidemicFraction(), s.meanPeakInfectedFraction(),
                        s.meanImmunizedFraction(), s.meanDuration());
            }
        }
    }

    private static void createParent(Path path) throws IOException {
        if (path.getParent() != null) Files.createDirectories(path.getParent());
    }
}
