package observermodel.spir.experiment;

import observermodel.experiment.NetworkType;
import observermodel.experiment.SeedDerivation;
import observermodel.network.RandomRegularGenerator;
import observermodel.replication.GraphAnalysis;
import observermodel.spir.network.CompactGraph;
import observermodel.spir.network.LargeBAGenerator;
import observermodel.spir.network.LargeERGenerator;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;
import java.util.SplittableRandom;

/** 実験と同じnetworkについて、局所木近似の分岐過程から転移点を計算する。 */
public final class BranchingThresholdMain {
    private static final long MASTER = 20261023L;
    private static final double[] PHIS = {0.05, 0.10, 0.30};

    private BranchingThresholdMain() {}

    public static void main(String[] args) throws Exception {
        int n = args.length == 0 ? 100_000 : Integer.parseInt(args[0]);
        Path output = Path.of("copy/psir_pspir_observers_n" + n + "/branching_thresholds.csv");
        Files.createDirectories(output.getParent());
        try (PrintWriter csv = new PrintWriter(Files.newBufferedWriter(output))) {
            csv.println("networkType,N,meanDegree,meanSquaredDegree,meanExcessDegree,phi,criticalP");
            calculate("ER", new LargeERGenerator(n, 4).generate(new SplittableRandom(
                    SeedDerivation.derive(MASTER, SeedDerivation.NETWORK, NetworkType.ER.ordinal()))), csv);
            calculate("BA", new LargeBAGenerator(n, 2).generate(new SplittableRandom(
                    SeedDerivation.derive(MASTER, SeedDerivation.NETWORK, NetworkType.BA.ordinal()))), csv);
            calculate("RR", GraphAnalysis.compact(new RandomRegularGenerator(n, 4).generate(
                    new SplittableRandom(SeedDerivation.derive(MASTER, SeedDerivation.NETWORK, 2)))), csv);
        }
        System.out.println(output.toAbsolutePath());
    }

    private static void calculate(String label, CompactGraph graph, PrintWriter csv) {
        double sum = 0.0, sumSquared = 0.0;
        for (int node = 0; node < graph.size(); node++) {
            double degree = graph.degree(node);
            sum += degree;
            sumSquared += degree * degree;
        }
        double mean = sum / graph.size();
        double meanSquared = sumSquared / graph.size();
        double meanExcess = (meanSquared - mean) / mean;
        for (double phi : PHIS) {
            // random observerは感染不能nodeなので、到達先がnon-observerである確率は1-phi。
            // 初期分岐の再生数 (1-phi)*P*meanExcess=1 を解く。
            double criticalP = 1.0 / ((1.0 - phi) * meanExcess);
            csv.printf(Locale.ROOT, "%s,%d,%.12f,%.12f,%.12f,%.12f,%.12f%n",
                    label, graph.size(), mean, meanSquared, meanExcess, phi, criticalP);
        }
    }
}
