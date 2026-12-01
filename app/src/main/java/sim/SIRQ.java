package sim;

import sim.network.DirectedGraph;
import sim.network.topology.undirected.ER;
import sim.simulation.SIRQResult;
import sim.simulation.SIRQSimulator;
import sim.utils.ArrayUtils;

import java.nio.file.Path;
import java.util.Arrays;

/** 初めてでも実行しやすい、S1/S2-SIRQ シミュレーションの入口。 */
public final class SIRQ {
    private SIRQ() {}

    public static void main(String[] args) throws Exception {
        // まず小さめの ER（ランダム無向）ネットワークで動かす。
        // 値を変えたい場合は例: ./gradlew :app:runSIRQ --args="--nodes=5000 --s2=0.2"
        int nodes = intArg(args, "nodes", 1_000);
        double averageDegree = doubleArg(args, "degree", 8.0);
        double s2Ratio = probabilityArg(args, "s2", 0.10);
        double initialRatio = probabilityArg(args, "initial", 0.01);
        double lambda = doubleArg(args, "lambda", 0.40); // 1本の辺あたりの感染率
        double mu = doubleArg(args, "mu", 0.20);         // 感染者・隔離者の回復率
        double tMax = doubleArg(args, "tmax", 50.0);
        long seed = longArg(args, "seed", 42L);
        Path output = Path.of(stringArg(args, "output", "out/sirq/timeseries.csv"));

        DirectedGraph graph = ER.generateERFromKAve(nodes, averageDegree, seed);

        // 同じシャッフル済み配列の先頭から S2 と初期感染者を選び、両者は重ねない。
        int[] shuffled = new int[nodes];
        for (int i = 0; i < nodes; i++) shuffled[i] = i;
        ArrayUtils.shuffle(shuffled, seed + 1);
        int s2Number = (int) Math.round(nodes * s2Ratio);
        boolean[] isS2 = new boolean[nodes];
        for (int i = 0; i < s2Number; i++) isS2[shuffled[i]] = true;

        int initialNumber = Math.max(1, (int) Math.round(nodes * initialRatio));
        initialNumber = Math.min(initialNumber, nodes - s2Number);
        int[] initialInfected = Arrays.copyOfRange(shuffled, s2Number, s2Number + initialNumber);

        SIRQSimulator simulator = new SIRQSimulator(
                graph, lambda, lambda, mu, tMax, isS2, seed + 2);
        SIRQResult result = simulator.run(initialInfected);
        result.writeCsv(output);

        int last = result.times.size() - 1;
        System.out.printf("完了: N=%d, S2=%d, 初期感染者=%d%n", nodes, s2Number, initialNumber);
        System.out.printf("最終状態: S1=%d, S2=%d, I=%d, Q=%d, R=%d%n",
                result.s1.get(last), result.s2.get(last), result.infected.get(last),
                result.quarantined.get(last), result.recovered.get(last));
        System.out.println("CSV: " + output.toAbsolutePath());
    }

    private static String stringArg(String[] args, String name, String defaultValue) {
        String prefix = "--" + name + "=";
        for (String arg : args) if (arg.startsWith(prefix)) return arg.substring(prefix.length());
        return defaultValue;
    }

    private static int intArg(String[] args, String name, int defaultValue) {
        return Integer.parseInt(stringArg(args, name, Integer.toString(defaultValue)));
    }

    private static long longArg(String[] args, String name, long defaultValue) {
        return Long.parseLong(stringArg(args, name, Long.toString(defaultValue)));
    }

    private static double doubleArg(String[] args, String name, double defaultValue) {
        return Double.parseDouble(stringArg(args, name, Double.toString(defaultValue)));
    }

    private static double probabilityArg(String[] args, String name, double defaultValue) {
        double value = doubleArg(args, name, defaultValue);
        if (value < 0 || value > 1) throw new IllegalArgumentException(name + " must be in [0, 1]");
        return value;
    }
}
