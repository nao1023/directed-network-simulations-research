package observermodel.experiment;

import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.EnumSet;
import java.util.List;
import java.util.Map;
import java.util.HashMap;
import java.util.Properties;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;

/** CLIから変更可能な全実験パラメータ。引数形式は --name=value。 */
public record ExperimentConfig(
        int n,
        double erMeanDegree,
        int baM,
        int regularDegree,
        double targetClustering,
        long maxRewireAttempts,
        double lambda,
        double mu,
        double phiStart,
        double phiEnd,
        double phiStep,
        int networkInstances,
        int epidemicRunsPerNetwork,
        long masterSeed,
        boolean fixedObserversPerNetworkPhi,
        boolean verboseRuns,
        Path outputDirectory,
        EnumSet<NetworkType> networkTypes) {

    public ExperimentConfig {
        if (n < 2 || erMeanDegree < 0 || erMeanDegree > n - 1
                || baM < 1 || baM >= n || regularDegree < 1 || regularDegree >= n
                || ((long) n * regularDegree) % 2 != 0) {
            throw new IllegalArgumentException("invalid network parameters");
        }
        if (targetClustering < 0 || targetClustering > 1 || maxRewireAttempts < 0) {
            throw new IllegalArgumentException("invalid clustering parameters");
        }
        if (lambda < 0 || mu <= 0) throw new IllegalArgumentException("require lambda>=0, mu>0");
        if (phiStart < 0 || phiEnd > 1 || phiStart > phiEnd || phiStep <= 0) {
            throw new IllegalArgumentException("invalid phi range");
        }
        if (networkInstances <= 0 || epidemicRunsPerNetwork <= 0) {
            throw new IllegalArgumentException("run counts must be positive");
        }
        networkTypes = EnumSet.copyOf(networkTypes);
    }

    /** 研究実行用の指定デフォルト。計算量が大きいため動作確認には --quick を使う。 */
    public static ExperimentConfig fromArgs(String[] args) {
        boolean quick = Arrays.asList(args).contains("--quick");
        Map<String, String> values = new HashMap<>();
        // propertiesを先に読み、後続のCLI引数で個別値を上書きできるようにする。
        for (String arg : args) {
            if (!arg.startsWith("--config=")) continue;
            Properties properties = new Properties();
            try (var reader = Files.newBufferedReader(Path.of(arg.substring("--config=".length())))) {
                properties.load(reader);
            } catch (IOException exception) {
                throw new UncheckedIOException("failed to read config: " + arg, exception);
            }
            for (String key : properties.stringPropertyNames()) values.put(key, properties.getProperty(key));
        }
        for (String arg : args) {
            if (arg.equals("--quick") || arg.startsWith("--config=")) continue;
            if (!arg.startsWith("--") || !arg.contains("=")) {
                throw new IllegalArgumentException("argument must be --name=value: " + arg);
            }
            int equals = arg.indexOf('=');
            values.put(arg.substring(2, equals), arg.substring(equals + 1));
        }

        var allowed = java.util.Set.of("n", "meanDegree", "baM", "regularDegree", "targetC",
                "maxAttempts", "lambda", "mu", "phiStart", "phiEnd", "phiStep",
                "networkInstances", "runs", "masterSeed", "observerPlacement", "verboseRuns",
                "outputDir", "networks");
        for (String key : values.keySet()) {
            if (!allowed.contains(key)) throw new IllegalArgumentException("unknown parameter: " + key);
        }

        int n = integer(values, "n", quick ? 1_000 : 10_000);
        String placementMode = values.getOrDefault("observerPlacement", "fixed");
        if (!placementMode.equalsIgnoreCase("fixed") && !placementMode.equalsIgnoreCase("per-run")) {
            throw new IllegalArgumentException("observerPlacement must be fixed or per-run");
        }
        return new ExperimentConfig(
                n,
                decimal(values, "meanDegree", 4.0),
                integer(values, "baM", 2),
                integer(values, "regularDegree", 4),
                decimal(values, "targetC", quick ? 0.20 : 0.50),
                longValue(values, "maxAttempts", quick ? 5_000_000L : 200_000_000L),
                decimal(values, "lambda", 1.0),
                decimal(values, "mu", 1.0),
                decimal(values, "phiStart", 0.0),
                decimal(values, "phiEnd", 0.30),
                decimal(values, "phiStep", quick ? 0.05 : 0.01),
                integer(values, "networkInstances", quick ? 2 : 10),
                integer(values, "runs", quick ? 10 : 1_000),
                longValue(values, "masterSeed", 123_456_789L),
                placementMode.equalsIgnoreCase("fixed"),
                Boolean.parseBoolean(values.getOrDefault("verboseRuns", "false")),
                Path.of(values.getOrDefault("outputDir", "out/observer-model")),
                parseNetworkTypes(values.getOrDefault("networks", "ER,BA,CLUSTERED")));
    }

    public List<Double> phiValues() {
        List<Double> result = new ArrayList<>();
        for (int i = 0; ; i++) {
            double phi = phiStart + i * phiStep;
            if (phi > phiEnd + 1e-12) break;
            // CSV表示とseed座標で浮動小数誤差を増幅しないよう12桁に正規化する。
            result.add(Math.rint(phi * 1e12) / 1e12);
        }
        return result;
    }

    private static EnumSet<NetworkType> parseNetworkTypes(String text) {
        EnumSet<NetworkType> types = EnumSet.noneOf(NetworkType.class);
        for (String token : text.split(",")) types.add(NetworkType.valueOf(token.trim().toUpperCase()));
        if (types.isEmpty()) throw new IllegalArgumentException("at least one network type is required");
        return types;
    }

    private static int integer(Map<String, String> map, String key, int fallback) {
        return Integer.parseInt(map.getOrDefault(key, Integer.toString(fallback)));
    }
    private static long longValue(Map<String, String> map, String key, long fallback) {
        return Long.parseLong(map.getOrDefault(key, Long.toString(fallback)));
    }
    private static double decimal(Map<String, String> map, String key, double fallback) {
        return Double.parseDouble(map.getOrDefault(key, Double.toString(fallback)));
    }
}
