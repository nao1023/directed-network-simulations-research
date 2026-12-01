package observermodel.spir.experiment;

import observermodel.experiment.NetworkType;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.EnumSet;
import java.util.HashMap;
import java.util.Map;
import java.util.Properties;

public record SpirExperimentConfig(
        int n, double meanDegree, int baM,
        double sirMu, double baselineAlpha,
        double phiLambda, double phiStart, double phiEnd, double phiStep,
        double lambdaStart, double lambdaFineEnd, double lambdaEnd,
        double lambdaFineStep, double lambdaCoarseStep,
        double[] lambdaSweepPhis,
        double[] alphaValues, double[] alphaSweepPhis, double alphaSweepLambda,
        boolean runAlphaSweep, boolean alphaSweepMatchTransmissibility,
        double clusteredC, long clusteredMaxAttempts,
        int runs, int parallelism, long masterSeed, Path outputDirectory,
        EnumSet<NetworkType> networks) {

    public static SpirExperimentConfig fromArgs(String[] args) {
        Map<String, String> values = new HashMap<>();
        for (String arg : args) {
            if (arg.startsWith("--config=")) load(values, Path.of(arg.substring(9)));
        }
        for (String arg : args) {
            if (arg.startsWith("--config=")) continue;
            if (!arg.startsWith("--") || !arg.contains("=")) {
                throw new IllegalArgumentException("expected --name=value: " + arg);
            }
            int equals = arg.indexOf('=');
            values.put(arg.substring(2, equals), arg.substring(equals + 1));
        }
        return new SpirExperimentConfig(
                integer(values, "n", 1_000_000), decimal(values, "meanDegree", 4),
                integer(values, "baM", 2), decimal(values, "sirMu", 1), decimal(values, "baselineAlpha", 2),
                decimal(values, "phiLambda", 1), decimal(values, "phiStart", 0),
                decimal(values, "phiEnd", 1), decimal(values, "phiStep", 0.01),
                decimal(values, "lambdaStart", 0), decimal(values, "lambdaFineEnd", 1),
                decimal(values, "lambdaEnd", 4), decimal(values, "lambdaFineStep", 0.02),
                decimal(values, "lambdaCoarseStep", 0.1),
                parseDoubles(values.getOrDefault("lambdaSweepPhis", "0.1,0.3")),
                parseDoubles(values.getOrDefault("alphaValues", "1.1,1.25,1.5,2,3,5,10,20")),
                parseDoubles(values.getOrDefault("alphaSweepPhis", "0.1,0.3")),
                decimal(values, "alphaSweepLambda", 1), bool(values, "runAlphaSweep", true),
                bool(values, "alphaSweepMatchTransmissibility", false),
                decimal(values, "clusteredC", 0.3),
                longValue(values, "clusteredMaxAttempts", 50_000_000L),
                integer(values, "runs", 1_000), integer(values, "parallelism", 8),
                longValue(values, "masterSeed", 987654321L),
                Path.of(values.getOrDefault("outputDir", "out/spir-n1000000")),
                parseNetworks(values.getOrDefault("networks", "ER,BA,CLUSTERED")));
    }

    public int phiCount() { return count(phiStart, phiEnd, phiStep); }
    public int lambdaCount() { return lambdaValues().length; }
    public double phiAt(int index) { return normalized(phiStart + index * phiStep); }
    public double lambdaAt(int index) { return lambdaValues()[index]; }

    public double[] lambdaValues() {
        int fineCount = count(lambdaStart, lambdaFineEnd, lambdaFineStep);
        int coarseCount = (int) Math.floor((lambdaEnd - lambdaFineEnd) / lambdaCoarseStep + 1e-9);
        double[] result = new double[fineCount + coarseCount];
        for (int i = 0; i < fineCount; i++) result[i] = normalized(lambdaStart + i * lambdaFineStep);
        for (int i = 1; i <= coarseCount; i++) result[fineCount + i - 1] = normalized(lambdaFineEnd + i * lambdaCoarseStep);
        return result;
    }

    /** SPIRのE[P]+E[I]をSIRのE[I]=1/sirMuに揃える。 */
    public double spirRecoveryRate(double alpha) {
        if (alpha <= sirMu) throw new IllegalArgumentException("alpha must be greater than sirMu");
        return 1.0 / (1.0 / sirMu - 1.0 / alpha);
    }

    /**
     * 平均総感染時間を揃えたSPIRで、SIR(alphaSweepLambda, sirMu)と
     * 1辺あたりtransmissibilityも一致させるSPIR側lambdaを返す。
     */
    public double spirLambdaMatchingSirTransmissibility(double alpha) {
        double muI = spirRecoveryRate(alpha);
        double noTransmissionProbability = sirMu / (sirMu + alphaSweepLambda);
        double excess = 1.0 / noTransmissionProbability - 1.0;
        return (-(alpha + muI)
                + Math.sqrt((alpha + muI) * (alpha + muI) + 4.0 * alpha * muI * excess)) / 2.0;
    }

    private static int count(double start, double end, double step) {
        return (int) Math.floor((end - start) / step + 1e-9) + 1;
    }
    private static double normalized(double value) { return Math.rint(value * 1e12) / 1e12; }
    private static void load(Map<String, String> values, Path path) {
        Properties properties = new Properties();
        try (var reader = Files.newBufferedReader(path)) { properties.load(reader); }
        catch (IOException error) { throw new UncheckedIOException(error); }
        for (String key : properties.stringPropertyNames()) values.put(key, properties.getProperty(key));
    }
    private static int integer(Map<String,String> map, String key, int fallback) {
        return Integer.parseInt(map.getOrDefault(key, Integer.toString(fallback)));
    }
    private static long longValue(Map<String,String> map, String key, long fallback) {
        return Long.parseLong(map.getOrDefault(key, Long.toString(fallback)));
    }
    private static double decimal(Map<String,String> map, String key, double fallback) {
        return Double.parseDouble(map.getOrDefault(key, Double.toString(fallback)));
    }
    private static boolean bool(Map<String,String> map, String key, boolean fallback) {
        return Boolean.parseBoolean(map.getOrDefault(key, Boolean.toString(fallback)));
    }
    private static double[] parseDoubles(String text) {
        String[] tokens = text.split(","); double[] values = new double[tokens.length];
        for (int i = 0; i < tokens.length; i++) values[i] = Double.parseDouble(tokens[i].trim());
        return values;
    }
    private static EnumSet<NetworkType> parseNetworks(String text) {
        EnumSet<NetworkType> result = EnumSet.noneOf(NetworkType.class);
        for (String token : text.split(",")) result.add(NetworkType.valueOf(token.trim().toUpperCase()));
        return result;
    }
}
