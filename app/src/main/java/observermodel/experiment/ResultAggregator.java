package observermodel.experiment;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** network instanceをまたいでnetworkType×phiごとの統計を計算する。 */
public final class ResultAggregator {
    private record Key(NetworkType type, double phi) {}

    private ResultAggregator() {}

    public static List<SummaryResult> aggregate(List<RawResult> rawResults) {
        Map<Key, List<RawResult>> groups = new LinkedHashMap<>();
        for (RawResult result : rawResults) {
            groups.computeIfAbsent(new Key(result.networkType(), result.phi()), ignored -> new ArrayList<>())
                    .add(result);
        }
        List<SummaryResult> summaries = new ArrayList<>();
        for (var entry : groups.entrySet()) {
            List<RawResult> values = entry.getValue();
            int count = values.size();
            double meanFinal = values.stream().mapToDouble(r -> r.simulation().finalEpidemicFraction()).average().orElseThrow();
            double sumSquares = values.stream().mapToDouble(r -> {
                double deviation = r.simulation().finalEpidemicFraction() - meanFinal;
                return deviation * deviation;
            }).sum();
            // 全raw runに対する記述統計として標本標準偏差を出す。
            double sd = count > 1 ? Math.sqrt(sumSquares / (count - 1)) : 0.0;
            // 同じnetwork instance上のrunは同一グラフを共有し、無条件には独立でない。
            // 複数instanceがある場合はinstance平均を独立単位として95% CIを計算する。
            Map<Integer, List<RawResult>> byInstance = new LinkedHashMap<>();
            for (RawResult value : values) {
                byInstance.computeIfAbsent(value.networkInstance(), ignored -> new ArrayList<>()).add(value);
            }
            List<Double> ciValues = byInstance.size() > 1
                    ? byInstance.values().stream().map(instanceResults -> instanceResults.stream()
                            .mapToDouble(r -> r.simulation().finalEpidemicFraction()).average().orElseThrow()).toList()
                    : values.stream().map(r -> r.simulation().finalEpidemicFraction()).toList();
            double ciMean = ciValues.stream().mapToDouble(Double::doubleValue).average().orElseThrow();
            double ciSumSquares = ciValues.stream()
                    .mapToDouble(value -> (value - ciMean) * (value - ciMean)).sum();
            double ciSd = ciValues.size() > 1
                    ? Math.sqrt(ciSumSquares / (ciValues.size() - 1)) : 0.0;
            double halfWidth = studentTCritical95(ciValues.size() - 1)
                    * ciSd / Math.sqrt(ciValues.size());
            double meanPeak = values.stream().mapToDouble(r -> r.simulation().peakInfectedFraction()).average().orElseThrow();
            double meanImmunized = values.stream().mapToDouble(r -> r.simulation().immunizedCount() / (double) r.n()).average().orElseThrow();
            double meanDuration = values.stream().mapToDouble(r -> r.simulation().epidemicDuration()).average().orElseThrow();
            summaries.add(new SummaryResult(entry.getKey().type, entry.getKey().phi, count, ciValues.size(),
                    meanFinal, sd, Math.max(0, meanFinal - halfWidth), Math.min(1, meanFinal + halfWidth),
                    meanPeak, meanImmunized, meanDuration));
        }
        summaries.sort(Comparator.comparing(SummaryResult::networkType).thenComparingDouble(SummaryResult::phi));
        return summaries;
    }

    /** 両側95% Student-t臨界値。df>30は正規近似の1.96を使う。 */
    private static double studentTCritical95(int degreesOfFreedom) {
        if (degreesOfFreedom <= 0) return 0.0;
        double[] critical = {0, 12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365,
                2.306, 2.262, 2.228, 2.201, 2.179, 2.160, 2.145, 2.131, 2.120,
                2.110, 2.101, 2.093, 2.086, 2.080, 2.074, 2.069, 2.064, 2.060,
                2.056, 2.052, 2.048, 2.045, 2.042};
        return degreesOfFreedom <= 30 ? critical[degreesOfFreedom] : 1.96;
    }
}
