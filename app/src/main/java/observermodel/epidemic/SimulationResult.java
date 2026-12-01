package observermodel.epidemic;

/** 1回の流行シミュレーション結果。fractionの分母は常に全人口N。 */
public record SimulationResult(
        int finalRecoveredCount,
        double finalEpidemicFraction,
        int peakInfectedCount,
        double peakInfectedFraction,
        int immunizedCount,
        double epidemicDuration,
        int observerCount,
        int numberOfInfectionEvents,
        int initialSeed,
        long randomSeed) {
}
