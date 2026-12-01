package observermodel.spir;

public record SpirResult(
        int finalRecoveredCount,
        double finalRecoveredFraction,
        int peakActiveInfectedCount,
        int immunizedCount,
        int activatedObserverCount,
        double duration,
        int initialSeed,
        long randomSeed) {
}
