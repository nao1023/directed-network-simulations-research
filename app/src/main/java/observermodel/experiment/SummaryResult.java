package observermodel.experiment;

public record SummaryResult(
        NetworkType networkType,
        double phi,
        int runs,
        int ciIndependentUnits,
        double meanFinalEpidemicFraction,
        double sdFinalEpidemicFraction,
        double ci95LowerFinalEpidemicFraction,
        double ci95UpperFinalEpidemicFraction,
        double meanPeakInfectedFraction,
        double meanImmunizedFraction,
        double meanDuration) {
}
