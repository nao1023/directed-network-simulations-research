package observermodel.experiment;

import observermodel.epidemic.SimulationResult;

public record RawResult(
        NetworkType networkType, int networkInstance, double phi, int run,
        int n, int edgeCount, double meanDegree, double clusteringCoefficient,
        double lambda, double mu, long networkSeed, long observerSeed,
        SimulationResult simulation) {
}
