package observermodel;

import observermodel.experiment.ExperimentConfig;
import observermodel.experiment.ExperimentRunner;

/** Takaguchi observer model比較実験のエントリポイント。 */
public final class Main {
    private Main() {}

    public static void main(String[] args) throws Exception {
        ExperimentConfig config = ExperimentConfig.fromArgs(args);
        System.out.printf("masterSeed=%d N=%d networkInstances=%d runsPerNetwork=%d observerPlacement=%s%n",
                config.masterSeed(), config.n(), config.networkInstances(), config.epidemicRunsPerNetwork(),
                config.fixedObserversPerNetworkPhi() ? "fixed per (network,phi)" : "per run");
        new ExperimentRunner(config).run();
    }
}
