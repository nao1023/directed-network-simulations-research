package observermodel.spir;

import observermodel.spir.experiment.SpirExperimentConfig;
import observermodel.spir.experiment.SpirExperimentRunner;

public final class SpirMain {
    private SpirMain() {}
    public static void main(String[] args) throws Exception {
        SpirExperimentConfig config = SpirExperimentConfig.fromArgs(args);
        System.out.printf("SIR/SPIR experiment N=%d runs=%d SIR-mu=%.3f baseline-alpha=%.3f%n",
                config.n(), config.runs(), config.sirMu(), config.baselineAlpha());
        new SpirExperimentRunner(config).run();
    }
}
