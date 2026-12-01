package observermodel.epidemic;

public record SimulationParameters(double lambda, double mu, boolean debug) {
    public SimulationParameters {
        if (lambda < 0 || mu <= 0) throw new IllegalArgumentException("require lambda >= 0 and mu > 0");
    }

    public SimulationParameters(double lambda, double mu) {
        this(lambda, mu, false);
    }
}
