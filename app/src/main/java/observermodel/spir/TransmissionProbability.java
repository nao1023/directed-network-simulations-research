package observermodel.spir;

/** SIR/SPIRの1辺あたり感染確率と、その逆変換。 */
public final class TransmissionProbability {
    private TransmissionProbability() {}

    public static double sir(double lambda, double mu) {
        return lambda / (lambda + mu);
    }

    /** lambda1=lambda2=lambda, mu1=mu2=muの場合。 */
    public static double spir(double lambda, double mu) {
        double noTransmissionInOneStage = mu / (lambda + mu);
        return 1.0 - noTransmissionInOneStage * noTransmissionInOneStage;
    }

    public static double sirLambda(double probability, double mu) {
        validate(probability, mu);
        return mu * probability / (1.0 - probability);
    }

    public static double spirLambda(double probability, double mu) {
        validate(probability, mu);
        return mu * (1.0 / Math.sqrt(1.0 - probability) - 1.0);
    }

    /** λ1=λ2=λ、P→I rate=onset、I→R rate=recovery の一般形の逆変換。 */
    public static double spirLambda(double probability, double onset, double recovery) {
        validate(probability, onset);
        if (recovery <= 0) throw new IllegalArgumentException();
        // 1-P = onset/(λ+onset) * recovery/(λ+recovery) をλについて解く。
        double discriminant = (onset - recovery) * (onset - recovery)
                + 4.0 * onset * recovery / (1.0 - probability);
        return (-(onset + recovery) + Math.sqrt(discriminant)) / 2.0;
    }

    public static double spir(double lambda, double onset, double recovery) {
        if (lambda < 0 || onset <= 0 || recovery <= 0) throw new IllegalArgumentException();
        return 1.0 - onset / (lambda + onset) * recovery / (lambda + recovery);
    }

    private static void validate(double probability, double mu) {
        if (probability < 0 || probability >= 1 || mu <= 0) throw new IllegalArgumentException();
    }
}
