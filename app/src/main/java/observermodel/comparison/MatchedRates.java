package observermodel.comparison;

/** Recipient baseline edge transmissibility, without observation/intervention. */
public final class MatchedRates {
    private MatchedRates() {}
    public static double[] rates(double p,double lambdaRatio,double muRatio) {
        if(!Double.isFinite(p)||p<0||p>=1||!Double.isFinite(lambdaRatio)||lambdaRatio<=0
                ||!Double.isFinite(muRatio)||muRatio<=0)throw new IllegalArgumentException();
        double mu2=2/(1+muRatio),mu1=muRatio*mu2;
        double b=lambdaRatio*mu2+mu1,c=mu1*mu2*p/(1-p);
        double x=c==0?0:2*c/(b+Math.sqrt(b*b+4*lambdaRatio*c));
        return new double[]{lambdaRatio*x,x,mu1,mu2};
    }
    public static double probability(double l1,double l2,double m1,double m2) {
        return 1-m1/(m1+l1)*m2/(m2+l2);
    }
}
