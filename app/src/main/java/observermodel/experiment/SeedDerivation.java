package observermodel.experiment;

/** 実験の各乱数ストリームを、実行順に依存せずmaster seedから決定する。 */
public final class SeedDerivation {
    public static final long NETWORK = 0x4e4554574f524bL;
    public static final long OBSERVER = 0x4f425345525645L;
    public static final long EPIDEMIC = 0x45504944454d49L;

    private SeedDerivation() {}

    public static long derive(long masterSeed, long domain, long... coordinates) {
        long value = mix64(masterSeed ^ domain);
        for (long coordinate : coordinates) value = mix64(value ^ mix64(coordinate));
        return value;
    }

    /** SplittableRandomでも使われる高品質な64-bit mixing関数。 */
    private static long mix64(long z) {
        z = (z ^ (z >>> 30)) * 0xbf58476d1ce4e5b9L;
        z = (z ^ (z >>> 27)) * 0x94d049bb133111ebL;
        return z ^ (z >>> 31);
    }
}
