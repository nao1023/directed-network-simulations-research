package observermodel.network;

import java.util.SplittableRandom;

@FunctionalInterface
public interface NetworkGenerator {
    Graph generate(SplittableRandom random);
}
