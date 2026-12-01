package observermodel.spir.network;

import java.util.SplittableRandom;

@FunctionalInterface
public interface LargeNetworkGenerator {
    CompactGraph generate(SplittableRandom random);
}
