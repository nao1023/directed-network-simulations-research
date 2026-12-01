package observermodel.observer;

import observermodel.network.Graph;
import java.util.SplittableRandom;

public interface ObserverPlacementStrategy {
    boolean[] place(Graph graph, double fraction, SplittableRandom random);
    String name();
}
