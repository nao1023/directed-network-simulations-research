package observermodel.observer;

import observermodel.epidemic.Node;
import observermodel.network.Graph;

/** detection delay等を後から差し替えられるようobserver介入を独立させる。 */
public interface ObserverIntervention {
    void onNewInfection(int newlyInfected, Graph graph, Node[] nodes, Immunizer immunizer);

    @FunctionalInterface
    interface Immunizer {
        void immunize(int node);
    }
}
