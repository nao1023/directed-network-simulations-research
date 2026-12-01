package observermodel.observer;

import observermodel.epidemic.Node;
import observermodel.epidemic.State;
import observermodel.network.Graph;

/** Takaguchi et al. (2014) の即時observer rule。 */
public final class TakaguchiObserverIntervention implements ObserverIntervention {
    @Override
    public void onNewInfection(int newlyInfected, Graph graph, Node[] nodes, Immunizer immunizer) {
        // 新規感染者jに隣接するobserverをすべて発動する。一人目による状態変更後も
        // 残りobserverを処理するので、observer近傍の重なりがあっても正しく動く。
        for (int observerId : graph.neighbors(newlyInfected)) {
            Node observer = nodes[observerId];
            if (!observer.observer()) continue;
            observer.activateObserver();
            for (int candidate : graph.neighbors(observerId)) {
                // 感染を検知させたj自身はIのまま。既感染・回復・免疫済みも変更しない。
                if (candidate != newlyInfected
                        && !nodes[candidate].observer()
                        && nodes[candidate].state() == State.SUSCEPTIBLE) {
                    immunizer.immunize(candidate);
                }
            }
        }
    }
}
