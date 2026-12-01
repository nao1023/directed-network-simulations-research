package observermodel.spir;

/** Read-only event hooks; implementations must not modify epidemic state or consume its RNG. */
public interface EpidemicEventListener {
    default void initialInfection(int node, byte state) {}
    default void transmission(int source, int target, byte sourceState, double time) {}
    default void onset(int node, double time) {}
    default void detection(int observer, int detectedCase, double time) {}
    default void quarantine(int node, double time) {}
}
