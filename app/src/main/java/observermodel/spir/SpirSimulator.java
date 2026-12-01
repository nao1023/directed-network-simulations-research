package observermodel.spir;

import observermodel.spir.network.CompactGraph;

import java.util.Arrays;
import java.util.SplittableRandom;

/** exact Gillespie法によるSIR/SPIR。全感染可能辺をarc単位で一様選択する。 */
public final class SpirSimulator {
    public static final byte SUSCEPTIBLE = 0;
    public static final byte PRESYMPTOMATIC = 1;
    public static final byte INFECTED = 2;
    public static final byte RECOVERED = 3;
    public static final byte IMMUNIZED = 4;

    private final CompactGraph graph;
    private final byte[] state;
    private final int[] pNodes;
    private final int[] pPosition;
    private final int[] iNodes;
    private final int[] iPosition;
    private final int[] transmissionArcs;
    private final int[] arcPosition;
    private final boolean[] activatedObserver;
    private final boolean[] quarantined;
    private final int[] touchedNodes;
    private final int[] activatedNodes;
    private int touchedSize, activatedSize;
    private int pSize, iSize, transmissionSize;
    private int recovered, immunized, activatedCount, peak;
    private SplittableRandom random;
    private boolean[] observers;
    private boolean observerInterventionEnabled;
    private boolean observerCanBeInfected;
    private boolean observerSelfProtection;
    private boolean excludeObserverSeeds;
    private boolean quarantineInfectedNeighbors;
    private int quarantinedInfectedCount;
    private int recoveredObserverCount;
    private EpidemicEventListener eventListener;
    private boolean observerTransmissionEnabled;
    private double simulationTime;

    public SpirSimulator(CompactGraph graph) {
        this.graph = graph;
        int n = graph.size();
        state = new byte[n];
        pNodes = new int[n]; pPosition = new int[n];
        iNodes = new int[n]; iPosition = new int[n];
        transmissionArcs = new int[graph.numberOfArcs()];
        arcPosition = new int[graph.numberOfArcs()];
        Arrays.fill(arcPosition, -1);
        activatedObserver = new boolean[n];
        quarantined = new boolean[n];
        touchedNodes = new int[n];
        activatedNodes = new int[n];
    }

    public SpirResult simulate(ModelType model, boolean[] observers, double lambda,
            double mu, double alpha, long seed) {
        return simulate(model, observers, lambda, mu, alpha, seed, 1);
    }

    /** 初期感染者数を指定する版。observer以外から重複なしで選ぶ。 */
    public SpirResult simulate(ModelType model, boolean[] observers, double lambda,
            double mu, double alpha, long seed, int initialInfectedCount) {
        return simulateInternal(model, observers, lambda, mu, alpha, seed, true,
                initialInfectedCount);
    }

    /** Variant where observer nodes are also valid infection targets. */
    public SpirResult simulate(ModelType model, boolean[] observers, double lambda,
            double mu, double alpha, long seed, int initialInfectedCount,
            boolean observerCanBeInfected) {
        return simulateInternal(model, observers, lambda, mu, alpha, seed, true,
                initialInfectedCount, observerCanBeInfected);
    }

    /** SIR audit variant: separate susceptibility, immediate self-protection and seed eligibility.
     * Existing SIR/SPIR overloads retain their historical behavior.
     */
    public SpirResult simulateSirObserverVariant(boolean[] observers, double lambda, double mu,
            long seed, boolean observerCanBeInfected, boolean observerSelfProtection,
            boolean excludeObserverSeeds) {
        return simulateInternal(ModelType.SIR, observers, lambda, mu, 1, seed, true, 1,
                observerCanBeInfected, observerSelfProtection, excludeObserverSeeds);
    }

    /** Reactive observers: allow P-stage infection, but immediately protect themselves
     * and quarantine all other neighbors when an adjacent case becomes I.
     * Quarantined P/I retain their disease clocks and count in final R, but cannot transmit.
     * Quarantined cases remain observable on the fixed surveillance graph at onset.
     * The common initial seed is selected outside the observer set for both models.
     */
    public SpirResult simulateReactiveObservers(ModelType model, boolean[] observers,
            double lambda, double mu, double alpha, long seed) {
        return simulateInternal(model, observers, lambda, mu, alpha, seed, true, 1,
                true, true, true, true);
    }

    /** Instrumented version of the same model, optionally blocking only observer outgoing infection. */
    public SpirResult simulateReactiveObserversDiagnostic(ModelType model, boolean[] observers,
            double lambda, double mu, double alpha, long seed, EpidemicEventListener listener,
            boolean observerTransmissionEnabled) {
        return simulateReactiveObserversDiagnostic(model, observers, lambda, mu, alpha, seed,
                listener, observerTransmissionEnabled, 1);
    }

    /** Multiple simultaneous initial cases; event hooks record every selected seed. */
    public SpirResult simulateReactiveObserversDiagnostic(ModelType model, boolean[] observers,
            double lambda, double mu, double alpha, long seed, EpidemicEventListener listener,
            boolean observerTransmissionEnabled, int initialInfectedCount) {
        return simulateInternal(model, observers, lambda, mu, alpha, seed, true, initialInfectedCount,
                true, true, true, true, listener, observerTransmissionEnabled);
    }

    /** SIRのランダムnode vaccination用。protected nodeは感染しないがobserver介入は行わない。 */
    public SpirResult simulateSirVaccination(boolean[] protectedNodes, double lambda,
            double mu, long seed) {
        return simulateInternal(ModelType.SIR, protectedNodes, lambda, mu, 1.0, seed, false, 1);
    }

    private SpirResult simulateInternal(ModelType model, boolean[] observers, double lambda,
            double mu, double alpha, long seed, boolean observerInterventionEnabled,
            int initialInfectedCount) {
        return simulateInternal(model, observers, lambda, mu, alpha, seed,
                observerInterventionEnabled, initialInfectedCount, false);
    }

    private SpirResult simulateInternal(ModelType model, boolean[] observers, double lambda,
            double mu, double alpha, long seed, boolean observerInterventionEnabled,
            int initialInfectedCount, boolean observerCanBeInfected) {
        return simulateInternal(model, observers, lambda, mu, alpha, seed,
                observerInterventionEnabled, initialInfectedCount, observerCanBeInfected, false, false);
    }

    private SpirResult simulateInternal(ModelType model, boolean[] observers, double lambda,
            double mu, double alpha, long seed, boolean observerInterventionEnabled,
            int initialInfectedCount, boolean observerCanBeInfected,
            boolean observerSelfProtection, boolean excludeObserverSeeds) {
        return simulateInternal(model, observers, lambda, mu, alpha, seed,
                observerInterventionEnabled, initialInfectedCount, observerCanBeInfected,
                observerSelfProtection, excludeObserverSeeds, false);
    }

    private SpirResult simulateInternal(ModelType model, boolean[] observers, double lambda,
            double mu, double alpha, long seed, boolean observerInterventionEnabled,
            int initialInfectedCount, boolean observerCanBeInfected,
            boolean observerSelfProtection, boolean excludeObserverSeeds,
            boolean quarantineInfectedNeighbors) {
        return simulateInternal(model, observers, lambda, mu, alpha, seed,
                observerInterventionEnabled, initialInfectedCount, observerCanBeInfected,
                observerSelfProtection, excludeObserverSeeds, quarantineInfectedNeighbors, null, true);
    }

    private SpirResult simulateInternal(ModelType model, boolean[] observers, double lambda,
            double mu, double alpha, long seed, boolean observerInterventionEnabled,
            int initialInfectedCount, boolean observerCanBeInfected,
            boolean observerSelfProtection, boolean excludeObserverSeeds,
            boolean quarantineInfectedNeighbors, EpidemicEventListener eventListener,
            boolean observerTransmissionEnabled) {
        if (observers.length != graph.size() || !Double.isFinite(lambda) || lambda < 0
                || !Double.isFinite(mu) || mu <= 0 || !Double.isFinite(alpha) || alpha <= 0
                || initialInfectedCount <= 0) {
            throw new IllegalArgumentException("invalid simulation parameters");
        }
        this.observerInterventionEnabled = observerInterventionEnabled;
        this.observerCanBeInfected = observerCanBeInfected;
        this.observerSelfProtection = observerSelfProtection;
        this.excludeObserverSeeds = excludeObserverSeeds;
        this.quarantineInfectedNeighbors = quarantineInfectedNeighbors;
        this.eventListener = eventListener;
        this.observerTransmissionEnabled = observerTransmissionEnabled;
        simulationTime = 0;
        reset(observers, seed);
        int[] initial = chooseInitialSeeds(initialInfectedCount);
        if (initial == null) return result(-1, seed, 0.0);
        for (int node : initial) {
            if (eventListener != null) eventListener.initialInfection(node,
                    model == ModelType.SIR ? INFECTED : PRESYMPTOMATIC);
            // 複数の初期感染者を先に全員I/Pへ設定する。
            // 途中でobserverを発動すると、未設定の初期感染者を誤ってIMMUNIZEDにするため。
            if (model == ModelType.SIR) infectAsI(node, false); else infectAsP(node);
        }
        if (model == ModelType.SIR && observerInterventionEnabled) {
            for (int node : initial) activateAdjacentObservers(node);
        }
        peak = initial.length;
        double time = 0.0;

        while (pSize + iSize > 0) {
            double transmissionRate = lambda * transmissionSize;
            double onsetRate = model == ModelType.SPIR ? alpha * pSize : 0.0;
            double recoveryRate = mu * iSize;
            double totalRate = transmissionRate + onsetRate + recoveryRate;
            if (totalRate <= 0) throw new IllegalStateException("positive-rate epidemic became stuck");
            time += -Math.log1p(-random.nextDouble()) / totalRate;
            simulationTime = time;
            double choice = random.nextDouble() * totalRate;
            if (choice < transmissionRate) {
                int arc = transmissionArcs[random.nextInt(transmissionSize)];
                int target = graph.neighborAtArc(arc);
                if (eventListener != null) {
                    int source = graph.neighborAtArc(graph.reverseArc(arc));
                    eventListener.transmission(source, target, state[source], time);
                }
                if (model == ModelType.SIR) infectAsI(target); else infectAsP(target);
            } else if (choice < transmissionRate + onsetRate) {
                int node = pNodes[random.nextInt(pSize)];
                if (eventListener != null) eventListener.onset(node, time);
                becomeSymptomatic(node);
            } else {
                int node = iNodes[random.nextInt(iSize)];
                recover(node);
            }
            peak = Math.max(peak, pSize + iSize);
        }
        return result(initial[0], seed, time);
    }

    private void reset(boolean[] observers, long seed) {
        if (transmissionSize != 0 || pSize != 0 || iSize != 0) {
            throw new IllegalStateException("previous epidemic did not terminate cleanly");
        }
        this.observers = observers;
        this.random = new SplittableRandom(seed);
        // N=1,000,000を100万run規模で回すため、毎run全Nを初期化しない。
        // 前runでS以外になったnodeと発動observerだけを記録し、変更箇所のみ戻す。
        for (int i = 0; i < touchedSize; i++) {
            state[touchedNodes[i]] = SUSCEPTIBLE;
            quarantined[touchedNodes[i]] = false;
        }
        for (int i = 0; i < activatedSize; i++) activatedObserver[activatedNodes[i]] = false;
        touchedSize = activatedSize = 0;
        recovered = immunized = activatedCount = peak = 0;
        quarantinedInfectedCount = recoveredObserverCount = 0;
    }

    private int[] chooseInitialSeeds(int count) {
        // Single-seed runs avoid scanning all N nodes. This consumes the identical
        // rejection-sampling RNG sequence as before. Check an empty eligible set
        // only after repeated rejections, so all-observer inputs still terminate.
        if (count == 1) {
            int rejected = 0;
            while (true) {
                int node = random.nextInt(graph.size());
                if ((observerCanBeInfected && !excludeObserverSeeds) || !observers[node]) return new int[] {node};
                if (++rejected == 32) {
                    boolean available = false;
                    for (boolean observer : observers) if (!observer) { available = true; break; }
                    if (!available) return null;
                }
            }
        }
        int available = 0;
        for (boolean value : observers) if ((observerCanBeInfected && !excludeObserverSeeds) || !value) available++;
        if (count > available) return null;
        int[] seeds = new int[count];
        for (int i = 0; i < count; i++) {
            int node;
            boolean duplicate;
            do {
                node = random.nextInt(graph.size());
                duplicate = (!observerCanBeInfected || excludeObserverSeeds) && observers[node];
                for (int j = 0; j < i && !duplicate; j++) duplicate = seeds[j] == node;
            } while (duplicate);
            seeds[i] = node;
        }
        return seeds;
    }

    private void infectAsP(int node) {
        validateSusceptibleTarget(node);
        state[node] = PRESYMPTOMATIC;
        touchedNodes[touchedSize++] = node;
        pPosition[node] = pSize;
        pNodes[pSize++] = node;
        updateEdgesAfterSusceptibleBecomesInfectious(node);
        // Pは感染性を持つがobserverから不可視なので、ここでは介入しない。
    }

    private void infectAsI(int node) {
        infectAsI(node, true);
    }

    private void infectAsI(int node, boolean activateObserver) {
        validateSusceptibleTarget(node);
        state[node] = INFECTED;
        touchedNodes[touchedSize++] = node;
        iPosition[node] = iSize;
        iNodes[iSize++] = node;
        // Immediate self-protection precedes the next stochastic event. Do this before
        // adding outgoing SI arcs so protected and reactive modes share arc ordering.
        if (observerInterventionEnabled && observerSelfProtection) {
            for (int arc = graph.arcStart(node); arc < graph.arcEnd(node); arc++) {
                int observer = graph.neighborAtArc(arc);
                if (observers[observer] && isInfectableSusceptible(observer)) immunize(observer);
            }
        }
        updateEdgesAfterSusceptibleBecomesInfectious(node);
        if (observerInterventionEnabled && activateObserver) activateAdjacentObservers(node);
    }

    private void becomeSymptomatic(int node) {
        if (state[node] != PRESYMPTOMATIC) throw new IllegalStateException("onset for non-P node");
        removeP(node);
        state[node] = INFECTED;
        iPosition[node] = iSize;
        iNodes[iSize++] = node;
        // PもIも同じλで感染させるためtransmission arcは変更不要。
        activateAdjacentObservers(node);
    }

    private void updateEdgesAfterSusceptibleBecomesInfectious(int node) {
        for (int arc = graph.arcStart(node); arc < graph.arcEnd(node); arc++) {
            int neighbor = graph.neighborAtArc(arc);
            if (isTransmitting(neighbor)) removeTransmission(graph.reverseArc(arc));
            else if (isInfectableSusceptible(neighbor)
                    && (observerTransmissionEnabled || !observers[node])) addTransmission(arc);
        }
    }

    private void activateAdjacentObservers(int newlySymptomatic) {
        for (int arc = graph.arcStart(newlySymptomatic); arc < graph.arcEnd(newlySymptomatic); arc++) {
            int observer = graph.neighborAtArc(arc);
            if (!observers[observer]) continue;
            if (eventListener != null) eventListener.detection(observer, newlySymptomatic, simulationTime);
            if (observerSelfProtection) protectOrQuarantine(observer);
            if (!activatedObserver[observer]) {
                activatedObserver[observer] = true;
                activatedNodes[activatedSize++] = observer;
                activatedCount++;
            }
            for (int observerArc = graph.arcStart(observer);
                    observerArc < graph.arcEnd(observer); observerArc++) {
                int candidate = graph.neighborAtArc(observerArc);
                if (candidate != newlySymptomatic) protectOrQuarantine(candidate);
            }
        }
    }

    private void protectOrQuarantine(int node) {
        if (isInfectableSusceptible(node)) {
            immunize(node);
        } else if (quarantineInfectedNeighbors && isInfectious(state[node])
                && !quarantined[node]) {
            // Remove the outgoing infection hazard immediately. P->I and I->R
            // clocks continue, so isolation never erases an established infection.
            for (int arc = graph.arcStart(node); arc < graph.arcEnd(node); arc++) {
                removeTransmission(arc);
            }
            quarantined[node] = true;
            if (eventListener != null) eventListener.quarantine(node, simulationTime);
            quarantinedInfectedCount++;
        }
    }

    private void immunize(int node) {
        state[node] = IMMUNIZED;
        touchedNodes[touchedSize++] = node;
        immunized++;
        for (int arc = graph.arcStart(node); arc < graph.arcEnd(node); arc++) {
            int neighbor = graph.neighborAtArc(arc);
            if (isTransmitting(neighbor)) removeTransmission(graph.reverseArc(arc));
        }
    }

    private void recover(int node) {
        if (state[node] != INFECTED) throw new IllegalStateException("recovery for non-I node");
        for (int arc = graph.arcStart(node); arc < graph.arcEnd(node); arc++) {
            if (isInfectableSusceptible(graph.neighborAtArc(arc))) removeTransmission(arc);
        }
        removeI(node);
        state[node] = RECOVERED;
        recovered++;
        if (observers[node]) recoveredObserverCount++;
    }

    private void addTransmission(int arc) {
        if (arcPosition[arc] >= 0) return;
        arcPosition[arc] = transmissionSize;
        transmissionArcs[transmissionSize++] = arc;
    }

    private void removeTransmission(int arc) {
        int position = arcPosition[arc];
        if (position < 0) return;
        int lastArc = transmissionArcs[--transmissionSize];
        if (position < transmissionSize) {
            transmissionArcs[position] = lastArc;
            arcPosition[lastArc] = position;
        }
        arcPosition[arc] = -1;
    }

    private void removeP(int node) {
        int position = pPosition[node];
        int last = pNodes[--pSize];
        if (position < pSize) { pNodes[position] = last; pPosition[last] = position; }
    }

    private void removeI(int node) {
        int position = iPosition[node];
        int last = iNodes[--iSize];
        if (position < iSize) { iNodes[position] = last; iPosition[last] = position; }
    }

    private void validateSusceptibleTarget(int node) {
        if (!isInfectableSusceptible(node)) throw new IllegalStateException("invalid infection target");
    }

    private boolean isInfectableSusceptible(int node) {
        return (observerCanBeInfected || !observers[node]) && state[node] == SUSCEPTIBLE;
    }

    private boolean isTransmitting(int node) {
        return isInfectious(state[node]) && !quarantined[node];
    }

    private static boolean isInfectious(byte value) {
        return value == PRESYMPTOMATIC || value == INFECTED;
    }

    private SpirResult result(int initial, long seed, double duration) {
        if (pSize != 0 || iSize != 0 || transmissionSize != 0) {
            throw new IllegalStateException("nonempty active sets at termination");
        }
        return new SpirResult(recovered, recovered / (double) graph.size(), peak,
                immunized, activatedCount, duration, initial, seed);
    }

    public byte stateAt(int node) { return state[node]; }
    public boolean isQuarantined(int node) { return quarantined[node]; }
    public int quarantinedInfectedCount() { return quarantinedInfectedCount; }
    public int recoveredObserverCount() { return recoveredObserverCount; }
}
