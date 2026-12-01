package observermodel.spir;

import java.util.Arrays;

/** Exhaustive outcomes based on actual direct children, not escape from an ego neighborhood. */
public final class ObserverOutcomeClassifier implements EpidemicEventListener {
    public record Counts(int infectedObservers, int noTransmission, int childrenDidNotTransmit,
            int childrenTransmitted, int childTransmissionBeforeDetection,
            int childTransmissionAfterDetection, int afterDetectionOnly) {}
    private final boolean[] observers;
    private final int[] parent, infected, detected;
    private final boolean[] hasChild, childForwarded, before, after;
    private final double[] firstDetection, quarantineTime;
    private int infectedSize, detectedSize;

    public ObserverOutcomeClassifier(boolean[] observers) {
        this.observers = observers;
        int n = observers.length;
        parent = new int[n]; infected = new int[n]; detected = new int[n];
        hasChild = new boolean[n]; childForwarded = new boolean[n];
        before = new boolean[n]; after = new boolean[n];
        firstDetection = new double[n]; quarantineTime = new double[n];
        Arrays.fill(firstDetection, Double.POSITIVE_INFINITY);
    }

    public void reset() {
        for (int i=0; i<detectedSize; i++) firstDetection[detected[i]]=Double.POSITIVE_INFINITY;
        infectedSize=detectedSize=0;
    }

    private void register(int node,int source) {
        parent[node]=source;
        hasChild[node]=childForwarded[node]=before[node]=after[node]=false;
        quarantineTime[node]=Double.POSITIVE_INFINITY;
        infected[infectedSize++]=node;
    }

    @Override public void initialInfection(int node,byte state) { register(node,-1); }

    @Override public void transmission(int source,int target,byte sourceState,double time) {
        if (time>=quarantineTime[source]) throw new IllegalStateException("transmission after source quarantine");
        register(target,source);
        hasChild[source]=true;
        int observer=parent[source];
        if (observer>=0 && observers[observer]) {
            childForwarded[observer]=true;
            if (time<firstDetection[observer]) before[observer]=true;
            else after[observer]=true;
        }
    }

    @Override public void detection(int observer,int detectedCase,double time) {
        if (firstDetection[observer]==Double.POSITIVE_INFINITY) {
            firstDetection[observer]=time;detected[detectedSize++]=observer;
        }
    }

    @Override public void quarantine(int node,double time) { quarantineTime[node]=time; }

    public Counts finish() {
        int total=0,a=0,b=0,c=0,pre=0,post=0,postOnly=0;
        for (int i=0;i<infectedSize;i++) {
            int node=infected[i];if (!observers[node]) continue;
            total++;
            if (!hasChild[node]) a++;
            else if (!childForwarded[node]) b++;
            else c++;
            if (before[node]) pre++;
            if (after[node]) post++;
            if (after[node]&&!before[node]) postOnly++;
        }
        if(a+b+c!=total || pre+postOnly!=c) throw new IllegalStateException("non-exhaustive observer classification");
        return new Counts(total,a,b,c,pre,post,postOnly);
    }
}
