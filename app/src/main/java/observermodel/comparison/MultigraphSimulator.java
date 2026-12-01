package observermodel.comparison;

import observermodel.spir.network.CompactGraph;
import java.util.*;

/** Exact CTMC by uniform infection proposals and rejection thinning. Disease and quarantine are separate. */
public final class MultigraphSimulator {
    public enum Policy { NONE, QUARANTINE, HALF_QUARANTINE, ADVICE, TWO_STAGE, RADIUS_TWO }
    public record Result(int recovered, int nonQuarantinedRecovered, int transmissions,
                         int infectedObservers, int detections,
                         int selfDetections, int uniqueActivated, int warned, int quarantineCount,
                         int peak, double duration, int[] initialNodes) {}
    public interface Listener {
        default void initial(int node, int state) {}
        default void infection(int source, int target, double time) {}
        default void detection(int observer, int trigger, double time) {}
        default void quarantine(int node, int state, double time) {}
        default void advice(int node, int count, double time) {}
        default void afterEvent(double time) {}
    }
    private static final int S=0, P=1, I=2, R=3;
    private final CompactGraph graph;
    private final int[] personOffsets, personNeighbors;
    private final byte[] state;
    private final boolean[] quarantined, activated;
    private final int[] advice, touched, mark, pNodes, pPos, iNodes, iPos, arcs, arcPos;
    private int touchedSize, stamp, pSize, iSize, arcSize;
    private final int[][] radiusTwo;
    private final int[] ballSeen, ballQueue, secondaryQueue, secondarySeen;
    private final byte[] firstCause;
    private int ballStamp,secondaryStamp,secondarySize,secondaryActivations;
    private boolean primaryIsolation,secondaryIsolation,deferSecondary;
    public int secondaryActivations(){return secondaryActivations;}
    public int firstQuarantineCauseAt(int u){return firstCause[u];}
    private int[] ball(int u){
        if(radiusTwo[u]!=null)return radiusTwo[u];
        if(++ballStamp==Integer.MAX_VALUE){Arrays.fill(ballSeen,0);ballStamp=1;}
        int count=0;ballSeen[u]=ballStamp;ballQueue[count++]=u;
        for(int a=personOffsets[u];a<personOffsets[u+1];a++){int v=personNeighbors[a];if(ballSeen[v]!=ballStamp){ballSeen[v]=ballStamp;ballQueue[count++]=v;}}
        int first=count;
        for(int j=1;j<first;j++){int v=ballQueue[j];for(int a=personOffsets[v];a<personOffsets[v+1];a++){int w=personNeighbors[a];if(ballSeen[w]!=ballStamp){ballSeen[w]=ballStamp;ballQueue[count++]=w;}}}
        int[] out=Arrays.copyOf(ballQueue,count);Arrays.sort(out);return radiusTwo[u]=out;
    }
    private void flushSecondary(){
        primaryIsolation=false;secondaryIsolation=true;
        for(int j=0;j<secondarySize;j++){int o=secondaryQueue[j];secondaryActivations++;isolate(o);for(int a=personOffsets[o];a<personOffsets[o+1];a++)isolate(personNeighbors[a]);}
        secondarySize=0;secondaryIsolation=false;
    }
    private void newBatch(){secondarySize=0;if(++secondaryStamp==Integer.MAX_VALUE){Arrays.fill(secondarySeen,0);secondaryStamp=1;}}

    private int recovered, nonQuarantinedRecovered, transmissions, infectedObservers, detections, selfDetections, uniqueActivated, warned, quarantineCount, peak;
    private double time;
    private boolean spir;
    private boolean[] observers;
    private int eligibleCount;
    private Policy policy;
    private SplittableRandom random;
    private Listener listener;

    public MultigraphSimulator(CompactGraph graph) {
        this.graph=graph;int n=graph.size();radiusTwo=new int[n][];ballSeen=new int[n];ballQueue=new int[n];secondaryQueue=new int[n];secondarySeen=new int[n];firstCause=new byte[n];state=new byte[n];quarantined=new boolean[n];activated=new boolean[n];
        advice=new int[n];touched=new int[n];mark=new int[n];pNodes=new int[n];pPos=new int[n];iNodes=new int[n];iPos=new int[n];
        int[] seen = new int[n], unique = new int[graph.numberOfArcs()];
        personOffsets = new int[n + 1]; int size = 0;
        for (int u = 0; u < n; u++) {
            for (int arc = graph.arcStart(u); arc < graph.arcEnd(u); arc++) {
                int v = graph.neighborAtArc(arc);
                if (v != u && seen[v] != u + 1) { seen[v] = u + 1; unique[size++] = v; }
            }
            personOffsets[u + 1] = size;
        }
        personNeighbors = Arrays.copyOf(unique, size);
        arcs=new int[graph.numberOfArcs()];arcPos=new int[graph.numberOfArcs()];Arrays.fill(arcPos,-1);
    }
    public Result simulate(boolean spir, boolean[] observers, Policy policy, double lambda1, double lambda2,
                           double mu1, double mu2, int initialCount, long seed, Listener listener) {
        if(observers.length!=graph.size() || initialCount<1 || !Double.isFinite(lambda1)||!Double.isFinite(lambda2)
                ||lambda1<0||lambda2<0||!Double.isFinite(mu1)||!Double.isFinite(mu2)||mu1<=0||mu2<=0)
            throw new IllegalArgumentException("invalid parameters");
        if(this.observers!=observers){eligibleCount=0;for(boolean value:observers)if(!value)eligibleCount++;}
        if(initialCount>eligibleCount)throw new IllegalArgumentException("not enough non-observers");
        reset();this.spir=spir;this.observers=observers;this.policy=policy;this.random=new SplittableRandom(seed);this.listener=listener;
        int[] seeds=new int[initialCount];
        for(int j=0;j<initialCount;) {
            int node=random.nextInt(graph.size());if(observers[node]||state[node]!=S)continue;
            seeds[j++]=node;infect(node,spir?P:I);
            if(listener!=null)listener.initial(node,state[node]);
        }
        // All simultaneous seeds are already infectious before any deterministic intervention.
        if(!spir){newBatch();deferSecondary=true;for(int node:seeds)recognize(node);deferSecondary=false;if(policy==Policy.TWO_STAGE)flushSecondary();}
        peak=pSize+iSize;
        if(listener!=null)listener.afterEvent(time);
        double maximum=Math.max(lambda1,lambda2);
        while(pSize+iSize>0) {
            double proposal=maximum*arcSize,onset=spir?mu1*pSize:0,recovery=mu2*iSize,total=proposal+onset+recovery;
            if(!(total>0)||!Double.isFinite(total))throw new IllegalStateException("invalid event rate");
            time+=-Math.log1p(-random.nextDouble())/total;
            double choice=random.nextDouble()*total;
            if(choice<proposal) {
                int arc=arcs[random.nextInt(arcSize)],target=graph.neighborAtArc(arc),source=graph.neighborAtArc(graph.reverseArc(arc));
                double rate=state[source]==P?lambda1:lambda2;
                double acceptance=rate/maximum*Math.scalb(1.0,-Math.min(advice[target],1075));
                if(random.nextDouble()<acceptance) {
                    if(quarantined[source]||quarantined[target]||state[target]!=S)throw new IllegalStateException("invalid transmission");
                    if(listener!=null)listener.infection(source,target,time);
                    infect(target,spir?P:I);transmissions++;
                    if(!spir)recognize(target);
                }
            } else if(choice<proposal+onset) {
                int node=pNodes[random.nextInt(pSize)];removeP(node);state[node]=I;addI(node);recognize(node);
            } else {
                int node=iNodes[random.nextInt(iSize)];removeI(node);state[node]=R;recovered++;
                if(!quarantined[node])nonQuarantinedRecovered++;
                for(int arc=graph.arcStart(node);arc<graph.arcEnd(node);arc++)removeArc(arc);
            }
            peak=Math.max(peak,pSize+iSize);
            if(listener!=null)listener.afterEvent(time);
        }
        if(arcSize!=0||recovered!=initialCount+transmissions||nonQuarantinedRecovered<0
                ||nonQuarantinedRecovered>recovered)throw new IllegalStateException("epidemic accounting");
        return new Result(recovered,nonQuarantinedRecovered,transmissions,infectedObservers,detections,selfDetections,uniqueActivated,warned,
                          quarantineCount,peak,time,seeds);
    }
    private void reset() {
        if(pSize+iSize+arcSize!=0)throw new IllegalStateException("unclean previous run");
        for(int j=0;j<touchedSize;j++){int n=touched[j];state[n]=S;quarantined[n]=activated[n]=false;advice[n]=0;firstCause[n]=0;}
        secondaryActivations=0;primaryIsolation=secondaryIsolation=deferSecondary=false;secondarySize=0;
        touchedSize=0;if(++stamp==Integer.MAX_VALUE){Arrays.fill(mark,0);stamp=1;}
        recovered=nonQuarantinedRecovered=transmissions=infectedObservers=detections=selfDetections=uniqueActivated=warned=quarantineCount=peak=0;time=0;
    }
    private void touch(int node){if(mark[node]!=stamp){mark[node]=stamp;touched[touchedSize++]=node;}}
    private void infect(int node,int next) {
        if(state[node]!=S||quarantined[node])throw new IllegalStateException("ineligible infection");
        touch(node);state[node]=(byte)next;if(observers[node])infectedObservers++;
        if(next==P){pPos[node]=pSize;pNodes[pSize++]=node;}else addI(node);
        for(int arc=graph.arcStart(node);arc<graph.arcEnd(node);arc++) {
            removeArc(graph.reverseArc(arc));int v=graph.neighborAtArc(arc);
            if(state[v]==S&&!quarantined[v])addArc(arc);
        }
    }
    private void recognize(int newlyI) {
        if(policy==Policy.NONE)return;
        if(policy==Policy.RADIUS_TWO){
            for(int o:ball(newlyI))if(observers[o]){
                touch(o);detections++;if(o==newlyI)selfDetections++;
                boolean firstActivation=!activated[o];
                if(firstActivation){activated[o]=true;uniqueActivated++;}
                if(listener!=null)listener.detection(o,o==newlyI?-1:newlyI,time);
                // Quarantine is permanent: repeated detection retains counters but adds no new vertices.
                if(firstActivation)for(int v:ball(o))isolate(v);
            }
            return;
        }
        if(policy==Policy.TWO_STAGE){if(!deferSecondary)newBatch();primaryIsolation=true;}
        if(observers[newlyI])intervene(newlyI,-1);
        for(int at=personOffsets[newlyI];at<personOffsets[newlyI+1];at++){int o=personNeighbors[at];if(observers[o])intervene(o,newlyI);}
        primaryIsolation=false;
        if(policy==Policy.TWO_STAGE&&!deferSecondary)flushSecondary();
    }
    private void intervene(int observer,int trigger) {
        touch(observer);detections++;if(trigger<0)selfDetections++;
        boolean alreadyActivated=activated[observer];
        if(!alreadyActivated){activated[observer]=true;uniqueActivated++;}
        if(listener!=null)listener.detection(observer,trigger,time);
        // Full quarantine is permanent; repeat detection keeps counters/callbacks but all endpoints already Q.
        if(alreadyActivated&&(policy==Policy.QUARANTINE||policy==Policy.TWO_STAGE))return;
        isolate(observer);
        for(int at=personOffsets[observer];at<personOffsets[observer+1];at++) {
            int target=personNeighbors[at];/* Include the triggering I in quarantine. */
            if(policy==Policy.ADVICE) {
                touch(target);if(advice[target]==0)warned++;
                if(advice[target]<Integer.MAX_VALUE)advice[target]++;
                if(listener!=null)listener.advice(target,advice[target],time);
            } else if((policy==Policy.QUARANTINE||policy==Policy.TWO_STAGE)||random.nextDouble()<.5)isolate(target);
        }
    }
    private void isolate(int node) {
        if(quarantined[node])return;
        boolean healthy=state[node]==S;
        if(state[node]==R)nonQuarantinedRecovered--;
        touch(node);quarantined[node]=true;quarantineCount++;
        firstCause[node]=(byte)(policy==Policy.RADIUS_TWO?3:secondaryIsolation?2:1);
        if(policy==Policy.TWO_STAGE&&primaryIsolation&&healthy){
            for(int a=personOffsets[node];a<personOffsets[node+1];a++){int o=personNeighbors[a];if(observers[o]&&secondarySeen[o]!=secondaryStamp){secondarySeen[o]=secondaryStamp;secondaryQueue[secondarySize++]=o;}}
        }
        if(listener!=null)listener.quarantine(node,state[node],time);
        for(int arc=graph.arcStart(node);arc<graph.arcEnd(node);arc++){removeArc(arc);removeArc(graph.reverseArc(arc));}
    }
    private void addArc(int arc){if(arcPos[arc]>=0)return;arcPos[arc]=arcSize;arcs[arcSize++]=arc;}
    private void removeArc(int arc){int pos=arcPos[arc];if(pos<0)return;int last=arcs[--arcSize];arcs[pos]=last;arcPos[last]=pos;arcPos[arc]=-1;}
    private void addI(int node){iPos[node]=iSize;iNodes[iSize++]=node;}
    private void removeI(int node){int pos=iPos[node],last=iNodes[--iSize];iNodes[pos]=last;iPos[last]=pos;}
    private void removeP(int node){int pos=pPos[node],last=pNodes[--pSize];pNodes[pos]=last;pPos[last]=pos;}
    public int stateAt(int node){return state[node];}
    public boolean quarantined(int node){return quarantined[node];}
    public int adviceCount(int node){return advice[node];}

    /** Independent full scan for small-system audit tests; never called in production. */
    void verifyBookkeeping() {
        boolean[] ps=new boolean[graph.size()],is=new boolean[graph.size()];int rs=0,as=0;
        for(int j=0;j<pSize;j++){int n=pNodes[j];if(ps[n]||pPos[n]!=j||state[n]!=P)throw new AssertionError("P bookkeeping");ps[n]=true;}
        for(int j=0;j<iSize;j++){int n=iNodes[j];if(is[n]||iPos[n]!=j||state[n]!=I)throw new AssertionError("I bookkeeping");is[n]=true;}
        for(int n=0;n<graph.size();n++) {
            if((state[n]==P)!=ps[n]||(state[n]==I)!=is[n])throw new AssertionError("state/list mismatch");
            if(state[n]==R)rs++;
            for(int a=graph.arcStart(n);a<graph.arcEnd(n);a++) {
                int v=graph.neighborAtArc(a);boolean expected=(state[n]==P||state[n]==I)&&!quarantined[n]&&state[v]==S&&!quarantined[v];
                if(expected!=(arcPos[a]>=0))throw new AssertionError("active arc mismatch");
                if(expected){as++;if(arcs[arcPos[a]]!=a)throw new AssertionError("arc position mismatch");}
            }
        }
        if(rs!=recovered||as!=arcSize)throw new AssertionError("count mismatch");
    }
}
