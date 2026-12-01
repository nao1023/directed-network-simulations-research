package observermodel.spir;

import observermodel.spir.network.CompactGraph;
import observermodel.spir.network.LargeERGenerator;
import org.junit.jupiter.api.Test;
import java.util.SplittableRandom;
import static org.junit.jupiter.api.Assertions.*;

class ObserverTransmissionTraceTest {
    @Test
    void chainEscapesBeforeDetectionAndInfectorOnset() {
        CompactGraph graph = CompactGraph.fromEdges(4, new int[]{0,1,2}, new int[]{1,2,3}, 3);
        ObserverTransmissionTrace trace = new ObserverTransmissionTrace(graph, new boolean[]{false,true,false,false});
        trace.reset();
        trace.initialInfection(0, SpirSimulator.PRESYMPTOMATIC);
        trace.transmission(0,1,SpirSimulator.PRESYMPTOMATIC,.1);
        trace.transmission(1,2,SpirSimulator.PRESYMPTOMATIC,.2);
        trace.transmission(2,3,SpirSimulator.PRESYMPTOMATIC,.3);
        trace.onset(0,.4);
        trace.detection(1,0,.4);
        var s = trace.finish();
        assertEquals(1,s.infectedObservers());
        assertEquals(1,s.forwardingObservers());
        assertEquals(1,s.escapingObservers());
        assertEquals(1,s.escapingBeforeDetection());
        assertEquals(1,s.escapingBeforeInfectorOnset());
        assertEquals(1,s.directThreeHopBeforeDetection());
        assertEquals(2,s.observerDescendantCases());
    }

    @Test
    void triangleStaysLocalUntilLaterGenerationLeavesNeighborhood() {
        CompactGraph graph = CompactGraph.fromEdges(5,new int[]{0,1,1,2,3},new int[]{1,2,3,3,4},5);
        ObserverTransmissionTrace trace = new ObserverTransmissionTrace(graph,new boolean[]{false,true,false,false,false});
        trace.reset(); trace.initialInfection(0,SpirSimulator.PRESYMPTOMATIC);
        trace.transmission(0,1,(byte)1,.1); trace.transmission(1,2,(byte)1,.2);
        trace.transmission(2,3,(byte)1,.3);
        assertEquals(1,trace.finish().locallyContainedForwardingObservers());
        trace.transmission(3,4,(byte)1,.4);
        trace.detection(1,0,.5);
        var s=trace.finish();
        assertEquals(1,s.escapingObservers());
        assertEquals(1,s.escapingBeforeDetection());
        assertEquals(0,s.directThreeHopBeforeDetection());
    }

    @Test
    void instrumentationPreservesOriginalTrajectoryAndBlockedObserversNeverForward() {
        CompactGraph graph=new LargeERGenerator(100,4).generate(new SplittableRandom(7));
        boolean[] observers=new ObserverSampler(100).sample(.3,new SplittableRandom(8));
        SpirSimulator simulator=new SpirSimulator(graph), reference=new SpirSimulator(graph);
        ObserverTransmissionTrace trace=new ObserverTransmissionTrace(graph,observers);
        for (ModelType model:ModelType.values()) {
            for(long seed=0;seed<100;seed++) {
                trace.reset();
                SpirResult actual=simulator.simulateReactiveObserversDiagnostic(model,observers,1,1.5,.5,seed,trace,true);
                assertEquals(reference.simulateReactiveObservers(model,observers,1,1.5,.5,seed),actual);
                var summary=trace.finish();
                assertEquals(actual.finalRecoveredCount()-1,summary.transmissionEvents());
                assertEquals(simulator.recoveredObserverCount(),summary.infectedObservers());
                assertEquals(summary.infectedObservers(),summary.observerInfectionsFromP());
                assertEquals(summary.forwardingObservers(),summary.locallyContainedForwardingObservers()+summary.escapingObservers());
                trace.reset();
                simulator.simulateReactiveObserversDiagnostic(model,observers,1,1.5,.5,seed,trace,false);
                assertEquals(0,trace.finish().observerTransmissionEvents());
            }
        }
    }
}
