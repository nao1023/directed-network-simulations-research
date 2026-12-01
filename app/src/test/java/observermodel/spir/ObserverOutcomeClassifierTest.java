package observermodel.spir;

import observermodel.spir.network.LargeERGenerator;
import org.junit.jupiter.api.Test;
import java.util.SplittableRandom;
import static org.junit.jupiter.api.Assertions.*;

class ObserverOutcomeClassifierTest {
    @Test void partitionsNoChildChildStoppedAndChildForwardedIncludingLateDetectedI() {
        boolean[] observers={false,true,false,false};
        ObserverOutcomeClassifier trace=new ObserverOutcomeClassifier(observers);
        trace.reset();trace.initialInfection(0,(byte)1);trace.transmission(0,1,(byte)1,.1);
        assertEquals(new ObserverOutcomeClassifier.Counts(1,1,0,0,0,0,0),trace.finish());
        trace.transmission(1,2,(byte)1,.2);
        assertEquals(new ObserverOutcomeClassifier.Counts(1,0,1,0,0,0,0),trace.finish());
        trace.detection(1,2,.3);trace.quarantine(1,.3);
        // The detected child 2 remains I and is exempt from this quarantine.
        trace.transmission(2,3,(byte)2,.4);
        assertEquals(new ObserverOutcomeClassifier.Counts(1,0,0,1,0,1,1),trace.finish());
    }

    @Test void forbidsCountingTransmissionAfterActualQuarantine() {
        ObserverOutcomeClassifier trace=new ObserverOutcomeClassifier(new boolean[]{false,true,false});
        trace.reset();trace.initialInfection(0,(byte)1);trace.transmission(0,1,(byte)1,.1);
        trace.quarantine(1,.2);
        assertThrows(IllegalStateException.class,()->trace.transmission(1,2,(byte)1,.3));
    }

    @Test void observerCountsAgreeWithSimulatorAndInstrumentationDoesNotAlterRuns() {
        var graph=new LargeERGenerator(100,4).generate(new SplittableRandom(11));
        boolean[] observers=new ObserverSampler(100).sample(.5,new SplittableRandom(12));
        SpirSimulator simulator=new SpirSimulator(graph),reference=new SpirSimulator(graph);
        ObserverOutcomeClassifier trace=new ObserverOutcomeClassifier(observers);
        for(ModelType model:ModelType.values()) for(long seed=0;seed<100;seed++) {
            trace.reset();
            var result=simulator.simulateReactiveObserversDiagnostic(model,observers,.7,1.5,.5,seed,trace,true);
            assertEquals(reference.simulateReactiveObservers(model,observers,.7,1.5,.5,seed),result);
            var counts=trace.finish();
            assertEquals(simulator.recoveredObserverCount(),counts.infectedObservers());
            assertEquals(counts.infectedObservers(),counts.noTransmission()+counts.childrenDidNotTransmit()+counts.childrenTransmitted());
            if(model==ModelType.SIR)assertEquals(0,counts.infectedObservers());
        }
    }
}
