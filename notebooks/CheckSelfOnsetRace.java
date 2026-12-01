import observermodel.comparison.ComparisonSimulator;
import observermodel.spir.network.CompactGraph;

/** Independent exponential-clock prediction for the newly requested self-onset rule. */
public class CheckSelfOnsetRace {
    public static void main(String[] args) {
        var graph=CompactGraph.fromEdges(2,new int[]{0},new int[]{1},1);
        var sim=new ComparisonSimulator(graph);boolean[] obs={false,true};int infected=0,selfFirst=0;
        for(long seed=0;seed<50000;seed++) {
            int[] first={Integer.MIN_VALUE};
            var listener=new ComparisonSimulator.Listener(){
                @Override public void detection(int observer,int trigger,double time){if(first[0]==Integer.MIN_VALUE)first[0]=trigger;}
            };
            var result=sim.simulate(true,obs,ComparisonSimulator.Policy.QUARANTINE,2,1,1,1,1,seed,listener);
            if(result.infectedObservers()==1){infected++;if(first[0]==-1)selfFirst++;}
        }
        double fraction=selfFirst/(double)infected;
        if(Math.abs(fraction-.5)>.015)throw new AssertionError("Expected 1/2 clock race");
        System.out.printf("{\"runs\":50000,\"infectedObservers\":%d,\"selfFirst\":%d,\"selfFirstFraction\":%.9f,\"independentExponentialPrediction\":0.5}%n",infected,selfFirst,fraction);
    }
}
