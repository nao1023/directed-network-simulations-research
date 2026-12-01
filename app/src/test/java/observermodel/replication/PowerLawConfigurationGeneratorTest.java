package observermodel.replication;

import org.junit.jupiter.api.Test;
import java.util.SplittableRandom;
import static org.junit.jupiter.api.Assertions.*;

class PowerLawConfigurationGeneratorTest {
    @Test void producesSimpleGraphWithMinimumDegreeTwo() {
        var graph=new PowerLawConfigurationGenerator().generate(2_000,2,3,10_000,new SplittableRandom(42));
        for(int i=0;i<graph.size();i++) assertTrue(graph.degree(i)>=2);
    }
}
