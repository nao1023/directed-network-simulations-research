import observermodel.experiment.SeedDerivation;
import observermodel.spir.ObserverSampler;
import java.nio.file.*;
import java.util.*;

/** Reconstructs the exact fixed placements for independent raw-data checks. No epidemics are run. */
public class ExportComparisonObservers {
    public static void main(String[] args) throws Exception {
        Path folder=Path.of(args[0]).resolve("observers");Files.createDirectories(folder);
        List<String> graphs=args.length>1?Arrays.asList(Arrays.copyOfRange(args,1,args.length)):List.of("ER4","SF4","ER8","SF8");
        for(String graph:graphs)for(double phi:new double[]{.1,.3,.5}) {
            String seedGraph=graph.startsWith("CL")?"SF"+graph.substring(2):graph;
            long seed=SeedDerivation.derive(20261029,SeedDerivation.OBSERVER,seedGraph.hashCode(),Double.doubleToLongBits(phi));
            boolean[] mask=new ObserverSampler(100000).sample(phi,new SplittableRandom(seed));
            byte[] bytes=new byte[mask.length];int count=0;
            for(int j=0;j<mask.length;j++)if(mask[j]){bytes[j]=1;count++;}
            Files.write(folder.resolve(graph+"_"+Math.round(phi*10)+".bin"),bytes);
            System.out.println(graph+" phi="+phi+" observers="+count+" seed="+seed);
        }
    }
}
