package observermodel.spir.experiment;

import observermodel.experiment.SeedDerivation;
import observermodel.spir.network.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Persist and verify the exact graphs before starting any epidemic. */
public final class AuditedStudyNetworks {
    public record Audit(String network, int n, int edges, double meanDegree, int giantSize,
            double giantFraction, int components, int isolates, int maxDegree, long seed) {}
    private AuditedStudyNetworks() {}

    public static void preflight(Path out,int n,long master) throws Exception {
        Files.createDirectories(out.resolve("networks"));
        try(PrintWriter csv=new PrintWriter(Files.newBufferedWriter(out.resolve("network_audit.csv")))) {
            csv.println("networkType,N,edges,meanDegree,giantSize,giantFraction,components,isolates,maxDegree,networkSeed");
            for(String network:new String[]{"ER","BA"}) {
                long seed=SeedDerivation.derive(master,SeedDerivation.NETWORK,network.equals("ER")?0:1);
                CompactGraph graph=network.equals("ER")?new LargeERGenerator(n,4).generate(new SplittableRandom(seed))
                        :new LargeBAGenerator(n,2).generate(new SplittableRandom(seed));
                graph.validateSimple();
                Path file=out.resolve("networks/"+network+".bin");
                try(DataOutputStream w=new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(file,StandardOpenOption.CREATE_NEW)))) {
                    w.writeInt(n);w.writeInt(graph.numberOfEdges());
                    for(int u=0;u<n;u++) for(int arc=graph.arcStart(u);arc<graph.arcEnd(u);arc++) {
                        int v=graph.neighborAtArc(arc);if(u<v){w.writeInt(u);w.writeInt(v);}
                    }
                }
                // All epidemic stages use this persisted ordering, not a regenerated graph.
                graph=load(out,network);
                Audit a=audit(network,graph,seed);
                if(Math.abs(a.meanDegree-4)>.03)throw new IllegalStateException("mean degree outside tolerance");
                if(network.equals("BA")&&(a.edges!=2*n-3||a.giantSize!=n))throw new IllegalStateException("invalid BA graph");
                if(network.equals("ER")&&Math.abs(a.giantFraction-.9802)>.01)throw new IllegalStateException("unexpected ER giant fraction");
                csv.printf(Locale.ROOT,"%s,%d,%d,%.12f,%d,%.12f,%d,%d,%d,%d%n",network,n,a.edges,a.meanDegree,a.giantSize,a.giantFraction,a.components,a.isolates,a.maxDegree,seed);
                System.out.printf(Locale.ROOT,"PREFLIGHT %s N=%d edges=%d meanDegree=%.8f giant=%d (%.8f) PASS%n",network,n,a.edges,a.meanDegree,a.giantSize,a.giantFraction);
            }
        }
    }

    public static CompactGraph load(Path out,String network) throws IOException {
        try(DataInputStream r=new DataInputStream(new BufferedInputStream(Files.newInputStream(out.resolve("networks/"+network+".bin"))))) {
            int n=r.readInt(),m=r.readInt();int[] a=new int[m],b=new int[m];
            for(int i=0;i<m;i++){a[i]=r.readInt();b[i]=r.readInt();}
            if(r.read()!=-1)throw new IOException("extra graph bytes");
            return CompactGraph.fromEdges(n,a,b,m);
        }
    }

    public static Audit audit(String label,CompactGraph graph,long seed) {
        int n=graph.size(),giant=0,components=0,isolates=0,maxDegree=0;
        boolean[] seen=new boolean[n];int[] queue=new int[n];
        for(int node=0;node<n;node++) {
            maxDegree=Math.max(maxDegree,graph.degree(node));if(graph.degree(node)==0)isolates++;
            if(seen[node])continue;
            components++;int front=0,back=0;queue[back++]=node;seen[node]=true;
            while(front<back){int u=queue[front++];for(int arc=graph.arcStart(u);arc<graph.arcEnd(u);arc++){
                int v=graph.neighborAtArc(arc);if(!seen[v]){seen[v]=true;queue[back++]=v;}
            }}
            giant=Math.max(giant,back);
        }
        return new Audit(label,n,graph.numberOfEdges(),graph.meanDegree(),giant,giant/(double)n,components,isolates,maxDegree,seed);
    }
}
