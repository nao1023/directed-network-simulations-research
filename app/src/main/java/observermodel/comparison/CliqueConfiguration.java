package observermodel.comparison;

import observermodel.spir.network.CompactGraph;
import observermodel.spir.experiment.AuditedStudyNetworks;
import java.nio.file.*;
import java.io.*;
import java.util.*;

/** Clustered configuration with clique motifs and randomly paired external stubs. */
public final class CliqueConfiguration {
    public static CompactGraph generate(int n,int k,long seed) {
        if(n%4!=0||(k!=4&&k!=8))throw new IllegalArgumentException();
        int seven=0;
        if(k==8){seven=(int)Math.round(.8*n/7);while(seven>=0&&(n-7*seven)%6!=0)seven--;if(seven<0)throw new IllegalArgumentException();}
        int[] household=new int[n],internal=new int[n];List<int[]> cliques=new ArrayList<>();int at=0;
        while(at<n){int size=k==4?4:(cliques.size()<seven?7:6);if(at+size>n)throw new IllegalStateException();
            int[] c=new int[size];for(int j=0;j<size;j++){c[j]=at;household[at]=cliques.size();internal[at]=size-1;at++;}cliques.add(c);}
        for(int attempt=0;attempt<5;attempt++) {
            var random=new SplittableRandom(seed+attempt);int[] a=new int[n*k/2],b=new int[a.length];int edges=0;
            var occupied=new HashMap<Long,Integer>(n*k);
            for(int[] c:cliques)for(int i=0;i<c.length;i++)for(int j=i+1;j<c.length;j++) {
                a[edges]=c[i];b[edges++]=c[j];occupied.put(key(c[i],c[j]),1);
            }
            int firstExternal=edges;int[] stubs=new int[n*k-2*edges];int s=0;
            for(int u=0;u<n;u++)for(int j=internal[u];j<k;j++)stubs[s++]=u;
            for(int j=s-1;j>0;j--){int i=random.nextInt(j+1),t=stubs[j];stubs[j]=stubs[i];stubs[i]=t;}
            for(int j=0;j<s;j+=2){a[edges]=stubs[j];b[edges++]=stubs[j+1];occupied.merge(key(stubs[j],stubs[j+1]),1,Integer::sum);}
            for(int i=firstExternal;i<edges;i++) {
                if(a[i]!=b[i]&&household[a[i]]!=household[b[i]]&&occupied.get(key(a[i],b[i]))==1)continue;
                boolean repaired=false;
                for(int tries=0;tries<100000&&!repaired;tries++) {
                    int j=firstExternal+random.nextInt(edges-firstExternal);if(j==i)continue;
                    int u=a[i],v=b[i],x=a[j],y=b[j];if(random.nextBoolean()){int t=x;x=y;y=t;}
                    if(x==y||occupied.get(key(x,y))!=1||household[x]==household[y])continue;
                    if(u==y||x==v||household[u]==household[y]||household[x]==household[v])continue;
                    long p=key(u,y),q=key(x,v);if(p==q||occupied.containsKey(p)||occupied.containsKey(q))continue;
                    dec(occupied,key(u,v));dec(occupied,key(x,y));occupied.put(p,1);occupied.put(q,1);
                    a[i]=u;b[i]=y;a[j]=x;b[j]=v;repaired=true;
                }
                if(!repaired)throw new IllegalStateException("external stub repair failed");
            }
            CompactGraph graph=CompactGraph.fromEdges(n,a,b,edges);graph.validateSimple();
            for(int u=0;u<n;u++)if(graph.degree(u)!=k)throw new IllegalStateException("degree changed");
            double c=graph.clusteringCoefficient();
            if(graph.isConnected()&&Math.abs(c-.5)<=.001)return graph;
        }
        throw new IllegalStateException("cannot achieve connected C=.5 within tolerance");
    }
    private static long key(int a,int b){return ((long)Math.min(a,b)<<32)|(Math.max(a,b)&0xffffffffL);}
    private static void dec(Map<Long,Integer> map,long key){int n=map.get(key);if(n==1)map.remove(key);else map.put(key,n-1);}
    public static void main(String[] args)throws Exception {
        Locale.setDefault(Locale.ROOT);Path out=Path.of(args[0]);Files.createDirectories(out.resolve("networks"));
        try(var w=new PrintWriter(Files.newBufferedWriter(out.resolve("network_audit.csv")))) {
            w.println("graph,N,edges,meanDegree,meanDegreeSquared,maxDegree,minimumDegree,giantSize,giantFraction,components,isolates,clusteringExact,seed");
            for(int k:new int[]{4,8}) {
                String name="CL"+k;Path file=out.resolve("networks/"+name+".bin");long seed=2026103000L+k;
                CompactGraph graph=Files.exists(file)?StudyGraphs.read(file):generate(100000,k,seed);
                if(!Files.exists(file))StudyGraphs.write(file,graph);
                graph.validateSimple();var audit=AuditedStudyNetworks.audit(name,graph,seed);double c=graph.clusteringCoefficient();
                if(Math.abs(c-.5)>.001||graph.meanDegree()!=k||audit.giantSize()!=100000)throw new IllegalStateException("cluster audit failed");
                w.printf("%s,100000,%d,%d,%d,%d,%d,100000,1,1,0,%.12f,%d%n",name,graph.numberOfEdges(),k,k*k,k,k,c,seed);w.flush();
                System.out.printf("CLUSTER PASS %s degree=%d C=%.9f giant=1%n",name,k,c);
            }
        }
    }
}
