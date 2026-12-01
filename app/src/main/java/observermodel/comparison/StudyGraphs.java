package observermodel.comparison;

import observermodel.spir.network.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Degree-constrained random-stub configuration, repaired and mixed on simple graphs. */
public final class StudyGraphs {
    public record Generated(CompactGraph graph,int degreeAdjustments,long repairs,int swapAttempts,int acceptedSwaps) {}
    private StudyGraphs() {}
    public static Generated scaleFree(int n,int mean,SplittableRandom random) {
        int minimum=mean/2,maximum=(int)Math.sqrt(n);int[] degree=new int[n];long sum=0;
        for(int u=0;u<n;u++) {
            double x=Math.min(maximum,minimum/Math.sqrt(Math.max(Double.MIN_VALUE,random.nextDouble())));
            int floor=(int)x;degree[u]=floor+(random.nextDouble()<x-floor?1:0);sum+=degree[u];
        }
        int adjustments=0;long target=(long)n*mean;
        while(sum!=target){int u=random.nextInt(n);if(sum<target&&degree[u]<maximum){degree[u]++;sum++;adjustments++;}
            else if(sum>target&&degree[u]>minimum){degree[u]--;sum--;adjustments++;}}
        int m=(int)(target/2);int[] stubs=new int[2*m];int p=0;
        for(int u=0;u<n;u++)for(int j=0;j<degree[u];j++)stubs[p++]=u;
        for(int j=stubs.length-1;j>0;j--){int i=random.nextInt(j+1),t=stubs[i];stubs[i]=stubs[j];stubs[j]=t;}
        int[] a=new int[m],b=new int[m];HashMap<Long,Integer> counts=new HashMap<>(m*2);
        for(int j=0;j<m;j++){a[j]=stubs[2*j];b[j]=stubs[2*j+1];increment(counts,key(a[j],b[j]));}
        long repairs=0;
        for(int j=0;j<m;j++) {
            if(a[j]!=b[j]&&counts.get(key(a[j],b[j]))==1)continue;
            boolean done=false;
            for(int attempt=0;attempt<100000&&!done;attempt++) {
                int k=random.nextInt(m);if(k==j||a[k]==b[k]||counts.get(key(a[k],b[k]))!=1)continue;
                done=swap(a,b,j,k,counts,random);
            }
            if(!done)throw new IllegalStateException("configuration repair failed");repairs++;
        }
        int attempts=20*m,accepted=0;
        for(int j=0;j<attempts;j++){int u=random.nextInt(m),v=random.nextInt(m);if(u!=v&&swap(a,b,u,v,counts,random))accepted++;}
        CompactGraph graph=CompactGraph.fromEdges(n,a,b,m);graph.validateSimple();
        for(int u=0;u<n;u++)if(graph.degree(u)!=degree[u])throw new IllegalStateException("degree sequence changed");
        return new Generated(graph,adjustments,repairs,attempts,accepted);
    }
    private static long key(int u,int v){return ((long)Math.min(u,v)<<32)|(Math.max(u,v)&0xffffffffL);}
    private static void increment(Map<Long,Integer> map,long k){map.merge(k,1,Integer::sum);}
    private static void decrement(Map<Long,Integer> map,long k){int n=map.get(k);if(n==1)map.remove(k);else map.put(k,n-1);}
    private static boolean swap(int[] a,int[] b,int i,int j,Map<Long,Integer> map,SplittableRandom random) {
        int u=a[i],v=b[i],x=a[j],y=b[j];if(random.nextBoolean()){int t=x;x=y;y=t;}
        if(u==y||x==v)return false;
        long first=key(u,y),second=key(x,v);
        if(first==second||map.containsKey(first)||map.containsKey(second))return false;
        decrement(map,key(u,v));decrement(map,key(x,y));increment(map,first);increment(map,second);
        a[i]=u;b[i]=y;a[j]=x;b[j]=v;return true;
    }
    public static void write(Path file,CompactGraph graph)throws IOException {
        try(var out=new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(file,StandardOpenOption.CREATE_NEW)))) {
            out.writeInt(graph.size());out.writeInt(graph.numberOfEdges());
            for(int u=0;u<graph.size();u++)for(int arc=graph.arcStart(u);arc<graph.arcEnd(u);arc++) {
                int v=graph.neighborAtArc(arc);if(u<v){out.writeInt(u);out.writeInt(v);}
            }
        }
    }
    public static CompactGraph read(Path file)throws IOException {
        try(var in=new DataInputStream(new BufferedInputStream(Files.newInputStream(file)))) {
            int n=in.readInt(),m=in.readInt();int[] a=new int[m],b=new int[m];
            for(int j=0;j<m;j++){a[j]=in.readInt();b[j]=in.readInt();}
            if(in.read()!=-1)throw new IOException("trailing graph bytes");return CompactGraph.fromEdges(n,a,b,m);
        }
    }
}
