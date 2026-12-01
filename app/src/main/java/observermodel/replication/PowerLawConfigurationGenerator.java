package observermodel.replication;

import observermodel.network.Edge;
import observermodel.network.Graph;
import observermodel.network.NetworkMetrics;

import java.util.ArrayList;
import java.util.PriorityQueue;
import java.util.SplittableRandom;

/** p(k) proportional to k^-3, k_min=2 のsimple configuration-model近似。 */
public final class PowerLawConfigurationGenerator {
    private record Residual(int node,int degree) {}

    public Graph generate(int n,int minimumDegree,double exponent,int maxRestarts,SplittableRandom random){
        if(minimumDegree<1||exponent<=2)throw new IllegalArgumentException();
        // The paper's p(k) ∝ k^-3 convention is the continuous power law
        // p(k)=(gamma-1) k_min^(gamma-1) k^-gamma, whose mean is 2*k_min=4.
        // Draw k = k_min U^(-1/(gamma-1)) and round to an integer.  A finite
        // structural cutoff of about 2*sqrt(N) avoids a single unrealistically
        // dominant hub while retaining the high-degree tail visible in Fig.2(c).
        int maximum=Math.max(minimumDegree,Math.min(n-1,2*(int)Math.floor(Math.sqrt(n))));
        for(int restart=0;restart<maxRestarts;restart++){
            int[] degree=new int[n];long sum=0;for(int i=0;i<n;i++){degree[i]=sampleContinuous(minimumDegree,maximum,exponent,random);sum+=degree[i];}
            if((sum&1)!=0){int node=random.nextInt(n);if(degree[node]<maximum)degree[node]++;else degree[node]--;}
            Graph graph=havelHakimi(degree,random);if(graph==null)continue;
            // Havel-Hakimi supplies a graphical degree sequence but is not itself a
            // uniform configuration-model pairing.  Many neutral degree-preserving
            // swaps remove its residual assortativity/disassortativity while keeping
            // the sampled degree sequence exactly fixed.
            randomize(graph,Math.max(1_000_000,100*graph.numberOfEdges()),random);
            NetworkMetrics.validateSimple(graph);return graph;
        }
        throw new IllegalStateException("failed to sample a graphical power-law degree sequence");
    }

    private static Graph havelHakimi(int[] degree,SplittableRandom random){
        PriorityQueue<Residual> queue=new PriorityQueue<>((a,b)->{int c=Integer.compare(b.degree,a.degree);return c!=0?c:Integer.compare(a.node,b.node);});
        for(int i=0;i<degree.length;i++)queue.add(new Residual(i,degree[i]));Graph graph=new Graph(degree.length);
        ArrayList<Residual> selected=new ArrayList<>();
        while(!queue.isEmpty()){
            Residual top=queue.poll();if(top.degree==0)break;if(top.degree>queue.size())return null;selected.clear();
            for(int j=0;j<top.degree;j++){Residual other=queue.poll();if(other==null||other.degree<=0)return null;graph.addEdge(top.node,other.node);selected.add(new Residual(other.node,other.degree-1));}
            queue.addAll(selected);
        }
        return graph;
    }

    private static void randomize(Graph graph,int attempts,SplittableRandom random){
        ArrayList<Edge> edges=new ArrayList<>(graph.edges());
        for(int step=0;step<attempts;step++){
            int i=random.nextInt(edges.size()),j=random.nextInt(edges.size()-1);if(j>=i)j++;
            Edge x=edges.get(i),y=edges.get(j);int a=x.u(),b=x.v(),c=y.u(),d=y.v();
            if(random.nextBoolean()){int t=c;c=d;d=t;}if(a==c||a==d||b==c||b==d||graph.hasEdge(a,d)||graph.hasEdge(c,b))continue;
            graph.removeEdge(a,b);graph.removeEdge(c,d);graph.addEdge(a,d);graph.addEdge(c,b);
            edges.set(i,new Edge(Math.min(a,d),Math.max(a,d)));edges.set(j,new Edge(Math.min(c,b),Math.max(c,b)));
        }
    }
    private static int sampleContinuous(int minimum,int maximum,double exponent,SplittableRandom random){
        double u=Math.max(Double.MIN_VALUE,random.nextDouble());
        int degree=(int)Math.round(minimum*Math.pow(u,-1.0/(exponent-1.0)));
        return Math.max(minimum,Math.min(maximum,degree));
    }
}
