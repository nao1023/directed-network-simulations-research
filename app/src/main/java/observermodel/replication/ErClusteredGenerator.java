package observermodel.replication;

import observermodel.network.Edge;
import observermodel.network.ERGenerator;
import observermodel.network.Graph;
import observermodel.network.NetworkMetrics;

import java.util.ArrayList;
import java.util.SplittableRandom;

/**
 * G(N,p)から開始し、次数保存double-edge swapのうち平均局所clustering Cを
 * 増加させる交換だけを採択する。ERのdegree sequenceは最後まで厳密に保存される。
 */
public final class ErClusteredGenerator {
    public record Result(Graph graph, long attempts, long accepted, double clustering) {}

    public Result generate(int n, double meanDegree, double targetC, long maxAttempts,
            SplittableRandom random) {
        Graph graph = new ERGenerator(n, meanDegree).generate(random.split());
        ArrayList<Edge> edges = new ArrayList<>(graph.edges());
        double clustering = graph.clusteringCoefficient();
        int[] marks = new int[n]; int generation = 0;
        int[] affected = new int[Math.min(n, 4096)];
        long accepted = 0, attempts = 0;
        while (clustering + 1e-12 < targetC && attempts++ < maxAttempts) {
            int firstIndex = random.nextInt(edges.size());
            int secondIndex = random.nextInt(edges.size() - 1);
            if (secondIndex >= firstIndex) secondIndex++;
            Edge first = edges.get(firstIndex), second = edges.get(secondIndex);
            int a = first.u(), b = first.v(), c = second.u(), d = second.v();
            if (a == c || a == d || b == c || b == d) continue;
            if (random.nextBoolean()) { int temporary = c; c = d; d = temporary; }
            if (graph.hasEdge(a, d) || graph.hasEdge(c, b)) continue;

            generation++; int affectedSize = 0;
            affectedSize = addAffected(affected, affectedSize, marks, generation, graph, a);
            affectedSize = addAffected(affected, affectedSize, marks, generation, graph, b);
            affectedSize = addAffected(affected, affectedSize, marks, generation, graph, c);
            affectedSize = addAffected(affected, affectedSize, marks, generation, graph, d);
            double before = localSum(graph, affected, affectedSize);
            graph.removeEdge(a, b); graph.removeEdge(c, d);
            graph.addEdge(a, d); graph.addEdge(c, b);
            affectedSize = addAffected(affected, affectedSize, marks, generation, graph, a);
            affectedSize = addAffected(affected, affectedSize, marks, generation, graph, b);
            affectedSize = addAffected(affected, affectedSize, marks, generation, graph, c);
            affectedSize = addAffected(affected, affectedSize, marks, generation, graph, d);
            double after = localSum(graph, affected, affectedSize);
            if (after > before + 1e-15) {
                edges.set(firstIndex, new Edge(Math.min(a, d), Math.max(a, d)));
                edges.set(secondIndex, new Edge(Math.min(c, b), Math.max(c, b)));
                clustering += (after - before) / n;
                accepted++;
            } else {
                graph.removeEdge(a, d); graph.removeEdge(c, b);
                graph.addEdge(a, b); graph.addEdge(c, d);
            }
        }
        NetworkMetrics.validateSimple(graph);
        double measured = graph.clusteringCoefficient();
        if (Math.abs(measured - clustering) > 1e-8) {
            throw new IllegalStateException("incremental clustering mismatch: " + clustering + " vs " + measured);
        }
        if (measured + 1e-12 < targetC) {
            System.err.printf("WARNING ER-cluster target C %.6f not reached: %.6f%n", targetC, measured);
        }
        return new Result(graph, attempts, accepted, measured);
    }

    private static int addAffected(int[] affected, int size, int[] marks, int generation, Graph graph, int node) {
        if (marks[node] != generation) { marks[node] = generation; affected[size++] = node; }
        for (int neighbor : graph.neighbors(node)) {
            if (marks[neighbor] != generation) { marks[neighbor] = generation; affected[size++] = neighbor; }
        }
        return size;
    }
    private static double localSum(Graph graph, int[] nodes, int size) {
        double sum = 0;
        for (int index=0; index<size; index++) { int node=nodes[index];
            int degree = graph.degree(node);
            if (degree < 2) continue;
            int links = 0;
            Integer[] neighbors = graph.neighbors(node).toArray(Integer[]::new);
            for (int i = 0; i < neighbors.length; i++) {
                for (int j = i + 1; j < neighbors.length; j++) {
                    if (graph.hasEdge(neighbors[i], neighbors[j])) links++;
                }
            }
            sum += 2.0 * links / (degree * (degree - 1.0));
        }
        return sum;
    }
}
