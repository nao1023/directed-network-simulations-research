package observermodel.replication;

import observermodel.experiment.SeedDerivation;
import observermodel.network.Edge;
import observermodel.network.Graph;
import observermodel.network.NetworkMetrics;
import observermodel.network.RandomRegularGenerator;
import observermodel.observer.RandomObserverPlacement;
import observermodel.spir.network.CompactGraph;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.SplittableRandom;

/**
 * 同一の次数4 RRを段階的にcluster化し、CごとのLCCとobserver残存LCC Uを測る高速実験。
 * 感染過程は回さない。各targetごとに新規生成しないため、C以外の差を抑えつつ高速化する。
 */
public final class RrClusteringStudyMain {
    private static final double[] TARGETS = {0, .05, .10, .15, .20, .25, .30, .35, .40, .45, .50};

    public static void main(String[] args) throws Exception {
        int n = integer(args, "n", 10_000);
        int placements = integer(args, "placements", 100);
        int instances = integer(args, "instances", 1);
        double phi = decimal(args, "phi", .1);
        long maxAttemptsPerTarget = Long.parseLong(value(args, "maxAttempts", "50000000"));
        long masterSeed = Long.parseLong(value(args, "seed", "20261017"));
        Path output = Path.of(value(args, "output",
                "copy/requested_variant/data/rr_c_vs_lcc.csv"));
        Files.createDirectories(output.getParent());

        try (PrintWriter writer = new PrintWriter(Files.newBufferedWriter(output))) {
            writer.println("instance,targetC,actualC,N,edges,meanDegree,lccFraction,phi,placements,meanObserverResidualLcc,attempts,accepted");
            for (int instance = 0; instance < instances; instance++) {
                SplittableRandom rewiring = new SplittableRandom(
                        SeedDerivation.derive(masterSeed, SeedDerivation.NETWORK, instance));
                Graph graph = new RandomRegularGenerator(n, 4).generate(rewiring.split());
                List<Edge> edges = new ArrayList<>(graph.edges());
                double clustering = graph.clusteringCoefficient();
                for (int targetIndex = 0; targetIndex < TARGETS.length; targetIndex++) {
                long attempts = 0, accepted = 0;
                while (clustering + 1e-12 < TARGETS[targetIndex]
                        && attempts++ < maxAttemptsPerTarget) {
                    int firstIndex = rewiring.nextInt(edges.size());
                    int secondIndex = rewiring.nextInt(edges.size() - 1);
                    if (secondIndex >= firstIndex) secondIndex++;
                    Edge first = edges.get(firstIndex), second = edges.get(secondIndex);
                    int a = first.u(), b = first.v(), c = second.u(), d = second.v();
                    if (a == c || a == d || b == c || b == d) continue;
                    if (rewiring.nextBoolean()) { int temporary = c; c = d; d = temporary; }
                    if (graph.hasEdge(a, d) || graph.hasEdge(c, b)) continue;

                    int removed = NetworkMetrics.commonNeighborCount(graph, a, b)
                            + NetworkMetrics.commonNeighborCount(graph, c, d);
                    graph.removeEdge(a, b); graph.removeEdge(c, d);
                    graph.addEdge(a, d); graph.addEdge(c, b);
                    int added = NetworkMetrics.commonNeighborCount(graph, a, d)
                            + NetworkMetrics.commonNeighborCount(graph, c, b);
                    if (added > removed) {
                        edges.set(firstIndex, new Edge(Math.min(a, d), Math.max(a, d)));
                        edges.set(secondIndex, new Edge(Math.min(c, b), Math.max(c, b)));
                        clustering += 6.0 * (added - removed) / (n * 4.0 * 3.0);
                        accepted++;
                    } else {
                        graph.removeEdge(a, d); graph.removeEdge(c, b);
                        graph.addEdge(a, b); graph.addEdge(c, d);
                    }
                }

                NetworkMetrics.validateSimple(graph);
                NetworkMetrics.validateRegular(graph, 4);
                double measured = graph.clusteringCoefficient();
                if (Math.abs(measured - clustering) > 1e-9) {
                    throw new IllegalStateException("incremental C mismatch: " + clustering + " vs " + measured);
                }
                if (measured + 1e-12 < TARGETS[targetIndex]) {
                    System.err.printf("WARNING target C %.3f not reached: %.6f%n",
                            TARGETS[targetIndex], measured);
                }

                CompactGraph compact = GraphAnalysis.compact(graph);
                double residualSum = 0;
                RandomObserverPlacement strategy = new RandomObserverPlacement();
                for (int trial = 0; trial < placements; trial++) {
                    boolean[] observers = strategy.place(graph, phi, new SplittableRandom(
                            SeedDerivation.derive(masterSeed, 0x5252434cL,
                                    instance, targetIndex, trial)));
                    residualSum += componentSearch(compact, observers) / (double) n;
                }
                writer.printf(Locale.ROOT,
                        "%d,%.8f,%.12f,%d,%d,%.12f,%.12f,%.8f,%d,%.12f,%d,%d%n",
                        instance, TARGETS[targetIndex], measured, n, graph.numberOfEdges(), graph.meanDegree(),
                        componentSearch(compact, null) / (double) n, phi, placements,
                        residualSum / placements, attempts, accepted);
                writer.flush();
                System.out.printf("RR instance=%d target C=%.2f actual=%.6f completed (%d attempts)%n",
                        instance, TARGETS[targetIndex], measured, attempts);
                }
            }
        }
    }

    private static int componentSearch(CompactGraph graph, boolean[] observers) {
        int n = graph.size(), largest = 0;
        boolean[] visited = new boolean[n]; int[] queue = new int[n];
        for (int root = 0; root < n; root++) {
            if (visited[root]) continue;
            int head = 0, tail = 0; visited[root] = true; queue[tail++] = root;
            while (head < tail) {
                int node = queue[head++];
                for (int arc = graph.arcStart(node); arc < graph.arcEnd(node); arc++) {
                    int neighbor = graph.neighborAtArc(arc);
                    if (!visited[neighbor] && !blocked(graph, node, neighbor, observers)) {
                        visited[neighbor] = true; queue[tail++] = neighbor;
                    }
                }
            }
            largest = Math.max(largest, tail);
        }
        return largest;
    }

    /** 論文のU：observerのegocentric networkに属する辺を感染経路から除く。 */
    private static boolean blocked(CompactGraph graph, int u, int v, boolean[] observers) {
        if (observers == null) return false;
        if (observers[u] || observers[v]) return true;
        for (int arc = graph.arcStart(u); arc < graph.arcEnd(u); arc++) {
            int candidate = graph.neighborAtArc(arc);
            if (observers[candidate] && graph.hasEdge(v, candidate)) return true;
        }
        return false;
    }

    private static String value(String[] args, String key, String fallback) {
        String prefix = "--" + key + "=";
        for (String arg : args) if (arg.startsWith(prefix)) return arg.substring(prefix.length());
        return fallback;
    }
    private static int integer(String[] args, String key, int fallback) {
        return Integer.parseInt(value(args, key, Integer.toString(fallback)));
    }
    private static double decimal(String[] args, String key, double fallback) {
        return Double.parseDouble(value(args, key, Double.toString(fallback)));
    }
}
