package observermodel.replication;

import observermodel.experiment.SeedDerivation;
import observermodel.observer.RandomObserverPlacement;
import observermodel.spir.network.CompactGraph;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;
import java.util.SplittableRandom;

/** ER起点の次数保存cluster化についてCとLCCを測定する独立実験。 */
public final class ErClusteringStudyMain {
    private static final double[] TARGETS = {0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30};

    public static void main(String[] args) throws Exception {
        int n = integer(args, "n", 100_000);
        int placements = integer(args, "placements", 1_000);
        int instances = integer(args, "instances", 1);
        double meanDegree = decimal(args, "meanDegree", 4);
        double phi = decimal(args, "phi", 0.1);
        long maxAttempts = Long.parseLong(value(args, "maxAttempts", "200000000"));
        long masterSeed = Long.parseLong(value(args, "seed", "20261009"));
        Path output = Path.of(value(args, "output", "copy/requested_variant/data/c_vs_lcc.csv"));
        Files.createDirectories(output.getParent());
        try (PrintWriter writer = new PrintWriter(Files.newBufferedWriter(output))) {
            writer.println("instance,targetC,actualC,N,edges,meanDegree,lccFraction,phi,placements,meanObserverResidualLcc");
            for (int instance = 0; instance < instances; instance++) {
                for (int ci = 0; ci < TARGETS.length; ci++) {
                    long seed = SeedDerivation.derive(masterSeed, SeedDerivation.NETWORK, instance, ci);
                    var generated = new ErClusteredGenerator().generate(n, meanDegree, TARGETS[ci],
                            maxAttempts, new SplittableRandom(seed));
                    CompactGraph graph = GraphAnalysis.compact(generated.graph());
                    double residual = 0;
                    RandomObserverPlacement placement = new RandomObserverPlacement();
                    for (int trial = 0; trial < placements; trial++) {
                        boolean[] observers = placement.place(generated.graph(), phi,
                                new SplittableRandom(SeedDerivation.derive(masterSeed, 0x554c4343L,
                                        instance, ci, trial)));
                        residual += residualLcc(graph, observers) / (double) n;
                    }
                    writer.printf(Locale.ROOT, "%d,%.8f,%.12f,%d,%d,%.12f,%.12f,%.8f,%d,%.12f%n",
                            instance, TARGETS[ci], generated.clustering(), n, graph.numberOfEdges(),
                            graph.meanDegree(), largestLcc(graph) / (double) n, phi, placements,
                            residual / placements);
                    writer.flush();
                    System.out.printf("C target=%.3f actual=%.6f completed%n", TARGETS[ci], generated.clustering());
                }
            }
        }
    }

    private static int largestLcc(CompactGraph graph) {
        return componentSearch(graph, null);
    }

    /** observerのego network内の辺を除いたgraphのLCC U。 */
    private static int residualLcc(CompactGraph graph, boolean[] observers) {
        return componentSearch(graph, observers);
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

    private static boolean blocked(CompactGraph graph, int u, int v, boolean[] observers) {
        if (observers == null) return false;
        if (observers[u] || observers[v]) return true;
        int node = graph.degree(u) <= graph.degree(v) ? u : v;
        int other = node == u ? v : u;
        for (int arc = graph.arcStart(node); arc < graph.arcEnd(node); arc++) {
            int candidate = graph.neighborAtArc(arc);
            if (observers[candidate] && graph.hasEdge(other, candidate)) return true;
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
