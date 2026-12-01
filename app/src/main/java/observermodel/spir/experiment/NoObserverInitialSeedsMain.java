package observermodel.spir.experiment;

import observermodel.experiment.SeedDerivation;
import observermodel.spir.*;
import observermodel.spir.network.CompactGraph;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.IntStream;
import java.util.zip.GZIPOutputStream;

/** Matched-P comparison with uniformly selected simultaneous seeds and no observers. */
public final class NoObserverInitialSeedsMain {
    private static final long MASTER = 20261027;
    private record Point(String network, double value, ModelType model, double mu1, double mu2, String id) {}
    private record Sample(long seed, int[] initialNodes, int recovered, double duration) {}
    private record Worker(SpirSimulator simulator, SeedRecorder recorder) {}

    private static final class SeedRecorder implements EpidemicEventListener {
        private final int[] nodes;
        private int count, transmissions;
        private byte expectedState;

        SeedRecorder(int initialCount) { nodes = new int[initialCount]; }
        void reset(ModelType model) {
            count = transmissions = 0;
            expectedState = model == ModelType.SIR ? SpirSimulator.INFECTED : SpirSimulator.PRESYMPTOMATIC;
        }
        @Override public void initialInfection(int node, byte state) {
            if (state != expectedState || count == nodes.length) throw new IllegalStateException("invalid initial cases");
            nodes[count++] = node;
        }
        @Override public void transmission(int source, int target, byte state, double time) { transmissions++; }
        @Override public void quarantine(int node, double time) { throw new IllegalStateException("quarantine at phi=0"); }
        @Override public void detection(int observer, int detectedCase, double time) { throw new IllegalStateException("detection at phi=0"); }
    }

    public static void main(String[] args) throws Exception {
        Path out = Path.of(value(args, "out", "out/audited_observer_er_ba_n100000/phi0_seed100_r100"));
        Path graphs = Path.of(value(args, "graphs", "out/audited_observer_er_ba_n100000"));
        Path plan = Path.of(value(args, "plan", graphs.resolve("phi0/plan_phi0.csv").toString()));
        int runs = Integer.parseInt(value(args, "runs", "100"));
        int initialCount = Integer.parseInt(value(args, "initial", "100"));
        int parallelism = Integer.parseInt(value(args, "parallelism", "8"));
        int expectedN = Integer.parseInt(value(args, "n", "100000"));
        if (runs < 2 || initialCount < 1 || initialCount > expectedN || parallelism < 1)
            throw new IllegalArgumentException("invalid run/initial/node counts");
        List<Point> points = Files.readAllLines(plan).stream().skip(1).filter(s -> !s.isBlank()).map(line -> {
            String[] f = line.split(",");
            double phi = Double.parseDouble(f[1]), p = Double.parseDouble(f[3]);
            double mu1 = Double.parseDouble(f[5]), mu2 = Double.parseDouble(f[6]);
            if (phi != 0 || !f[2].equals("P") || !Set.of("ER", "BA").contains(f[0])
                    || !Double.isFinite(p) || p < 0 || p >= 1
                    || !Double.isFinite(mu1) || mu1 <= 0 || !Double.isFinite(mu2) || mu2 <= 0)
                throw new IllegalArgumentException("expected valid phi=0, P-axis plan");
            return new Point(f[0], p, ModelType.valueOf(f[4]), mu1, mu2, f[7]);
        }).toList();
        if (points.stream().map(Point::id).distinct().count() != points.size())
            throw new IllegalArgumentException("duplicate condition ids");
        Map<String, CompactGraph> networks = new LinkedHashMap<>();
        // Audit both persisted graphs before generating any epidemic data.
        for (String network : List.of("ER", "BA")) {
            CompactGraph graph = AuditedStudyNetworks.load(graphs, network);
            graph.validateSimple();
            var audit = AuditedStudyNetworks.audit(network, graph, 0);
            if (graph.size() != expectedN || Math.abs(audit.meanDegree() - 4) > .03)
                throw new IllegalStateException("network preflight failed");
            System.out.printf(Locale.ROOT, "PREFLIGHT %s N=%d meanDegree=%.8f giant=%d (%.8f)%n",
                    network, graph.size(), audit.meanDegree(), audit.giantSize(), audit.giantFraction());
            networks.put(network, graph);
        }
        Files.createDirectories(out);
        String stem = plan.getFileName().toString().replace(".csv", "") + "_k" + initialCount + "_r" + runs;
        Path rawFile = out.resolve("raw_" + stem + ".csv.gz"), summaryFile = out.resolve("summary_" + stem + ".csv");
        if (Files.exists(rawFile) || Files.exists(summaryFile))
            throw new FileAlreadyExistsException("use a new output directory for a new seed-count experiment");
        Path rawTemp = out.resolve("raw_" + stem + ".tmp"), summaryTemp = out.resolve("summary_" + stem + ".tmp");
        try (PrintWriter raw = new PrintWriter(new GZIPOutputStream(Files.newOutputStream(rawTemp)));
             PrintWriter summary = new PrintWriter(Files.newBufferedWriter(summaryTemp));
             ForkJoinPool pool = new ForkJoinPool(parallelism)) {
            raw.println("id,run,randomSeed,initialInfectedCount,initialNodes,recoveredCount,duration");
            summary.println("id,networkType,phi,axis,value,model,mu1,mu2,lambda,lambda1,lambda2,P,N,runs,initialInfectedCount,meanRinf,sdRinf,ci95Lower,ci95Upper,majorRuns,majorOutbreakProbability,meanRinfGivenMajor");
            for (var entry : networks.entrySet()) {
                String network = entry.getKey(); CompactGraph graph = entry.getValue();
                boolean[] observers = new boolean[graph.size()];
                int networkCode = network.equals("ER") ? 0 : 1;
                ThreadLocal<Worker> workers = ThreadLocal.withInitial(() -> new Worker(new SpirSimulator(graph), new SeedRecorder(initialCount)));
                for (Point p : points) {
                    if (!p.network.equals(network)) continue;
                    double lambda = p.model == ModelType.SIR ? TransmissionProbability.sirLambda(p.value, 1)
                            : TransmissionProbability.spirLambda(p.value, p.mu1, p.mu2);
                    double probability = p.model == ModelType.SIR ? TransmissionProbability.sir(lambda, 1)
                            : TransmissionProbability.spir(lambda, p.mu1, p.mu2);
                    long base = SeedDerivation.derive(MASTER, SeedDerivation.EPIDEMIC, networkCode,
                            Double.doubleToLongBits(0), 1, Double.doubleToLongBits(p.value), initialCount);
                    Sample[] samples = new Sample[runs];
                    pool.submit(() -> IntStream.range(0, runs).parallel().forEach(run -> {
                        Worker w = workers.get(); w.recorder.reset(p.model);
                        long seed = SeedDerivation.derive(base, run);
                        SpirResult result = w.simulator.simulateReactiveObserversDiagnostic(p.model, observers,
                                lambda, p.model == ModelType.SIR ? 1 : p.mu2, p.mu1,
                                seed, w.recorder, true, initialCount);
                        int[] nodes = w.recorder.nodes.clone();
                        if (w.recorder.count != initialCount || Arrays.stream(nodes).distinct().count() != initialCount
                                || result.finalRecoveredCount() != initialCount + w.recorder.transmissions
                                || result.immunizedCount() != 0 || result.activatedObserverCount() != 0
                                || w.simulator.quarantinedInfectedCount() != 0
                                || (lambda == 0 && result.finalRecoveredCount() != initialCount))
                            throw new IllegalStateException("seed-count or no-observer invariant failed");
                        samples[run] = new Sample(seed, nodes, result.finalRecoveredCount(), result.duration());
                    })).join();
                    double mean = 0, m2 = 0, majorSum = 0; int major = 0;
                    for (int run = 0; run < runs; run++) {
                        Sample s = samples[run]; double fraction = s.recovered / (double) graph.size();
                        double delta = fraction - mean; mean += delta / (run + 1); m2 += delta * (fraction - mean);
                        if (fraction >= .01) { major++; majorSum += fraction; }
                        String nodes = String.join(";", Arrays.stream(s.initialNodes).mapToObj(Integer::toString).toList());
                        raw.printf(Locale.ROOT, "%s,%d,%d,%d,%s,%d,%.12f%n", p.id, run, s.seed, initialCount, nodes, s.recovered, s.duration);
                    }
                    double sd = Math.sqrt(m2 / (runs - 1)), half = 1.96 * sd / Math.sqrt(runs);
                    summary.printf(Locale.ROOT, "%s,%s,0,P,%.8f,%s,%.8f,%.8f,%.12f,%.12f,%.12f,%.12f,%d,%d,%d,%.12f,%.12f,%.12f,%.12f,%d,%.12f,%.12f%n",
                            p.id, network, p.value, p.model, p.mu1, p.mu2, lambda, lambda, lambda, probability,
                            graph.size(), runs, initialCount, mean, sd, Math.max(0, mean - half), Math.min(1, mean + half),
                            major, major / (double) runs, major == 0 ? Double.NaN : majorSum / major);
                    raw.flush(); summary.flush();
                    if (raw.checkError() || summary.checkError()) throw new IOException("output failed");
                    System.out.printf(Locale.ROOT, "%s P=%.2f %s mu1=%.1f initial=%d runs=%d completed%n",
                            network, p.value, p.model, p.mu1, initialCount, runs);
                }
            }
        }
        Files.move(rawTemp, rawFile, StandardCopyOption.ATOMIC_MOVE);
        Files.move(summaryTemp, summaryFile, StandardCopyOption.ATOMIC_MOVE);
        System.out.println(summaryFile.toAbsolutePath());
    }

    private static String value(String[] args, String key, String fallback) {
        String prefix = "--" + key + "=";
        for (String arg : args) if (arg.startsWith(prefix)) return arg.substring(prefix.length());
        return fallback;
    }
}
