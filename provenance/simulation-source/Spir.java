package spir;

import java.util.Random;
import java.util.Set;
import java.util.HashSet;
import java.util.Arrays;

import java.nio.file.Path;
import java.nio.file.Files;
import java.io.BufferedWriter;
import java.io.IOException;

import java.util.stream.IntStream;
import java.util.concurrent.ForkJoinPool;
import java.util.concurrent.atomic.AtomicInteger;

public class Spir {
    private static class Graph {
        int N; // ノード数
        int M; // エッジ数
        int[] degrees; // 各ノードの次数
        int[] addressList;
        int[] edgeList;
        int[] reverseEdgeList;
    }

    private static Graph generateER(int N, int k, Random random) {
        if (N * k % 2 != 0) {
            throw new IllegalArgumentException("N * k must be even");
        }

        int numEdges = N * k / 2;
        int[] starts = new int[numEdges];
        int[] ends = new int[numEdges];
        int[] degrees = new int[N];
        int edgeCount = 0;
        Set<String> selected = new HashSet<>();

        while (edgeCount < numEdges) {
            int u = random.nextInt(N);
            int v = random.nextInt(N);
            if (u != v) {
                String key = u < v ? u + " " + v : v + " " + u;
                if (selected.add(key)){
                    starts[edgeCount] = u;
                    ends[edgeCount] = v;
                    degrees[u]++;
                    degrees[v]++;
                    edgeCount++;
                }
            }
        }

        int[] addressList = new int[N+1];
        int[] cursorList = new int[N+1];

        for (int i = 0; i < N; i++) {
            addressList[i+1] = addressList[i] + degrees[i];
            cursorList[i+1] = addressList[i+1];
        }

        int[] edgeList = new int[numEdges * 2];
        int[] reverseEdgeList = new int[numEdges * 2];

        for (int i = 0; i < numEdges; i++) {
            int u = starts[i];
            int v = ends[i];

            int uv = cursorList[u]++;
            int vu = cursorList[v]++;

            edgeList[uv] = v;
            edgeList[vu] = u;
            reverseEdgeList[uv] = vu;
            reverseEdgeList[vu] = uv;
        }

        Graph graph = new Graph();
        graph.N = N;
        graph.M = numEdges;
        graph.degrees = degrees;
        graph.addressList = addressList;
        graph.edgeList = edgeList;
        graph.reverseEdgeList = reverseEdgeList;

        return graph;
    }

    private static Graph generateGleeson(int N, int k, int c1, Random random) {
        if (N % c1 != 0) {
            throw new IllegalArgumentException("N must be divisible by c1");
        }

        // まず、N/c1個のノードを持つERグラフを生成する
        int erN = N/c1;
        Graph er = generateER(erN, k, random);
        int erM = er.M;

        int M = erN * (c1 * (c1 - 1)) / 2 + erM;
        int[] starts = new int[M];
        int[] ends = new int[M];

        int edgeCount = 0;
        int[] degrees = new int[N];

        // ERで頂点となっていたものを頂点数c1の完全グラフに置き換える
        for (int i=0; i<erN; i++) {
            for (int j=0; j<c1; j++) {
                for (int l=j+1; l<c1; l++) {
                    starts[edgeCount] = i * c1 + j;
                    ends[edgeCount] = i * c1 + l;

                    degrees[i * c1 + j]++;
                    degrees[i * c1 + l]++;

                    edgeCount++;
                }
            }
        }

        // ERのエッジをc1個のノードにランダムに割り当てる
        for (int u=0; u<erN; u++) {
            for (int i=0; i<er.degrees[u]; i++) {
                int v = er.edgeList[er.addressList[u] + i];

                if (u >= v) {
                    continue; // ERのエッジは一方向にしか記録されていないので、u<vのときだけ処理する
                }

                int gleesonStart = u * c1 + random.nextInt(c1);
                int gleesonEnd = v * c1 + random.nextInt(c1);

                starts[edgeCount] = gleesonStart;
                ends[edgeCount] = gleesonEnd;

                degrees[gleesonStart]++;
                degrees[gleesonEnd]++;

                edgeCount++;
            }
        }


        int[] addressList = new int[N+1];
        int[] cursorList = new int[N+1];

        for (int i = 0; i < N; i++) {
            addressList[i+1] = addressList[i] + degrees[i];
            cursorList[i+1] = addressList[i+1];
        }

        int[] edgeList = new int[M * 2];
        int[] reverseEdgeList = new int[M * 2];

        for (int i = 0; i < M; i++) {
            int u = starts[i];
            int v = ends[i];

            int uv = cursorList[u]++;
            int vu = cursorList[v]++;

            edgeList[uv] = v;
            edgeList[vu] = u;
            reverseEdgeList[uv] = vu;
            reverseEdgeList[vu] = uv;
        }

        Graph graph = new Graph();
        graph.N = N;
        graph.M = M;
        graph.degrees = degrees;
        graph.addressList = addressList;
        graph.edgeList = edgeList;
        graph.reverseEdgeList = reverseEdgeList;

        return graph;
    }

    private static class SimResult {
        int nonIsolatedR;
        int totalR;
    }

    // SIペアを削除する処理
    private static int removeSI(int edgeIdx, int[] siList, int[] siPosition, int numSI) {
        int pos = siPosition[edgeIdx];

        // SIペアとして登録されていない場合
        if (pos < 0) {
            return numSI; // すでに削除済みの場合は何もしない。
        }

        int lastEdge = siList[numSI - 1];

        siList[pos] = lastEdge;
        siPosition[lastEdge] = pos;

        siPosition[edgeIdx] = -1;

        return numSI - 1;
    }

    // SPペアを削除する処理
    private static int removeSP(int edgeIdx, int[] spList, int[] spPosition, int numSP) {
        int pos = spPosition[edgeIdx];

        // SPペアとして登録されていない場合
        if (pos < 0) {
            return numSP; // すでに削除済みの場合は何もしない。
        }

        int lastEdge = spList[numSP - 1];

        spList[pos] = lastEdge;
        spPosition[lastEdge] = pos;

        spPosition[edgeIdx] = -1;

        return numSP - 1;
    }

    private static final byte S = 0, P = 1, I = 2, R = 3, Q = 4;

    private static final class Epidemic {
        final Graph graph;
        final boolean[] observers;
        final byte[] state;
        final int[] presymptomatic, infectious, casePosition, detectors;
        final int[] sp, si, spPosition, siPosition;
        final int radius;
        final int[] isolatedByState = new int[4];
        int numP, numI, numSP, numSI, totalInfected, recovered;

        int quarantinedInfected() {
            return isolatedByState[P] + isolatedByState[I] + isolatedByState[R];
        }

        Epidemic(Graph graph, boolean[] observers, int radius) {
            if (radius != 1 && radius != 2) throw new IllegalArgumentException("Isolation radius");
            this.graph = graph;
            this.observers = observers;
            this.radius = radius;
            state = new byte[graph.N];
            presymptomatic = new int[graph.N];
            infectious = new int[graph.N];
            casePosition = new int[graph.N];
            detectors = new int[graph.N];
            sp = new int[graph.M];
            si = new int[graph.M];
            spPosition = new int[2 * graph.M];
            siPosition = new int[2 * graph.M];
            Arrays.fill(spPosition, -1);
            Arrays.fill(siPosition, -1);
        }

        void removeCase(int u) {
            int[] cases = state[u] == P ? presymptomatic : infectious;
            int last = state[u] == P ? --numP : --numI;
            int moved = cases[last];
            int position = casePosition[u];
            cases[position] = moved;
            casePosition[moved] = position;
        }

        void removeEdges(int u) {
            for (int edge = graph.addressList[u]; edge < graph.addressList[u + 1]; edge++) {
                int reverse = graph.reverseEdgeList[edge];
                numSP = removeSP(edge, sp, spPosition, numSP);
                numSP = removeSP(reverse, sp, spPosition, numSP);
                numSI = removeSI(edge, si, siPosition, numSI);
                numSI = removeSI(reverse, si, siPosition, numSI);
            }
        }

        void addEdges(int u, byte stage) {
            for (int edge = graph.addressList[u]; edge < graph.addressList[u + 1]; edge++) {
                if (state[graph.edgeList[edge]] != S) continue;
                if (stage == P) {
                    spPosition[edge] = numSP;
                    sp[numSP++] = edge;
                } else {
                    siPosition[edge] = numSI;
                    si[numSI++] = edge;
                }
            }
        }

        void isolate(int u) {
            byte previous = state[u];
            if (previous == Q) return;
            if (previous == P || previous == I) removeCase(u);
            if (previous == R) recovered--;
            isolatedByState[previous]++;
            state[u] = Q;
            removeEdges(u);
        }

        void detect(int u) {
            // 発動する観測者を、隔離が始まる前に全員確定する。
            int count = 0;
            if (observers[u]) detectors[count++] = u;
            for (int edge = graph.addressList[u]; edge < graph.addressList[u + 1]; edge++) {
                int v = graph.edgeList[edge];
                if (observers[v] && state[v] != Q) detectors[count++] = v;
            }
            for (int i = 0; i < count; i++) {
                int observer = detectors[i];
                isolate(observer);
                for (int edge = graph.addressList[observer]; edge < graph.addressList[observer + 1]; edge++) {
                    int neighbor = graph.edgeList[edge];
                    isolate(neighbor);
                    if (radius == 2) {
                        for (int next = graph.addressList[neighbor]; next < graph.addressList[neighbor + 1]; next++) {
                            isolate(graph.edgeList[next]);
                        }
                    }
                }
            }
        }

        void onset(int u) {
            if (state[u] == P) {
                removeCase(u);
                removeEdges(u);
            }
            state[u] = I;
            casePosition[u] = numI;
            infectious[numI++] = u;
            addEdges(u, I);
            detect(u);
        }

        void infect(int u, boolean spir) {
            if (state[u] != S) throw new IllegalStateException("Target must be susceptible");
            totalInfected++;
            removeEdges(u);
            if (spir) {
                state[u] = P;
                casePosition[u] = numP;
                presymptomatic[numP++] = u;
                addEdges(u, P);
            } else {
                onset(u);
            }
        }

        void recover(int u) {
            removeCase(u);
            removeEdges(u);
            state[u] = R;
            recovered++;
        }
    }

    static int sampleObserversAndSeed(boolean[] isObserver, double f, Random random) {
        if (!(f >= 0.0 && f <= 1.0)) {
            throw new IllegalArgumentException("Observer probability f must be in [0, 1]");
        }

        int nonObserverCount = 0;
        for (int u = 0; u < isObserver.length; u++) {
            isObserver[u] = random.nextDouble() < f;
            if (!isObserver[u]) {
                nonObserverCount++;
            }
        }

        if (nonObserverCount == 0) {
            throw new IllegalStateException("No non-observer is available as an infection seed");
        }

        int seedRank = random.nextInt(nonObserverCount);
        for (int u = 0; u < isObserver.length; u++) {
            if (!isObserver[u] && seedRank-- == 0) {
                return u;
            }
        }
        throw new AssertionError("Non-observer seed rank was not found");
    }

    private static SimResult runSPIR(Graph g, double lambdaSPIR, double muPtoI, double muItoR,
            double f, Random random) {
        return runSPIR(g, lambdaSPIR, muPtoI, muItoR, f, random, 1);
    }

    private static SimResult runSPIR(Graph g, double lambdaSPIR, double muPtoI, double muItoR,
            double f, Random random, int radius) {
        return runEpidemic(g, true, lambdaSPIR, muPtoI, muItoR, f, random, radius);
    }

    private static SimResult runSIR(Graph g, double lambdaSIR, double muItoR, double f, Random random) {
        return runEpidemic(g, false, lambdaSIR, 0, muItoR, f, random, 1);
    }

    private static SimResult runEpidemic(Graph g, boolean spir, double lambda, double muPtoI,
            double muItoR, double f, Random random, int radius) {
        boolean[] observers = new boolean[g.N];
        int initial = sampleObserversAndSeed(observers, f, random);
        Epidemic epidemic = new Epidemic(g, observers, radius);
        epidemic.infect(initial, spir);

        while (epidemic.numP > 0 || epidemic.numI > 0) {
            double fromP = lambda * epidemic.numSP;
            double transmission = fromP + lambda * epidemic.numSI;
            double onset = muPtoI * epidemic.numP;
            double total = transmission + onset + muItoR * epidemic.numI;
            double draw = random.nextDouble() * total;
            if (draw < transmission) {
                int edge = draw < fromP ? epidemic.sp[random.nextInt(epidemic.numSP)]
                        : epidemic.si[random.nextInt(epidemic.numSI)];
                epidemic.infect(g.edgeList[edge], spir);
            } else if (draw < transmission + onset) {
                epidemic.onset(epidemic.presymptomatic[random.nextInt(epidemic.numP)]);
            } else {
                epidemic.recover(epidemic.infectious[random.nextInt(epidemic.numI)]);
            }
        }

        if (epidemic.totalInfected != epidemic.recovered + epidemic.quarantinedInfected()) {
            throw new IllegalStateException("Final infection count is inconsistent");
        }
        SimResult result = new SimResult();
        result.nonIsolatedR = epidemic.recovered;
        result.totalR = epidemic.totalInfected;
        return result;
    }

    private static void printProgress(int completed, int total, long startTime) {
        int barLength = 100;
        double progress = (double) completed / total;
        int filled = (int) (barLength * progress);

        StringBuilder bar = new StringBuilder();

        bar.append("[");

        for (int i=0; i<barLength; i++) {
            bar.append(i < filled ? "#" : "-");
        }

        bar.append("] ");

        double elapsed = (System.nanoTime() - startTime) / 1e9;
        double remaining = completed > 0 ? elapsed * (total - completed) / completed : 0;

        long hours = (long) remaining / 3600;
        long minutes = ((long) remaining % 3600) / 60;
        long seconds = (long) remaining % 60;

        System.out.printf("\r%s %6.2f%% (%d/%d) - ETA: %02d:%02d:%02d", bar, progress * 100, completed, total, hours, minutes, seconds);

        System.out.flush();
    }

    public static void main(String[] args) throws IOException {
        if (args.length > 1 || (args.length == 1 && !args[0].equals("--sir"))) {
            throw new IllegalArgumentException("Usage: Spir [--sir]");
        }
        boolean sir = args.length == 1;

        // ネットワーク生成のパラメータ
        String graphType = "ER";
        int N = 60000;
        int k = 6; // ERグラフの平均次数

        int c1 = 6; // Gleeson完全グラフのサイズ

        // シミュレーションのパラメータ
        int numGraphs = 10; {/* 何個のネットワークを生成するか*/}
        int itr = 1000; {/* 1ネットワークあたり何回試行するか*/}
        double minTSIR = 0.0;
        double maxTSIR = 0.9;
        int numTSIR = 100;
        double[] TSPIRList = new double[numTSIR];
        for (int i=0; i<numTSIR; i++) {
            TSPIRList[i] = minTSIR + i * (maxTSIR - minTSIR) / (numTSIR - 1);
        }
        double muItoR = 1.0;
        double[] alphaList = sir ? new double[]{Double.NaN} : new double[]{0.5, 2.0};
        double f = 0.1; // 各頂点が独立にオブザーバーに選ばれる確率

        long graphSeed = 42L;
        long simSeed = 123L;

        // 出力ディレクトリの設定
        String abst = sir ? "obs-sir-terminal-q" : "obs-spir-terminal-q";

        // 使用コア数設定
        int numThreads = Integer.parseInt(System.getenv().getOrDefault("RESEARCH_PARALLELISM", "2"));
        ForkJoinPool pool = new ForkJoinPool(numThreads);

        // 進捗表示用
        int totalSimulations = numGraphs * itr * TSPIRList.length * alphaList.length;
        AtomicInteger completedSimulations = new AtomicInteger(0);

        long startTime = System.nanoTime();

        Path outputDir = Path.of("out", abst, graphType, "N=" + N, "k=" + k);
        Files.createDirectories(outputDir);

        System.out.println("N=" + N + ", k=" + k + ", numGraphs=" + numGraphs + ", itr=" + itr);
        System.out.println("starting simulations...");

        try {
            pool.submit(() -> {

                IntStream.range(0, numGraphs).parallel().forEach(graphIdx -> {
                    Random graphRandom = new Random(graphSeed + graphIdx);
                    Graph graph = new Graph();
                    if (graphType.equals("ER")) {
                        graph = generateER(N, k, graphRandom);
                    } else if (graphType.equals("Gleeson")) {
                        graph = generateGleeson(N, k, c1, graphRandom);
                    } else {
                        throw new IllegalArgumentException("Unknown graph type: " + graphType);
                    }

                    Path outputPath = outputDir.resolve("graph" + graphIdx + ".csv");

                    try (BufferedWriter writer = Files.newBufferedWriter(outputPath)) {
                        writer.write(sir ? "itr,T,lambda,muPtoI,muItoR,alpha,f,nonIsolatedR,totalR"
                                : "itr,TSPIR,lambda,muPtoI,muItoR,alpha,f,nonIsolatedR,totalR");
                        writer.newLine();

                        synchronized (System.out) {
                            printProgress(completedSimulations.get(), totalSimulations, startTime);
                        }

                        for (int itrIdx = 0; itrIdx < itr; itrIdx++) {
                            for (double TSPIR : TSPIRList) {
                                for (double alpha : alphaList) {
                                    double muPtoI = sir ? 0 : muItoR / alpha;
                                    double lambda = sir ? muItoR * TSPIR / (1 - TSPIR)
                                            : (-(muItoR + muPtoI) + Math.sqrt((muItoR + muPtoI) * (muItoR + muPtoI) + 4 * muItoR * muPtoI * TSPIR / (1 - TSPIR))) / 2;
                                    Random simRandom = new Random(simSeed + graphIdx * itr + itrIdx);
                                    SimResult result = sir ? runSIR(graph, lambda, muItoR, f, simRandom)
                                            : runSPIR(graph, lambda, muPtoI, muItoR, f, simRandom);

                                    writer.write(String.format("%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.2f,%d,%d", graphIdx * itr + itrIdx, TSPIR, lambda, muPtoI, muItoR, alpha, f, result.nonIsolatedR, result.totalR));
                                    writer.newLine();

                                    int completed = completedSimulations.incrementAndGet();
                                    
                                    if (completed % 100 == 0 || completed == totalSimulations) {
                                        synchronized (System.out) {
                                            printProgress(completed, totalSimulations, startTime);
                                        }
                                    }
                                }
                            }
                        }
                    } catch (IOException e) {
                        throw new java.io.UncheckedIOException(e);
                    }
                });
            }).join();
        } finally {
            pool.shutdown();
            pool.close();
        }

        long endTime = System.nanoTime();
        double elapsedTimeInSeconds = (endTime - startTime) / 1e9;
        System.out.printf("\nSimulations completed in %.2f seconds.\n", elapsedTimeInSeconds);
        System.out.println("Results saved to " + outputDir);

    }

}
