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

    // 頂点を隔離する処理のSPIR版
    private static int[] isolatedNodeSPIR(Graph g, int u, boolean[] isIsolated, int[] spList, int[] spPosition, int numSP, int[] siList, int[] siPosition, int numSI) {
        isIsolated[u] = true;

        for (int i=0; i<g.degrees[u]; i++) {
            int edgeIdx = g.addressList[u] + i;
            numSP = removeSP(edgeIdx, spList, spPosition, numSP); // uの状態によらず、u->vのSPペアを削除する
            numSP = removeSP(g.reverseEdgeList[edgeIdx], spList, spPosition, numSP); // uの状態によらず、v->uのSPペアを
            numSI = removeSI(edgeIdx, siList, siPosition, numSI); // uの状態によらず、u->vのSIペアを削除する
            numSI = removeSI(g.reverseEdgeList[edgeIdx], siList, siPosition, numSI); // uの状態によらず、v->uのSIペアを削除する
        }

        return new int[]{numSP, numSI};
    }

    // PからIになる感染イベント後の状態更新処理
    private static int[] updateAfterInfectionFromP(Graph g, int u, byte[] state, boolean[] isObserver, boolean[] isIsolated, int[] spList, int[] spPosition, int numSP, int[] siList, int[] siPosition, int numSI, int[] detectedObservers) {
        if (isIsolated[u]) {
            return new int[]{numSP, numSI}; // uが隔離されている場合は何もしない
        }

        int numDetected = 0;

        if (isObserver[u]) {
            detectedObservers[numDetected] = u;
            numDetected++;
        }

        // uが新規感染
        for (int i=0; i<g.degrees[u]; i++) {
            int v = g.edgeList[g.addressList[u] + i];

            // u->vがP->SからI->Sに変化する場合、SPペアを削除し、SIペアを追加する
            if (state[v] == 0 && !isIsolated[v]) {
                numSP = removeSP(g.addressList[u] + i, spList, spPosition, numSP);
                siList[numSI] = g.addressList[u] + i;
                siPosition[g.addressList[u] + i] = numSI;
                numSI++;
            }

            // 感染を検知したオブサーバーを記録
            if (isObserver[v] && !isIsolated[v]) {
                detectedObservers[numDetected] = v;
                numDetected++;
            }
        }

        // 検知した全オブサーバーについて隔離を発動
        for (int i=0; i<numDetected; i++) {
            int obs = detectedObservers[i];

            // オブサーバー自身を隔離
            if (!isIsolated[obs]) {
                // オブサーバーを隔離し、関連するSPとSIペアを更新する
                int[] arr = isolatedNodeSPIR(g, obs, isIsolated, spList, spPosition, numSP, siList, siPosition, numSI);
                numSP = arr[0];
                numSI = arr[1];
            }

            // オブサーバーの全隣接頂点を隔離
            for (int j=0; j<g.degrees[obs]; j++) {
                int w = g.edgeList[g.addressList[obs] + j];

                if (!isIsolated[w]) {
                    int[] arr = isolatedNodeSPIR(g, w, isIsolated, spList, spPosition, numSP, siList, siPosition, numSI);
                    numSP = arr[0];
                    numSI = arr[1];
                }
            }
        }

        return new int[]{numSP, numSI};
    }
    private static SimResult runSPIR(Graph g, double lambdaSPIR, double muPtoI, double muItoR, double f, Random random) {
        int numP = 0;
        int numI = 0;
        int[] presymptomaticList = new int[g.N];
        int[] infectedList = new int[g.N];
        byte[] state = new byte[g.N]; // 0: S, 1: P, 2: I, 3: R

        // SPペアの管理
        int numSP = 0;
        int[] spList = new int[g.M];
        int[] spPosition = new int[g.M * 2];
        Arrays.fill(spPosition, -1);

        // SIペアの管理
        int numSI = 0;
        int[] siList = new int[g.M];
        int[] siPosition = new int[g.M * 2];
        Arrays.fill(siPosition, -1);

        int numNonIsolatedR = 0;
        int numTotalR = 0;

        // オブサーバーをランダムに選ぶ
        boolean[] isObserver = new boolean[g.N];
        int[] nodes = new int[g.N];
        
        for (int i=0; i<g.N; i++) {
            nodes[i] = i;
        }

        int numObservers = (int)(f * g.N);

        for (int i=0; i<numObservers; i++) {
            int j = i + random.nextInt(g.N - i);
            int temp = nodes[i];
            nodes[i] = nodes[j];
            nodes[j] = temp;

            isObserver[nodes[i]] = true;
        }

        // 初期感染者をオブサーバー以外からランダムに選び、Pにする。
        int initialInfected = nodes[random.nextInt(g.N - numObservers) + numObservers];
        state[initialInfected] = 1;
        presymptomaticList[numP] = initialInfected;
        numP++;

        // 初期感染からP->Sのエッジを記録する
        for (int i=0; i<g.degrees[initialInfected]; i++) {
            spList[numSP] = g.addressList[initialInfected] + i;
            spPosition[g.addressList[initialInfected] + i] = numSP;
            numSP++;
        }

        boolean[] isIsolated = new boolean[g.N];
        int[] detectedObservers = new int[g.N]; // 同時に感染を検知したオブサーバーの数を記録するための配列

        while (numP > 0 || numI > 0) {
            double infectionRateFromSP = lambdaSPIR * numSP;
            double infectionRateFromSI = lambdaSPIR * numSI;
            double recoveryRateToI = muPtoI * numP;
            double recoveryRateToR = muItoR * numI;
            double infectionRate = infectionRateFromSP + infectionRateFromSI;
            double recoveryRate = recoveryRateToI + recoveryRateToR;
            double totalRate = infectionRate + recoveryRate;

            // 感染イベントと回復イベントの選択
            double r = random.nextDouble() * totalRate;

            if (r < infectionRate) {
                // Iからの感染イベント
                int edgeIdx = r < infectionRateFromSP ? spList[random.nextInt(numSP)] : siList[random.nextInt(numSI)];
                int u = g.edgeList[edgeIdx];

                state[u] = 1;
                presymptomaticList[numP] = u;
                numP++;

                // uがPになる
                for (int i=0; i<g.degrees[u]; i++) {
                    int v = g.edgeList[g.addressList[u] + i];

                    // u->vがS->SからS->Pに変化する場合、SPペアを追加する
                    if (state[v] == 0 && !isIsolated[v]) {
                        spList[numSP] = g.addressList[u] + i;
                        spPosition[g.addressList[u] + i] = numSP;
                        numSP++;

                    // u->vがS->PからP->Pに変化する場合、SPペアを削除する
                    } else if (state[v] == 1) {
                        numSP = removeSP(g.reverseEdgeList[g.addressList[u] + i], spList, spPosition, numSP);

                    // u->vがS->IからP->Iに変化する場合、SIペアを削除する
                    } else if (state[v] == 2) {
                        numSI = removeSI(g.reverseEdgeList[g.addressList[u] + i], siList, siPosition, numSI);
                    }
                }

            } else {
                if (r < infectionRate + recoveryRateToI) { // P->I
                    int idx = random.nextInt(numP);
                    int u = presymptomaticList[idx];

                    state[u] = 2;

                    int lastIdx = numP - 1;
                    presymptomaticList[idx] = presymptomaticList[lastIdx];
                    numP--;

                    infectedList[numI] = u;
                    numI++;

                    int[] after = updateAfterInfectionFromP(g, u, state, isObserver, isIsolated, spList, spPosition, numSP, siList, siPosition, numSI, detectedObservers);
                    numSP = after[0];
                    numSI = after[1];

                } else { // I->R
                    int idx = random.nextInt(numI);
                    int u = infectedList[idx];

                    state[u] = 3;
                    numTotalR++;

                    int lastIdx = numI - 1;
                    infectedList[idx] = infectedList[lastIdx];
                    numI--;

                    // I->Sのエッジを更新する
                    for (int i=0; i<g.degrees[u]; i++) {
                        numSI = removeSI(g.addressList[u] + i, siList, siPosition, numSI);
                    }
                }
            }
        }

        for (int i=0; i<g.N; i++) {
            // 最終的に隔離されずに回復したノードの数を数える
            if (state[i] == 3 && !isIsolated[i]) {
                numNonIsolatedR++;
            }
        }

        SimResult result = new SimResult();
        result.nonIsolatedR = numNonIsolatedR;
        result.totalR = numTotalR;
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
        double[] alphaList = {0.5, 2.0};
        double f = 0.1; // オブサーバーの割合

        long graphSeed = 42L;
        long simSeed = 123L;

        // 出力ディレクトリの設定
        String abst = "obs-spir";

        // 使用コア数設定
        int numThreads = 10; // ForkJoinPoolの目標並列度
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
                        writer.write("itr,TSPIR,lambda,muPtoI,muItoR,alpha,f,nonIsolatedR,totalR");
                        writer.newLine();

                        synchronized (System.out) {
                            printProgress(completedSimulations.get(), totalSimulations, startTime);
                        }

                        for (int itrIdx = 0; itrIdx < itr; itrIdx++) {
                            for (double TSPIR : TSPIRList) {
                                for (double alpha : alphaList) {
                                    double muPtoI = muItoR / alpha;
                                    double lambdaSIR = (-(muItoR + muPtoI) + Math.sqrt((muItoR + muPtoI) * (muItoR + muPtoI) + 4 * muItoR * muPtoI * TSPIR / (1 - TSPIR))) / 2;
                                    Random simRandom = new Random(simSeed + graphIdx * itr + itrIdx);
                                    SimResult result = runSPIR(graph, lambdaSIR, muPtoI, muItoR, f, simRandom);

                                    writer.write(String.format("%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.2f,%d,%d", graphIdx * itr + itrIdx, TSPIR, lambdaSIR, muPtoI, muItoR, alpha, f, result.nonIsolatedR, result.totalR));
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
