"""Build an instrumented driver from the exact, frozen research reference."""
import hashlib
from pathlib import Path

home = Path(__file__).resolve().parent
reference = home / "Spir.java"
if not reference.exists():
    reference = home.parents[2] / "研究資料/コード/モデル原本/Spir.java"
raw = reference.read_bytes()
assert hashlib.sha256(raw).hexdigest() == "90ef590b14061966c0ba8cadfc220d5bb8451e61b858a7b6058feceba62edf61"
source = raw.decode()
source = source[:source.index("    private static void printProgress(")]
source = source.replace("public class Spir {", "public class PaperFigures {")
source = source.replace("package spir;", """package spir;

import java.io.*;
import java.util.*;
import java.util.concurrent.*;
import java.util.zip.*;\nimport java.nio.file.StandardCopyOption;""")

def insert(old, new):
    global source
    if source.count(old) != 1:
        raise RuntimeError(f"Reference anchor changed: {old}")
    source = source.replace(old, new)

insert("        final int radius;", """        final int radius;
        DegreeCounts audit;
        int[] newlyIsolated;
        int newlyCount;""")
insert("        void removeCase(int u) {", """        void reset(DegreeCounts stats) {
            audit = stats;
            if (stats != null && newlyIsolated == null) newlyIsolated = new int[graph.N];
            Arrays.fill(state, S);
            Arrays.fill(isolatedByState, 0);
            Arrays.fill(spPosition, -1);
            Arrays.fill(siPosition, -1);
            numP = numI = numSP = numSI = totalInfected = recovered = newlyCount = 0;
        }

        void removeCase(int u) {""")
insert("            isolatedByState[previous]++;", """            isolatedByState[previous]++;
            if (audit != null) newlyIsolated[newlyCount++] = u;""")
insert("            for (int i = 0; i < count; i++) {", """            newlyCount = 0;
            if (audit != null) {
                int k = graph.degrees[u];
                audit.onsets[k]++;
                if (count > 0) audit.activations[k]++;
            }
            for (int i = 0; i < count; i++) {""")
insert("        }\n\n        void onset(int u)", """            if (audit != null && count > 0) {
                for (int i = 0; i < newlyCount; i++) {
                    int v = newlyIsolated[i];
                    for (int edge = graph.addressList[v]; edge < graph.addressList[v + 1]; edge++) {
                        if (state[graph.edgeList[edge]] == S) audit.blocked[graph.degrees[u]]++;
                    }
                }
            }
        }

        void onset(int u)""")
insert("            totalInfected++;", """            totalInfected++;
            if (audit != null) audit.infected[graph.degrees[u]]++;""")
insert("            double muItoR, double f, Random random, int radius) {\n        boolean[] observers",
       """            double muItoR, double f, Random random, int radius) {
        return runEpidemic(g, spir, lambda, muPtoI, muItoR, f, random, radius, null);
    }

    private static SimResult runEpidemic(Graph g, boolean spir, double lambda, double muPtoI,
            double muItoR, double f, Random random, int radius, DegreeCounts audit) {
        return runEpidemic(g, spir, lambda, muPtoI, muItoR, f, random, radius, audit, false);
    }

    private static SimResult runEpidemic(Graph g, boolean spir, double lambda, double muPtoI,
            double muItoR, double f, Random random, int radius, DegreeCounts audit, boolean reuse) {
        boolean[] observers""")
insert("        epidemic.infect(initial, spir);", """        epidemic.audit = audit;
        epidemic.infect(initial, spir);""")
insert("""        boolean[] observers = new boolean[g.N];
        int initial = sampleObserversAndSeed(observers, f, random);
        Epidemic epidemic = new Epidemic(g, observers, radius);
        epidemic.audit = audit;""", """        Epidemic epidemic = reuse ? WORKSPACE.get() : null;
        if (epidemic == null || epidemic.graph != g || epidemic.radius != radius) {
            epidemic = new Epidemic(g, new boolean[g.N], radius);
            if (reuse) WORKSPACE.set(epidemic);
        }
        epidemic.reset(audit);
        int initial = sampleObserversAndSeed(epidemic.observers, f, random);""")
insert("                epidemic.infect(g.edgeList[edge], spir);", """                if (audit != null) {
                    int infector = g.edgeList[g.reverseEdgeList[edge]];
                    audit.direct[graphDegree(g, infector)]++;
                }
                epidemic.infect(g.edgeList[edge], spir);""")
source = source.replace("graphDegree(g, infector)", "g.degrees[infector]")
target = Path(__import__("sys").argv[1])
target.mkdir(parents=True, exist_ok=True)
(target / "PaperFigures.java").write_text(source + (home / "driver.java.inc").read_text() + "\n}\n")

(target / "Spir.java").write_bytes(raw)
