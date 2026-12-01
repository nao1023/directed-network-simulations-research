package sim.simulation;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Locale;

/** S1/S2 を持つ SIRQ シミュレーションの集計結果。 */
public final class SIRQResult {
    public final List<Double> times;
    public final List<Integer> s1;
    public final List<Integer> s2;
    public final List<Integer> infected;
    public final List<Integer> quarantined;
    public final List<Integer> recovered;

    SIRQResult(List<Double> times, List<Integer> s1, List<Integer> s2,
            List<Integer> infected, List<Integer> quarantined, List<Integer> recovered) {
        this.times = List.copyOf(times);
        this.s1 = List.copyOf(s1);
        this.s2 = List.copyOf(s2);
        this.infected = List.copyOf(infected);
        this.quarantined = List.copyOf(quarantined);
        this.recovered = List.copyOf(recovered);
    }

    /** 時系列を time,S1,S2,I,Q,R という扱いやすい CSV に保存する。 */
    public void writeCsv(Path path) throws IOException {
        Path parent = path.getParent();
        if (parent != null) {
            Files.createDirectories(parent);
        }
        try (BufferedWriter writer = Files.newBufferedWriter(path);
                PrintWriter out = new PrintWriter(writer)) {
            out.println("time,S1,S2,I,Q,R");
            for (int i = 0; i < times.size(); i++) {
                out.printf(Locale.ROOT, "%.9f,%d,%d,%d,%d,%d%n",
                        times.get(i), s1.get(i), s2.get(i), infected.get(i),
                        quarantined.get(i), recovered.get(i));
            }
        }
    }
}
