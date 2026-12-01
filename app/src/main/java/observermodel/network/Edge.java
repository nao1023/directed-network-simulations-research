package observermodel.network;

/** 無向辺。常に u < v に正規化するため、辺の比較や重複検査が一意になる。 */
public record Edge(int u, int v) {
    public Edge {
        if (u == v) throw new IllegalArgumentException("self-loop: " + u);
        if (u > v) {
            int temporary = u;
            u = v;
            v = temporary;
        }
    }
}
