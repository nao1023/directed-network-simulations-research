package observermodel.epidemic;

/** 疫学状態とobserver属性を分離して保持する。 */
public final class Node {
    private final int id;
    private State state = State.SUSCEPTIBLE;
    private boolean observer;
    private boolean observerActivated;

    public Node(int id) { this.id = id; }
    public int id() { return id; }
    public State state() { return state; }
    public boolean observer() { return observer; }
    public boolean observerActivated() { return observerActivated; }

    public void reset(boolean isObserver) {
        state = State.SUSCEPTIBLE;
        observer = isObserver;
        observerActivated = false;
    }

    public void setState(State state) { this.state = state; }
    public void activateObserver() { observerActivated = true; }
}
