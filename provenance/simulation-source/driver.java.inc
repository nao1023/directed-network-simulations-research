    private static final int MAGIC = 0x50464731;
    private static final ThreadLocal<Epidemic> WORKSPACE = new ThreadLocal<>();

    // Same 48-bit sequence and nextDouble/nextInt methods as java.util.Random.
    private static final class TrialRandom extends Random {
        private long state;
        TrialRandom(long seed) { state = (seed ^ 0x5deece66dL) & ((1L << 48) - 1); }
        @Override protected int next(int bits) {
            state = (state * 0x5deece66dL + 11) & ((1L << 48) - 1);
            return (int)(state >>> (48 - bits));
        }
    }

    private static final double GAMMA = 2.6119273018983824;

    private static final class DegreeCounts {
        final long[] infected, direct, onsets, activations, blocked;
        DegreeCounts(int n) {
            infected = new long[n];
            direct = new long[n];
            onsets = new long[n];
            activations = new long[n];
            blocked = new long[n];
        }
    }

    private record GraphKey(String network, int n, long seed) {}
    private record Cell(String id, GraphKey graph, int graphIndex, int f, int t,
                        int alpha, int radius, int trials, long seed,
                        boolean degrees, int offset) {}

    private static long key(int a, int b) {
        return ((long) Math.min(a,b) << 32) | (Math.max(a,b) & 0xffffffffL);
    }

    private static void validateGraph(Graph g, GraphKey key, Path output) throws Exception {
        int largest = 0;
        boolean[] seen = new boolean[g.N];
        int[] queue = new int[g.N];
        for (int u = 0; u < g.N; u++) {
            var neighbors = new HashSet<Integer>();
            for (int e = g.addressList[u]; e < g.addressList[u+1]; e++) {
                int v = g.edgeList[e];
                if (v == u || !neighbors.add(v) || g.edgeList[g.reverseEdgeList[e]] != u
                        || g.reverseEdgeList[g.reverseEdgeList[e]] != e) {
                    throw new IllegalStateException("Invalid simple graph: " + key);
                }
            }
            if (seen[u]) continue;
            queue[0] = u;
            seen[u] = true;
            int size = 1;
            for (int head = 0; head < size; head++) {
                int v = queue[head];
                for (int e = g.addressList[v]; e < g.addressList[v+1]; e++) {
                    int w = g.edgeList[e];
                    if (!seen[w]) { seen[w] = true; queue[size++] = w; }
                }
            }
            largest = Math.max(largest, size);
        }
        if (largest < g.N * .75) throw new IllegalStateException("Unexpectedly small giant component: " + key);
        var digest = java.security.MessageDigest.getInstance("SHA-256");
        var bytes = java.nio.ByteBuffer.allocate(4);
        for (int[] array : new int[][]{g.addressList, g.edgeList, g.reverseEdgeList}) {
            for (int x : array) {
                bytes.clear();
                bytes.putInt(x);
                digest.update(bytes.array());
            }
        }
        String hash = java.util.HexFormat.of().formatHex(digest.digest());
        String line = String.format(Locale.ROOT, "%s,%d,%d,%d,%.10f,%d,%d,%d,%s%n",
                key.network, g.N, key.seed, g.M, 2.0*g.M/g.N, largest,
                Arrays.stream(g.degrees).min().orElseThrow(),
                Arrays.stream(g.degrees).max().orElseThrow(), hash);
        Path path = output.resolve("graphs").resolve(key.network+"-"+key.n+"-"+key.seed+".csv");
        if (Files.exists(path) && !Files.readString(path).equals(line)) {
            throw new IOException("Graph provenance changed: " + path);
        }
        Files.writeString(path, line);
    }

    private static Graph fromEdges(int n, int[] a, int[] b) {
        Graph g = new Graph();
        g.N=n; g.M=a.length; g.degrees=new int[n];
        for (int e=0;e<a.length;e++) { g.degrees[a[e]]++; g.degrees[b[e]]++; }
        g.addressList=new int[n+1];
        for (int u=0;u<n;u++) g.addressList[u+1]=g.addressList[u]+g.degrees[u];
        int[] cursor=g.addressList.clone();
        g.edgeList=new int[2*g.M]; g.reverseEdgeList=new int[2*g.M];
        for (int e=0;e<a.length;e++) {
            int p=cursor[a[e]]++, q=cursor[b[e]]++;
            g.edgeList[p]=b[e]; g.edgeList[q]=a[e];
            g.reverseEdgeList[p]=q; g.reverseEdgeList[q]=p;
        }
        return g;
    }

    private static void removeCount(Map<Long,Integer> counts, long edge) {
        int value=counts.get(edge);
        if(value==1) counts.remove(edge); else counts.put(edge,value-1);
    }

    // Pair shuffled stubs, then replace loops or duplicate edges by degree-preserving switches.
    private static Graph paired(int[] degree, Random random) {
        int[] stubs=new int[Arrays.stream(degree).sum()];
        int cursor=0;
        for(int u=0;u<degree.length;u++) for(int j=0;j<degree[u];j++) stubs[cursor++]=u;
        if(stubs.length%2!=0) throw new IllegalArgumentException("Odd degree sum");
        for(int i=stubs.length-1;i>0;i--) {
            int j=random.nextInt(i+1), save=stubs[i]; stubs[i]=stubs[j]; stubs[j]=save;
        }
        int[] a=new int[stubs.length/2],b=new int[a.length];
        var counts=new HashMap<Long,Integer>();
        for(int e=0;e<a.length;e++) {
            a[e]=stubs[2*e]; b[e]=stubs[2*e+1];
            counts.merge(key(a[e],b[e]),1,Integer::sum);
        }
        for(int e=0;e<a.length;e++) {
            int u=a[e],v=b[e];
            long old=key(u,v);
            if(u!=v && counts.get(old)==1) continue;
            boolean repaired=false;
            for(int attempt=0;attempt<20_000 && !repaired;attempt++) {
                int i=random.nextInt(a.length);
                if(i==e) continue;
                int x=a[i],y=b[i];
                if(random.nextBoolean()) { int swap=x; x=y; y=swap; }
                long good=key(x,y), left=key(u,y), right=key(x,v);
                if (x==y || counts.get(good)!=1 || u==y || x==v || left==right
                        || counts.containsKey(left) || counts.containsKey(right)) continue;
                removeCount(counts,old); removeCount(counts,good);
                counts.put(left,1); counts.put(right,1);
                a[e]=u; b[e]=y; a[i]=x; b[i]=v;
                repaired=true;
            }
            if(!repaired) throw new IllegalStateException("Could not repair stub pairing");
        }
        Graph g=fromEdges(degree.length,a,b);
        if(!Arrays.equals(g.degrees,degree)) throw new IllegalStateException("Degree sequence changed");
        return g;
    }

    private static Graph scaleFree(int n, Random random) {
        int max=(int)Math.sqrt(n);
        double[] cdf=new double[max-1];
        double mass=0;
        for(int k=2;k<=max;k++) { mass+=Math.pow(k,-GAMMA); cdf[k-2]=mass; }
        int[] degree=new int[n];
        int sum=0;
        for(int i=0;i<n;i++) {
            int index=Arrays.binarySearch(cdf,random.nextDouble()*mass);
            degree[i]=2+(index>=0?index:-index-1);
            sum+=degree[i];
        }
        if(sum%2!=0) {
            int choice;
            do { choice=random.nextInt(n); } while(degree[choice]>=max);
            degree[choice]++;
        }
        return paired(degree,random);
    }

    private static Graph valdez(int n, Random random) {
        // The dual graph has a vertex per K4 and an edge per person with two memberships.
        int[] degree=new int[n/2];
        Arrays.fill(degree,4);
        Graph dual=paired(degree,random);
        int[] member=new int[2*n];
        int next=0;
        for(int u=0;u<dual.N;u++) {
            for(int edge=dual.addressList[u];edge<dual.addressList[u+1];edge++) {
                if(u<dual.edgeList[edge]) {
                    member[edge]=next;
                    member[dual.reverseEdgeList[edge]]=next++;
                }
            }
        }
        if(next!=n) throw new IllegalStateException("Wrong clique membership count");
        int[] a=new int[3*n],b=new int[3*n];
        int e=0;
        for(int clique=0;clique<dual.N;clique++) {
            int start=dual.addressList[clique];
            for(int i=0;i<4;i++) for(int j=i+1;j<4;j++) {
                a[e]=member[start+i]; b[e++]=member[start+j];
            }
        }
        Graph result=fromEdges(n,a,b);
        if(Arrays.stream(result.degrees).anyMatch(k->k!=6)) throw new IllegalStateException("Valdez degree");
        return result;
    }

    private static Graph makeGraph(GraphKey key, Path output) {
        Random random=new Random(key.seed);
        Graph graph=switch(key.network) {
            case "ER" -> generateER(key.n,4,random);
            case "SF" -> scaleFree(key.n,random);
            case "Gleeson" -> generateGleeson(key.n,6,6,random);
            case "Valdez" -> valdez(key.n,random);
            default -> throw new IllegalArgumentException(key.network);
        };
        try { validateGraph(graph,key,output); }
        catch(Exception e) { throw new IllegalStateException(e); }
        return graph;
    }

    private static double lambda(int alpha, double t) {
        if(alpha==0) return t/(1-t);
        double p=100.0/alpha, c=4*p*t/(1-t), a=1+p;
        return c/(2*(Math.sqrt(a*a+c)+a));
    }

    private static void calculate(Cell cell, Graph g, Path destination, Path stop) throws IOException {
        Path temp=Files.createTempFile(destination.getParent(),cell.id,".tmp");
        double t=cell.t/1000.0, f=cell.f/1000.0, mu=cell.alpha==0?0:100.0/cell.alpha;
        double rate=lambda(cell.alpha,t);
        double back=cell.alpha==0?rate/(1+rate):1-mu/((mu+rate)*(1+rate));
        if(Math.abs(back-t)>1e-12) throw new IllegalStateException("Invalid T inversion");
        int max=Arrays.stream(g.degrees).max().orElseThrow()+1;
        DegreeCounts counts=cell.degrees?new DegreeCounts(max):null;
        try {
            try(var out=new DataOutputStream(new BufferedOutputStream(new GZIPOutputStream(Files.newOutputStream(temp))))) {
                out.writeInt(MAGIC); out.writeInt(cell.trials);
                for(int i=0;i<cell.trials;i++) {
                    if(i%25==0 && (Thread.currentThread().isInterrupted()||Files.exists(stop))) {
                        throw new InterruptedIOException("STOP");
                    }
                    long seed=mix(cell.seed+cell.offset+i);
                    SimResult result=runEpidemic(g,cell.alpha!=0,rate,mu,1,f,
                            new TrialRandom(seed),cell.radius,counts,true);
                    if(result.totalR<1||result.totalR>g.N||(t==0&&result.totalR!=1))
                        throw new IllegalStateException("Invalid final size");
                    out.writeInt(result.totalR);
                }
                out.writeInt(counts==null?0:max);
                if(counts!=null) for(int k=0;k<max;k++) {
                    if(counts.activations[k]>counts.onsets[k]||counts.onsets[k]>counts.infected[k])
                        throw new IllegalStateException("Invalid degree denominators");
                    for(long x:new long[]{counts.infected[k],counts.direct[k],counts.onsets[k],
                            counts.activations[k],counts.blocked[k]}) out.writeLong(x);
                }
            }
            Files.move(temp,destination,StandardCopyOption.ATOMIC_MOVE);
        } finally { Files.deleteIfExists(temp); }
    }

    private static long mix(long x) {
        x=(x^(x>>>30))*0xbf58476d1ce4e5b9L;
        x=(x^(x>>>27))*0x94d049bb133111ebL;
        return x^(x>>>31);
    }

    private static void selfTest() throws Exception {
        Graph g=fromEdges(5,new int[]{0,0,1,2,2},new int[]{1,2,2,3,4});
        boolean[] observed={false,true,true,false,false};
        Epidemic s=new Epidemic(g,observed,1);
        s.reset(new DegreeCounts(5));
        s.infect(0,false);
        if(s.numI!=0||s.totalInfected!=1||s.quarantinedInfected()!=1
                ||s.audit.onsets[2]!=1||s.audit.activations[2]!=1||s.audit.blocked[2]!=0)
            throw new AssertionError("SIR, simultaneous detection, F and D");
        for(byte state:s.state) if(state!=Q) throw new AssertionError("Lost simultaneous detector");
        Graph path=fromEdges(4,new int[]{0,1,2},new int[]{1,2,3});
        Epidemic p=new Epidemic(path,new boolean[]{false,true,false,false},1);
        p.reset(new DegreeCounts(3));
        p.infect(0,true);
        p.infect(2,true);
        p.onset(0);
        if(p.numP!=0||p.numI!=0||p.quarantinedInfected()!=2||p.state[3]!=S
                ||p.audit.blocked[1]!=1||p.audit.onsets[1]!=1) throw new AssertionError("Terminal Q and D");
        Epidemic r=new Epidemic(path,new boolean[]{false,true,false,false},2);
        r.infect(1,true);
        r.onset(1);
        if(r.state[3]!=Q) throw new AssertionError("Self detection and radius two");
        for (int n : new int[]{600,100000}) {
            Graph auditGraph=generateER(n,4,new Random(199));
            DegreeCounts baseline=new DegreeCounts(Arrays.stream(auditGraph.degrees).max().orElseThrow()+1);
            DegreeCounts optimized=new DegreeCounts(baseline.infected.length);
            long[] seeds=new long[24];
            for(int i=0;i<seeds.length;i++) seeds[i]=mix(i+45);
            long start=System.nanoTime();
            SimResult[] expected=new SimResult[seeds.length];
            for(int i=0;i<seeds.length;i++) expected[i]=runEpidemic(auditGraph,true,0.9,0.5,1,
                0.1,new Random(seeds[i]),2,baseline,false);
            long midpoint=System.nanoTime();
            for(int i=0;i<seeds.length;i++) {
                SimResult actual=runEpidemic(auditGraph,true,0.9,0.5,1,
                    0.1,new TrialRandom(seeds[i]),2,optimized,true);
                if(actual.totalR!=expected[i].totalR || actual.nonIsolatedR!=expected[i].nonIsolatedR)
                    throw new AssertionError("Optimized per-trial output changed");
            }
            if(!Arrays.deepEquals(new long[][]{baseline.infected,baseline.direct,baseline.onsets,
                baseline.activations,baseline.blocked}, new long[][]{optimized.infected,optimized.direct,
                    optimized.onsets,optimized.activations,optimized.blocked}))
                throw new AssertionError("Optimized degree counts changed");
            System.out.printf(Locale.ROOT,"N=%d exact replay: baseline %.3fs, optimized %.3fs%n",
                n,(midpoint-start)/1e9,(System.nanoTime()-midpoint)/1e9);
        }
        var original=Class.forName("spir.Spir");
        var make=original.getDeclaredMethod("generateER",int.class,int.class,Random.class);
        make.setAccessible(true);
        for(int n:new int[]{600,100000}) {
            var graph=generateER(n,4,new Random(119));
            var referenceGraph=make.invoke(null,n,4,new Random(119));
            var run=original.getDeclaredMethod("runSPIR",referenceGraph.getClass(),
                double.class,double.class,double.class,double.class,Random.class);
            run.setAccessible(true);
            for(int i=0;i<12;i++) {
                long seed=mix(i+752);
                double f=i%2==0?0.1:0.3;
                double rate=i%3==0?0:1.4;
                double mu=i%2==0?0.5:2;
                var expected=run.invoke(null,referenceGraph,rate,mu,1.0,f,new Random(seed));
                var total=expected.getClass().getDeclaredField("totalR");
                var nonQ=expected.getClass().getDeclaredField("nonIsolatedR");
                total.setAccessible(true);
                nonQ.setAccessible(true);
                SimResult actual=runEpidemic(graph,true,rate,mu,1,f,new TrialRandom(seed),1,null,true);
                if(actual.totalR!=total.getInt(expected)||actual.nonIsolatedR!=nonQ.getInt(expected))
                    throw new AssertionError("Frozen reference disagrees with instrumented driver");
            }
        }
        System.out.println("24 paired replays matched frozen Spir.java");
        System.out.println("PASS: SIR seed isolation, simultaneous detection, terminal Q, D(k), F(k), radius 2");
    }

    public static void main(String[] args) throws Exception {
        if(args[0].equals("test")) { selfTest(); return; }
        Path root=Path.of(args[1]);
        Path raw=Files.createDirectories(root.resolve("raw"));
        Files.createDirectories(root.resolve("graphs"));
        Path stop=args.length>3?Path.of(args[3]):root.resolve("STOP");
        int workers=Integer.parseInt(args[2]);
        var pool=Executors.newFixedThreadPool(workers);
        var queue=new ExecutorCompletionService<Void>(pool);
        var graphs=new ConcurrentHashMap<GraphKey,Graph>();
        int submitted=0,received=0;
        long skipped=0;
        try(var reader=Files.newBufferedReader(Path.of(args[0]))) {
            reader.readLine();
            for(String line;(line=reader.readLine())!=null;) {
                if(Files.exists(stop)) throw new InterruptedIOException("STOP");
                String[] x=line.split(",");
                Cell cell=new Cell(x[0],new GraphKey(x[1],Integer.parseInt(x[2]),Long.parseLong(x[3])),
                        Integer.parseInt(x[4]),Integer.parseInt(x[5]),Integer.parseInt(x[6]),
                        Integer.parseInt(x[7]),Integer.parseInt(x[8]),Integer.parseInt(x[9]),
                        Long.parseLong(x[10]),x[11].equals("1"),Integer.parseInt(x[12]));
                Path target=raw.resolve(cell.id+".gz");
                if(Files.exists(target)) { skipped++; continue; }
                if(submitted-received>=workers*2) { queue.take().get(); received++; }
                queue.submit(()->{
                    Graph graph=graphs.computeIfAbsent(cell.graph,key->makeGraph(key,root));
                    calculate(cell,graph,target,stop);
                    System.out.println("complete "+cell.id+" trials="+cell.trials);
                    return null;
                });
                submitted++;
            }
            while(received<submitted) { queue.take().get(); received++; }
            System.out.printf("phase completed: %d new, %d resumed chunks%n",received,skipped);
        } finally {
            pool.shutdownNow();
            pool.awaitTermination(30,TimeUnit.SECONDS);
        }
    }
