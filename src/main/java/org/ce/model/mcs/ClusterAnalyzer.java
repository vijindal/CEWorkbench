package org.ce.model.mcs;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

/**
 * Connected-component cluster / precipitate size-distribution analyzer
 * over nearest-neighbor (1NN) pair bonds in a {@link LatticeConfig}.
 */
public final class ClusterAnalyzer {

    public record ClusterDistribution(
            Map<Integer, Integer> sizeCounts,
            int totalSoluteAtoms,
            int clusterCount,
            int largestClusterSize) {}

    private ClusterAnalyzer() {}

    /**
     * Finds connected 1NN clusters of {@code targetSpecies} on {@code config}.
     */
    public static ClusterDistribution analyze1nnClusters(
            MCSGeometry geo, LatticeConfig config, int targetSpecies) {

        int N = config.getN();
        List<Embeddings.Embedding> nn1Pairs = find1nnPairs(geo);
        if (nn1Pairs == null) {
            return new ClusterDistribution(Map.of(), 0, 0, 0);
        }

        @SuppressWarnings("unchecked")
        List<Integer>[] adj = new List[N];
        for (Embeddings.Embedding emb : nn1Pairs) {
            int[] s = emb.getSiteIndices();
            int a = s[0], b = s[1];
            if (config.getOccupation(a) == targetSpecies && config.getOccupation(b) == targetSpecies) {
                if (adj[a] == null) adj[a] = new ArrayList<>();
                if (adj[b] == null) adj[b] = new ArrayList<>();
                adj[a].add(b);
                adj[b].add(a);
            }
        }

        boolean[] visited = new boolean[N];
        Map<Integer, Integer> sizeCounts = new TreeMap<>();
        ArrayDeque<Integer> queue = new ArrayDeque<>();
        int totalSolutes = 0;
        int clusters = 0;
        int largest = 0;

        for (int i = 0; i < N; i++) {
            if (config.getOccupation(i) != targetSpecies) continue;
            totalSolutes++;
            if (visited[i]) continue;

            int size = 0;
            visited[i] = true;
            queue.add(i);
            while (!queue.isEmpty()) {
                int u = queue.poll();
                size++;
                if (adj[u] != null) {
                    for (int v : adj[u]) {
                        if (!visited[v]) {
                            visited[v] = true;
                            queue.add(v);
                        }
                    }
                }
            }
            clusters++;
            largest = Math.max(largest, size);
            sizeCounts.merge(size, 1, Integer::sum);
        }
        return new ClusterDistribution(sizeCounts, totalSolutes, clusters, largest);
    }

    private static List<Embeddings.Embedding> find1nnPairs(MCSGeometry geo) {
        if (geo == null || geo.cfEmbeddings == null) return null;
        List<Embeddings.Embedding> best = null;
        double bestDistSq = Double.POSITIVE_INFINITY;
        for (List<Embeddings.Embedding> col : geo.cfEmbeddings) {
            if (col == null || col.isEmpty()) continue;
            Embeddings.Embedding first = col.get(0);
            if (first.size() == 2) {
                double d2 = PairSroExtractor.minImageDistSq(geo, first);
                if (d2 < bestDistSq) {
                    bestDistSq = d2;
                    best = col;
                }
            }
        }
        return best;
    }

    /**
     * Computes per-species Bragg-Williams B2 long-range order parameters
     * {@code eta[c] = |x_c(alpha) - x_c(beta)|} on a BCC lattice by separating
     * integer corner sites (alpha) from half-integer body-center sites (beta).
     */
    public static double[] b2OrderParameters(MCSGeometry geo, LatticeConfig config) {
        int N = config.getN();
        int K = config.getNumComp();
        int[] countsA = new int[K];
        int[] countsB = new int[K];
        int nA = 0;
        int nB = 0;

        for (int i = 0; i < N; i++) {
            var pos = geo.positions.get(i);
            boolean isCenter = Math.abs(pos.getX() - Math.rint(pos.getX())) > 0.25;
            int occ = config.getOccupation(i);
            if (isCenter) {
                countsB[occ]++;
                nB++;
            } else {
                countsA[occ]++;
                nA++;
            }
        }

        double[] eta = new double[K];
        if (nA == 0 || nB == 0) return eta;
        for (int c = 0; c < K; c++) {
            eta[c] = Math.abs((double) countsA[c] / nA - (double) countsB[c] / nB);
        }
        return eta;
    }
}
