package org.ce.model.mcs;

import org.ce.model.ThermodynamicResult.PairSro;
import org.ce.model.cluster.ClusterPrimitives.Vector3D;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/**
 * Extracts Cowley-Warren pair short-range order parameters
 * {@code alpha_ij = 1 - p_ij / (x_i * x_j)} across neighbour shells
 * ({@code "1NN"}, {@code "2NN"}, ...) from the final {@link LatticeConfig}.
 */
public final class PairSroExtractor implements ObservableExtractor {

    public static final PairSroExtractor INSTANCE = new PairSroExtractor();

    private PairSroExtractor() {}

    @Override
    public StructuralObservables extract(MCSGeometry geo, MetropolisMC.MCResult result, LatticeConfig finalConfig) {
        if (geo == null || finalConfig == null || geo.cfEmbeddings == null) {
            return new StructuralObservables(null, null);
        }

        // Collect one embedding list per distinct 2-site clusterType
        Map<Integer, List<Embeddings.Embedding>> pairByType = new LinkedHashMap<>();
        for (List<Embeddings.Embedding> col : geo.cfEmbeddings) {
            if (col == null || col.isEmpty()) continue;
            Embeddings.Embedding first = col.get(0);
            if (first.size() == 2) {
                pairByType.putIfAbsent(first.getClusterType(), col);
            }
        }
        if (pairByType.isEmpty()) {
            return new StructuralObservables(null, null);
        }

        // Sort pair cluster types by periodic minimum-image distance ascending -> 1NN, 2NN, ...
        List<Map.Entry<Integer, List<Embeddings.Embedding>>> shells = new ArrayList<>(pairByType.entrySet());
        shells.sort(Comparator.comparingDouble(e -> minImageDistSq(geo, e.getValue().get(0))));

        double[] x = finalConfig.composition();
        int K = finalConfig.getNumComp();
        int[] occ = finalConfig.getRawOcc();

        Map<String, List<PairSro>> out = new LinkedHashMap<>();
        double[] avgCFs = (result != null) ? result.getAvgCFs() : null;
        org.ce.model.cluster.CvCfBasis cvcf = (geo.basis instanceof org.ce.model.cluster.CvCfBasis b) ? b : null;

        for (int s = 0; s < shells.size(); s++) {
            String label = (s + 1) + "NN";
            String cfPrefix = (s == 0) ? "v21" : (s == 1) ? "v22" : null;
            List<PairSro> avgPairs = (cfPrefix != null && cvcf != null && avgCFs != null)
                    ? fromCvcfAvg(cvcf, avgCFs, x, K, cfPrefix) : null;
            if (avgPairs != null) {
                out.put(label, avgPairs);
                continue;
            }

            List<Embeddings.Embedding> embs = shells.get(s).getValue();
            long[][] counts = new long[K][K];
            for (Embeddings.Embedding emb : embs) {
                int[] sites = emb.getSiteIndices();
                counts[occ[sites[0]]][occ[sites[1]]]++;
            }
            double total = embs.size();
            List<PairSro> pairs = new ArrayList<>();
            for (int i = 0; i < K; i++) {
                for (int j = i + 1; j < K; j++) {
                    double p = (counts[i][j] + counts[j][i]) / (2.0 * total);
                    double ref = x[i] * x[j];
                    double alpha = (ref > 0.0) ? 1.0 - (p / ref) : Double.NaN;
                    pairs.add(new PairSro(i, j, p, ref, alpha));
                }
            }
            out.put(label, pairs);
        }

        double[] b2Lro = ClusterAnalyzer.b2OrderParameters(geo, finalConfig);
        Map<Integer, ClusterAnalyzer.ClusterDistribution> clusters = new LinkedHashMap<>();
        for (int c = 0; c < K; c++) {
            if (x[c] > 0.0) {
                clusters.put(c, ClusterAnalyzer.analyze1nnClusters(geo, finalConfig, c));
            }
        }
        return new StructuralObservables(out, null, b2Lro, clusters);
    }

    static double minImageDistSq(MCSGeometry geo, Embeddings.Embedding emb) {
        int[] s = emb.getSiteIndices();
        Vector3D p0 = geo.positions.get(s[0]);
        Vector3D p1 = geo.positions.get(s[1]);
        double L = geo.L;
        double dx = p1.getX() - p0.getX(); dx -= L * Math.rint(dx / L);
        double dy = p1.getY() - p0.getY(); dy -= L * Math.rint(dy / L);
        double dz = p1.getZ() - p0.getZ(); dz -= L * Math.rint(dz / L);
        return dx * dx + dy * dy + dz * dz;
    }

    private static List<PairSro> fromCvcfAvg(
            org.ce.model.cluster.CvCfBasis cvcf,
            double[] avgCFs,
            double[] x,
            int K,
            String prefix) {
        List<PairSro> pairs = new ArrayList<>();
        for (int i = 0; i < K; i++) {
            for (int j = i + 1; j < K; j++) {
                String name = prefix + (char) ('A' + i) + (char) ('A' + j);
                int idx = cvcf.indexOfCf(name);
                if (idx < 0 || idx >= avgCFs.length) return null;
                double p = avgCFs[idx];
                double ref = x[i] * x[j];
                double alpha = (ref > 0.0) ? 1.0 - (p / ref) : Double.NaN;
                pairs.add(new PairSro(i, j, p, ref, alpha));
            }
        }
        return pairs;
    }
}
