package org.ce.model.mcs;

import org.ce.model.ThermodynamicResult.PairSro;
import org.ce.model.ThermodynamicResult.TetrahedronSro;

import java.util.List;
import java.util.Map;

/**
 * Strategy interface for extracting structural observables (Cowley-Warren SRO,
 * LRO, cluster-size distributions) from a completed MC simulation.
 */
@FunctionalInterface
public interface ObservableExtractor {

    record StructuralObservables(
            Map<String, List<PairSro>> pairSro,
            Map<String, TetrahedronSro> tetrahedronSro,
            double[] b2Lro,
            Map<Integer, ClusterAnalyzer.ClusterDistribution> clusterDistributions) {
        public StructuralObservables(
                Map<String, List<PairSro>> pairSro,
                Map<String, TetrahedronSro> tetrahedronSro) {
            this(pairSro, tetrahedronSro, null, null);
        }
    }

    /** No-op extractor used when structural post-processing is not requested. */
    ObservableExtractor NONE = (geo, result, finalConfig) -> new StructuralObservables(null, null);

    StructuralObservables extract(MCSGeometry geo, MetropolisMC.MCResult result, LatticeConfig finalConfig);
}
