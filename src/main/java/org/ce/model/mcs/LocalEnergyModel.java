package org.ce.model.mcs;

/**
 * Strategy interface for evaluating total configurational energy and local
 * transition energy differences ({@code ΔE}) on a {@link LatticeConfig}.
 *
 * <p>Decouples Monte Carlo sweep engines from the underlying cluster-expansion
 * representation so faster kernels or alternative Hamiltonians can be plugged in.</p>
 */
public interface LocalEnergyModel {

    /** Computes the full configurational energy (J) of {@code config}. */
    double totalEnergy(LatticeConfig config);

    /** Computes {@code ΔE} (J) for swapping occupations at sites {@code i} and {@code j}. */
    double deltaEExchange(LatticeConfig config, int i, int j);

    /**
     * Computes {@code ΔE} (J) for flipping site {@code site} to {@code newSpecies}
     * (used by semi-grand canonical / single-site flip ensembles).
     */
    default double deltaEFlip(LatticeConfig config, int site, int newSpecies) {
        throw new UnsupportedOperationException("Single-site flip ΔE is not supported by " + getClass().getSimpleName());
    }

    /** Creates the default CVCF cluster-expansion local energy model. */
    static LocalEnergyModel cvcf(MCSGeometry geo, double[] eciCvcf, double[] eciOrth,
                                 Embeddings.CsrSiteToCfIndex siteToCfIndex, int ncf) {
        int maxEmbPerCol = Embeddings.maxEmbPerCfColumn(geo.cfEmbeddings);
        ThreadLocal<Embeddings.DeltaScratch> scratchLocal = ThreadLocal.withInitial(
                () -> new Embeddings.DeltaScratch(ncf, ncf * maxEmbPerCol));
        return new LocalEnergyModel() {
            @Override
            public double totalEnergy(LatticeConfig config) {
                return Embeddings.totalEnergyCvcf(
                        config, geo.cfEmbeddings, geo.pointCfEmbeddings(),
                        geo.flatBasisMatrix, ncf, eciCvcf, geo.basis, geo.numComp);
            }

            @Override
            public double deltaEExchange(LatticeConfig config, int i, int j) {
                Embeddings.DeltaScratch s = scratchLocal.get();
                double dE = Embeddings.deltaEExchangeCvcfV2(
                        i, j, config, geo.flatEmbData, geo.flatBasisMatrix,
                        siteToCfIndex, ncf, eciCvcf, geo.basis, s, maxEmbPerCol, eciOrth, geo.numComp);
                s.cleanup(maxEmbPerCol);
                return dE;
            }

            @Override
            public double deltaEFlip(LatticeConfig config, int site, int newSpecies) {
                Embeddings.DeltaScratch s = scratchLocal.get();
                double dE = Embeddings.deltaEFlipCvcf(
                        site, newSpecies, config, geo.flatEmbData, geo.pointCfEmbeddings(),
                        geo.flatBasisMatrix, siteToCfIndex, ncf, eciOrth, s, maxEmbPerCol, geo.numComp);
                s.cleanup(maxEmbPerCol);
                return dE;
            }
        };
    }
}
