package org.ce.model.mcs;

import org.ce.model.PhysicsConstants;
import org.ce.model.mcs.MetropolisMC.MCResult;

import java.util.Random;
import java.util.concurrent.CancellationException;

/**
 * Semi-Grand Canonical Monte Carlo (SGMC) engine at fixed {@code (T, Δμ)}.
 *
 * <p>Trial moves flip a single site's species {@code s_old -> s_new} and accept
 * with {@code min(1, exp(-(ΔE - (Δμ[s_new] - Δμ[s_old])) / (R*T)))}.
 * Returns the sampled average composition {@code <x>} in {@link MCResult#getComposition()}.</p>
 */
public final class SemiGrandCanonicalEngine implements McSimulationEngine {

    private final MCSGeometry geo;
    private final double[] deltaMu;
    private final double R;

    public SemiGrandCanonicalEngine(MCSGeometry geo, double[] deltaMu) {
        this(geo, deltaMu, PhysicsConstants.R_GAS);
    }

    public SemiGrandCanonicalEngine(MCSGeometry geo, double[] deltaMu, double R) {
        if (deltaMu == null || deltaMu.length != geo.numComp) {
            throw new IllegalArgumentException("deltaMu length must equal numComp=" + geo.numComp);
        }
        this.geo = geo;
        this.deltaMu = deltaMu.clone();
        this.R = R;
    }

    @Override
    public SimulationOutput run(MCSRunner runner, SimulationSpec spec) {
        int N = geo.nSites();
        int K = geo.numComp;
        int ncf = geo.basis != null ? geo.basis.numNonPointCfs : 0;
        double T = runner.temperature();
        double invRT = 1.0 / (R * T);

        LocalEnergyModel energy = runner.energyModel();
        Random rng = new Random(spec.seed());

        LatticeConfig config;
        if (spec.initialConfig() != null && spec.initialConfig().getN() == N && spec.initialConfig().getNumComp() == K) {
            config = spec.initialConfig().copy();
        } else {
            config = new LatticeConfig(N, K);
            config.randomise(spec.composition(), rng);
        }

        double currentE = energy.totalEnergy(config);

        for (int s = 0; s < spec.nEquil(); s++) {
            if (spec.cancellationCheck() != null && spec.cancellationCheck().getAsBoolean()) {
                throw new CancellationException("SGMC cancelled during equilibration (sweep " + s + ")");
            }
            for (int m = 0; m < N; m++) {
                int site = rng.nextInt(N);
                int oldSp = config.getOccupation(site);
                int newSp = (oldSp + 1 + rng.nextInt(K - 1)) % K;
                double dE = energy.deltaEFlip(config, site, newSp);
                double dOmega = dE - (deltaMu[newSp] - deltaMu[oldSp]);
                if (dOmega <= 0.0 || rng.nextDouble() < Math.exp(-dOmega * invRT)) {
                    config.setOccupation(site, newSp);
                    currentE += dE;
                }
            }
        }

        int nAvg = spec.nAvg();
        double[] seriesE = new double[nAvg];
        double[] seriesHmix = new double[nAvg];
        double[][] seriesCF = new double[ncf][nAvg];
        double[] sumCF = new double[ncf];
        double[] sumComp = new double[K];
        double sumE = 0.0;
        long accepted = 0;
        long totalMoves = (long) nAvg * N;

        for (int s = 0; s < nAvg; s++) {
            if (spec.cancellationCheck() != null && spec.cancellationCheck().getAsBoolean()) {
                throw new CancellationException("SGMC cancelled during averaging (sweep " + s + ")");
            }
            for (int m = 0; m < N; m++) {
                int site = rng.nextInt(N);
                int oldSp = config.getOccupation(site);
                int newSp = (oldSp + 1 + rng.nextInt(K - 1)) % K;
                double dE = energy.deltaEFlip(config, site, newSp);
                double dOmega = dE - (deltaMu[newSp] - deltaMu[oldSp]);
                if (dOmega <= 0.0 || rng.nextDouble() < Math.exp(-dOmega * invRT)) {
                    config.setOccupation(site, newSp);
                    currentE += dE;
                    accepted++;
                }
            }
            seriesE[s] = currentE;
            seriesHmix[s] = currentE;
            sumE += currentE;

            double[] comp = config.composition();
            for (int k = 0; k < K; k++) sumComp[k] += comp[k];

            double[] uFull = Embeddings.measureFullCVsFromConfig(
                    config, geo.cfEmbeddings, geo.pointCfEmbeddings(), geo.flatBasisMatrix, ncf, K);
            double[] vCvcf = Embeddings.applyTinvTransform(uFull, geo.basis);
            for (int l = 0; l < ncf; l++) {
                seriesCF[l][s] = vCvcf[l];
                sumCF[l] += vCvcf[l];
            }
        }

        double[] avgComp = new double[K];
        for (int k = 0; k < K; k++) avgComp[k] = sumComp[k] / nAvg;

        double[] avgCF = new double[ncf];
        for (int l = 0; l < ncf; l++) avgCF[l] = sumCF[l] / nAvg;

        double ePerSite = sumE / ((double) nAvg * N);
        MCResult result = new MCResult(
                T, avgComp, spec.nEquil(), nAvg, geo.L, N,
                (double) accepted / totalMoves, ePerSite, ePerSite,
                avgCF, seriesHmix, seriesE, seriesCF);
        return new SimulationOutput(result, config);
    }
}
