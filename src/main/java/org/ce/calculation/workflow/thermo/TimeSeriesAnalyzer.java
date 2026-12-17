package org.ce.calculation.workflow.thermo;

import org.ce.model.mcs.MetropolisMC.MCResult;

/**
 * Strategy interface for statistical post-processing of raw MC time series
 * (e.g. Sokal autocorrelation + block averaging + jackknife, or bootstrap).
 */
@FunctionalInterface
public interface TimeSeriesAnalyzer {

    record StatsSummary(
            double stdHmixPerSite,
            double heatCapacity,
            double cvStdErr,
            double tauInt,
            int nEff,
            double[] stdCFs) {}

    StatsSummary analyze(MCResult result, double R);

    /** Default analyzer backed by {@link MCSStatisticsProcessor}. */
    TimeSeriesAnalyzer SOKAL_JACKKNIFE = (r, R) -> {
        MCSStatisticsProcessor p = new MCSStatisticsProcessor(
                r.getNSites(), R, r.getTemperature(),
                r.getSeriesHmix(), r.getSeriesE(), r.getSeriesCF());
        p.computeStatistics();
        return new StatsSummary(
                p.getStdHmixPerSite(),
                p.getCvJackknife(),
                p.getCvStdErr(),
                p.getTauInt(),
                p.getNEff(),
                p.getStdCFs());
    };
}
