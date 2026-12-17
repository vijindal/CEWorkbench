package org.ce.calculation.workflow.thermo;

import org.ce.calculation.CalculationDescriptor.Property;
import org.ce.debug.MCSDebug;
import org.ce.model.ModelSession;
import org.ce.model.PhysicsConstants;
import org.ce.model.ProgressEvent;
import org.ce.model.ThermodynamicResult;
import org.ce.model.mcs.LatticeConfig;
import org.ce.model.mcs.LocalEnergyModel;
import org.ce.model.mcs.MCSGeometry;
import org.ce.model.mcs.MCSRunner;
import org.ce.model.mcs.McSimulationEngine;
import org.ce.model.mcs.McsGeometryProvider;
import org.ce.model.mcs.ObservableExtractor;
import org.ce.model.mcs.PairSroExtractor;
import org.ce.model.mcs.MetropolisMC.MCResult;

import java.util.Arrays;
import java.util.function.Consumer;

/**
 * Unified engine for Monte Carlo thermodynamic calculations (MCS).
 * Handles caching of expensive model state (supercell geometry and ECI runner).
 */
public class ThermodynamicWorkflow {

    private record McsCache(ModelSession session, int L, MCSGeometry geo,
            double T, MCSRunner runner) {
        boolean geoValidFor(ModelSession s, int l) {
            return session == s && L == l;
        }

        boolean runnerValidFor(ModelSession s, int l, double t) {
            return geoValidFor(s, l) && Double.compare(T, t) == 0;
        }
    }

    /** Pluggable strategy bundle for the MCS pipeline. */
    public record McsPipeline(
            McsGeometryProvider geometryProvider,
            McSimulationEngine simulationEngine,
            TimeSeriesAnalyzer statsAnalyzer,
            ObservableExtractor observableExtractor) {
        public static final McsPipeline DEFAULT = new McsPipeline(
                McsGeometryProvider.DEFAULT,
                McSimulationEngine.CANONICAL_METROPOLIS,
                TimeSeriesAnalyzer.SOKAL_JACKKNIFE,
                PairSroExtractor.INSTANCE);
    }

    private final McsPipeline pipeline;
    private McsCache mcsCache;

    public ThermodynamicWorkflow() {
        this(McsPipeline.DEFAULT);
    }

    public ThermodynamicWorkflow(McsPipeline pipeline) {
        this.pipeline = pipeline != null ? pipeline : McsPipeline.DEFAULT;
    }

    /**
     * Request describing a single calculation point.
     */
    public static record Request(
            double temperature,
            double[] composition,
            Property property,
            Consumer<String> progressSink,
            Consumer<ProgressEvent> eventSink,
            int mcsL,
            int mcsNEquil,
            int mcsNAvg,
            Long mcsSeed,
            LatticeConfig initialConfig,
            double[] fixedCorrelations) {
        public Request(double T, double[] x) {
            this(T, x, Property.ENTHALPY, null, null, 4, 1000, 2000, null, null, null);
        }
        public Request(double temperature, double[] composition, Property property,
                Consumer<String> progressSink, Consumer<ProgressEvent> eventSink,
                int mcsL, int mcsNEquil, int mcsNAvg, Long mcsSeed, double[] fixedCorrelations) {
            this(temperature, composition, property, progressSink, eventSink,
                    mcsL, mcsNEquil, mcsNAvg, mcsSeed, null, fixedCorrelations);
        }
    }

    /** Result of a single MCS point paired with its final lattice configuration for warm-starting. */
    public record StepOutput(ThermodynamicResult result, LatticeConfig finalConfig) {}

    public ThermodynamicResult runCalculation(ModelSession session, Request request) throws Exception {
        return runCalculationWithState(session, request).result();
    }

    public StepOutput runCalculationWithState(ModelSession session, Request request) throws Exception {
        validateInputs(session, request.temperature, request.composition);

        emit(request.progressSink, String.format(
                "\nCALCULATION START [%s] — T=%.1f K, x=%s (%s)",
                session.engineConfig, request.temperature, Arrays.toString(request.composition), request.property));

        StepOutput output = switch (session.engineConfig) {
            case MCS -> runMcs(session, request);
        };
        printResultSummary(request.progressSink, request.temperature, request.composition, output.result());
        return output;
    }

    private void validateInputs(ModelSession session, double T, double[] x) {
        if (T < 0)
            throw new IllegalArgumentException("Temperature cannot be negative: " + T);
        if (x == null || x.length == 0)
            throw new IllegalArgumentException("Composition array missing");
        if (x.length != session.numComponents())
            throw new IllegalArgumentException(
                    "Composition length " + x.length + " != numComponents " + session.numComponents());
        double sum = 0;
        for (double val : x)
            sum += val;
        if (Math.abs(sum - 1.0) > 1e-4) {
            throw new IllegalArgumentException("Composition does not sum to 1.0: " + Arrays.toString(x));
        }
    }

    // ── MCS Engine ────────────────────────────────────────────────────────────

    private StepOutput runMcs(ModelSession session, Request request) throws Exception {
        // Route debug output to the GUI progress sink
        MCSDebug.setSink(request.progressSink());
        try {
            return runMcsInternal(session, request);
        } finally {
            MCSDebug.clearSink();
        }
    }

    private synchronized McsCache getOrBuildMcsCache(ModelSession session, Request request) throws Exception {
        int L = request.mcsL;
        if (mcsCache == null || !mcsCache.geoValidFor(session, L)) {
            emit(request.progressSink, String.format("  [MCS Geometry] rebuilding for L=%d...", L));
            MCSGeometry geo = pipeline.geometryProvider().build(session, L, request.progressSink());
            mcsCache = new McsCache(session, L, geo, Double.NaN, null);
        }
        if (mcsCache.runner() == null || !mcsCache.runnerValidFor(session, L, request.temperature)) {
            emit(request.progressSink,
                    String.format("  [MCS Model] evaluating ECIs at T=%.1f K...", request.temperature));
            MCSRunner runner = MCSRunner.forTemperature(mcsCache.geo(), session, request.temperature, request.progressSink());
            mcsCache = new McsCache(session, L, mcsCache.geo(), request.temperature, runner);
        } else {
            emit(request.progressSink, String.format("  [MCS Model] reusing cached model (T=%.1f K, L=%d)",
                    request.temperature, L));
        }
        return mcsCache;
    }

    private StepOutput runMcsInternal(ModelSession session, Request request) throws Exception {
        McsCache cache = getOrBuildMcsCache(session, request);

        if (request.eventSink() != null) {
            request.eventSink()
                    .accept(new org.ce.model.ProgressEvent.EngineStart("MCS", request.mcsNEquil() + request.mcsNAvg()));
        }

        boolean deterministic = request.mcsSeed() != null;
        long seed = deterministic ? request.mcsSeed() : System.currentTimeMillis();

        McSimulationEngine.SimulationOutput output = pipeline.simulationEngine().run(
                cache.runner(),
                new McSimulationEngine.SimulationSpec(
                        request.composition(),
                        request.mcsNEquil(),
                        request.mcsNAvg(),
                        seed,
                        deterministic,
                        request.initialConfig(),
                        request.progressSink(),
                        mcUpdate -> {
                            if (request.eventSink() != null) {
                                request.eventSink().accept(new org.ce.model.ProgressEvent.McSweep(
                                        mcUpdate.getStep(),
                                        request.mcsNEquil() + request.mcsNAvg(),
                                        mcUpdate.getE_total() / cache.geo().nSites(),
                                        mcUpdate.getAcceptanceRate(),
                                        mcUpdate.getPhase() == org.ce.model.mcs.MetropolisMC.MCSUpdate.Phase.EQUILIBRATION,
                                        mcUpdate.getCfs()));
                            }
                        },
                        () -> Thread.currentThread().isInterrupted()));
        MCResult r = output.result();

        TimeSeriesAnalyzer.StatsSummary stats = pipeline.statsAnalyzer().analyze(r, PhysicsConstants.R_GAS);
        ObservableExtractor.StructuralObservables obs =
                pipeline.observableExtractor().extract(cache.geo(), r, output.finalConfig());

        // ── MCS-DBG: MCResult → ThermodynamicResult mapping ──
        if (MCSDebug.ENABLED) {
            MCSDebug.separator("MCResult → ThermodynamicResult MAPPING");
            MCSDebug.log("FLOW", "MCResult.hmixPerSite   = %.10f  → ThermodynamicResult.enthalpy", r.getHmixPerSite());
            MCSDebug.log("FLOW", "MCResult.energyPerSite = %.10f  (incremental running E/N, not used)", r.getEnergyPerSite());
            MCSDebug.log("FLOW", "MCResult.acceptRate    = %.4f", r.getAcceptRate());
            MCSDebug.vector("FLOW", "MCResult.avgCFs → ThermodynamicResult.avgCFs", r.getAvgCFs());
        }

        ThermodynamicResult res = new ThermodynamicResult(
                request.temperature(),
                request.composition(),
                Double.NaN, // G requires Thermodynamic Integration (Phase 2)
                r.getHmixPerSite(),
                Double.NaN, // S requires Thermodynamic Integration (Phase 2)
                stats.stdHmixPerSite(),
                stats.heatCapacity(),
                null,
                r.getAvgCFs(),
                stats.stdCFs(),
                request.property());
        if (obs.pairSro() != null) res.withSro(obs.pairSro());
        if (obs.tetrahedronSro() != null) res.withTetrahedronSro(obs.tetrahedronSro());
        return new StepOutput(res, output.finalConfig());
    }

    private void printResultSummary(Consumer<String> sink, double T, double[] x, ThermodynamicResult r) {
        if (sink == null)
            return;
        emit(sink, "  RESULTS AT " + T + " K (" + Arrays.toString(x) + ")");
        emit(sink, "  " + "-".repeat(60));
        if (!Double.isNaN(r.gibbsEnergy))
            emit(sink, String.format("  Gibbs Energy (G): %15.6f J/mol", r.gibbsEnergy));
        if (!Double.isNaN(r.enthalpy))
            emit(sink, String.format("  Enthalpy (H):     %15.6f J/mol", r.enthalpy));
        if (!Double.isNaN(r.entropy))
            emit(sink, String.format("  Entropy (S):      %15.6f J/mol\u00B7K", r.entropy));
        emit(sink, "  " + "-".repeat(60));
    }

    private void emit(Consumer<String> sink, String msg) {
        if (sink != null)
            sink.accept(msg);
    }
}
