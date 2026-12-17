package org.ce.model.mcs;

import org.ce.model.ModelSession;

import java.util.function.BooleanSupplier;
import java.util.function.Consumer;

/**
 * Strategy interface for Monte Carlo sampling engines (canonical Metropolis,
 * semi-grand canonical, parallel tempering, n-fold way, etc.).
 */
public interface McSimulationEngine {

    /** Inputs for a single MC run at fixed temperature. */
    record SimulationSpec(
            double[] composition,
            int nEquil,
            int nAvg,
            long seed,
            boolean deterministic,
            LatticeConfig initialConfig,
            Consumer<String> progressSink,
            Consumer<MetropolisMC.MCSUpdate> updateListener,
            BooleanSupplier cancellationCheck) {}

    /** Output of a single MC run, including the final lattice state for warm-starting or SRO. */
    record SimulationOutput(
            MetropolisMC.MCResult result,
            LatticeConfig finalConfig) {}

    SimulationOutput run(MCSRunner runner, SimulationSpec spec);

    /** Default canonical Metropolis engine backed by {@link MCSRunner#run}. */
    McSimulationEngine CANONICAL_METROPOLIS = (runner, spec) -> {
        MCSRunner.MCSRunResult run = runner.run(
                spec.composition(),
                spec.nEquil(),
                spec.nAvg(),
                spec.seed(),
                spec.deterministic(),
                spec.initialConfig(),
                spec.progressSink(),
                spec.updateListener(),
                spec.cancellationCheck());
        return new SimulationOutput(run.result, run.finalConfig);
    };
}
