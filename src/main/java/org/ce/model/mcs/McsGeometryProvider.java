package org.ce.model.mcs;

import org.ce.model.ModelSession;

import java.util.function.Consumer;

/**
 * Strategy interface for building temperature-independent supercell geometry
 * and cluster embeddings for Monte Carlo simulations.
 */
@FunctionalInterface
public interface McsGeometryProvider {

    /** Default provider backed by {@link MCSGeometry#build}. */
    McsGeometryProvider DEFAULT = MCSGeometry::build;

    MCSGeometry build(ModelSession session, int L, Consumer<String> progressSink) throws Exception;
}
