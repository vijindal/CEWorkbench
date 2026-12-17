package org.ce.model.cluster;

import java.util.List;

/**
 * Strategy interface for cluster correlation-function (CF) basis transformations
 * between the raw orthogonal site-product CFs ({@code u_orth}) and a target ECI/CF
 * basis ({@code v_target}, such as CVCF, pure orthogonal, or ATAT-compatible).
 */
public interface ClusterBasisTransform {

    int numComponents();

    int numNonPointCfs();

    List<String> cfNames();

    List<String> eciNames();

    /**
     * Transforms a full orthogonal CF vector {@code uFull = [uNonPoint ; uPoint]}
     * into the target non-point CF vector {@code v} of length {@link #numNonPointCfs()}.
     */
    double[] toTargetCfs(double[] uFullOrth);

    /**
     * Projects target-basis ECIs {@code eciTarget} onto the full orthogonal CF space
     * so {@code ΔE = N * sum(Δu_orth * eciOrth)} matches {@code N * sum(Δv * eciTarget)}.
     * May return {@code null} when no pre-projected fast path is available.
     */
    double[] toOrthogonalEci(double[] eciTarget);
}
