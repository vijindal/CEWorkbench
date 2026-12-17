package org.ce.model.cluster;

import java.util.Arrays;
import java.util.List;

/**
 * Identity {@link ClusterBasisTransform} for working directly in the orthogonal
 * site-product CF basis (no CVCF {@code Tinv} transformation).
 */
public final class OrthogonalBasisTransform implements ClusterBasisTransform {

    private final int numComponents;
    private final int numNonPointCfs;
    private final List<String> cfNames;
    private final List<String> eciNames;

    public OrthogonalBasisTransform(int numComponents, List<String> cfNames, List<String> eciNames) {
        this.numComponents = numComponents;
        this.numNonPointCfs = cfNames.size();
        this.cfNames = List.copyOf(cfNames);
        this.eciNames = List.copyOf(eciNames);
    }

    @Override public int numComponents() { return numComponents; }
    @Override public int numNonPointCfs() { return numNonPointCfs; }
    @Override public List<String> cfNames() { return cfNames; }
    @Override public List<String> eciNames() { return eciNames; }

    @Override
    public double[] toTargetCfs(double[] uFullOrth) {
        return Arrays.copyOf(uFullOrth, numNonPointCfs);
    }

    @Override
    public double[] toOrthogonalEci(double[] eciTarget) {
        return Arrays.copyOf(eciTarget, numNonPointCfs);
    }
}
