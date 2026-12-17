package org.ce.model.cluster;

/**
 * Default polynomial site basis {@code phi_alpha(sigma) = sequence[sigma]^alpha}
 * backed by {@link ClusterMath#buildBasis(int)}.
 */
public final class PolynomialSiteBasis implements SiteBasis {

    private final int numComp;
    private final double[][] matrix;

    public PolynomialSiteBasis(int numComp) {
        if (numComp < 2) throw new IllegalArgumentException("numComp must be >= 2");
        this.numComp = numComp;
        double[] seq = ClusterMath.buildBasis(numComp);
        this.matrix = new double[numComp - 1][numComp];
        for (int alpha = 1; alpha < numComp; alpha++) {
            for (int s = 0; s < numComp; s++) {
                matrix[alpha - 1][s] = Math.pow(seq[s], alpha);
            }
        }
    }

    @Override public int numComponents() { return numComp; }

    @Override
    public double evaluate(int alpha, int sigma) {
        return matrix[alpha - 1][sigma];
    }

    @Override
    public double[][] toMatrix() {
        double[][] copy = new double[numComp - 1][];
        for (int i = 0; i < copy.length; i++) copy[i] = matrix[i].clone();
        return copy;
    }
}
