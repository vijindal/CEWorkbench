package org.ce.model.cluster;

/**
 * ATAT trigonometric site basis ({@code TrigoCorrFuncTable} in {@code calccorr.c++},
 * van de Walle 2009):
 * <ul>
 *   <li>{@code phi_{2t-1}(s) = -cos(2*pi*s*t / K)} for {@code t = 1 .. K/2}</li>
 *   <li>{@code phi_{2t}(s)   = -sin(2*pi*s*t / K)} for {@code t = 1 .. (K+1)/2 - 1}</li>
 * </ul>
 * For {@code K = 2}, this reduces to {@code {-1, +1}}.
 */
public final class AtatTrigoSiteBasis implements SiteBasis {

    private final int numComp;
    private final double[][] matrix;

    public AtatTrigoSiteBasis(int numComp) {
        if (numComp < 2) throw new IllegalArgumentException("numComp must be >= 2");
        this.numComp = numComp;
        this.matrix = new double[numComp - 1][numComp];
        for (int s = 0; s < numComp; s++) {
            for (int t = 1; t <= numComp / 2; t++) {
                matrix[2 * t - 2][s] = -Math.cos(2.0 * Math.PI * s * t / numComp);
            }
            for (int t = 1; t <= (numComp + 1) / 2 - 1; t++) {
                matrix[2 * t - 1][s] = -Math.sin(2.0 * Math.PI * s * t / numComp);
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
