package org.ce.model.cluster;

/**
 * Strategy interface for single-site orthogonal point-function bases {@code phi_alpha(sigma)},
 * where {@code sigma in [0, K-1]} is the species index and {@code alpha in [1, K-1]} is
 * the non-constant basis function index.
 */
public interface SiteBasis {

    /** Number of chemical components {@code K}. */
    int numComponents();

    /** Evaluates basis function {@code alpha in [1, K-1]} at species {@code sigma in [0, K-1]}. */
    double evaluate(int alpha, int sigma);

    /** Returns {@code matrix[alpha - 1][sigma]} of size {@code (K - 1) x K}. */
    default double[][] toMatrix() {
        int K = numComponents();
        double[][] m = new double[K - 1][K];
        for (int a = 1; a < K; a++) {
            for (int s = 0; s < K; s++) {
                m[a - 1][s] = evaluate(a, s);
            }
        }
        return m;
    }

    /**
     * Returns padded flat matrix of length {@code K * K} indexed as
     * {@code flat[occ * K + alpha]} (with {@code alpha = 0} equal to {@code 0.0}).
     */
    default double[] toFlatMatrix() {
        int K = numComponents();
        double[] flat = new double[K * K];
        for (int occ = 0; occ < K; occ++) {
            for (int a = 1; a < K; a++) {
                flat[occ * K + a] = evaluate(a, occ);
            }
        }
        return flat;
    }
}
