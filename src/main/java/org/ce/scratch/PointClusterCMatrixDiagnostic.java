package org.ce.scratch;

import org.ce.model.cluster.ClusterIdentificationRequest;
import org.ce.model.cluster.ClusterCFIdentificationPipeline;
import org.ce.model.cluster.ClusterCFIdentificationPipeline.PipelineResult;
import org.ce.model.cluster.CMatrixPipeline;
import org.ce.model.cluster.CMatrixPipeline.CMatrixData;
import org.ce.model.cluster.Cluster;

import java.util.List;
import java.util.Arrays;

/**
 * Prints the C-matrix for point (single-site) clusters in the orthogonal basis
 * for quaternary systems.
 *
 * The point cluster (K=1) represents a single site with K occupancy possibilities.
 * Its C-matrix maps the K site occupation probabilities to the point CFs.
 */
public class PointClusterCMatrixDiagnostic {

    public static void main(String[] args) throws Exception {
        String[][] systems = {
            {"Nb-Ti",      "2"},
            {"Nb-Ti-V",    "3"},
            {"Nb-Ti-V-Zr", "4"},
        };

        for (String[] sys : systems) {
            String elements = sys[0];
            int K = Integer.parseInt(sys[1]);

            System.out.println("\n" + "=".repeat(80));
            System.out.println("  " + elements + " (K=" + K + ") — Point Cluster C-Matrix");
            System.out.println("=".repeat(80));

            // Run full pipeline
            ClusterIdentificationRequest config =
                ClusterIdentificationRequest.fromSystem(elements, "BCC_A2", "T");
            PipelineResult pr = ClusterCFIdentificationPipeline.runFullWorkflow(config, null);

            List<List<double[][]>> cmat = pr.getMatrixData().getCmat();
            int[][] lcv = pr.getMatrixData().getLcv();
            int tcdis = pr.getTcdis();  // total cluster types (discrete)

            // Point cluster is the last type (t = tcdis - 1)
            int t_point = tcdis - 1;
            System.out.println("\nCluster type t=" + t_point + " (POINT CLUSTER)");

            if (t_point < 0 || t_point >= cmat.size()) {
                System.out.println("  ERROR: point cluster index out of bounds");
                continue;
            }

            List<double[][]> cmatType = cmat.get(t_point);
            int[] lcvType = lcv[t_point];

            System.out.println("  Number of groups (j): " + lcvType.length);
            System.out.println("  Number of CF columns: " + pr.getNcf());

            for (int j = 0; j < lcvType.length; j++) {
                System.out.println("\n  Group j=" + j + "  (lcv=" + lcvType[j] + " distinct rows)");

                if (j >= cmatType.size()) {
                    System.out.println("    ERROR: group index out of bounds");
                    continue;
                }

                double[][] cmatBlock = cmatType.get(j);
                if (cmatBlock == null || cmatBlock.length == 0) {
                    System.out.println("    Empty C-matrix block");
                    continue;
                }

                int ncols = cmatBlock[0].length;
                int nrows = cmatBlock.length;

                System.out.println("    Shape: " + nrows + " rows (CV configurations) × "
                        + ncols + " cols (total CFs)");

                // Print header
                System.out.print("    Row");
                for (int k = 0; k < ncols; k++) {
                    System.out.print(String.format(" %12d", k));
                }
                System.out.println();

                System.out.print("    " + "────");
                for (int k = 0; k < ncols; k++) {
                    System.out.print(" " + "─".repeat(12));
                }
                System.out.println();

                // Print all rows and columns
                for (int v = 0; v < nrows; v++) {
                    System.out.print("    " + v);
                    for (int k = 0; k < ncols; k++) {
                        System.out.print(String.format(" %+12.8f", cmatBlock[v][k]));
                    }
                    System.out.println();
                }
            }

            // Print CF names for reference
            System.out.println("\n  CF Column Mapping:");
            int ncf = pr.getNcf();
            int totalCfs = ncf + K + 1;  // non-point + point + empty cluster

            System.out.println("    Non-point CFs (optimization variables): cols 0–" + (ncf - 1));
            System.out.println("    Point CFs: cols " + ncf + "–" + (totalCfs - 2));
            System.out.println("    Empty cluster constant: col " + (totalCfs - 1));

            System.out.println("    Total: " + totalCfs + " columns");
        }

        System.out.println("\n" + "=".repeat(80));
    }
}
