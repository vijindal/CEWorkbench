package org.ce.model.mcs;

import org.ce.model.cluster.ClusterPrimitives.Vector3D;

import java.util.ArrayList;
import java.util.List;
import java.util.Locale;

/**
 * Exports a {@link LatticeConfig} supercell snapshot to standard atomic-structure
 * formats (extended XYZ and VASP POSCAR) for visualization in OVITO or VESTA.
 */
public final class SupercellSnapshotExporter {

    private SupercellSnapshotExporter() {}

    /**
     * Formats the supercell as extended XYZ (coordinates scaled by {@code a0} in Å).
     */
    public static String toXyz(MCSGeometry geo, LatticeConfig config, List<String> elements, double a0) {
        int N = config.getN();
        double box = geo.L * a0;
        StringBuilder sb = new StringBuilder();
        sb.append(N).append('\n');
        sb.append(String.format(Locale.US,
                "Lattice=\"%.6f 0 0 0 %.6f 0 0 0 %.6f\" Properties=species:S:1:pos:R:3\n",
                box, box, box));
        for (int i = 0; i < N; i++) {
            Vector3D p = geo.positions.get(i);
            int sp = config.getOccupation(i);
            String sym = (elements != null && sp < elements.size()) ? elements.get(sp) : ("S" + sp);
            sb.append(String.format(Locale.US, "%-4s %12.6f %12.6f %12.6f\n",
                    sym, p.getX() * a0, p.getY() * a0, p.getZ() * a0));
        }
        return sb.toString();
    }

    /**
     * Formats the supercell as VASP 5 POSCAR (Direct fractional coordinates).
     */
    public static String toPoscar(MCSGeometry geo, LatticeConfig config, List<String> elements, double a0) {
        int N = config.getN();
        int K = config.getNumComp();
        double box = geo.L * a0;

        @SuppressWarnings("unchecked")
        List<Integer>[] bySpecies = new List[K];
        for (int k = 0; k < K; k++) bySpecies[k] = new ArrayList<>();
        for (int i = 0; i < N; i++) bySpecies[config.getOccupation(i)].add(i);

        StringBuilder sb = new StringBuilder();
        sb.append("CEWorkbench MCS Snapshot\n");
        sb.append("1.0\n");
        sb.append(String.format(Locale.US, "  %12.6f  0.000000  0.000000\n", box));
        sb.append(String.format(Locale.US, "  0.000000  %12.6f  0.000000\n", box));
        sb.append(String.format(Locale.US, "  0.000000  0.000000  %12.6f\n", box));

        StringBuilder symLine = new StringBuilder();
        StringBuilder cntLine = new StringBuilder();
        for (int k = 0; k < K; k++) {
            if (bySpecies[k].isEmpty()) continue;
            String sym = (elements != null && k < elements.size()) ? elements.get(k) : ("S" + k);
            symLine.append(sym).append(' ');
            cntLine.append(bySpecies[k].size()).append(' ');
        }
        sb.append(symLine.toString().trim()).append('\n');
        sb.append(cntLine.toString().trim()).append('\n');
        sb.append("Direct\n");

        double invL = 1.0 / geo.L;
        for (int k = 0; k < K; k++) {
            for (int site : bySpecies[k]) {
                Vector3D p = geo.positions.get(site);
                sb.append(String.format(Locale.US, "  %12.8f  %12.8f  %12.8f\n",
                        p.getX() * invL, p.getY() * invL, p.getZ() * invL));
            }
        }
        return sb.toString();
    }
}
