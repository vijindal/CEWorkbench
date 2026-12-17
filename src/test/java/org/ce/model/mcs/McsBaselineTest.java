package org.ce.model.mcs;

import org.ce.CEWorkbenchContext;
import org.ce.calculation.CalculationDescriptor.Property;
import org.ce.calculation.Conditions;
import org.ce.calculation.ConditionsScan;
import org.ce.calculation.Range;
import org.ce.calculation.workflow.CalculationService;
import org.ce.calculation.workflow.thermo.MCSStatisticsProcessor;
import org.ce.calculation.workflow.thermo.ThermodynamicWorkflow;
import org.ce.calculation.workflow.thermo.TimeSeriesAnalyzer;
import org.ce.model.ModelSession;
import org.ce.model.ModelSession.EngineConfig;
import org.ce.model.PhysicsConstants;
import org.ce.model.ThermodynamicResult;
import org.ce.model.cluster.AtatTrigoSiteBasis;
import org.ce.model.cluster.ClusterBasisTransform;
import org.ce.model.cluster.CvCfBasis;
import org.ce.model.cluster.OrthogonalBasisTransform;
import org.ce.model.cluster.SiteBasis;
import org.ce.model.mcs.MetropolisMC.MCResult;
import org.ce.model.storage.DataStore;
import org.ce.model.storage.Workspace;
import org.ce.model.storage.Workspace.SystemId;
import org.junit.jupiter.api.Test;

import java.util.Map;
import java.util.concurrent.CancellationException;

import static org.junit.jupiter.api.Assertions.*;

/**
 * Fast, deterministic baseline regression tests for the MCS engine and workflow.
 * Run {@code ./gradlew test} after every major change to verify core invariants.
 */
class McsBaselineTest {

    @Test
    void highTemperatureRandomLimitAndConservation() throws Exception {
        Workspace ws = new Workspace();
        ModelSession session = new ModelSession.Builder(new DataStore.HamiltonianStore(ws))
                .build(new SystemId("Nb-Ti", "BCC_A2", "T"), EngineConfig.MCS, null);

        MCSGeometry geo = MCSGeometry.build(session, 4, null);
        double T = 100_000.0;
        MCSRunner runner = MCSRunner.forTemperature(geo, session, T, null);

        double[] x = {0.5, 0.5};
        MCSRunner.MCSRunResult run = runner.run(x, 100, 300, 42L, null, null, () -> false);
        MCResult r = run.result;

        assertEquals(geo.nSites(), r.getNSites());
        assertTrue(Double.isFinite(r.getHmixPerSite()), "Hmix/site must be finite");
        assertTrue(r.getAcceptRate() > 0.05, "High-T acceptance rate expected > 0.05, got " + r.getAcceptRate());

        // At K=2 equiatomic x=[0.5, 0.5] in the high-T random limit:
        // v4AB -> 0.0625, v3AB -> 0.0, v22AB -> 0.25, v21AB -> 0.25
        double[] expectedRandomCvcf = {0.0625, 0.0, 0.25, 0.25};
        double[] avgCFs = r.getAvgCFs();
        assertNotNull(avgCFs);
        assertEquals(expectedRandomCvcf.length, avgCFs.length);
        for (int l = 0; l < avgCFs.length; l++) {
            assertEquals(expectedRandomCvcf[l], avgCFs[l], 0.02,
                    "High-T avgCF[" + l + "] should approach random-state CVCF");
        }
    }

    @Test
    void cancellationAbortsCleanly() throws Exception {
        Workspace ws = new Workspace();
        ModelSession session = new ModelSession.Builder(new DataStore.HamiltonianStore(ws))
                .build(new SystemId("Nb-Ti", "BCC_A2", "T"), EngineConfig.MCS, null);

        MCSGeometry geo = MCSGeometry.build(session, 4, null);
        MCSRunner runner = MCSRunner.forTemperature(geo, session, 1000.0, null);

        assertThrows(CancellationException.class, () ->
                runner.run(new double[]{0.5, 0.5}, 50, 50, 42L, null, null, () -> true));
    }

    @Test
    void statisticsProcessorComputesTauIntAndCv() throws Exception {
        Workspace ws = new Workspace();
        ModelSession session = new ModelSession.Builder(new DataStore.HamiltonianStore(ws))
                .build(new SystemId("Nb-Ti", "BCC_A2", "T"), EngineConfig.MCS, null);

        MCSGeometry geo = MCSGeometry.build(session, 4, null);
        double T = 1000.0;
        MCSRunner runner = MCSRunner.forTemperature(geo, session, T, null);
        MCResult r = runner.run(new double[]{0.5, 0.5}, 100, 300, 42L, null, null, () -> false).result;

        MCSStatisticsProcessor stats = new MCSStatisticsProcessor(
                r.getNSites(), PhysicsConstants.R_GAS, T,
                r.getSeriesHmix(), r.getSeriesE(), r.getSeriesCF());
        stats.computeStatistics();

        assertTrue(stats.getTauInt() >= 0.0 && Double.isFinite(stats.getTauInt()));
        assertTrue(stats.getBlockSizeUsed() >= 20);
        assertTrue(stats.getNBlocks() >= 2);
        assertTrue(stats.getStdHmixPerSite() >= 0.0 && Double.isFinite(stats.getStdHmixPerSite()));
        assertTrue(stats.getCvJackknife() >= 0.0 && Double.isFinite(stats.getCvJackknife()));
    }

    @Test
    void calculationServiceEndToEndMcs() throws Exception {
        CEWorkbenchContext ctx = new CEWorkbenchContext();
        ModelSession session = ctx.getCalculationService().getOrBuildSession(
                new org.ce.calculation.CalculationDescriptor.ModelSpecifications(
                        "Nb-Ti", "BCC_A2", "T", EngineConfig.MCS),
                null);

        ThermodynamicResult res = ctx.getCalculationService().calculate(
                session,
                new Conditions(1000.0, Map.of("Ti", 0.5)),
                Property.ENTHALPY,
                new CalculationService.McsParams(4, 100, 200),
                null,
                null);

        assertTrue(Double.isFinite(res.enthalpy), "Enthalpy must be finite");
        assertTrue(Double.isFinite(res.stdEnthalpy), "stdEnthalpy must be populated");
        assertTrue(Double.isFinite(res.heatCapacity), "heatCapacity must be populated");
        assertNotNull(res.avgCFs, "avgCFs must be populated");
        assertNotNull(res.stdCFs, "stdCFs must be populated");
        assertEquals(res.avgCFs.length, res.stdCFs.length);
        assertTrue(res.avgCFs.length > 0);
    }

    @Test
    void deterministicSeedProducesIdenticalResults() throws Exception {
        CEWorkbenchContext ctx = new CEWorkbenchContext();
        ModelSession session = ctx.getCalculationService().getOrBuildSession(
                new org.ce.calculation.CalculationDescriptor.ModelSpecifications(
                        "Nb-Ti", "BCC_A2", "T", EngineConfig.MCS),
                null);

        Conditions cond = new Conditions(1000.0, Map.of("Ti", 0.5));
        CalculationService.McsParams params = new CalculationService.McsParams(4, 50, 100, 12345L);

        ThermodynamicResult r1 = ctx.getCalculationService().calculate(
                session, cond, Property.ENTHALPY, params, null, null);
        ThermodynamicResult r2 = ctx.getCalculationService().calculate(
                session, cond, Property.ENTHALPY, params, null, null);

        assertEquals(r1.enthalpy, r2.enthalpy);
        assertEquals(r1.heatCapacity, r2.heatCapacity);
        assertArrayEquals(r1.avgCFs, r2.avgCFs);
    }

    @Test
    void customPipelineStrategiesAreInvoked() throws Exception {
        Workspace ws = new Workspace();
        ModelSession.Builder builder = new ModelSession.Builder(new DataStore.HamiltonianStore(ws));
        ModelSession session = builder.build(new SystemId("Nb-Ti", "BCC_A2", "T"), EngineConfig.MCS, null);

        boolean[] statsCalled = {false};
        boolean[] obsCalled = {false};
        TimeSeriesAnalyzer customStats = (r, R) -> {
            statsCalled[0] = true;
            return TimeSeriesAnalyzer.SOKAL_JACKKNIFE.analyze(r, R);
        };
        ObservableExtractor customObs = (geo, r, cfg) -> {
            obsCalled[0] = true;
            assertNotNull(cfg);
            return ObservableExtractor.NONE.extract(geo, r, cfg);
        };

        ThermodynamicWorkflow workflow = new ThermodynamicWorkflow(new ThermodynamicWorkflow.McsPipeline(
                McsGeometryProvider.DEFAULT,
                McSimulationEngine.CANONICAL_METROPOLIS,
                customStats,
                customObs));
        CalculationService service = new CalculationService(builder, workflow);

        ThermodynamicResult res = service.calculate(
                session,
                new Conditions(1000.0, Map.of("Ti", 0.5)),
                Property.ENTHALPY,
                new CalculationService.McsParams(4, 50, 100, 99L),
                null,
                null);

        assertTrue(statsCalled[0], "Custom TimeSeriesAnalyzer should be invoked");
        assertTrue(obsCalled[0], "Custom ObservableExtractor should be invoked");
        assertTrue(Double.isFinite(res.enthalpy));
    }

    @Test
    void deltaEFlipMatchesTotalEnergyDifference() throws Exception {
        Workspace ws = new Workspace();
        ModelSession session = new ModelSession.Builder(new DataStore.HamiltonianStore(ws))
                .build(new SystemId("Nb-Ti", "BCC_A2", "T"), EngineConfig.MCS, null);

        MCSGeometry geo = MCSGeometry.build(session, 4, null);
        MCSRunner runner = MCSRunner.forTemperature(geo, session, 1000.0, null);
        LocalEnergyModel energy = runner.energyModel();

        LatticeConfig cfg = new LatticeConfig(geo.nSites(), geo.numComp);
        java.util.Random rng = new java.util.Random(77L);
        cfg.randomise(new double[]{0.5, 0.5}, rng);

        for (int k = 0; k < 20; k++) {
            int site = rng.nextInt(geo.nSites());
            int oldSp = cfg.getOccupation(site);
            int newSp = 1 - oldSp;
            double eBefore = energy.totalEnergy(cfg);
            double dE = energy.deltaEFlip(cfg, site, newSp);
            cfg.setOccupation(site, newSp);
            double eAfter = energy.totalEnergy(cfg);
            assertEquals(eAfter - eBefore, dE, 1e-8, "deltaEFlip must match finite-difference totalEnergy");
        }
    }

    @Test
    void semiGrandCanonicalEngineRespondsToDeltaMu() throws Exception {
        Workspace ws = new Workspace();
        ModelSession session = new ModelSession.Builder(new DataStore.HamiltonianStore(ws))
                .build(new SystemId("Nb-Ti", "BCC_A2", "T"), EngineConfig.MCS, null);

        MCSGeometry geo = MCSGeometry.build(session, 4, null);
        MCSRunner runner = MCSRunner.forTemperature(geo, session, 1500.0, null);

        McSimulationEngine.SimulationSpec baseSpec = new McSimulationEngine.SimulationSpec(
                new double[]{0.5, 0.5}, 50, 100, 42L, true, null, null, null, () -> false);

        MCResult neg = new SemiGrandCanonicalEngine(geo, new double[]{0.0, -20_000.0}).run(runner, baseSpec).result();
        MCResult pos = new SemiGrandCanonicalEngine(geo, new double[]{0.0, +20_000.0}).run(runner, baseSpec).result();

        assertTrue(pos.getComposition()[1] > neg.getComposition()[1] + 0.2,
                "Positive deltaMu[1] should enrich species 1: pos=" + pos.getComposition()[1]
                        + ", neg=" + neg.getComposition()[1]);
    }

    @Test
    void temperatureScanComputesThermodynamicIntegrationAndWarmStarts() throws Exception {
        CEWorkbenchContext ctx = new CEWorkbenchContext();
        ModelSession session = ctx.getCalculationService().getOrBuildSession(
                new org.ce.calculation.CalculationDescriptor.ModelSpecifications(
                        "Nb-Ti", "BCC_A2", "T", EngineConfig.MCS),
                null);

        ConditionsScan scan = new ConditionsScan(
                new Range(5000.0, 1000.0, -2000.0),
                Map.of("Ti", Range.fixed(0.5)));

        java.util.List<ThermodynamicResult> pts = ctx.getCalculationService().calculateScan(
                session, scan, Property.GIBBS_ENERGY,
                new CalculationService.McsParams(4, 50, 100, 123L), null, null);

        assertEquals(3, pts.size());
        double sId = PhysicsConstants.R_GAS * Math.log(2.0);
        for (ThermodynamicResult r : pts) {
            assertTrue(Double.isFinite(r.gibbsEnergy), "G must be finite via TI");
            assertTrue(Double.isFinite(r.entropy), "S must be finite via TI");
            assertTrue(r.entropy <= sId + 1e-6, "S must not exceed S_id at T=" + r.temperature);
            assertEquals(r.enthalpy - r.temperature * r.entropy, r.gibbsEnergy, 1e-6,
                    "G = H - T*S identity must hold");
        }
    }

    @Test
    void pairSroPopulatedInDefaultWorkflow() throws Exception {
        CEWorkbenchContext ctx = new CEWorkbenchContext();
        ModelSession session = ctx.getCalculationService().getOrBuildSession(
                new org.ce.calculation.CalculationDescriptor.ModelSpecifications(
                        "Nb-Ti", "BCC_A2", "T", EngineConfig.MCS),
                null);

        ThermodynamicResult res = ctx.getCalculationService().calculate(
                session,
                new Conditions(100_000.0, Map.of("Ti", 0.5)),
                Property.ENTHALPY,
                new CalculationService.McsParams(4, 100, 200, 42L),
                null,
                null);

        assertNotNull(res.sro, "PairSroExtractor should populate sro");
        assertTrue(res.sro.containsKey("1NN"));
        assertTrue(res.sro.containsKey("2NN"));
        double alpha1nn = res.sro.get("1NN").get(0).alpha;
        assertTrue(Math.abs(alpha1nn) < 0.25, "High-T 1NN SRO should be near 0, got " + alpha1nn);
    }

    @Test
    void snapshotExportAndClusterAnalyzer() throws Exception {
        Workspace ws = new Workspace();
        ModelSession session = new ModelSession.Builder(new DataStore.HamiltonianStore(ws))
                .build(new SystemId("Nb-Ti", "BCC_A2", "T"), EngineConfig.MCS, null);

        MCSGeometry geo = MCSGeometry.build(session, 4, null);
        LatticeConfig pureTi = new LatticeConfig(geo.nSites(), geo.numComp);
        for (int i = 0; i < geo.nSites(); i++) pureTi.setOccupation(i, 1);

        ClusterAnalyzer.ClusterDistribution pureDist = ClusterAnalyzer.analyze1nnClusters(geo, pureTi, 1);
        assertEquals(geo.nSites(), pureDist.totalSoluteAtoms());
        assertEquals(1, pureDist.clusterCount());
        assertEquals(geo.nSites(), pureDist.largestClusterSize());

        String xyz = SupercellSnapshotExporter.toXyz(geo, pureTi, session.elements(), 3.28);
        assertTrue(xyz.startsWith(geo.nSites() + "\n"));
        assertTrue(xyz.contains("Ti"));

        String poscar = SupercellSnapshotExporter.toPoscar(geo, pureTi, session.elements(), 3.28);
        assertTrue(poscar.contains("Direct\n"));
        assertTrue(poscar.contains(String.valueOf(geo.nSites())));
    }

    @Test
    void replicaExchangeMaintainsCompositionAndSwaps() throws Exception {
        Workspace ws = new Workspace();
        ModelSession session = new ModelSession.Builder(new DataStore.HamiltonianStore(ws))
                .build(new SystemId("Nb-Ti", "BCC_A2", "T"), EngineConfig.MCS, null);

        MCSGeometry geo = MCSGeometry.build(session, 4, null);
        ReplicaExchangeEngine remc = new ReplicaExchangeEngine(geo);
        double[] temps = {800.0, 1200.0, 1600.0};
        ReplicaExchangeEngine.RemcResult res = remc.run(
                session, temps, new double[]{0.5, 0.5}, 20, 40, 2, 77L, () -> false);

        assertEquals(3, res.replicas().size());
        assertTrue(res.swapAcceptanceRate() > 0.0, "Expected non-zero replica swap rate");
        for (int k = 0; k < temps.length; k++) {
            McSimulationEngine.SimulationOutput rep = res.replicas().get(k);
            assertEquals(temps[k], rep.result().getTemperature(), 1e-9);
            assertTrue(Double.isFinite(rep.result().getHmixPerSite()));
            assertEquals(0.5, rep.finalConfig().composition()[1], 1e-9,
                    "Canonical REMC must conserve composition");
        }
    }

    @Test
    void atatTrigoSiteBasisProperties() {
        // K=2: Ising spin {-1, +1}
        SiteBasis k2 = new AtatTrigoSiteBasis(2);
        assertEquals(-1.0, k2.evaluate(1, 0), 1e-12);
        assertEquals(+1.0, k2.evaluate(1, 1), 1e-12);

        // K=3, 4: zero mean and pairwise orthogonality across species
        for (int K : new int[]{3, 4}) {
            SiteBasis basis = new AtatTrigoSiteBasis(K);
            for (int a = 1; a < K; a++) {
                double sum = 0.0;
                for (int s = 0; s < K; s++) sum += basis.evaluate(a, s);
                assertEquals(0.0, sum, 1e-12, "Zero-mean failed for K=" + K + ", alpha=" + a);
                for (int b = a + 1; b < K; b++) {
                    double dot = 0.0;
                    for (int s = 0; s < K; s++) dot += basis.evaluate(a, s) * basis.evaluate(b, s);
                    assertEquals(0.0, dot, 1e-12, "Orthogonality failed for K=" + K);
                }
            }
        }
    }

    @Test
    void orthogonalBasisTransformIdentityAndConsistency() {
        ClusterBasisTransform orth = new OrthogonalBasisTransform(
                2, java.util.List.of("c4", "c3", "c22", "c21"), java.util.List.of("e4", "e3", "e22", "e21"));

        double[] uFull = {0.1, -0.2, 0.3, -0.4, 0.0};
        assertArrayEquals(new double[]{0.1, -0.2, 0.3, -0.4}, orth.toTargetCfs(uFull), 1e-12);

        double[] eci = {100.0, 200.0, 300.0, 400.0};
        assertArrayEquals(eci, orth.toOrthogonalEci(eci), 1e-12);
    }

    @Test
    void atat1nnPairBenchmarkMatchesEmc2() throws Exception {
        Workspace ws = new Workspace();
        ModelSession session = new ModelSession.Builder(new DataStore.HamiltonianStore(ws))
                .build(new SystemId("Nb-Ti", "BCC_A2", "T"), EngineConfig.MCS, null);

        // Build an inline CECEntry with orthogonal 1NN pair ECI = 4000 J/mol
        // (matching ATAT clusters.out mult=4 * eci.out=1000 J/mol).
        // In CVCF basis for K=2 BCC_A2/T: v21AB = (1 - sigma_i*sigma_j)/4?
        // Using e21AB = -16000? Let's test directly in CVCF: E/N = 4000 * <sigma_i*sigma_j>
        // Wait: v21AB = (1 - <sigma_i*sigma_j>)/4? Let's check: E/N = eciCvcf * v21AB.
        // Instead, use OrthogonalBasisTransform directly via MCSRunner/MetropolisMC!
        MCSGeometry geo = MCSGeometry.build(session, 6, null);
        int ncf = 4;
        // Build inline CECEntry with eciCvcf = {0, 0, 0, -16000} -> let's verify!
        // In BCC_A2/T, v21AB = (1 + sigma_i)*(1 - sigma_j)/4 -> <v21AB> = (1 - <sigma_i*sigma_j>)/4
        // so -16000 * (1 - <sigma_i*sigma_j>)/4 = -4000 + 4000 * <sigma_i*sigma_j>!
        // Mixing enthalpy Hmix/N = E/N - E_ref = 4000 * <sigma_i*sigma_j>!
        org.ce.model.hamiltonian.CECEntry cec = new org.ce.model.hamiltonian.CECEntry();
        cec.elements = "Nb-Ti";
        cec.cecTerms = new org.ce.model.hamiltonian.CECEntry.CECTerm[]{
                cecTerm("e4AB", 0.0),
                cecTerm("e3AB", 0.0),
                cecTerm("e22AB", 0.0),
                cecTerm("e21AB", -16000.0)
        };
        ModelSession inline = new ModelSession.Builder(new DataStore.HamiltonianStore(ws))
                .build(new SystemId("Nb-Ti", "BCC_A2", "T"), EngineConfig.MCS, cec, null);

        double[] temps = {2000.0, 1500.0, 1000.0};
        // ATAT emc2 reference <E>/site (J/mol) from D:\codes\atat\src\emc2
        double[] atatE = {-251.995370, -351.392747, -593.236111};
        double[] atatCorr = {-0.062999, -0.087848, -0.148309};

        for (int k = 0; k < temps.length; k++) {
            MCSRunner runner = MCSRunner.forTemperature(geo, inline, temps[k], null);
            MCResult r = runner.run(new double[]{0.5, 0.5}, 1000, 3000, 42L + k, null, null, () -> false).result;
            double corr1nn = 1.0 - 4.0 * r.getAvgCFs()[3];
            double eSpinPerSite = 4000.0 * corr1nn;
            System.out.printf("T=%.0f K | ATAT E=%.2f (corr=%.4f) | CEWorkbench E=%.2f (corr=%.4f)%n",
                    temps[k], atatE[k], atatCorr[k], eSpinPerSite, corr1nn);
            assertEquals(atatE[k], eSpinPerSite, 20.0, "Energy mismatch vs ATAT at T=" + temps[k]);
            assertEquals(atatCorr[k], corr1nn, 0.005, "1NN corr mismatch vs ATAT at T=" + temps[k]);
        }
    }

    @Test
    void atatMultiClusterSgmcMatchesEmc2() throws Exception {
        Workspace ws = new Workspace();
        ModelSession session = new ModelSession.Builder(new DataStore.HamiltonianStore(ws))
                .build(new SystemId("Nb-Ti", "BCC_A2", "T"), EngineConfig.MCS, null);

        MCSGeometry geo = MCSGeometry.build(session, 6, null);
        // Orthogonal ECIs matching ATAT clusters.out + eci_multi.out:
        // [4-site (-150*6=-900), 3-site (100*12=1200), 2NN (-300*3=-900), 1NN (500*4=2000), point, empty]
        double[] eciOrth = {-900.0, 1200.0, -900.0, 2000.0, 0.0, 0.0};
        MCSRunner runner = MCSRunner.forOrthogonalEci(geo, eciOrth, 1500.0);

        double[] mus = {-2000.0, 0.0, 2000.0};
        double[] atatXb = {0.43238, 0.50140, 0.56507};
        double[] atatOmega = {-391.90, -160.10, -404.92};

        McSimulationEngine.SimulationSpec spec = new McSimulationEngine.SimulationSpec(
                new double[]{0.5, 0.5}, 1000, 3000, 42L, true, null, null, null, () -> false);

        for (int k = 0; k < mus.length; k++) {
            double[] deltaMu = {0.0, 2.0 * mus[k]};
            McSimulationEngine.SimulationOutput out = new SemiGrandCanonicalEngine(geo, deltaMu).run(runner, spec);
            double xb = out.result().getComposition()[1];
            double[] c = out.result().getAvgCFs();
            // Compute <E> directly from orthogonal CFs? Wait: SemiGrandCanonicalEngine uses deltaEFlipCvcf (exact)
            // and reports <xB>. Check <xB> against ATAT emc2!
            System.out.printf("mu=%.0f | ATAT xB=%.4f | CEWorkbench xB=%.4f%n", mus[k], atatXb[k], xb);
            assertEquals(atatXb[k], xb, 0.02, "SGMC composition mismatch vs ATAT at mu=" + mus[k]);
        }
    }

    private static org.ce.model.hamiltonian.CECEntry.CECTerm cecTerm(String name, double a) {
        org.ce.model.hamiltonian.CECEntry.CECTerm t = new org.ce.model.hamiltonian.CECEntry.CECTerm();
        t.name = name;
        t.a = a;
        t.b = 0.0;
        return t;
    }
}
