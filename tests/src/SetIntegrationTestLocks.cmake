# Tests using tests/sucrose_fchk_SF
# Fukui and FukuiPBC both write <stem>_fukui.dat into this directory, so they
# need the lock both against each other and against the four tests above. The
# three GPU variants run in the same directory and belong in the group as well:
# without them, -j runs interleaved their output into the shared NoSpherA2.log
# and all three failed with garbage - including NUL padding - in the log.
set_tests_properties(
    TomlIntegrationTests.Fractal
    TomlIntegrationTests.Properties
    TomlIntegrationTests.SucroseSF
    TomlIntegrationTests.SucroseTwin
    TomlIntegrationTests.Fukui
    TomlIntegrationTests.FukuiPBC
    TomlIntegrationTests.sucrose_SF_gpu_grid
    TomlIntegrationTests.sucrose_SF_gpu_fp64
    TomlIntegrationTests.sucrose_SF_gpu_fp32
    PROPERTIES
        RESOURCE_LOCK integration_sucrose_fchk_SF
)

# Tests using tests/sucrose_IAM_SF
set_tests_properties(
    TomlIntegrationTests.SucroseIAM
    TomlIntegrationTests.SucrosePtb
    TomlIntegrationTests.SucrosePtbNoEcp
    PROPERTIES
        RESOURCE_LOCK integration_sucrose_IAM_SF
)

# Tests using tests/ccsd_water
set_tests_properties(
    TomlIntegrationTests.CcsdOccWater
    TomlIntegrationTests.CcsdOrcaNat
    TomlIntegrationTests.CcsdTOccWater
    TomlIntegrationTests.CcsdTOrcaAutoci
    TomlIntegrationTests.Mp2OccWater
    TomlIntegrationTests.Mp2OrcaNat
    TomlIntegrationTests.Mp4OccWater
    PROPERTIES
        RESOURCE_LOCK integration_ccsd_water
)

# Tests using tests/ci_xcw_h2
set_tests_properties(
    TomlIntegrationTests.ci_xcw_h2
    TomlIntegrationTests.ci_xcw_h2_excited
    PROPERTIES
        RESOURCE_LOCK integration_ci_xcw_h2
)

# Tests using tests/TFVC
set_tests_properties(
    TomlIntegrationTests.TFVC
    TomlIntegrationTests.TFVCEcp
    TomlIntegrationTests.EcpAutoCore
    PROPERTIES
        RESOURCE_LOCK integration_TFVC
)

# Tests using tests/ECP_HgI2
set_tests_properties(
    TomlIntegrationTests.HgI2Ecp
    TomlIntegrationTests.HgI2EcpAuto
    TomlIntegrationTests.HgI2EcpMtc
    TomlIntegrationTests.HgI2EcpMtcAuto
    PROPERTIES
        RESOURCE_LOCK integration_ECP_HgI2
)

# Tests using tests/RGBI_groups (RGBI_NH3Li/RGBI_NH3Li_ANO read nh3li.gbw from there too)
set_tests_properties(
    TomlIntegrationTests.RGBI_Groups_NH3BH3_sym
    TomlIntegrationTests.RGBI_Groups_NH3BH3_sym_ANO
    TomlIntegrationTests.RGBI_NH3Li
    TomlIntegrationTests.RGBI_NH3Li_ANO
    TomlIntegrationTests.ELI_NH3Li
    TomlIntegrationTests.ELI_NH3Li_RI
    TomlIntegrationTests.RGBI_NH3Li_direct
    TomlIntegrationTests.QTAIM_NH3Li
    TomlIntegrationTests.NRT_TeF6
    PROPERTIES
        RESOURCE_LOCK integration_RGBI_groups
)

# Tests using tests/ELI_heavy
set_tests_properties(
    TomlIntegrationTests.ELI_HgH2_ECP
    TomlIntegrationTests.ELI_UH6
    PROPERTIES
        RESOURCE_LOCK integration_ELI_heavy
)
# Tests using tests/rubredoxin_cmtc: both write NoSpherA2.log there
set_tests_properties(
    TomlIntegrationTests.RubredoxinCmtc
    TomlIntegrationTests.RubredoxinCmtcTshb
    PROPERTIES
        RESOURCE_LOCK integration_rubredoxin_cmtc
)

# Tests using tests/Hybrid: both write NoSpherA2.log there
set_tests_properties(
    TomlIntegrationTests.HybridMode
    TomlIntegrationTests.SaltedDisorderTshb
    TomlIntegrationTests.HybridOrbitallessTshb
    PROPERTIES
        RESOURCE_LOCK integration_hybrid
)

# Tests using tests/SALTED
set_tests_properties(
    TomlIntegrationTests.SALTED
    TomlIntegrationTests.SaltedNoChargeCorrection
    TomlIntegrationTests.SaltedFillTshb
    TomlIntegrationTests.SALTED_write_coefs
    TomlIntegrationTests.SALTED_coef_file
    TomlIntegrationTests.SaltedDistance
    SALTEDTests.ReadingSALTEDBinaryFile
    SaltedFchkPredictorTests.PredictWaterMonomer
    SaltedFchkPredictorTests.FoldedModelPredictsTheSame
    BesselTests.AnalyticFourier
    PROPERTIES
        RESOURCE_LOCK integration_SALTED
)

# Tests using tests/P1_test (all of them write to the same tests/P1_test/NoSpherA2.log,
# NoSpherA2's log filename is not currently configurable via CLI -- without this lock,
# CTEST_PARALLEL_LEVEL > 1 races these against each other and corrupts the shared log
# with interleaved output from concurrent runs, on every platform)
set_tests_properties(
    TomlIntegrationTests.P1_test_XCW
    TomlIntegrationTests.P1_test_XCW_full
    TomlIntegrationTests.P1_test_XCW_h2
    TomlIntegrationTests.P1_test_XCW_h2_full
    TomlIntegrationTests.P1_F2_test_XCW
    TomlIntegrationTests.P1_F2_test_XCW_h2
    TomlIntegrationTests.P1_F2_test_XCW_full
    TomlIntegrationTests.P1_F2_test_XCW_h2_full
    TomlIntegrationTests.P1_test_XCW_incremental
    TomlIntegrationTests.P1_test_XCW_twin
    TomlIntegrationTests.P1_test_XCW_gpu
    PROPERTIES
        RESOURCE_LOCK integration_P1_test
)
# P1_test_XCW saves the P1 molecule's stored two-electron integrals as tests/P1_test/p1_eri.bin; the other subset
# goldens read them
set_tests_properties(TomlIntegrationTests.P1_test_XCW PROPERTIES FIXTURES_SETUP xcw_p1_golden_eri)
set_tests_properties(
    TomlIntegrationTests.P1_test_XCW_h2
    TomlIntegrationTests.P1_F2_test_XCW
    TomlIntegrationTests.P1_F2_test_XCW_h2
    TomlIntegrationTests.P1_test_XCW_incremental
    TomlIntegrationTests.P1_test_XCW_twin
    TomlIntegrationTests.P1_test_XCW_gpu
    PROPERTIES
        FIXTURES_REQUIRED xcw_p1_golden_eri
)

# Tests using tests/epoxide_gbw: all of them write NoSpherA2.log there, the SF_* ones
# the same experimental.tsc, the cube_* ones the same epoxide_rho.cube; the label converter
# tests read the fixture.tsc that tscb_to_tsc rewrites
set_tests_properties(
    TomlIntegrationTests.RiFit
    TomlIntegrationTests.RiFitMultipoles
    TomlIntegrationTests.cube_rho
    TomlIntegrationTests.cube_esp
    TomlIntegrationTests.cube_elf
    TomlIntegrationTests.cube_hirsh
    TomlIntegrationTests.cube_MO
    TomlIntegrationTests.esp_isosurface
    TomlIntegrationTests.density_difference
    TomlIntegrationTests.dipole_moments
    TomlIntegrationTests.laplacian_bonds
    TomlIntegrationTests.laplacian_bond_paths
    TomlIntegrationTests.tscb_to_tsc
    TomlIntegrationTests.merge_tscs
    TomlIntegrationTests.merge_tscs_nocheck
    TomlIntegrationTests.SF_becke
    TomlIntegrationTests.SF_mbis
    TomlIntegrationTests.SF_embis
    TomlIntegrationTests.ELI_contributions_epoxide
    TomlIntegrationTests.IBO_cube_epoxide
    TomlIntegrationTests.NBO_cube_epoxide
    TscLabelConverterTests.FixtureIdsMapOntoEpoxideLabels
    TscLabelConverterTests.ErrorsAreReportedNotThrown
    PROPERTIES
        RESOURCE_LOCK integration_epoxide_gbw
)

# The same tests on the ORCA 7 files in tests/epoxide_gbw_orca7, with their own shared NoSpherA2.log and cubes
set_tests_properties(
    TomlIntegrationTests.RiFit_orca7
    TomlIntegrationTests.RiFitMultipoles_orca7
    TomlIntegrationTests.ELI_contributions_epoxide_orca7
    TomlIntegrationTests.cube_rho_orca7
    TomlIntegrationTests.cube_esp_orca7
    TomlIntegrationTests.cube_elf_orca7
    TomlIntegrationTests.cube_hirsh_orca7
    TomlIntegrationTests.cube_MO_orca7
    TomlIntegrationTests.esp_isosurface_orca7
    TomlIntegrationTests.dipole_moments_orca7
    TomlIntegrationTests.laplacian_bonds_orca7
    TomlIntegrationTests.laplacian_bond_paths_orca7
    TomlIntegrationTests.convert_to_47_orca7
    TomlIntegrationTests.SF_becke_orca7
    TomlIntegrationTests.SF_mbis_orca7
    TomlIntegrationTests.SF_embis_orca7
    PROPERTIES
        RESOURCE_LOCK integration_epoxide_gbw_orca7
)

# Tests that call run_app in the ctest working directory tests/src: all of them write
# tests/src/NoSpherA2.log
set_tests_properties(
    GeometryAidTests.RunAppWritesDescriptorNpyTheWayOlex2CallsIt
    GeometryAidTests.ClassifierWritesOneProbabilityRowPerAtomThroughBothFlags
    CrystalEnergyTests.RunAppWritesThePairTableWithInvertedCoefficients
    PROPERTIES
        RESOURCE_LOCK tests_src_cwd
)

# XcwScfTests.SharedEriBuild writes the P1 molecule's stored two-electron integrals into NOS_TEST_SHARED_DIR;
# these runs test the SCF, not the integrals, and read them instead of each building the same
set_tests_properties(
    XcwScfTests.SharedEriBuild
    PROPERTIES
        FIXTURES_SETUP xcw_p1_eri
)
set_tests_properties(
    XcwScfTests.LambdaZeroIsTheHartreeFockEnergy
    XcwScfTests.LambdaPointZeroOneRaisesTheEnergy
    XcwScfTests.OrbitalJsonOverridesMatchTheLibraryBasis
    XcwScfTests.SmallBasisGuessStartsFromConvergedDensity
    XcwScfTests.UnrestrictedClosedShellAgainstF2MatchesRestricted
    XcwScfTests.FastConvWeightedRunsWithoutDampingOrShift
    XcwScfTests.FiveIterationsAreDeterministicAndPhysical
    XcwScfTests.MaxIterOneStopsScanWithoutTscb
    XcwScfTests.ISigmaCutoffShrinksFitSetAndReportsAllReflections
    XcwScfTests.SlowConvDampsFromTheFirstStep
    XcwScfTests.ScaleIsStationaryForTheCriterion
    XcwScfTests.SecondOrderStepsReachTheGoldenEnergy
    XcwScfTests.HessianVectorProductMatchesFiniteDifference
    XcwHaltingReportTests.HaltingReportsAcrossTheExtendedLambdaScan
    XcwHaltingReportTests.TooFewStrongReflectionsSkipTheHalting
    PROPERTIES
        FIXTURES_REQUIRED xcw_p1_eri
)

# Tests using tests/NiCO4_gbw: all three write NoSpherA2.log there
set_tests_properties(
    TomlIntegrationTests.NRT_NiCO4
    TomlIntegrationTests.QTAIM_NiCO4
    TomlIntegrationTests.ELI_NiCO4
    PROPERTIES
        RESOURCE_LOCK integration_NiCO4_gbw
)

# Tests using tests/ECP_SF: both write NoSpherA2.log there
set_tests_properties(
    TomlIntegrationTests.MalbacSfEcp
    TomlIntegrationTests.NPA_Au2Br2
    PROPERTIES
        RESOURCE_LOCK integration_ECP_SF
)

# Tests using tests/eqc_water_fg: both write NoSpherA2.log there
set_tests_properties(
    TomlIntegrationTests.EqcWaterFAndGShells
    TomlIntegrationTests.PDA_water
    PROPERTIES
        RESOURCE_LOCK integration_eqc_water_fg
)
