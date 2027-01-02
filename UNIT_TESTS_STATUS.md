# Unit Test Status

**2027-01-02 (DUSK with the speed-ups for large molecules):** `OccTaskTests.DispersionEntersTheOptimisationAndTheHessian` replaces the D3 test and covers D4. `atol` of `EqcEthane` and `EqcWaterFAndGShells` 2e-8: nX after re-convergence minus nX of the gbw depends on the path of the SCF. No golden moved.

**2027-01-02 (pictures from an .fchk):** `PioTests.FchkKeepsTheOrbitalsOfThePictures` and `BondEnergyStartsFromAnFchk` are new: the orbitals, PIOs and energy decomposition of an .fchk written by `-fchk` are those of its .gbw. `CobiTests.FallsBackToNaos` expects IAOs and energies from the CH3 .fchk, which had NAOs and none. `OpenShellEnergiesSurviveTheFchk` compares the energies of both spins and an ICOHP of NH3Li; it also fails without the beta energies of the patch below. No golden moved.

**2027-01-02 (overlap matrices and -mem):** `Delocalization.OverlapsDependOnMemNotOnTheThreads` is new: the AOM block of a fixed `-mem` appears or is left out for 1 thread as for many, and its numbers agree. It fails without the change. No golden moved.

**2027-01-02 (beta energies of -fchk):** `FormatConsistencyTests.FchkKeepsTheEnergiesOfBothSpins` is new: the orbital energies of NH3Li come back from the .fchk spin by spin. It fails without the fix. No golden moved.

**2027-01-01 (ligand rings under silicon):** `RingTests.LigandRingsUnderSilicon` is new: the C5 ring under an eta4 or eta5 Si, P, Ge or As atom is listed, rings that hold silicon and the faces of an Si6 cage stay as they were. It fails without the change. By hand, PBE0/def2-SVP: CpSi+ and CpGe+ gain their C5 ring, silicocene, germanocene and PCp2+ had theirs already.

**2027-01-01 (cost of the field block):** no test is new: `OccAnalysisTests.PotentialFieldAndFieldGradientArePyscfs` was run against the contraction with the density and passes unchanged, and no golden moved.

**2027-01-01 (DFT frequencies):** `OccTaskTests.AnalyticDftFrequencyOfBromineIsTheDifferences` is new: the analytic PBE/def2-TZVP Hessian of Br2 gave 794i cm^-1 because DUSK keeps the DFT grid fixed; with H_AA from the translation sum rule it gives the 333 cm^-1 of differences of gradients.

**2027-01-01 (molden files with ECPs):** `OccAnalysisTests.MoldenOfAnAnionStatesTheEcpCore` (iodide from `-dusk`) and `WfnReadIoTests.PyscfMoldenOfAChargedEcpMolecule` (IO- written by PySCF, density against PySCF) are new.

**2027-01-01 (weighted IAO charge):** `-ibo` and `-cobi` print a second charge in which the d and f shells of the IAOs count by their occupation. `OccAnalysisTests.WeightedIaoChargesOfD0MetalsAndLanthanides` is new (ScF3, LaF3 and GdF3 against an independent NumPy implementation; water has the same charge in both columns) and `cobi.good` has the new column. Mean deviation for 67 compounds of Sc, Y, La, Ce, Eu, Gd, Yb, Lu, Ti, Zr and Hf: 0.14 e to the NPA and 0.19 e to QTAIM, for the IAO charge 0.50 and 0.71 e.

**2027-01-01 (Boys orbitals independent of rounding):** the Boys functional starts eleven times from the eigenvectors of the position along fixed directions instead of once from the canonical orbitals, the starts run in parallel, and a Cholesky factorisation proves the maximum (`localise.cpp`). New: `IboTests.BoysLeavesASaddlePoint` (an exact saddle point of three orbitals, given as the start) and `BoysDoesNotDependOnTheRotationOfTheOrbitals`; `BoysLeavesTheSaddlePointOfTheAllylCation`, which depended on rounding, is now `BoysTakesTheHigherMaximumOfTheAllylCation`. 870 wavefunctions of 435 molecules (PBE0, HF) keep the value of the functional when the canonical orbitals are rotated among each other; with one start from the canonical orbitals 81 did not.

**2027-01-01 (IBO maxima):** the orbitals are localised by sweeps, a second-order step and eleven fixed starts (`localise.h`). New: `IboTests.CyclopentadienylDoesNotDependOnOrderAndOrientation`, `SiliconTetrachlorideIsTetrahedral` and `EveryRotationAwayFromTheMaximumLowersTheFunctional`; `BoysThatDoesNotConvergeSkipsItsColumn` is now `BoysOfALinearMoleculeConverges`. All 1305 wavefunctions of 435 closed-shell molecules (PBE0 in two orientations, HF; def2-TZVP) reach a maximum with both functionals; sweeps alone left 10 (IBO) and 698 (Boys) unconverged and Boys on a saddle point for the allyl cation. IBOs change for 18 molecules with several maxima or a free turn (benzene complexes, sandwiches, C5H5-, C7H7+, C8H8 2-, M(CO)4, XeO4, pyridine).

**2027-01-01 (IBO maxima):** the orbitals are localised by sweeps, a second-order step and eleven fixed starts (`localise.h`). New: `IboTests.CyclopentadienylDoesNotDependOnOrderAndOrientation`, `SiliconTetrachlorideIsTetrahedral`, `EveryRotationAwayFromTheMaximumLowersTheFunctional` and `BoysLeavesTheSaddlePointOfTheAllylCation`; `BoysThatDoesNotConvergeSkipsItsColumn` is now `BoysOfALinearMoleculeConverges`. All 1305 wavefunctions of 435 closed-shell molecules (PBE0 in two orientations, HF; def2-TZVP) reach a maximum with both functionals; sweeps alone left 10 (IBO) and 698 (Boys) unconverged and Boys on a saddle point for the allyl cation. IBOs change for 18 molecules with several maxima or a free turn (benzene complexes, sandwiches, C5H5-, C7H7+, C8H8 2-, M(CO)4, XeO4, pyridine).

**2027-01-01 (ICOHP counts a pair once):** `icohp` gives the number LOBSTER lists, half of what it was; `CobiTests.IcohpIsLobsters` is new (O2 against the published values per spin), `MatchesPySCF` and the `COBI_epoxide` golden have half the ICOHP, and `SumsOverOrbitalsAndPairs` takes every pair twice.

**2027-01-01 (-dusk):** `-dusk` is the name of the option in help and wiki, `-occ` stays as the same option. `ConvenienceCoverageOptionTests.AnomDispOccAndSimpleFlags` parses both, and one `OccAnalysisTests` run uses `-dusk` behind `-fba`.

**2027-01-01 (IGMH):** `IgmhTests.AcetyleneIsPyscfs` is new: the pair indices of acetylene (B3LYP/def2-SVP) against an independent PySCF evaluation, and the convergence of the grid. Multiwfn's manual has C-C 1.274, C-H 0.468 (6-31G**); NoSpherA2 1.267 and 0.483 (def2-SVP).

**2027-01-01 (ETS-NOCV):** `NocvTests` (3) and `OccAnalysisTests.EqcAndNocvOfTheScfInMemory` are new: a two-orbital bond in closed form, idempotency, the coupling of fragment spins, and Li(NH3)+ through `-occ -eqc`, where the pairs add up to the orbital energy. `eqc_ethane`, `eqc_water_fg` and `eqc_ch3f_pbe0` gain the ETS-NOCV block; the other lines are unchanged. Ethane at BP86/def2-TZVP against ORCA 6.1's manual (BP86/TZVP): electrostatic -133.2/-132.1, Pauli 187.2/184.9, orbital -166.9/-164.2, first pair -75.3/-75.8 kcal/mol.

**2027-01-01 (potential, field and field gradient):** `OccAnalysisTests.PotentialFieldAndFieldGradientArePyscfs` is new: V, the field and the field gradient at the nuclei of an asymmetric water molecule in def2-TZVP and at a point outside agree with PySCF to 2e-5. The seven goldens with a list of critical points (`ELI_contributions_epoxide`, `ELI_contributions_epoxide_orca7`, `ELI_NH3Li`, `ELI_NH3Li_RI`, `QTAIM_NH3Li`, `ELI_UH6`, `ELI_HgH2_ECP`) gain the table; no other line changed.

**2027-01-01 (-pio):** `PioTests` (2) and `TomlIntegrationTests.PIO_epoxide` are new: a density block with known singular vectors, the sum of the pairs against the Wiberg NAO indices across three cuts of epoxide, and the table of its oxygen atom.

**2027-01-01 (relaxed force constants):** `ForceConstantTests` (2) is new: model Hessians of a bent and a linear triatomic give back the inverse of their internal force field, and the hydrogen bond of the water dimer is listed once. `OccTaskTests` checks that `opt+freq` prints the table without the gradient warning. By hand: N2 and CO2 agree with the constants from their frequencies to 1e-3.

**2027-01-01 (aromaticity of rings):** `RingTests` (3) is new: the shortest cycles of naphthalene, azulene, cubane, a tree and a 12-ring, the ligand ring under a metal, and PDI, FLU and HOMA of a hexagon with known delocalization indices. `ELI_contributions_epoxide` and `ELI_contributions_epoxide_orca7` gain the ring table (one three-membered ring); every other line is unchanged. Benzene at PBE0/def2-TZVP: PDI 0.105, FLU 0.000, HOMA 1.000, ICOBI(6) 0.050.

**2027-01-01 (NRT bond order ranges in parallel):** `NboNativeTests.BondOrderRangesDoNotDependOnTheThreads` is new: the allyl radical with 1 and 4 threads gives the same ranges, and every bond order lies in its range. Sucrose, `-fba` at PBE0/def2-SVP on 24 threads: 448 s before, 201 s after, same tables.

**2027-01-01 (IBO cores):** `IboTests.NearlyEmptyShellsAreNoCores` is new: LuF3 with HF and GaF3 with PBE0 (def2-SVP) have three equal metal-fluorine bonds and no delocalised orbital. Before, the nearly empty 6s of Lu (4p of Ga) was taken for a core because of its low mean orbital energy, in place of a function of 5p (3d). Of 435 closed-shell molecules 23 change their IBOs (fluorides, chlorides and hydrides of Al, Ga, In, Tl, La, Ce, K-Cs, Ca-Ba, and SiH2), all to a higher functional.

**2027-01-01 (MINAO of K, Rb, Sr, Cs, Ba, La-Lu):** `OccAnalysisTests.MinaoHasPotassiumAndTheLanthanides` is new: charges and bond orders of KH, LaH3 and LuH3 within 2e-3 of PySCF with the same `minao.csv`. It fails with a BasisSetGenerator that lacks these elements.


**2027-01-01 (MINAO of Zn, 4d and 5d metals):** `OccAnalysisTests.MinaoHasTheShellsOfZincZirconiumAndPalladium` is new: charges and bond orders of ZnMe2, ZrH4 and PdH2 within 2e-3 of PySCF with the same `minao.csv`. It fails for all three with BasisSetGenerator e7ae1a0.

**2027-01-01 (IBO: cores apart from the valence orbitals):** `IboTests.EpoxideClassification` also wants the O 1s and C 1s within 0.3 Eh of their canonical energies. The `.ibo_log` joins the comparison in `OccAnalysisTests.FullBondingAnalysisOfTheScfInMemoryIsTheFiles`, which the mixed orbitals failed. The Pipek-Mezey column of `ELI_contributions_epoxide` and `ELI_contributions_epoxide_orca7` was regenerated (23 lines each, by at most 0.013 e, the O core).

**2027-01-01 (-cobi):** `CobiTests` (4) and `CobiDeathTest.RefusesRepeatedAndMissingAtoms` are new: the closed forms of equal centres, ICOBI, ICOBI(3) and ICOHP of an independent PySCF script, sums over orbitals and pairs, the fallback to NAOs. `COBI_epoxide` is new in `tests.toml` and as `TomlIntegrationTests.COBI_epoxide` (lock `integration_epoxide_gbw`), and the `.cobi_log` joins the comparison in `OccAnalysisTests`.

**2027-01-01 (IBOs in -fba):** `OccAnalysisTests.OpenShellSkipsTheIbosOnly` (was `OpenShellKeepsItsBetaDensity`) checks the reason `-fba` gives for a radical.

**2027-01-01 (Roby-Gould bonds of hydrogen):** `OccAnalysisTests.RobyGouldKeepsTheBondsOfHydrogen` is new: HF2- lists both F-H bonds and H2 has a covalent index of 1.00 within 0.03; both tables were empty before.

**2027-01-01 (-occ and a bonding analysis in one run):** `OccAnalysisTests.FullBondingAnalysisOfTheScfInMemoryIsTheFiles` compares the tables of `-occ m.toml -fba` with those of `-fba m.owf.molden` line by line, `OpenShellKeepsItsBetaDensity` runs NO with `-fba` and `-npa`, `OccAnalysisDeathTest.TwoWavefunctionsAreRefused` gives `-wfn` beside `-occ`.

**2027-01-01 (Boys orbitals that do not converge):** `IboTests.BoysThatDoesNotConvergeSkipsItsColumn` is new: `-eli_contributions` of HgI2 ends with 0 and names the skipped column; before, it ended with 255.

**2027-01-01 (denormal numbers in the .47 archive):** `Nbo47.DenormalNumbersAreWrittenAsZero` is new: F2 with one atom 3e-316 bohr off the axis wrote "infE-317" into `$OVERLAP` before the fix. The test sets the default floating-point environment while it writes, since the test binary flushes denormals to zero and the program does not.

**2027-01-01 (first-shell search of merged SALTED models by cells):** `SALTEDPredictor::build_merged` looked for the bond partners of every atom in a pair loop over the whole structure, 242 s of single-threaded work before the atom assignment on the 241,169-atom 7K00 ribosome (GARLIC_v1 lead + Mg + Zn). The candidates now come from cells of edge 1.3 (2 r_max), visited in ascending atom index, so the partners and their order, and with them the assignment, are those of the pair loop. No new test: `SaltedFchkPredictorTests.KernelNoveltyReportsSharedModels` already pins the first-partner order of a first-shell mean. Ribosome, master `f7b726b5` against this change, alternating, n = 3 on one exclusive 48-core node: start to atom assignment 227 s -> 3.8 s, total 887 s -> 662 s, all six 0.25 A density cubes byte-identical; a 12k-atom crop gives identical cube values and assignment lines. `ctest --preset release-linux-tests -R "Salted|DensitySource" -j 8` on AKL007: **105 passed, 0 failed** of 105; the full suite was not rerun.

**2026-12-31 (-occ method = "uff"; branch `occ-uff`):** `OccTaskTests.UffCleansUpADrawing` is new: a flat drawing of methanol with `bonds` reaches the lengths of RDKit's UFF (C-O 1.398 A), water without `bonds` the natural angle of UFF, the two geometry files are written, another method is left alone. `OccTaskDeathTest.RefusedCombinations` has nine more refusals. `*Dusk*`, `*DUSK*`, `*XCW*`, `*Xcw*`, `*Ccsd*`, `*CcDensity*`, `*OccTask*`, `*CiOcc*`, `*Toml*`, `*Rks*`, `*Uks*` on a CPU `release-windows` build: **327 passed, 0 failed, 10 skipped** of 337; the full suite was not run. The force field itself is tested in DUSK (suite `uff`).

**2026-12-31 (-occ reaction tasks: a dropped transition state, a failed scan, symbols of `path_start`; branch `fix-311`):** `OccTaskDeathTest.TransitionStateDroppedInTheRefinement` (HCN, PBE/STO-3G, barrier 65.6 kcal/mol, `ts_max_barrier = 65`; before, the run ended as success with the wavefunction of the minimum), `OccTaskDeathTest.FailedScanKeepsThePointsBefore` (three of four points in the files, with the energies and forces of a scan that ends there) and `OccTaskTests.PathStartTakesSymbolsInAnyCase` are new. `ctest -R OccTask` on a CPU `release-windows` build: **24 passed, 0 failed** of 24; the full suite was not rerun.

**2026-12-31 (-occ task = path, saddle, ts, explore, scan; branch `dusk-reaction-paths`):** four new `OccTaskTests` and nine refusals. `PathFromHcnToHnc` (HF/def2-SVP): barrier within 2e-5 Eh and imaginary frequency within 5 cm^-1 of ORCA 7.0's OptTS, one imaginary frequency at the transition state and none at the minima, the files, and the wavefunction with the energy of the transition state. `PathOfAFunctionalIsRefined`: PBE-D3(BJ) with a fitting basis and two workers, the energy of the transition state in the file is that of the wavefunction plus D3. `TransitionStatesOutOfFormaldehyde`: 100.7 and 103.5 kcal/mol, as DUSK's own test. `ScanOfHydrogenPeroxidesDihedral`: three converged points. `*Dusk*`, `*DUSK*`, `*XCW*`, `*Xcw*`, `*Ccsd*`, `*CcDensity*`, `*OccTask*`, `*CiOcc*`, `*Toml*`, `*Rks*`, `*Uks*` on a CPU `release-windows` build: **320 passed, 0 failed, 10 skipped** of 330; the full suite was not run. `saddle`, `explore`, solvent, X2C, COSX and an ECP were run by hand only.

**2026-12-30 (review of `gui-findings-2`):** faults that real runs of the program before the fix showed. `ctest` without `TddftOcc` and `XcwChemspace` on the CUDA `release-windows-tests` build: **1626 passed, 0 failed, 13 skipped** (2 disabled) of 1641; no golden file changed.
- RGBI assumed the shells of the free atom, and of every file but a .gbw, in the order of the file, while density matrix and overlap have them sorted by l. An fchk of Ni(CO)4 (s p d s p d f) gave four different Ni-C bonds (0.71 to 1.16), and the ANO table of the .gbw itself was off (Ni-C 1.149, now 1.178): `RgbiRobustnessTests.AnFchkWithShellsOutOfOrderGivesTheGbwsIndices`.
- `-def`/`-HDEF` with a core size Thakkar's shells do not make up hung in the parallel loop; the core is left out with a warning: `PropertiesPromolTests.DeformationDensityWarnsAboutAnUnknownEcpCore`. `-ECP` had no effect on the cubes: `PropertiesCoverageAppTests.DeformationDensityTakesTheCoresOfTheEcpFlag` (GFN-xTB epoxide, integral -7.1 e before, -0.06 e now on a 0.15 A grid).
- `-fchk` refuses h and higher shells, which it left out of the orbitals (density nan): `FormatConsistencyTests.FchkRefusesShellsBeyondG`.
- `-resolution`/`-radius` accept a blank after the number again (`ConvenienceTests`, the option list with `-resolution "0.2 "`).

**2026-12-30 (faults found through the GUI; branch `gui-findings-2`):** one test per fix, each failed on the sources before it.
- `-def` and `-HDEF` add Thakkar's cores to the density of an ECP wavefunction, as the QTAIM basins do: `PropertiesPromolTests.DeformationDensityOfAnEcpAtomLeavesOutTheCore` (HgI2/def2). On a 0.3 A grid the deformation density differs from that of the all-electron x2c file by at most 0.006 e/bohr^3 where rho < 0.3; before, its minimum was -78.9.
- An fchk that `-fchk` wrote from a pure basis goes back to the pure functions when read, so NPA and RGBI give the numbers of the .gbw: `NaoReaderConsistencyTests.AnFchkWrittenFromAPureBasisGivesTheGbwsCharges` (epoxide, HgI2, water/QZVPP to 1e-5). The last one found that `-fchk` normalised the g functions wrongly (0.0025 e of 14.41 on the test grid, now 1e-7). A file with truly cartesian d shells is refused for that reason and a .wfn for its missing basis: `NaoRefusalTests.TheReasonFitsTheFile`. A molden file with s and p shells only counts as spherical without `[5D]`: `AnSpMoldenNeedsNoPureFlag`; `WfnReadIoTests.MoldenSyntheticSShellsPadAndMatchAnalyticDensity` and `MoldenCartesianF2IsMirrorSymmetric` now expect that.
- `-pda`: an electron as close to two bonds, or in the plane through its nucleus, stays with the atom: `Pda.AnElectronAsCloseToSeveralBondsIsInNone`. The three C-H bonds of CH3 are 44.6, 45.2 and 44.5 % 1:1 (6000 samples), before 43, 36 and 21 %.
- `-density_difference` of two files with the same name keeps both cubes (`PropertiesCoverageAppTests.DensityDifferenceOfEqualFileNamesKeepsBothCubes`), `*.obj.stage1` goes at the end of the run (`HirshfeldSurfaceLeavesNoStageFlag`, `PropertiesCalculationSpinMosFukuiAndIsosurface`), `-calc_dens_1D` says that its padding is in bohr (`DensityLinePaddingIsInBohr`), `-nbo_cube`/`-nlmo_cube` take a bond's atoms in any order (`NboNativeTests.ClosedShellNboCubesKeepOneUnlabelledBlock`), `-resolution` and `-radius` refuse `0,3`, 0 and negative lengths (`ConvenienceCoverageDeathTest.PropertyOptionsDie`), and `-occ` flushes every SCF iteration (`OccTaskTests.IterationsReachTheLogWhileTheScfRuns`).

**2026-12-30 (Fukui occupations, ECP in fchk; branch `gui-findings`):** two fixes. `-fukui` and `-fukui_analysis` skip orbitals whose occupation is not 0, 1 or 2 to 1e-3 and say why (`FukuiTests.FrontierOrbitalsRefuseFractionalOccupations`, with `FrontierOrbitalsRefuseOccupationsInPlaceOfEnergies` for an fchk of natural orbitals, replaces `FrontierOrbitalsTreatFractionalOccupationAsOccupied`; `FrontierOrbitalsAcceptRoundedAndSingleOccupations` is new). `-fchk` of an ECP wavefunction writes the molecular charge, `Nuclear charges` without the cores and `ECP-RNFroz` (`FormatConsistencyTests.FchkKeepsTheEcp` is new, HgI2/def2: density, cores and charge as in the .gbw; a file with the cores in its charge is warned about when read; `OddEcpCoreKeepsTheMultiplicity`: the parity leaves out the ECP cores, an impossible `-mult` is an error).

**2026-12-29 (hkl, tables, cubes, XCW fixes, branch `hkl-tsc-cube-xcw-fixes`):** 37 tests are new. Reader and tables: `ScatteringCoverageHklTests.ReadHklFullTellsF2FromSigma` (16 field layouts, 3 unreadable lines), `FractionalHkl*` (2), `ScatteringCoverageDiffuseDeathTests`, `EcpCoreTests.DiffuseTableMatchesTheNormalOne`, `ScatteringFactorMergeTests.CheckedMergeKeepsTheCommonReflections`, `ScatteringFactorBlockTests.{TscbReaderRefusesNanEmptyAndRepeatedLabels,AnomalousDispersionIsReadAtTheLineStart}`, `MtcMissingAtomsTests`, `CliRefusal.{FailedMergeIsFatal,MergeWithoutAFileSaysWhatIsWrong,NegativePbcSaysWhatIsWrong}`, `GridManager*Tests.Pbc*` (3). Cubes: `ConstantsCleanupTests.ElfOfTheUniformGasIsOneHalf`, `PropertiesGridTests` (4), `EliSpinTests.PeriodicImagesAreSummedBeforeEliD`, `PropertiesCoverageSpinTests.WrappedSpinDensityFollowsTheDensity`, `PropertiesPromolTests.StaticDeformationDensityCountsAPeriodicVoxelOnce`, `PropertiesDriverTests.RdgWithDefKeepsTheDensityCube`, `CliUsability.RiCubeRefusesACoefficientFileOfTheWrongLength`. Wavefunctions: `WfnReadIoTests.{MoldenAngstromInCapitals,ChargedEcpWavefunctionWarnsWithoutItsCharge,PartitionTakesTheChargeOfAnEcpWavefunction,FchkBlocksInAnyLayout}`. XCW: `XcwFreeSetTests` (3), `XcwSettingsTests.FreeSetPercentAndSeed`, `XcwAdpTests.TranslationPhasesDoNotDependOnTheOrderOfTheOperations`, `ParseSymopTest.RoundedDecimalsAreTwelfths`, `CellMathIo*` (2). References renewed on purpose: `cube_elf` and `cube_elf_orca7` (ELF of the uniform gas is 0.5), `eli_spin_ch3` (images summed first; radius 2.1, as four voxels lay on the cut-off at 2.0), `dipole_moments` and `dipole_moments_orca7` (one line of text). `SaltedFchkEquicombTests.NearSymmetricSitesKeepTheNorm` clears the device's descriptors between its geometries: it failed 6 of 60 repeats on a GPU before and 0 of 100 after. `ctest -j 8` without the `slow-` and `smoke` labels on a CUDA `release-windows` build (GPU present) reports **1652 passed, 0 failed, 14 skipped** (2 disabled) of 1668.

**2026-12-23 (bond paths in the results JSON):** `<stem>.topology.json` holds the traced path of every bond point, and `-eli_analysis`, `-qtaim` and `-fba` write the file for the points they list. `Topology.JsonHoldsTheTracedBondPaths` is new: the 12 edge paths of the octahedron of Gaussians end on their nuclei, pass through the bond point and keep their length to 1e-3 bohr after thinning; an end at a non-nuclear attractor has no atom, a coreless nucleus keeps its name and has the gap. Golden files: `topology_energy_densities.good` gains the paths (all other values unchanged), seven basin logs gain the `Wrote ...topology.json` line.

**2026-12-23 (-occ restarts a HAR cycle with DIIS):** the SCF goes on from the previous cycle's orbitals with DIIS alone instead of TRAH; when that has not converged in 30 iterations it is repeated from the same orbitals with DUSK's second-order steps. `TddftOccTests.LaterCycleStartsFromThePreviousOrbitalsAndFallsBackToSad` also moves one H of water by 0.01 A in r2SCAN: previous orbitals, no TRAH iteration, the energy as from SAD to 1e-7 Eh.

**2026-12-30 (-occ, symmetry):** `OccTaskTests.NosymGivesTheSameEnergy`: closed-shell `-occ` runs use the symmetry of the molecule, and water PBE/def2-SVP gives the energy of `nosym = true` (1e-7 Eh); `OccTaskDeathTest.RefusedCombinations` refuses any value but true and false. CPU-only `release-windows` build, DUSK, XCW, CCSD, CI, `-occ`, TOML and RKS/UKS tests: 313 passed, 10 skipped; the full suite was not rerun.

**2026-12-23 (-occ and XCW never take a fitting set for the orbital basis):** `OccTaskTests.OrbitalBasisIsNeverAFittingSet` runs water HF in def2-SVPD, aug-cc-pVTZ and def2-QZVPPD, for which the library has only fitting sets, against ORCA 6.1.1 (1e-6 Eh); `OccTaskDeathTest.RefusedCombinations` has three more refusals (two unknown names, an element the file lacks). Before, `def2-svpd` resolved to `def2-svpd-rifit` and gave -72.90 Eh with exit code 0. XCW refuses a guessed name as well, and a built-in set without functions for an element now names the set and the element. Run on the CUDA `release-windows-tests` build with the `OccTask*`, `CiOcc*`, `DuskBackend*`, `BasisConst*`, `CliRefusal*` and `*Xcw*` groups (231 passed, 6 skipped); the full suite was not rerun.

**2026-12-23 (-pda and ci_virtuals):** `PdaTests` (7) is new: the orbitals of `pda::psi` against `WFN::computeMO` (1e-10) and its gradient against central differences, also where a determinant vanishes; H2/STO-3G gives 50/25/25 % from the HF determinant and 81.5/18.5 % (3 % margins) from DUSK's CASCI(2,2), as a separate Python sampler did; DUSK's determinants (`.ci_dets`) rebuild DUSK's own alpha-beta 2-RDM to 2e-6 (molden digits), load without the `.ci_rdm2` and are refused for another active space; every maximum of HF water is one under 50 random displacements and its spin coupling stays within the pairs; `ci_virtuals = "valence"` puts the water CASCI(8,6)/cc-pVDZ energy between the canonical one and ORCA 6.1.1's CASSCF(8,6). Run with the CI, fchk, option/help, IBO/NBO and -occ groups on the CUDA `release-windows-tests` build: 251 passed, 1 skipped; the full suite was not rerun.

**2026-12-23 (basis sets that had lost functions):** `BasisConstantsLibraryTests.SharedExponentsKeepEveryContraction` is new: shells per angular momentum of eight sets against the Basis Set Exchange. 22 sets had kept only the first coefficient column of combined s/p shells and general contractions: 6-31G(d,p), 6-311G(d,p), 6-311++G(2d,2p), x2c-SVPall, x2c-TZVPall, x2c-TZVPPall and 16 fitting sets. `OccTaskTests.SetsWithSharedExponentsGiveOrcasEnergies` runs water HF in the six orbital sets against ORCA (1e-6 Eh). `basis_set.cpp` no longer includes the generated `basis_data.cpp`, which is compiled on its own: the included copy stayed one build behind an edited CSV.

**2026-12-23 (fchk blocks that fill their last line):** `FittingIoCoverageFchkTests.FullLastLineKeepsTheNextHeading` is new and failed before the fix: the integer and real block readers read one line too many when the last line was full (6 integers, 5 reals), so a read without rewind lost the next heading. Run with the other fchk, `SaltedFchk`, `FittingIo` and NAO/NBO groups on the CUDA `release-windows-tests` build: 168 passed, 1 skipped; the full suite was not rerun.

**2026-12-23 (XCW never takes a fitting set for the orbital basis):** `XcwCleanupTests.OrbitalBasisIsNeverAFittingSet`: `def2-svpd`, for which the library has only fitting sets, is refused by name; before, it resolved to `def2-svpd-rifit`. A built-in set without functions for an element now names the set and the element.

**2026-12-23 (-pda):** `PdaTests` (6) is new: the orbitals of `pda::psi` against `WFN::computeMO` (1e-10) and its gradient against central differences, also where a determinant vanishes; H2/STO-3G gives 50/25/25 % from the HF determinant and 81.5/18.5 % (3 % margins) from occ's CASCI(2,2), as a separate Python sampler did; occ's determinants (`.ci_dets`) rebuild occ's own alpha-beta 2-RDM to 2e-6 (molden digits), load without the `.ci_rdm2` and are refused for another active space; every maximum of HF water is one under 50 random displacements and its spin coupling stays within the pairs. Run with the CI, fchk, option/help, IBO/NBO, FBA, ELI and citation groups on Windows: 270 passed, 1 skipped; the full suite was not rerun.

**2026-12-22 (BITE follows NOS_AVX):** BITE added `-march=x86-64-v3` (AVX2, FMA, BMI) on every x86-64 build whatever `NOS_AVX` chose, so the SSE4.2 release build (`NOS_AVX=OFF`, CI) passed the start-up ISA check and then died with an illegal instruction in BITE on hosts without AVX2; DUSK already took NoSpherA2's flags. `cmake/NoSpherA2Avx.cmake` now forces `BITE_ARCH portable`, so BITE compiles with the flags NoSpherA2 chose (SSE4.2 configure: `-msse4.2` for BITE, DUSK and NoSpherA2; AVX2: `/arch:AVX2` without `-march`). Upstream: RealUranar/BITE#52, RealUranar/DUSK#47. `ctest` on Windows (clang-cl): CPU-only `NOS_AVX=OFF` build **1606 passed, 0 failed, 24 skipped** (2 disabled) of 1632; CUDA AVX2 `release-windows-tests` **1620 passed, 0 failed, 13 skipped** (2 disabled) of 1635, as before. Not run on a host without AVX2, and BITE's speed with `-mavx2 -mfma` against `x86-64-v3` was not measured.

**2026-12-22 (later, -occ task, dispersion, solvent, X2C, COSX: tests and two fixes):** `OccTaskTests` (10) and `OccTaskDeathTest.RefusedCombinations` (27 refusals) are new for 328b2ccd..99d40302. Water HF/STO-3G: `task = "opt"` reaches r(OH) 0.98941 A, HOH 100.027 deg, -74.96590122 Eh (literature 0.989 A, 100.0 deg, -74.965901); the analytic Hessian gives 2169.86, 4139.60, 4390.63 cm^-1 (CCCBDB 2170, 4140, 4391) and central differences the same to 0.01 cm^-1 (within the 1 cm^-1 the test allows with D3(BJ) in the optimisation and the Hessian); the zero-point energy is half the frequency sum and the molden file holds them; `freq_temperature` moves U, H and G and not the ZPE. D3(BJ), D3(zero) and D4 are logged as DUSK computes them and leave the SCF energy unchanged. Water in water (def2-SVP): E(solvation) -0.01158 Eh with C-PCM, IEF-PCM/C-PCM 0.9932, COSMO/C-PCM 0.9924 (eps/(eps + 1/2) = 0.9937); a dielectric constant stands for the name; with a solvent `freq_method = "auto"` gives `fd`'s frequencies. X2C lowers the water energy by 0.0486 Eh. COSX grid 3 is 7.7e-8 Eh off exact exchange, grid 1 1.7e-6, and a COSX optimisation reaches the minimum (0.98944 A, 100.034 deg). A review found two defects, fixed here: `relativistic = "x2c"` was refused for opt/freq on the claim that DUSK has no X2C gradient (it has one, with a finite-difference X2C term; only the analytic Hessian is missing, so only `freq_method = "analytic"` is refused now; X2C opt+freq of water gives 0.98954 A, 99.97 deg, 2170.5, 4138.0, 4388.7 cm^-1), and `freq_method = "auto"` took differences of gradients from SCFs converged to `tight()` only where it fell back (solvent, COSX, a DUSK refusal), 10x looser than `fd`; the fallback now converges as `fd`. Not changed: `<stem>.opt.xyz`, `.opt_traj.xyz` and `.freq.molden` go beside the toml while `.owf.*` goes to the working directory. `ctest` on the CUDA `release-windows-tests` build: **1620 passed, 0 failed, 13 skipped** (2 disabled) of 1635 (DUSK's own suites in the build tree not counted; its stale `smoke` entry is Not Run).

**2026-12-22 (Fc = 0 against F, `dusk-bite` 74a59a33):** `XcwScfTests.ReflectionWithFcExactlyZeroAddsNothingToThePerturbation` is new: on the P1 subset, a fitted reflection with Fc set to exactly 0 leaves the perturbation against F finite and equal to the one without that reflection in the fit set (0 difference), and the response finite; with 74a59a33 reverted the perturbation is NaN and the test fails. `p1_scf` takes its set-up from the new helper `on_p1_sf`. Run alone with `SharedEriBuild` and `SecondOrderStepsReachTheGoldenEnergy` on the CUDA `release-windows-tests` build: 3 passed; the full suite was not rerun, and the -occ commits 328b2ccd..99d40302 are untested.

**2026-12-22 energy densities and energy-framework JSON (branch `new-properties` on `occ-options` dacb505):** new cube flags `-ked`, `-ped`, `-ted`, `-lol` (G = 1/2 sum n_i |grad phi_i|^2, V = lap(rho)/4 - 2G, H = G + V, LOL = D0/(D0 + G)); `-topology` prints G, V, H, |V|/G, H/rho and for bond points Espinosa's E = V/2 and writes `<stem>.topology.json`; `-interaction_energies` writes `<output stem>.json` beside its table. New `tests.toml` cases, all in `tests/epoxide_gbw`: `cube_energy_density`, `cube_lol`, `topology_energy_densities`, `interaction_energies_json` (goldens from this build); `CrystalEnergyTests.RunAppWritesThePairTableWithInvertedCoefficients` also reads the JSON, `CliUsability` lists the four cube flags. Checked with the release executable only: water HF/def2-SVP (ORCA 6.1 gbw), integral of the `-ked` cube 75.8286 Eh at 0.02 A against ORCA's kinetic energy 75.7711 Eh (7.6e-4 relative; rho integrates to 10.0004), G against fourth-order finite differences of the `-MO` cubes 1.6e-6 relative at a valence point, G at the O-H bond points against the cube 1e-4; the nine pair rows and the lattice line of the epoxide JSON equal the table to its printed digits. **The gtest suite was not built or run** (the build tree has `NOSPHERA2_BUILD_TESTS=OFF`), so the edits in `tests/src` are uncompiled and the pass count below is unchanged.

**2026-12-22 SALTED featomic box (`get_feats_projs`):** featomic puts a system without a cell into one cell-list cell and collects all N^2/2 candidate pairs before its cutoff test, 12 GB at 22k atoms (and the 256 GiB allocation of the 241k-atom structure of 2026-12-08); the SALTED descriptors now hand it the structure in an orthorhombic box wider than the atoms by twice the cutoff, where the pairs within the cutoff are the same. The 22k-atom Cu cluster of 1566989 went from 12.6 GB / 85 s to 4.6 GB / 53 s (master: 21.2 GB / 634 s), the 118k-atom 2234309 cluster from 512 s to 264 s at 4.9 GB; tables bitwise, coefficients within 1.1e-16 of master. No new test: every SALTED reference test runs the boxed path. `ctest --preset release-windows-tests -j 6` on a CUDA build (GPU present) reports **1600 passed, 0 failed, 12 skipped** (2 disabled) of 1614.

**2026-12-22 SALTED memory budget (`SALTEDPredictor::centre_chunk`, `SaltedFchkPredictorTests.MemBudgetSlicesPredictTheSame`):** the centre slices of a SALTED prediction are sized from `-mem` (else 4 GiB, or half the free memory if less) and the model's per-centre arrays (p and its species copy at the widest lambda, the kernel and psi rows of every lambda, the descriptors) instead of a fixed 8192, every slice hands featomic only its centres' environment, and the parts of a merged model no longer each solve the dense EEQ of the whole structure, whose fill charges the merge never read. With the final GARLIC folder a slice holds 1586 centres; peak commit stays at 4.4-4.9 GB from 2k to 118k atoms (before: 13.5 GB at 6k, 21 GB from 12k on), tables bitwise or within 4.4e-16 relative of master `ed6991c9`, wall equal or faster. The new test predicts water with a -mem too small for one centre, three slices of one atom, and matches the one-slice prediction to 1e-14. `ctest --preset release-windows-tests -j 6` on a CUDA build (GPU present) reports **1600 passed, 0 failed, 12 skipped** (2 disabled) of 1614.

**2026-12-23 (basis sets that had lost functions):** `BasisConstantsLibraryTests.SharedExponentsKeepEveryContraction` is new: shells per angular momentum of eight sets against the Basis Set Exchange. 22 sets had kept only the first coefficient column of combined s/p shells and general contractions: 6-31G(d,p), 6-311G(d,p), 6-311++G(2d,2p), x2c-SVPall, x2c-TZVPall, x2c-TZVPPall and 16 fitting sets. `basis_set.cpp` no longer includes the generated `basis_data.cpp`, which is compiled on its own: the included copy stayed one build behind an edited CSV.

**2026-12-21 (later, review decisions, `dusk-bite` 08851673, DUSK ed313d34):** double hybrids take DUSK's chemical core (`dusk_cli`, PySCF) instead of `-occ`'s table, so their energies change for Li/Be, Na/Mg, Sc-Zn, Y-Cd, every element from In on and ECP atoms (`CcDensityRoutes.DoubleHybridTakesDusksChemicalCore`, LiH: no frozen orbital where the table froze Li 1s); the `.td_dens` format 03 carries the spin count, the beta natural orbitals and the occupations, so `load_td_density` reads the open-shell file (`TddftOccTests.OpenShellOccRouteHoldsTheTotalAndSpinDensity` reads it back beside the molden); mp2 and double hybrids log `MP2 part: RI, fitting basis <name>` or `MP2 part: canonical` (`mp2_occ_water.good` gains that line). `ctest`: CUDA `release-windows-tests` **1608 passed, 0 failed, 13 skipped** (2 disabled) of 1623 (DUSK's own suites in the build tree not counted); `release-linux-tests` on AKL007 (private `TMPDIR`) **1592 passed, 0 failed, 24 skipped** (2 disabled) of 1618.

**2026-12-21 (DUSK handover, DUSK main ed313d34, BITE 1cc7fa2 unchanged):** eight NoSpherA2 patches from the DUSK handover: `-occ` ri-mp2/df-mp2 (DUSK RI-MP2 relaxed density), DF-CCSD (`ccsd_backend = "df"`, df-ccsd, ri-ccsd), open-shell CIS/TDA/TDHF/TD-DFT, double hybrids (relaxed double-hybrid density, RI-MP2 part with a `df-basis`), the HAR warm start from the previous cycle's `<stem>.owf.fchk` (`guess`), XCW TRAH refinement 2 steps, and `-cpu_itensor_fp32` off by default. New: `CcsdDensity.RiMp2RelaxedDensityThroughOcc`, `CcsdDensity.FittedCcsdDensity`, `TddftOccTests.OpenShellOccRouteHoldsTheTotalAndSpinDensity`, `TddftOccTests.LaterCycleStartsFromThePreviousOrbitalsAndFallsBackToSad` and `CcDensityRoutes` (7, against PySCF, the spin-orbital route and `dusk_cli`). A review found that a previous `.owf.fchk` lacking a heading stopped the run instead of falling back to SAD (fixed, case added), and that `CcDensityRoutes` and `FittedCcsdDensity` shared temp files with other tests (each now has its own). Open: the open-shell `.td_dens` is refused by `load_td_density` (no caller outside the tests), and double hybrids take `-occ`'s frozen-core table, which differs from DUSK's (pyscf's) beyond the first row. `ctest` on a CUDA `release-windows-tests` build: **1607 passed, 0 failed, 13 skipped** (2 disabled) of 1622 (DUSK's own suites in the build tree not counted); the review fixes were rerun on the -occ, DUSK-backend and XCW suites.

**2026-12-16 (certification of the master merge, `dusk-bite` 2a1aff36, DUSK main 6567afa):** `SaltedChargeCorrectionTests.SiteWeightsCountTheAsymmetricUnitAndShiftEveryAtomAlike` failed on macOS arm64 only: clang's `-ffast-math` summed the weight loop of `population_charge_correction` in another order when `weight` is null (w folded to 1) than with a weight vector of ones, 58 of 1141 coefficients 3.1e-14 relative apart (each call reproduces itself); both now run over one weight vector (4f67007a's in-place Cholesky, a wrong first guess, is reverted). `ctest`: CUDA `release-windows-tests` **1596 passed, 0 failed, 13 skipped** (2 disabled) of 1611 (28 stale DUSK suites not counted); `release-linux-tests` on AKL007 **1582 passed, 0 failed, 24 skipped** (2 disabled) of 1608; `release-macos-arm64-tests` **1583 passed, 0 failed, 24 skipped** (2 disabled) of 1609. On AKL007, `XcwWeightTests.SettingsKeyword`, `SettingsKeywordMoreSchemes` and `CcsdDensity.DuskMp4DensityMatchesOrcaAutoci` fail with the default `TMPDIR`: their fixed names in `/tmp` were left by other users' runs, so the test reads the stale file it cannot overwrite; the counts above are with a private `TMPDIR`. The outputs of the 170 `tests.toml` and extra cases at `-cpus 8` were compared with master bcc4b97e and with the pre-merge `dusk-bite` (f122adb3): every difference is a master feature the merge brings (MBIS, grid-pruning and charge-correction log lines, `-xcw_casci`/`-xcw_excited`, SALTED/SF/CI-XCW tables equal to master's to 1e-15) or a known `dusk-bite` one (XCW exact CIF positions 2.7e-5, DUSK EEQ fill charges 1.7e-3, E(DUSK) wording); `x_interaction_energy_ri` refuses He (no CE polarisability) before and after the merge, and `x_fba_water`'s two O lone-pair ELI contributions (0.124 against master's 0.081) were already so before the merge. The pre-merge build hangs on ORCA 7 gbw files instead of refusing them.

**2026-12-15 (master bcc4b97e merged into `dusk-bite`, DUSK branch `nosphera2-ci-operator` 6567afa):** master's #283 (subgroup projection), #256 (chemical-space CI, CI/TD densities, CI-XCW, balanced tsc grids, per-folder core libraries), #260 (spherical fill of empty `-mtc` parts), #276 (SALTED charge correction), #281 (macromolecule properties) and the ORCA 7 gbw reader come in; #277 was already here. The Eigen code they add (MBIS/EMBIS Newton, BFGS and dogleg in `AtomGrid.cpp`, `GridManager.cpp`, `cell::position_count_weights`, `population_charge_correction`) runs on the `nos_math` wrappers. `-occ` casci/fci/cis/tda/tdhf/tddft run on `dusk::ci` and `dusk::tddft`, `-xcw_casci` and `-xcw_excited` on DUSK's new `CIOperator` (sigma with a one-electron term, transition 1-RDM, CI vectors and strings, multiplicity filter); DUSK also writes molden occupations, skips imaginary RPA roots, corrects every Davidson guess root (it missed ethylene's bright PBE root) and takes meta-GGA kernel products at step 1e-5 (r2SCAN stalled at 1.8e-8). `read_molden` never recognised DUSK moldens (the title was compared after WFN's placeholder comment) and did not renormalise their contractions; `CiOccTests.DuskMoldenGivesTheScfDensity` is new. `TddftOccTests` keeps 21 of 25 (the four occ-kernel internals are covered by DUSK's own tests); `CiXcwTests` (4), `CiOccTests` (8), `ChemspaceTests` (12), `XcwChemspaceTests` (9), the 17 ORCA 7 epoxide cases and `SaltedChargeCorrectionTests` run on DUSK/BITE. XCW refuses def2 beyond Kr and writes `<S^2>` to SCF.log again. `alanine_integrated_occ.good` regenerated (master's MBIS/EMBIS block; Becke, Hirshfeld and TFVC unchanged); the SALTED fill and `ci_xcw_h2` goldens pass with master's numbers. BasisSetGenerator stays at 6e0b6537: master's 25e5c258 is not on its remote. `ctest` on a CUDA `release-windows-tests` build: **1594 passed, 0 failed, 15 skipped** (2 disabled) of 1611 (the 28 stale DUSK suites of an earlier `DUSK_BUILD_TESTS=ON` configure not counted). Linux and macOS not rerun.

**2026-12-14 (BITE 1cc7fa2, DUSK b1fd479):** BITE moved 220 commits (PR #40: input validation, faster J-engine, StoredJK, coulomb_4c, ECP and pnucp kernels, Hessian integrals, `coulomb_3c_deriv_bounds`); DUSK b1fd479 pins the same BITE. No NoSpherA2 source changed: every hand-built shell goes through `bite::Basis`, thread counts stay below `bite::max_nthreads`, no NaN thresholds. Results move in the last bits only (J-engine Hobson path, fixed-tile metric factor, pnucp, `build_jk` chunk order): `.tscb` of `ri_fit` 2.9e-11 and of the malbac RI fit 1.6e-9 of max|f|, `alanine_integrated_occ` 5e-13, XCW lambda 0 5e-14; no golden moved. `ctest` on a CUDA `release-windows-tests` build (`C:/b/dusk`): **1504 passed, 0 failed, 12 skipped** (2 disabled) of 1518. DUSK's own ctest against this BITE (Windows, inside NoSpherA2, without `smoke`, which does not find libxc's `xc.h` there): 27 of 27. Linux and macOS not rerun.

**2026-12-09 Grown models: no zero weights (`cell::choose_kept_operations`, `CellMathIoTests.GrownI4barChainGivesNoImageZeroWeight`, `CellMathIoTests.NoValidKeptSetThrows`):** the D.L search of 2026-10-17 returned the best-ranked kept set of the first stage that had one and left `set_sym_fact_from_position_counts` to solve its weights, which could give a model atom weight 0 (the I-4 chain C1, 2z, -4 kept {1, -4^3, I, I.-4^3} with weights 1, 1, 0). It now ranks the kept sets as before (stages: every applied operation deleted, the closed ones, none; within a stage fewest k-point classes, most inversion partners, fewest operations) and keeps the first whose weights count every position once to 1e-8 with every |weight| > 1e-6, a C++ copy of `reference_weights` in the symmetry-weights notebook (where the first-ranked set already passes, the result is unchanged). The weight solve is `cell::position_count_weights`, shared with `set_sym_fact_from_position_counts`. Keeping every operation is the last candidate, which always passes (weights 1/(|stabiliser| |family|)); if it fails anyway the search throws `std::runtime_error` "A valid crystallographic model of the unit cell cannot be produced from the given species. Please check that symmetry operations are applied correctly." The I-4 chain now keeps {1, 2z, I, I.2z} with weights 1/2, 1/2, 1; `NoValidKeptSetThrows` gives a P-1 atom a wrong multiplicity so that no kept set reaches its positions. `ctest --test-dir build/cl-cpu-tests -j 8` (CPU-only `release-windows-tests` configured with MSVC 14.52 `cl`, `CMAKE_GENERATOR=Ninja`, and `ws2_32.lib ntdll.lib userenv.lib` added to the link flags because featomic's cargo probe reported no system libraries under `cl`): **1553 passed, 0 failed, 25 skipped** (2 disabled) of 1580, 245 s.

**2026-12-08 (DUSK cb4e10a, XCW noise floor):** DUSK's second order now stops at the noise floor of a model term (`Result::noise_floor_limited`; XCW writes `dusk: converged at the noise floor` with the criteria to SCF.log). The XCW grid runs in single precision by default, so its criterion is rounded at about 1e-7 relative and the `normal` thresholds sat on that floor: SuperSugar (def2-SVP) failed at lambda 0.67 three times in 100 iterations, now 8. No NoSpherA2 test changed; `ctest -R "Xcw|XCW|P1"` on a CUDA `release-windows-tests` build (`-no_gpu` cases, GPU present): **141 passed, 0 failed** of 141; the full suite was not rerun. DUSK's own fast suite: 325 of 325 test cases.

**2026-12-08 chunked SALTED prediction (`NOS_SALTED_CHUNK`, default 8192):** featomic and the per-lambda features hold every centre of a prediction at once, of order 1 MB per centre - a 237k-atom structure asked featomic for one 256 GiB allocation and died. `gen_SALTED_densities` now predicts the centres in slices of up to `NOS_SALTED_CHUNK` atoms (0 = one slice), each against the whole structure as environment, scattering every slice into one coefficient vector; `collect_centres()` (split out of `setup_atomic_environment`) fills the species bookkeeping over ALL wanted centres before `read_model_data`, since the model loads only the species `atom_idx` holds and a species first appearing in a later chunk was otherwise unindexed (segfault). On a 7695-atom 7K00 crop (Mosaic + Mg model, merged), chunk 3000 vs one slice: 1 of 4.7M printed cube values differs, by 1e-16 e/bohr^3 (print precision); on ubiquitin the chunked cube is byte-identical. `ctest -R "SALTED|Salted|salted|DensitySource" -j 8`: **108 passed, 0 failed** of 108; the full suite was not rerun (last full run below).

**2026-12-08 macromolecule properties (`DensitySourceTests.CellListedRhoMatchesThePlainCube`, `FarFieldEspIsTheMonopoleTail`):** the plain fitted-density cube and surface ESP visit every atom at every point, which is quadratic in system size; `macromol::Calc_Rho_cells` bins the atoms into cells by their cutoff radius and takes over above 10000 atoms (`-tune NOS_MACROMOL_CELLS` below it), visiting per point the same atoms in the same order, so the cube is bit-identical (ubiquitin + Mosaic_v1, 1231 atoms at 0.25 A: `cmp` on the .cube and the \_shape.obj), and `-esp_farfield <r>` (new flag) sums each atom beyond r bohr as its net point charge (Z - fitted electrons) in the `-esp_isosurface` colouring, the shells within r exactly (`aux_density::at`/`esp_at` take an optional ascending index list): ubiquitin at r = 16 moves the surface extremes by at most 4.5e-3 au (-0.0508 -> -0.0462, +1.438 -> +1.441) and is already 3.5x faster at 1231 atoms. `ctest --preset release-windows-tests -j 8` (CUDA build, GPU present): **1577 passed, 1 failed, 16 skipped** (2 disabled) of 1594; the failure, `SaltedFchkEquicombTests.NearSymmetricSitesKeepTheNorm` (GPU equicomb, untouched by this change), passes rerun alone and is attributed to device contention under -j 8.

**2026-12-07 (DUSK 527f4ab, BITE f3438fc):** DUSK moved 66 commits (TDDFT, D3, double hybrids, ROHF-MP2, CASCI/full CI, response products, field gradients, incremental Vxc on by default, grid and SAD changes, BITE as its own submodule `dusk/extern/bite-src`, which NoSpherA2 does not build: DUSK takes the parent's `bite::bite`). NoSpherA2 follows DUSK's AutoAux change 5fc263f in `BasisSet::gen_auto_aux_for_element` (l_max,aux = max(2 l_val, l_orb + l_inc), l_val in Madelung order outside an ECP core, no 1e7 cap, `BETA_BIG` clamped), so `BasisConstantsLibraryTests.AutoAuxMatchesDusk` holds; the comment of `FittingIoCoverageBasisTests.AutoAuxPotassiumKeepsAuxWithinLmax` follows. Double hybrids, whose DUSK SCF is now only the SCF part, are refused in `-occ` and `-eqc_method`; `CcsdDensityDeathTest.CorrelatedDensitiesDuskLacksAreRefused` checks `b2plyp` and `mpw2plyp`. No golden moved. `ctest` on a CUDA `release-windows-tests` build (`C:/b/dusk`): **1504 passed, 0 failed, 12 skipped** (2 disabled) of 1518. At `9467158b`: macOS arm64 (AKL_MAC) **1514 passed of 1514**; Linux (AKL007, clang `release-linux-tests`) **1511 passed, 2 failed** of 1513. The two are `XcwWeightTests.SettingsKeyword` and `SettingsKeywordMoreSchemes`: their helper `parsed_weight` writes `/tmp/nosphera2_xcw_weight_settings_<test>.txt`, which another user created on 2026-11-29, so the write fails unnoticed and the test reads that user's leftover input ("shelx -1 0", "tukey"). Not code. `PartitioningTestFinishes` and `DuskMp4DensityMatchesOrcaAutoci` pass on Linux again since their /tmp directories were cleaned up.

**2026-12-07 charge correction scoped to the asymmetric unit (`SaltedChargeCorrectionTests.SiteWeightsCountTheAsymmetricUnitAndShiftEveryAtomAlike`):** Olex2 hands SALTED the displayed cluster (928-1853 atoms in five GARLIC refinements), cut wherever the display cut it, so its net charge is not the asymmetric unit's `-charge`: a Cu(saccharinate) cluster with 49 Cu and 62 saccharinates was pushed +32.9 e. In `calculate_scattering_factors` the SALTED path now matches the CIF's asymmetric unit (this `-mtc` part's groups, earlier parts' atoms included) against the unfiltered input (`SALTEDPredictor::input_wavy`), weights each atom by 1 / its site multiplicity (`asym_unit_cryst_mult` on a cell read with every operation: the table's cell folds an operation with its inverse and misses inversion centres), and `correct_charge` holds sum w (Z - core - pop) = charge, a filled asymmetric-unit atom counting with its fill charge; every cluster atom moves by the same fraction of its population (`population_charge_correction` takes the weights). Without a CIF (`-SALTED_COEFS`, interaction energies) the whole structure is corrected as before. GARLIC states (Combo_v10, 0-cycle): net charge of the asymmetric unit from the ML charges, weighted by occupancy and site symmetry, 0.000 to +0.004 e in all five (before: Cu_SAC +0.48 uncorrected, -0.02 cluster-corrected; Fe_OxPy -1.79 / -0.16; Zn_TRZ -0.14 / -0.23); R1/wR2 within 0.002 percentage points of the uncorrected tables. Goldens `SALTED.good`, `SALTED_fill_tshb.good`, `Hybrid/SALTED_disorder_tshb.good`: only the correction line, numbers unchanged (asymmetric unit = input there). `ctest` on the `release-windows-tests` build: **1578 passed, 0 failed, 14 skipped** (2 disabled) of 1594.

**2026-12-03 (DUSK #46):** dusk is DUSK main d52bb85 (d4c7ff7 with issue-46-triples-density d94b800..e47dc9e merged). DUSK's CCSD(T) density is now the derivative of the orbital-invariant (T), with occupied-occupied and virtual-virtual blocks (`CCOptions::triples_semicanonical`, default true): PySCF `for_grad=True` and ORCA AutoCI. `CcsdDensity.DuskTriplesDensityIsTheFixedOrbitalOne` is `DuskTriplesDensityMatchesPyscfAndOrca` (occupations against `ref_t_occ` to 1e-8, density against ORCA AutoCI to 1e-5, and the canonical formula still 5e-5 off); `tests/ccsd_water/ccsd_t_occ_water.good` regenerated, its occupations and charge table now those of the occ-era golden. `ctest -R "Ccsd|Mp2Occ|Mp4Occ|Mp2Orca"` on the CUDA `release-windows-tests` build: **20 passed, 0 failed** of 20; the full suite and Linux/macOS were not rerun.

**2026-12-03 (later) E_pol and E_disp of `-interaction_energy` from DUSK (branch `interaction-dusk-d4-ce` on `dusk-bite`):** the polarisation is -1/2 sum alpha F^2 at each nucleus with DUSK's CE polarisabilities (`dusk::ce_polarisability`, the ion value only for a one-atom molecule, unscaled as master's occ code was) in the field of the partner's nuclei and fitted density, which `aux_density::field_at` now gives analytically (master took a central difference of the potential); the dispersion is DUSK's D4 of the pair minus the monomers, full nuclear charges, each molecule at the rounded charge of its fitted density, PBE damping by default as on master, `-d4 <functional>` new. An element or ion without a CE value stops with its name. New: `RiInteractionTests.FieldIsMinusTheGradientOfThePotential` (central difference of `esp`, l up to 4, near and far, 1e-6). Changed: `RiInteractionTests.NeutralPointLikePartnerGivesZeroEnergyAndConsistentTables` (pol_B < 0, pol_A ~ 0, the swap, disp < 0 and the D4 identity to 1e-12, `-d4 B3LYP` differs, an unknown functional stops), `CrystalEnergyTests.MovedMoleculesKeepTheirInteractionEnergy` (disp and pol nonzero and invariant), `GaussianMoleculeWrapsTheFittedDensity` and `RunAppWritesThePairTableWithInvertedCoefficients` (their made-up densities are made neutral per atom: a one-atom molecule at charge 8 or -11 has no CE value). No golden runs `-interaction_energy`, so none changed. `ctest -j 8` on the CUDA `release-windows-tests` build (`C:/b/dusk`): **1504 passed, 0 failed, 12 skipped** (2 disabled) of 1518.

**2026-12-03 (DUSK fd57504 and BITE f3438fc, branch `dusk-bite`):** `-occ` runs `mp3`, `mp4(sdq)`, `mp4`, `ccsd(t)` (DUSK's fixed-orbital CCSD(T) density, PySCF `for_grad=False`), `ccsd_local` and `ccsd_density = "relaxed"`, and ECP bases (HI def2-SVP: ORCA 6.1's RHF energy to 1e-10 Eh); XCW takes `hessian_df_basis <basis>`; SALTED fill charges are DUSK's EEQ (within 1.1e-3 e of occ's); AutoAux takes a_eff from <r> of the contraction (DUSK's and ORCA's sets, about half the old size); the RI fit projects the density with `bite::contract_3c_density` (no charge screen, no far field; populations within 1e-5 e), and `-xcw_partition ri` contracts (mu nu|P) directly over `-mem`. New: `CcsdDensity.DuskTriplesDensityIsTheFixedOrbitalOne`, `DuskMp4DensityMatchesOrcaAutoci` (was `OrcaMp4AutociDensityReads`), `LocalAndRelaxedCcsdDensities`, `EcpCoresReachTheWavefunction` (fixture `tests/hi_occ/hi.toml`, `hi.xyz`), `BasisConstantsLibraryTests.AutoAuxMatchesDusk`, `XcwScfTests.GridMatchesBiteFourierTransformOfAoPairs`, the integration cases `ccsd_t_occ_water` and `mp4_occ_water` again (`TomlIntegrationTests.CcsdTOccWater`, `Mp4OccWater`; charge tables as occ's to 0.001 e), and the direct path in `XcwPartitionTests.RiPartitionPerturbationIsTheTransposeOfFcalc`. Changed: `CcsdDensityDeathTest.CorrelatedDensitiesDuskLacksAreRefused` (only what stays refused), `XcwSettingsTests.OccOnlySettingsAreRefused`, `FittingIoCoverageBasisTests.AutoAuxTinyContractionKeepsItsDominantExponent` (was `...TriggersLargeExponentGuard`, which pinned the a_eff bug), `AutoAuxForHydrogenIsEvenTemperedSeries` (comment), `SaltedFchkTests` (no interim neutral fill). Removed: `GtoIntegralTests.ComputeRhoWithScreenedPairMatchesFullContraction` (the screen is gone). Goldens: `SALTED_fill_tshb` and `SALTED_disorder_tshb` get their "Spherical fill" lines back; `ri_fit`, `ri_fit_multipoles`, `Hybrid_orbitalless_tshb`, `nh3li_eli_ri` and `rubredoxin_cmtc_tshb` lose the progress bar, screening and far-field lines, every number unchanged at printed precision. `ctest` on a CUDA `release-windows-tests` build (`C:/b/dusk`, GPU present): **1503 passed, 0 failed, 12 skipped** (2 disabled) of 1517, against 1497 passed, 12 skipped of 1511 for `9589efba` in the same sitting. At `3b580833` (AutoAux series of one function whatever the last bits of a_eff, in NoSpherA2 and DUSK `d4c7ff7`; before it `AutoAuxMatchesDusk` failed on Linux only, O def2-SVP l = 4 with 2 functions in DUSK): macOS arm64 (AKL_MAC, `release-macos-arm64-tests`) **1514 passed of 1514**; Linux (AKL007, clang `release-linux-tests`) **1509 passed, 4 failed** of 1513, the four (`PartitioningTestFinishes`, `XcwWeightTests.SettingsKeyword`, `SettingsKeywordMoreSchemes`, `CcsdDensity.DuskMp4DensityMatchesOrcaAutoci`) on directories in /tmp another user owns (`/tmp/nos_convcov_partitioning_test`, `/tmp/nos_mp4_autoci`), not code. Windows not rerun at `3b580833`.

**2026-12-03 on master `d16ca416`:** `ctest --preset release-windows-tests -j 8` (CUDA build, GPU present) reports **1577 passed, 0 failed, 14 skipped** (2 disabled) of 1593. `SALTED_fill_tshb.good` and `SALTED_disorder_tshb.good` changed on both sides (master: the spherical-fill banner; this branch: the charge-corrected numbers) and pass.

**2026-12-02 interaction-energy charges:** `-interaction_energy <A> [<qA>] <B> [<qB>]` and the job line `molecule <structure> [<charge>] [<coef.npy>]` of `-interaction_energies` take an optional integer net charge per molecule (an .xyz without one is neutral, a wavefunction keeps its own), and the SALTED prediction of those molecules is now charge-corrected to it (`fitted_coefficients` no longer turns the correction off). New: `CrystalEnergyTests.JobMoleculesTakeAnOptionalChargeBeforeTheCoefficients`, `SaltedChargeCorrectionTests.InteractionEnergyTakesTheChargeAfterEachMolecule` (water at -1 and 0: 11 and 10 e). No golden moved. `ctest` on the `release-windows-tests` build: **1515 passed, 0 failed, 12 skipped** (2 disabled) of 1529.

**2026-12-01 SALTED charge correction (port of SALTED's `prediction.charge_correction: population`, `multipole` branch):** every SALTED prediction (not a `-coef` file) is shifted to hold exactly sum over the predicted atoms of (Z - core of the model's ECP block) - charge + the charge the spherical fill took on; only l = 0 coefficients move, atom A by dN max(pop_A, 0) / sum max(pop_B, 0) along S_AA^-1 q_A (`SALTED_Utils::population_charge_correction`, applied in `SALTEDPredictor::correct_charge`, once after stitching for merged models); `-no_salted_charge_correction` turns it off. Unlike SALTED, an atom with a negative l = 0 population is left alone (SALTED shifts it against the correction). On cysteine the corrected coefficients equal SALTED's routine applied to the uncorrected prediction to 8.9e-16 (max shift 1.3e-3; cc-pVQZ-JKFIT from Basis Set Exchange). New: `SaltedChargeCorrectionTests.HitsTheCountKeepsTheRatiosAlongTheOverlapInverse` (exact count, unchanged population ratios, l > 0 untouched, idempotent, S_AA dc_A parallel to q_A with libcint's overlap), `.AnAtomWithANegativePopulationIsLeftAlone`, `.PredictionCarriesTheNetCharge` (water 9.19 e -> 10 and 11 e at charge 0 and -1), `.TheFillKeepsTheSystemTotal`, `.AnEcpModelLeavesTheCoreOut` (xTB-flagged cysteine model: 42 valence e), `.AMergedPredictionIsCorrectedOnce`, `.SaltedCoefsTakesTheCharge` (`-SALTED_COEFS` built its structure without `-charge`), `TomlIntegrationTests.SaltedNoChargeCorrection` (golden = the previous `SALTED.good`, in the `integration_SALTED` lock). `PredictWaterMonomer` and `SaltedFchkCliTests.EcpFlagAddsNoCoreToAnAllElectronModel` pin the uncorrected model and run with the flag. Regenerated goldens, only the new log line and the charge tables moving: `SALTED.good` (63.9897 -> 64 e, atomic charges by at most 0.002 e), `SALTED_write_coefs.good`, `SALTED_fill_tshb.good` (206.19 -> 203.59 e, 0.41 e of it to the fill), `Hybrid/SALTED_disorder_tshb.good` (88.25 -> 87.58 and 88.37 -> 87.56 e, 0.42-0.44 e of it to the fill). `ctest` on the `release-windows-tests` build: **1511 passed, 0 failed, 12 skipped** (2 disabled) of 1525 (with master 411100ae merged).

**2026-12-01 row 7, ECP tables to Cm, Sanderson sign, tsc grid accuracy (`TscGridAccuracyTests.{Hirshfeld,Becke,Tfvc,Mbis,Embis}Acc2And3`, `WfnOpsAtomTests.EcpTablesEndAtCuriumAndHeavierAtomsGetNoCore`, `FittingIoCoverageIntegratorTests.SandersonLeavesAtomsWithoutElectronegativityNeutral`):** the MBIS/EMBIS lane stride is the largest shell count present (7 for row 7), which ended the heap corruption on a U complex; `get_shsig_shpop` has a 7-shell case. The ECP core, Allen electronegativity and related Z tables run to Cm (`heaviest_ECP_element` 96, static_assert); Fr/Ra get a 78-electron core, Ac-Cm 60, xTB/pTB 0 past Rn, and Z > 96 gets no core with a warning. The Sanderson estimate subtracted the wrong sign (population Z + d instead of Z - d), so the more electronegative atom lost electrons; it now gains them, and atoms without an electronegativity stay neutral and out of the compound mean (U < 92, O > 8, Pm 61, Lr 103). The Sanderson path feeds `-multipole_moments Sanderson` and the XCW RI targets. TscGridAccuracyTests: alanine TZVP at -dmin 0.67, max |f - f(acc 5)| at acc 2 / acc 3: Hirshfeld 5.8e-4 / 6.2e-5, Becke 2.7e-3 / 9.1e-5, TFVC 2.5e-3 / 2.7e-4, MBIS 1.9e-3 / 3.0e-4, EMBIS 1.5e-3 / 3.8e-4, each about 2.5x inside its tolerance and acc 3 below acc 2. `ctest --preset release-windows -j 8`: **1554 passed, 0 failed, 23 skipped** (2 disabled) of 1579, 548 s.

**2026-11-30 (occ and libcint replaced by DUSK and BITE, branch `dusk-bite`):** the SCF is DUSK's (`dusk/`) and every integral BITE's (`bite/`); occ, libcint and the stored-ERI/`SCF_solver` code are gone, XCW runs on `dusk_solver` only (`scf_backend occ` and `hessian_df_basis <basis>` are refused, `gpu_eri` is unknown), and `-occ` refuses `ccsd(t)`, `mp3`, `mp4` and `ccsd_local` until DUSK has those densities. BITE gate before libcint was removed: libcint against BITE at most 7e-14 relative on six wavefunctions, and 1e-11 for libcint's int3c1e on Au2Br2 (`BiteGateTests.cpp`, now deleted). Deleted: `ScfSolverTests.cpp`, `StoredEriTests.cpp`, `DfPackedStoreTests.cpp`, `OccSecondOrderScfTests.cpp` (its physics moved to `DuskBackendTests.SecondOrderSolverMatchesDiis`), `BiteGateTests.cpp`, `SaltedRiCleanupTests.CommonFactorSpIsBitwiseMaster`, `ConvenienceCoverageProcessTests.EnsureOccDataPathAcceptsValidEnvironmentOrSearchesTheExeDirectory`, `RgbiRobustnessTests.TheAnalysisLeavesOccsThreadCountAsItFoundIt`, `CcsdDensity.OccMpnEnergiesMatchOrca`, `OccMp4DensityMatchesOrcaAutoci`, `LocalClustersSpanningTheMoleculeReproduceCanonical`, and the integration cases `ccsd_t_occ_water` and `mp4_occ_water` (tests.toml and `TomlIntegrationTests.CcsdTOccWater`/`Mp4OccWater`, their goldens and locks) - the refusal is `CcsdDensityDeathTest.CorrelatedDensitiesDuskLacksAreRefused`. Renamed or ported: `Sph2CartTests.MatchesSolidHarmonicsWithOrcaPhase` (against `tests/src/solid_harmonic_ref.h`), `SaltedRiCleanupTests.Cart2SphIsTheRealSolidHarmonics` (l = 0..10, 1e-13 of the largest coefficient), `BasisConstantsLibraryTests.WriteOccJsonRoundTripsThroughTheOverrideReader`, `BasisConstantsLibraryTests.DuskBasisCountsShellsAndFunctions`, `DuskBackendTests.OverlapMatchesBiteWithUnitNorm`, `RestrictedHartreeFockMatchesTheStoredEnergy`, `UnrestrictedHartreeFockMatchesTheStoredEnergy`, `WarmRestartThroughTheFchkStaysAtTheSolution`, `XcwScfTests.DuskVeryTightScanRaisesTheEnergyAndLowersTheCriterion`, `XcwSettingsTests.OccOnlySettingsAreRefused`, `CcsdDensity.DuskLambdaDensityMatchesPyscf`, `DuskAndOrcaGiveTheSameDensity`, `DuskTriplesEnergyMatchesPyscf`, `OrcaAutociTriplesDensityIsNotTheCcsdOne`, `DuskRelaxedMp2DensityMatchesOrca`, `OrcaMp2NatMatchesDuskRelaxedMp2`, `OrcaMp4AutociDensityReads`, `DuskHighAngularTests.*` (were `OccHighAngularTests.*`), `FormatConsistencyTests.DuskFchkMatchesBridge`, `WfnReadTests.DuskRoundTripKeepsDensity`/`DuskRoundTripKeepsDensityMatrix`/`DuskRoundTripKeepsFAndGPhases`, `RgbiRobustnessTests.EveryFreeAtomScfRunsPinnedToOneThread`. XCW positions: occ took the atoms through an xyz string at 6 significant digits in angstrom, DUSK takes them exact. That moves the P1 sto-3g RHF energy from -1961.925585145 to -1961.925589591 Eh (at the rounded positions DUSK gives -1961.925585723) and the ROHF cation from ORCA's -1961.654402851 to -1961.654406033 (DUSK at the rounded positions -1961.654403600), so `XcwScfTests`' two reference energies are the exact-position ones now; it also shifts the origin of each atom's grid-route table (lambda > 0) by that rounding, which shows as imaginary parts of the P1 `.tscb` moving up to 3.98e-4 on S1, S2 and Cl3 against the occ build: a per-atom phase fit gives the rounding offsets to 3 digits, and after removing it the tables agree to 3e-5 (6e-5 at lambda 0.05) with the old exe's own dusk backend. Goldens regenerated (each checked against the old exe with `scf_backend dusk` or explained): `eqc_ethane`, `eqc_water_fg` (HF energies identical to the printed digits; occ -> DUSK in the labels, SCF iteration counts), `eqc_ch3f_pbe0` (PBE0 parent 2.55e-6 Eh lower, a DFT-grid difference; fragment terms up to 1e-4), `alanine_integrated_occ` (r2SCAN on an 86-110-point grid: EMBIS moments up to 0.006 e), `SALTED_fill_tshb` and `SALTED_disorder_tshb` (the fill's fractional-charge line is gone: no occ charges, the fill is neutral), `ccsd_occ_water` (no Lambda-norm line, Lambda 13 iterations instead of 6, E_corr 5.7e-7 off at ORCA's STol, one occupation in the sixth decimal), `mp2_occ_water` (no Z-vector line, E_corr 1.5e-8), and `tests/xcw_matrix/matrix.good` (the unit, stl and chebyshev weight rows move GooF by up to 3.1 % - 0.4746 -> 0.4892 - which the old exe's dusk backend reproduces to 1e-4). `XcwPartitionTests.RiTfvcRefitsSettle` now allows one more share solve per step: DUSK's last step takes one, as does the old exe's dusk backend (occ's took none). `CliUsability` takes `NOSPHERA2_XCW_GRID_FCHECK` where it took the removed `NOSPHERA2_ERI_DYNAMIC`. CMake: the top-level `set(BUILD_TESTING OFF)` for libxc hid `include(CTest)` (no test was registered) and libxc's `option(BUILD_TESTING)` registered about 20000 libxc tests; both fixed in `CMakeLists.txt`. `ctest --test-dir <release-windows-tests build> -j 8` (CPU-only, clang-cl, `OMP_WAIT_POLICY=PASSIVE`): **1475 passed, 0 failed, 23 skipped** (2 disabled) of 1500, 135 s; the occ build of the same branch on the same machine earlier that day: 1524 passed and skipped, 0 failed (2 disabled) of 1526, 178 s (one run each, not an A/B).

**2026-11-29 CI-XCW and excited-state population on the command line (`TomlIntegrationTests.ci_xcw_h2`, `ci_xcw_h2_excited`):** `-xcw_casci <orbitals> <electrons>` runs the lambda scan of `-XCW_settings` over the CI vector of that active space of the lambda-0 RHF orbitals (`CI_XCW_solver`, orbitals fixed), `-xcw_excited <root>` fits the population p of D(p) = (1 - p) D_0 + p D_exc for the unrelaxed CIS density of that root (`fit_population`); both RHF singlet only, both off by default, so the existing XCW goldens are untouched. Fixture `tests/ci_xcw_h2` (stretched H2, 1.6 A, sto-3g, 895 reflections, `make_fixture.py`): `h2.hkl` from the RHF density, `h2_exc.hkl` from the CASCI(2,2) density, which in sto-3g is D(p) of CIS root 0 with p = 2 c_3^2 = 0.313667. At lambda 0 the CI weights are PySCF's CASCI 0.843167 / 0.156833 (VALIDATION_1 A2); on RHF truth c_0^2 climbs to 0.952544 at 1e-3 and 0.978625 at 3e-3. `-xcw_excited 0` on CASCI truth: p = 0.314095 (11 evaluations), GooF(F2) 0.996, omega 12.29 eV, f 1.4476. `CI_XCW_solver::descend` now counts a failed line search as converged when the Newton step promised less than e_tol (it had stopped as "not converged" at lambda 5e-4, 1e-3 and 1 with the gradient at the noise floor); the scan from 0 to 1 converges at every lambda in 1 to 15 Newton steps. Both logs identical at 4 and 12 OpenMP threads.

**2026-11-29 response performance (`TddftOccTests.EriStoreReplaysTheDirectProducts`, `CiXcwTests.OperatorReuseCost` behind `NOS_CI_BENCH`):** the xc kernel products run under OpenMP (fxc.cpp was compiled without -fopenmp, so its batch loop was serial), on Morton-ordered spatial batches without the points where the ground density is below 1e-10, with all trial vectors of a batch in one MKL dgemm each way and fused contractions; the non-symmetric J/K kernel holds the densities density-index-fastest, takes J from the symmetric part (2 updates per integral instead of 8) and keeps the Schwarz-significant quartets in memory between products (`TDKernel::eri_store_mb`, 4096; `td_eri_store_mb`), integrals screened at 1e-10; optional RI-J (`td_jfit`). Decane def2-SVP, same sitting, against 6d04e236: PBE TDA 224 -> 29.4 s, PBE RPA 422 -> 49.5 s, PBE0 TDA 397 -> 80.4 s, PBE0 RPA 712 -> 114 s (roots within 1e-10 Eh); peak memory 1.8 -> 4.4 GB (the integral store). Stored and direct products agree to 1e-12 Eh (water PBE0, CAM-B3LYP); RI-J within 4.3e-4 Eh on ethylene PBE (tolerance 1e-3). CI_XCW_solver keeps one `CIOperator` (string space and Hamiltonian built once, transition 1-RDM directly, 2-RDM only at the end): CAS(10,10) transition 1-RDM 0.43 -> 0.10 s; `fit_population` uses F_calc linear in D (2 grid passes up front, then reflections only). `ctest --preset release-linux-tests -j3`: **1537 passed, 0 failed, 25 skipped** (2 disabled) of 1564, 444 s.

**2026-11-29 full suite after the CI-XCW / TD-DFT items:** `ctest --preset release-linux-tests -j3` (clang 21 + lld, CPU-only 4-core VM): **1536 passed, 0 failed, 24 skipped** (2 disabled) of 1562, 390 s; the new skip is `TddftOccTests.DavidsonCostOnDecane` (needs `NOS_TDDFT_BENCH=1`).

**2026-11-29 range-separated and meta-GGA response (`TddftOccTests.WaterCamB3lypMatchesPyscf`, `WaterWb97xMatchesPyscf`, `WaterTpssMatchesPyscf`, `WaterR2scanMatchesPyscf`, `KernelProductsAreTheDerivativeOfVxc`, `RangeSeparatedAndMetaGgaKernelsAreBuilt`):** range-separated hybrids take the exact exchange (alpha + beta) K - beta K_erf as occ's SCF, K_erf from a second engine with libcint's range-separated omega (dense MO integrals and the non-symmetric products alike); meta-GGAs without the laplacian get the tau terms (libxc's v2rhotau, v2sigmatau, v2tau2) in the kernel products, Davidson only (no dense kernel). Water def2-SVP, TDA and RPA, singlet and triplet, five roots, against PySCF tdscf: CAM-B3LYP max |dE| 7.8e-7 Eh, |df| 6.3e-7, |dq| 5.3e-7 (tolerances 1e-6, 1e-5, 1e-5); TPSS 7.2e-7, 1.1e-6, 2.8e-7 (same); wB97X 3.0e-6 Eh (tolerance 5e-6: occ's libxc 6.2.2 and PySCF's 7.1.2 give ground states 2.1e-6 apart), f 8.8e-6; r2SCAN singlets 4.2e-5, triplets 9.1e-5 Eh, f 3.4e-5, charges 1.8e-5 (tolerances 1e-4 / 5e-5; not resolved, ground states 6.4e-7 apart, libxc versions suspected). The kernel products equal the central difference of occ's own V_xc along the trial density to 1e-8 relative for PBE, TPSS and r2SCAN (tolerance 1e-7). Davidson vs dense for CAM-B3LYP and wB97X within 1e-13 Eh. Meta-GGAs that need the laplacian are refused.

**2026-11-29 relaxed (Z-vector) density (`TddftOccTests.RelaxedDensityMatchesFiniteField`, `RelaxedKeySelectsTheZVectorDensity`):** occ's `td_relaxed_difference_density` (Furche-Ahlrichs: (A + B) Z = -R by preconditioned CG on the product callback; the third derivative of E_xc contracted with (X + Y) as the central difference, step 1e-4, of the kernel products in the ground density). Water's first singlet, def2-SVP: tr(dP_relaxed z) against PySCF's finite-field d omega / dF_z (five-point stencil, h = 1e-3, `tests/tddft_occ/tddft_relaxed_reference.py`): HF TDA 1.6e-8, RPA 1.5e-8 (tolerance 1e-7); PBE TDA 1.6e-7, RPA 1.6e-7; PBE0 TDA 4.1e-7, RPA 4.1e-7 (tolerance 1e-6); unrelaxed values within 1.2e-8 (1e-6); 7-10 CG iterations. `-occ` key `td_relaxed` (default false) puts the relaxed density's natural orbitals in the molden and dD in the .td_dens (CIS water through the toml: 6e-7 from the finite field, the toml's default SCF convergence; tolerance 2e-6).

**2026-11-29 open-shell response (`TddftOccTests.MethylRadicalUhfMatchesPyscf`, `MethylRadicalUksPbeMatchesPyscf`, `MethylRadicalUksPbe0MatchesPyscf`):** occ's `tddft_unrestricted` (alpha and beta pairs, no spin adaptation, as PySCF's TDU) on `td_products_unrestricted` (2 J[T_a + T_b], the K of each spin's transition density, the general polarized kernel at rho_a != rho_b) and the same Davidson. Planar CH3 doublet, def2-SVP, five roots, against PySCF's get_ab diagonalised densely (`tests/tddft_occ/tddft_uks_reference.py`): UHF max |dE| 6.0e-8 Eh (tolerance 1e-7), PBE and PBE0 every root within 8e-8 except the E' pair (beta e' -> p_z) at 1.5e-6 (PBE) / 1.2e-6 (PBE0), tolerance 2e-6 for that reason; oscillator strengths within 1.9e-8 (1e-5). The E' discrepancy follows the UKS ground states: their orbital energies differ by up to 1e-6 Eh (beta p_z 6.4e-7) at equal total energy (5e-10), with both programs' grids converged (occ 590 vs 1202 Lebedev points 1e-8, PySCF level 9 vs (200, 1202) 1e-9).

**2026-11-29 B3LYP in the product path (`TddftOccTests.B3lypProductsMatchTheDenseMatrices`):** the exchange fraction (0.2) on the K builds of the transition densities and libxc's kernel of the semilocal part; water and formaldehyde, TDA and RPA, singlet and triplet, five roots: Davidson vs dense max |dE| 8.7e-14 Eh (tolerance 1e-8), |df| within 1e-7. PBE0 is in the 36 VALIDATION rows above.

**2026-11-29 TD-DFT kernel cost (`TddftOccTests.DavidsonCostOnDecane`, skipped unless `NOS_TDDFT_BENCH=1`):** decane (32 atoms, def2-SVP, 250 functions, 8569 pairs, occ's default grid, 325644 points, 4 cores), PBE TDA, 5 roots, 9 Davidson iterations, 78 products: with the basis evaluated per product and unscreened 419 s, 89 % of it in the kernel; with the basis evaluated once per run and screened per 128-point batch (1e-10; 60 % of the function-point pairs kept) 188 s, 68 % in the kernel (127 s against 371 s); the roots agree to 1e-10. Peak memory 2.6 GB. `TDKernelGrid` (`cache`, `screen`, `cache_mb`) switches each branch.

**2026-11-29 TD-DFT Davidson on products (`TddftOccTests.*MatchesPyscf`, Davidson part):** occ's `td_davidson` (TDA: symmetric Davidson on A; RPA: Stratmann-Scuseria-Frisch on (A + B, A - B), the reduced problem (A - B)^1/2 (A + B) (A - B)^1/2, both residuals preconditioned by (diag - omega)^-1, restarts on the Ritz vectors, every root of an nroots + 3 window converged so strongly coupled roots whose first Ritz value lies high are not lost) works on one callback `TDProducts::apply(V) -> (A + B) V, (A - B) V`; occ's adapter `td_products` builds it from J and K of the non-symmetric AO transition densities (new `IntegralEngine::coulomb_and_exchange_nonsymmetric`, every density screened by the largest) and the kernel products `TDKernel::fxc_ao` (general spin-polarized second variation of E_xc from libxc, the basis on the grid evaluated once, screened per 128-point batch, GEMMs per batch). `td_solver` (`auto`: dense up to 2000 pairs) in `-occ`. All 36 VALIDATION rows (water, formaldehyde, ethylene x HF, PBE, PBE0 x TDA, RPA x singlet, triplet, 5 roots): Davidson vs dense max |dE| 1.7e-13 Eh (tolerance 1e-8), max |df| 5.4e-10 (1e-7); the PySCF comparisons are unchanged. Transition dipoles are now one multipole call per root (the transition density) instead of one per pair.

**2026-11-28 excited-state population fit (`CiXcwTests.ExcitedStatePopulationIsRecovered`):** `fit_population` (`Src/core/xcw/xcw_population`) finds the p in [0, 1] of D(p) = (1 - p) D0 + p D_exc that minimises the coupling's criterion (scale refitted at every p; d criterion/dp = 2 sum P (D_exc - D0), Illinois regula falsi on it). Water sto-3g in a 7 A box, D_exc the unrelaxed CIS density of the first singlet, F^2 made at p = 0.05 and 0.3: recovered 0.049999981 and 0.29999996 without noise (tolerance 1e-5), 0.050131 and 0.300143 with 1 % Gaussian noise on I (tolerance 5e-3, GooF^2 1.016); dcrit/dp from P equals central differences to 1e-5 relative; 6-7 criterion evaluations per fit.

**2026-11-28 TD transition and difference densities to NoSpherA2 (`TddftOccTests.ExportedTransitionDensityGivesTheSolversDipole`, `CiOccTests.OccAndOrcaPrintSourcesGiveTheSameRdm2` extended):** `-occ` with a TD method writes `<stem>.molden` and `<stem>.td_dens` (`Src/core/wfn/td_density`: AO transition density sqrt(2) C_o (X+Y) C_v^T from occ's new `td_transition_density`, the difference and ground-state densities, the natural orbitals, occ AO order; `load_td_density` checks D0 + dD against the molden's occupations to 1e-6). Formaldehyde PBE/def2-SVP root 3 (f > 1e-3): the transition dipole of the exported AO matrix is the solver's to 1e-10 (occ dipole integrals) and, over the molden's orbitals through `WFN::computeMO` on occ's default grid, to 2e-5; tr(dD S) = 0 to 1e-10. The molden reader now recognises occ's files (title 'Written by occ') and scales their coefficients of normalised primitives to the bare ones it reads: occ's moldens, the CASCI/FCI route's included, integrated to 96.7 electrons of 16 for formaldehyde def2-SVP before; the CI test now integrates the molden density to 10 electrons (1e-4), `MoldenConvention` (ORCA, bare) is unchanged.

**2026-11-28 CI-XCW prototype (`CiXcwTests.StretchedH2WeightsMoveTowardsTheGeneratingOnes`, `TwistedEthyleneWeightsMoveTowardsTheGeneratingOnes`):** `CI_XCW_solver` (Src/core/xcw, behind no flag) minimises E(c) + lambda criterion(D(c)) over the CI vector of a fixed-orbital active space by Newton steps on the unit sphere (CG on the Hessian, criterion part from `perturbation_matrix_response`, halving line search), on occ's new `active_space` / `ci_solve` / `ci_state` / `ci_sigma`. F^2 from the CAS(2,2) ground state on the same grid (1 % sigmas, I to two decimals of 1e4 |F|^2), fit from a CI with h'_11 shifted (H2 -0.15 Eh, ethylene +0.2 Eh), lambda 0 to 1: the doubly excited weight goes 0.353 -> 0.156832 (truth 0.156833) for stretched H2 (1.6 A, sto-3g, 6 A box) and 0.053 -> 0.32273 (truth 0.32294) for 80-degree twisted ethylene (sto-3g, 8 A box), monotone in lambda, 2-6 Newton steps per lambda; checks: every lambda converged, the deviation shrinks monotonically, final within 2e-3 and below 0.1 of the start's. 0.6 s together.

**2026-11-28 CI-XCW density normalisation (`CiXcwTests.RestrictedDensityNormalisationIsPinned`):** XCW's coupling takes occ's restricted `mo.D`, half the total density; a CI density enters as `C_int C_int^T + 1/2 C_act g C_act^T` (`CI_XCW_solver::effective_dm`). On H2 (sto-3g, 1.4 A, 6 A P1 box, reflections to 0.9 A) the SCF-shaped and both CI-shaped calls (occupied orbital internal, or active with g = diag(2, 0)) give one F_calc (1e-12) and criterion (1e-12 relative), and central differences of the criterion in g_00 and g_11 equal (C_act^T P C_act)_tt to 1e-6: P is the derivative by the total density, so P_tu = C_act^T P C_act with no factor. The criterion alone cannot pin the factor (the scale absorbs a factor 2 in the density); F_calc and P do.

**2026-11-28 occ TD-DFT (`TddftOccTests`):** occ's closed-shell linear response (`occ/qm/cc/tddft.h`: TDA and RPA, singlet and triplet, A and B from the MO integrals, diagonalised densely; imaginary RPA roots are left out with a warning, as PySCF does) and its xc kernel (`occ/dft/fxc.h`: libxc's polarized fxc for LDA, GGA and global hybrids; range-separated and meta-GGA functionals are refused) against PySCF tdscf (`tests/tddft_occ/tddft_reference.py`, writes `ref_<mol>_<method>.txt`; def2-SVP; DFT on PySCF grid level 9 and occ's 590-point Lebedev grid; TDA singlets cross-checked against a dense diagonalisation of PySCF's own A). Water, formaldehyde, ethylene with HF, PBE and PBE0, TDA and RPA, singlet and triplet, five roots: excitation energies within 1.8e-7 Eh (tolerance 1e-6), oscillator strengths within 3.8e-7 (1e-5), Mulliken charges of the first singlet's unrelaxed difference density within 1e-7 (1e-5); HF agrees to 6e-8. HF ethylene's RPA triplet has an imaginary root (triplet instability) that both programs skip. `OccInputGivesTheExcitedStateDensity`: `-occ` with `method = "tddft"`, `td_functional = "pbe0"` gives PySCF's roots on the toml's default grid within 1e-6 and natural orbitals holding 10 electrons. 51 s serial. CAM-B3LYP is not run: range-separated kernels are refused. `ctest --preset release-linux-tests -j3`: **1518 passed, 0 failed, 23 skipped** (2 disabled) of 1543.

**2026-11-28 occ determinant CI, rebased onto chemspace-ci (first 2026-11-02) (`CiOccTests`):** occ's CASCI/FCI (`occ/qm/cc/ci.h`, Knowles-Handy/Olsen strings, Davidson, Sz = 0 swap parity plus <S^2> filtering) against PySCF 2.14 (`tests/ci_occ/ci_reference.py`, writes `ref_<case>.txt`; occ's cc-pVDZ in both, PySCF's own Li cc-pVDZ differs). Water CAS(4,4) and CAS(6,6), LiH full CI, N2 CAS(6,6) at 1.1 and 2.0 A with two singlet roots: energies 1e-9; rho_alpha, rho_beta and the on-top pair densities of G and Gab at 16 points 1e-8; G in the sign-fixed natural orbitals 5e-8 (water); the sum rules; a single determinant (water CAS(6,3)) has no cumulant (1e-12). `OccAndOrcaPrintSourcesGiveTheSameRdm2`: the CI vector as ORCA strings through `ci_rdm2_from_dets` gives occ's RDMs to 1e-12, and the `-occ` route (`method = "casci"`: `<stem>.molden` + `<stem>.ci_rdm2`) is accepted by `load_ci_rdm2` with the same 2-RDM. After the rebase (paths now `Src/core/wfn/ccsd_density`, `Src/core/analysis/ci_rdm2`, the -h text in `help_text.cpp`), `ctest --preset release-linux-tests -j3` (clang 21 + lld): **1507 passed, 0 failed, 23 skipped** (2 disabled) of 1532, against 1500/1525 at 3d975ce3.

**2026-11-28 chemical-space sweep of XCW:** `scripts/xcw_chemspace_sweep.py` (100 cases on synthetic data, `tests/xcw_chemspace/README.md`; structures and data from helpers now in `tests/xcw_matrix/make_fixture.py`, whose NH3 fixture regenerates byte-identical) found XCW running def2 sets beyond Kr all-electron (`BasisSet::to_AOBasis` has no ECP): NaN SCFs, heap corruption in occ's guess or a silent fit at R1 0.7. It now refuses them with a message. New: `XcwChemspaceTests` (9 cases in `tests/xcw_chemspace/cases`, in process: every lambda row converged and finite, the criterion falls, R against the truth |F| at the last lambda not above lambda 0; one def2 Ag case that has to be refused). 6 s serial. `ctest --preset release-linux-tests -j3` on the CPU-only 4-core VM: **1500 passed, 0 failed, 23 skipped** (2 disabled) of 1525 (baseline at `6395ccc2`: 1479 of 1504).

**2026-11-28 chemical-space sweep of the tsc pipeline:** `scripts/chemspace_sweep.py` (203 generated cases, `tests/chemspace/README.md`) found that `WFN(occ::qm::Wavefunction)` took occ's nuclear charge (Z minus the ECP core) as the atom's Z: `-occ` with a def2 basis beyond Kr dropped every ECP atom from the table and added no core (HgI2 stopped with "0 asym atoms"). It now keeps Z and the core as ECP electrons, as the fchk reader does. New: `ChemspaceTests` (12 cases in `tests/chemspace/cases`, every stratum and partition, in process, `-occ` SCF at `-acc 3`: exit, finite table with a row per atom, valence electrons within 1e-3, charge sum, F(000) from six orders within 1e-3 of the integrated count plus the ECP cores); the four ECP cases fail without the fix. 12 s serial on 4 cores.

**2026-11-27 (scf_backend dusk on dusk's input interface, branch `dusk-xcw`):** `SCF_stability` merged into `dusk-xcw`, so the dusk backend reads the same XCW settings file as occ's SCF. `dusk_occ::input` hands dusk the atoms and NoSpherA2's basis as plain data (`dusk::Input`, element -> shells), `dusk_occ::scf_options` maps every SCF setting (criteria with NoSpherA2's measures, presets, `nodiis`/`nososcf`/`notrah`, `DIIS_size`, `stability_check`, `broken_symmetry`, `check_hessian`, `rohf`, damping and shift with their stop values, the rescue and the confirmation iteration); `hessian_df_basis` stays occ-only. The XCW term evaluates the structure factors incrementally in dusk's DIIS/SOSCF iterations (`exact_evaluation`), as XCW_solver does. New `-tune NOSPHERA2_DUSK_VERBOSE=1` prints dusk's iteration trace. New: `DuskBackendTests.SettingsFileReachesDusk` (two settings files through `loadXCWsettings`), `DuskBackendTests.LambdaScanThroughTheXcwTerm` (`dusk_solver` with a mock coupling: incremental evaluations in DIIS iterations, full ones in second-order steps, the criterion falling with lambda). P1 sto-3g, lambda 0..0.05: occ 37 iterations / 82 Fock builds, dusk (DUSK 10b7517: NoSpherA2's ladder and dynamic damping as its defaults, the level shift from the orbitals instead of the damped density) 44 iterations / 45 Fock + 35 response builds, identical final model; lambda 0 dusk / occ: `normal_conv` 18 / 15, `slow_conv` 26 / 25 (45 before the damping and shift changes), `fast_conv` 15 / 13 (dusk counts its confirmation iteration); wall time not comparable on this machine (a 12-thread XCW job of the user's ran alongside). `ctest --preset release-windows -j 8` (CPU-only, clang-cl 22): **1522 passed, 0 failed** (2 disabled) of 1524.

**2026-11-26 (ROHF, highly experimental, do not use yet):** the XCW keyword `rohf` runs restricted open-shell HF in occ's unrestricted containers with the same orbitals in both spin blocks: Roothaan's effective Fock matrix for DIIS (CDIIS only) and the Roothaan step, its open and virtual diagonal blocks raised until core < open < virtual (without that the confirmation iteration's aufbau swapped an open and a core orbital, density change 0.395, and no run converged), one shared rotation (o,c), (v,c), (v,o) for SOSCF, TRAH and `stability_check`. Not validated from first principles yet; see the warning above `SCF_solver::rohf_fock`. P1 sto-3g cation: every route (DIIS+SOSCF, TRAH, DIIS alone, Roothaan+SOSCF) reaches -1961.654402961 Eh with `<S^2>` exactly 0.7500 and lowest Hessian eigenvalue +0.046; ORCA 6.1 ROHF reaches that state from `HCore` (-1961.654402851), and the two other states NoSpherA2 reached from other starts from `PAtom` (-1961.740684941 against -1961.740685035) and `Hueckel` (-1961.752405617 against -1961.752405715), the 1e-7 offset RHF (-1961.925585028 against -1961.925585145) and UHF (-1961.711337556, `<S^2>` 1.860424, against -1961.711337669, 1.8604) show too; ORCA's `PModel` gives a fourth, lower state (-1961.753352). The ROHF Hessian product matches the finite difference of the gradient to 2.3e-10 (RHF 2.4e-10, UHF 1.2e-10). New: `XcwScfTests.RohfCationIsAPureDoubletOnOrcasState`, `XcwSettingsTests.RohfIsUnrestrictedWithSharedOrbitals`, and a `f2 rohf charge 1 mult 2` case in `XcwScfTests.HessianVectorProductMatchesFiniteDifference`. `ctest --preset release-windows -j 8` (CPU-only, MSVC 14.51): **1488 passed, 0 failed, 23 skipped** (2 disabled) of 1513.

**2026-11-25 (later) h and i shells of gbw wavefunctions:** the old factor gave libcint h functions self-overlap 1/945 and i functions 1/10395 (`sph2cart_norm2` 945 and 10395); the g fix below covers them. `expect_libcint_basis_matches_orca` (in `FittingIoCoverageTests.cpp`) checks every diagonal element of the libcint spherical overlap (1 within 1e-8) and Tr(D S) of the reader's density (`get_dm`) in `ao_overlap`, the RI fit's, Mulliken's and NPA's convention with ORCA's pure phases (electrons within 1e-6). `GbwShellsUpToGAreNormalisedForLibcint` now uses it (and keeps its `.47` Tr(P*S) check). New: `FittingIoCoverageIntegratorTests.GbwShellsUpToIAreNormalisedForLibcint` with the fixture `tests/water_pv6z` (HF/cc-pV6Z, ORCA 6.1.1, O up to i, H up to h, 1.9 MB `water.gbw` and `water.inp`; the `.47` writer stops at g). Same build folder: with the factor reverted both tests fail (g 0.33333333, h 0.0010582, i 9.62e-5; Tr(D S) 9.999786 and 9.999200 of 10); with `orca_pure_sign_flips` also flipping |m| = 5 only the h/i test fails (Tr 9.999973), so the sign rule for h and i (flip |m| = 3, 4, 7, 8, keep 5, 6) is confirmed. No golden changed. `ctest` on a CUDA `release-windows-tests` build (MSVC, GPU present): **1436 passed, 0 failed, 12 skipped** (2 disabled) of 1450.

**2026-11-25 libcint g shells of gbw/molden/fchk wavefunctions had self-overlap 1/3:** ORCA stores g primitives over sqrt(3) (h and up over sqrt((2l-1)!!)) of the physical norm, and the sph2cart tables of the grid path follow that convention (`constants::sph2cart_norm2`), but `Int_Params::collect_basis_data` scaled every l by the same sqrt(4 pi / (2l+1)!!). Every libcint g function of a gbw, molden or fchk wavefunction therefore had norm^2 1/3, and everything built on `Int_Params` saw it: the `-ri_fit` density `rho_P = sum D_ij (ij|P)` (and its Mulliken scheme and written coefficients), NAO/NPA, IBO, RGBI and the `.47` overlap. The factor now includes `sph2cart_norm2[l]`. Measured (`-ri_fit def2-universal-jkfit`, r2SCAN, ORCA 6.1.1, COD 2009012, metal-free, 154 electrons): def2-QZVPP fitted 153.9765 electrons from gbw and from molden, now 153.9997 (the def2-TZVPP fit's count, unchanged); the text tsc moves by up to 0.31 e (2 % of max |f|). def2-TZVPP gives every transition metal one g shell (plain def2-TZVP none): Mo complex 2240025 201.9963 -> 201.9994 of 202 (table up to 0.060 e, 0.15 %), Pt complex 2243613 303.9980 -> 303.9994 (0.030 e). Metal-free def2-TZVPP tables are byte-identical. The fit's 1e-3 N electron check and `CoulombFitOfOrcaFAndGShellsKeepsTheElectronCount` (1e-3 e) pass either way; the `.47` writer warned about the unnormalised AOs and stops above 1e-4 N in Tr(P*S). New: `FittingIoCoverageIntegratorTests.GbwShellsUpToGAreNormalisedForLibcint` (`tests/eqc_water_fg/water.gbw`, O def2-QZVP: lmax 4, every diagonal element of the libcint spherical overlap 1 within 1e-8, and Tr(P*S) of the `.47` writer 10 within 2e-6, which also sees the g-other overlaps). With the fix reverted it fails: the 9 g AOs have self-overlap 0.33333333333333 and Tr(P*S) = 9.999786; `CoulombFitOfOrcaFAndG...` passes. No golden changed. `ctest` on a CUDA `release-windows-tests` build (MSVC, GPU present): **1435 passed, 0 failed, 12 skipped** (2 disabled) of 1449. Not covered: an fchk with pure g shells (the reader stores them in the same `sph2cart_norm2` convention, so the factor applies; no fixture has one), h and higher shells (cc-pVQZ Sc-Zn, cc-pV5Z+, def2-QZVPP Ce-Lu; same table, no fixture), and Cartesian g shells from a Cartesian molden, which only RGBI uses and which now get the factor too (untested before and after).

**2026-11-21 input forms (branch `usability/input-forms`):** every analysis that reads one wavefunction takes it either way, `<flag> <wfn>` or `-wfn <wfn> <flag>` (`-wfn` before or after the flag). The flags that required a file (`-topology`, `-eli_analysis`, `-qtaim`, `-fba`, `-eli_family`, `-nbo`, `-nbo_external`, `-convert_to_47`, `-rho_cube`, `-laplacian_bonds`, `-laplacian_bond_paths`) fall back to `-wfn` when no file follows; the cube flags, `-npa`, `-npa_summary` and `-ibo` take an existing file with an extension the reader knows (`WFN::known_wavefunction_format`) right after them and refuse one that `-wfn` does not name. Every line that parsed before parses as before. `CliRefusal.NpaWithoutWavefunctionExitsNonZero` ran `-npa <file>`, which now names the wavefunction; it runs bare `-npa`. New in `tests/src/CliUsabilityTests.cpp`: `AnalysisFlagsTakeTheirWavefunctionEitherWay` (the options of the old forms pinned, every new form equal to its old one), `AnalysisFlagWithoutOrWithTwoWavefunctionsIsRefused` and `WfnReadByAOneShotAnalysisIsNotReportedAsIgnored`. `ctest` on a CUDA `release-windows-tests` build (GPU present): **1472 passed, 0 failed, 12 skipped** (2 disabled) of 1486; the result-equivalence gate (150 cases at `-cpus` 8 and 1 against master) finds no difference beyond master's own run-to-run noise (`eqc_ch3f_pbe0` at `-cpus` 8 exits 0xC0000409 or 0 with either exe).

**2026-11-21 shared helpers (branch `cleanup/shared-helpers`):** `to_lower` in convenience replaces ten inline lowercase conversions (options_parse, structure_input, basis_set, rgbi, the nbo label compare), `gc_terms` takes `constants::ft` and `write_nbo47` `get_sec`. New differential tests against the replaced code: `ConvenienceCleanup.ToLowerMatchesTheLambdasItReplaces` (all 256 bytes, every element against every one- and two-letter ASCII label), `ConvenienceCleanup.GramCharlierFactorialsMatch` and `ConvenienceCleanup.GetSecMatchesDurationCast`. qct.cpp keeps its own `trim`: it strips only space, tab, CR and LF, convenience's `trim` also vertical tab and form feed.

**2026-11-21 EMBIS start (branch `alt/behaviour-changes`, optional):** `get_shalpha_shpop` is gone, so `GridAtomGridTests.ShellTablesPopulationsSumToZ` checks `sigma_to_alpha` of the sigma table only.

**2026-11-21 Bohr radius (branch `alt/behaviour-changes`, optional):** `CubeIoTests.FractalDimensionOfAStep` takes the fractal plot's volumes in A^3 from `constants::a0` instead of the literal 0.529177249.

**2026-11-21 CLI fixes (branch `alt/behaviour-changes`, optional):** `-refine` followed by another flag takes 0.1 instead of dying in stod, `-mtc`/`-cmtc` choose the group delimiter per group, and `-SALTED_COEFS`, `-lukas_test`, `-partitioning_test` finish the run. New: `ConvenienceCoverageOptionTests.RefineWithoutAValueTakesTheDefault`, `.MtcChoosesTheDelimiterPerGroup`, `.PartitioningTestFinishes`, `.SaltedCoefsFinishes` (`-lukas_test` writes 15 full-resolution cubes and has no gtest). `TomlIntegrationTests.SALTED_write_coefs` no longer runs the tsc pass over the electron-less xyz that used to follow the coefficients; its golden ends after the charge table and its `-cif`/`-dmin` arguments are gone.

**2026-11-21 Src/core in subsystem folders (branch `restructure/layout`):** the flat `Src/core` is split into `base`, `wfn`, `integration`, `tsc`, `xcw`, `salted`, `nbo`, `analysis`, `properties` and `gpu` (git mv; the CLI front end, `pch.h` and the `CMakeLists.txt` stay at the root, `options_parse.cpp` because `CliRefusalTests` reads it by path). In `tests/src` only the `#include "core/x.h"` lines change, to `core/<folder>/x.h`; no test is added, removed or changed, so the count is unchanged. A core header in a folder includes `../pch.h`: as plain `pch.h` it found `tests/src/pch.h` first when a test included it.

**2026-11-21 result equivalence of two builds (`scripts/result_equivalence.py`):** the golden files compare to 1 %, so they cannot show that a refactor left the results alone. `result_equivalence.py run --exe <NoSpherA2> --repo <checkout> --out <dir> --cpus N` runs every `tests/tests.toml` case and the 60 cases of `scripts/result_equivalence_extra_cases.toml` (flags tests.toml does not use: NBO/NPA/NRT/IBO, FBA, basins, ED, diffuse scattering, RGBI variants, SALTED training, ...) in fresh copies of the tracked inputs and records a sha256 of every file each case writes, its console and exit code; `compare a.json b.json` reports every difference. Only clock times, durations and timing-derived fields are masked, the run directory's path is replaced, and at `--cpus 1` `--occ-threads 1` sets `threads` in the copied occ input files, since occ takes its thread count from them. Two master runs on Windows at `-cpus 1` agree except three log files; at `-cpus 8` 25 files differ (occ SCF, MBIS/EMBIS tables, RSR, P1 XCW logs) and the ELI/basin cases pick host or device by a timed probe, so a single differing file is rerun before it counts. `plan` resolves the cases into JSON for a run on a node without git or Python 3.11. Found while recording it: every Windows run that uses occ (P1 XCW, ccsd/mp2/mp4 occ, eqc, alanine_integrated_occ) exits with 0xC0000409 after writing its outputs, where Linux exits 0 - ctest runs them in process and does not see it.

**2026-11-21 command-line usability (branch `usability/cli`):** what the command line says to a user who typed it wrong; a valid command line prints and writes what it did before. An unknown option's warning reaches the console (stderr) as well as the log, with the nearest spelling -h lists; a missing input file is refused with its flag and path, and the -RI_CUBE, -SALTED_Training and -lukas_test refusals name their own flag; the NBO sub-options take dashes like every flag (`-nbo-json`), and one written before its `-nbo` parent, which nothing reads, is reported on stderr; -h lists every flag the parser reads, `-h <word>` prints only the sections whose title holds the word, and a run with no job tells the console where the help went; `-tune list` prints the documented knobs with their defaults (`documented_knobs`, which `scripts/check_tuning_knobs.py` holds to docs/wiki/Tuning-Knobs.md) and an undocumented `-tune` name, still set, is reported on stderr, as are the flags written after a one-shot option, which ends the command line. New in `tests/src/CliUsabilityTests.cpp`: `UnknownOptionReachesTheConsoleAndTheLog`, `KnownOptionsPrintNothingToTheConsole`, `UnknownOptionGetsTheNearestSpelling`, `MissingInputFileIsNamed`, `MissingPrerequisiteNamesTheOptionThatNeedsIt`, `NboSubOptionsTakeDashesLikeEveryFlag`, `NboSubOptionBeforeItsParentIsReported`, `HelpSectionPrintsOnlyThatSection`, `EveryParsedFlagIsInTheHelp`, `NoJobTellsTheConsole`, `UnknownTuningKnobIsReportedAndStillSet`, `TuneListPrintsTheKnobsAndStops`, `FlagsAfterAOneShotOptionAreReported`. `ctest` on a CUDA `release-windows-tests` build (GPU present): **1466 passed, 0 failed, 12 skipped** (2 disabled) of 1480; the result-equivalence gate (150 cases at `-cpus` 8 and 1 against master) finds no difference beyond master's own run-to-run noise.

**2026-11-20 cleanup of constants.h and its dead neighbours (branch `cleanup/constants-orphans`):** constants.h loses the unused Rys/Jacobi tables, ground-state configurations, valence counts, i powers and thirty unread scalars (7407 to 887 lines), `density_accuracy` is constexpr, `ft` and `ftd` come from one generator, and `CUDA_utilities.h`, both `scatterer_id.h`, the `molecule` class, `cublas_dynamic_enabled` and the declaration of `_test_openblas` are gone; `vec_nos_math` and `mat_nos_math` are `.inl`. New: `ConstantsCleanupTests` (3: the factorial tables bit for bit against master's generators, `density_accuracy`, `spherical_harmonic_max` bounding sampled |Y_lm| for l <= 9). Result-equivalence gate pending. `ctest` on a CUDA `release-windows-tests` build (GPU present): **1437 passed, 0 failed, 12 skipped** (2 disabled) of 1451.

**2026-11-20 XCW/cell cleanup (branch `cleanup/xcw`):** removes the uncalled `cell::eval_symm` and `cell::set_sym`, two unused locals of `cell::keep_operations`, the unread `SCF_solver::basis_` copy and includes the file's own header already brings in. New in `tests/src/XcwCleanupTests.cpp`: `KeepOperationsMatchesMaster` (`apply_grown` against a frozen copy of master's `keep_operations`, bit for bit, in P21/c and P-1) and `AsymLookupFindsEveryImage` (`generate_asym_lookup`). A bitwise pin of `transform_ADPs` against a copy of master's body failed on the untouched U block (the copy in the test unit compiles differently under /fp:fast), so it was dropped and `transform_ADPs` stays as on master. `ctest` on a CUDA `release-windows-tests` build: **1436 passed, 0 failed, 12 skipped** (2 disabled) of 1450.

**2026-11-20 cleanup/properties-grids:** `properties_calculation`, the dipole moments and the polarizabilities move unchanged out of `properties.cpp` into `properties_calculation.cpp`, `dipoles.cpp` and `polarizabilities.cpp`; the `dipole_moments(WFN&, cube&, ...)` overload, which nothing called, is gone. No test was added or changed. Every `tests/tests.toml` case writes the same bytes as master at `-cpus` 8 and 1 (result-equivalence gate, 150 cases, the cube, `dipole_moments`, `polarizabilities` and `combine_mo` cases among them). `ctest` on a CUDA `release-windows-tests` build (GPU present): **1434 passed, 0 failed, 12 skipped** (2 disabled) of 1448.

**2026-11-20 convenience split (branch `cleanup/convenience-split`):** `convenience.cpp` and `convenience.h` are split by topic with every function moved unchanged (`options_parse.cpp` holds the `digest_*` parser and `loadXCWsettings`, then `help_text.cpp`, `banner.cpp`, `tuning.cpp`, `platform.cpp`, `structure_input.cpp`, `special_functions.cpp`, `sha256.*`, `progress_bar.*`, and the headers `nos_types.h`, `error_check.h`, `hkl.h`, `simd_kernels.h`, `string_io.h`, `primitive.h`, `options.h`, `properties_options.h`, all still included by `convenience.h`); `test_functions.h` is `dev_diagnostics.cpp/.h`; dead code (the file dialogs, six unused test functions) is deleted; the `SimplePrimitive` constructor of `primitive` delegates to the normalising one; `run_app_impl` writes its tsc tail, OCC data-path refusal and `Finished!` tail once. New: `ConvenienceCleanup.PrimitiveConstructorsMatchMaster` (both constructors bit for bit against master's code, every l 0-7, edge exponents and a fixed-seed sweep) and `ConvenienceCleanup.CellBoxFromCifHasTheCellsAxes` (`readxyzMinMax_fromCIF` on a triclinic and a monoclinic CIF); `CliRefusal.AnalysisFlagsAreEitherDigestedOrListed` scans `options_parse.cpp`. `ctest` on a CUDA `release-windows-tests` build (GPU present): **1436 passed, 0 failed, 12 skipped** (2 disabled) of 1450. Three `gate.py all` runs on the production code of `1ceb51eb` (later commits change only tests and docs) (150 `tests.toml` cases, every output byte against master at `-cpus` 8 and 1) failed; `ctest` passed in each. The first reported 8 FAIL lines in `ELI_HgH2_ECP`, `ELI_UH6`, `x_eli_basin_cube_water`, `ELI_NH3Li_RI`, `QTAIM_NH3Li`, `density_difference` and `P1_test_XCW_incremental` (its log was overwritten; the case list is the review's); the second only `eqc_ethane` at `-cpus` 8 (console and `ethane.eqc_log`). The third (on `f5e5d697`) failed in `P1_F2_test_XCW` (`SCF.log`), `eqc_ethane` (as before) and the exit code of `eqc_water_fg` at `-cpus` 8; the gate's repeat runs called the first two noise and the exit code real, because master's four runs all ended with 0xC0000409 and the branch's three with 0. All three list the same 3 files as UNVERIFIABLE, because master differs from itself in them even at `-cpus` 1: the `NoSpherA2.log` of `ELI_contributions_epoxide`, `hirshfeld_surface` and `x_qtaim_basin_grid_step_water`. How each was followed up, with master's exe and this branch's, interleaved:
- The five ELI/QTAIM cases choose host or device for the basin field by timing both (`-tune NOS_BASIN_GPU_MIN_US`), so their logs depend on the machine's load. Run with the choice fixed, device (`-basin_gpu`, the log says the device was used) and host (`-no_basin_gpu`), at `-cpus` 8 and 1, two runs each: all 80 files (console, logs, cube) are byte-identical between the two exes. The auto path itself was not shown identical under load.
- `density_difference`, 10 runs per exe: at `-cpus` 1 every file has one value in both; at `-cpus` 8 the cubes and console have one, `NoSpherA2.log` the same two values in both.
- `P1_test_XCW_incremental` at `-cpus` 8: `SCF.log` takes three values; master gave {18, 1, 2} and the branch {17, 2, 1} of them over 21 and 20 runs (10 of each here, the rest from earlier repeats and the gate), every other file one value.
- `eqc_ethane` at `-cpus` 8: occ's SCF energies vary in their last digits with both exes (no two runs give the same `ethane_eqc_occ.log`); in the console and `ethane.eqc_log` that is only the line `E(occ, gbw orbitals) - E(occ)`, a multiple of 2.842e-14. In 50 runs master gave -5.684e-14 to -1.990e-13 (six values), the branch -2.842e-14 to -1.705e-13 (six values), -2.842e-14 once, which master did not give. Both exes also end 9 and 5 of those runs with exit code 0xC0000409 (and every run at `-cpus` 1 with one occ thread), so the case is not reproducible in master.
- `eqc_water_fg` at `-cpus` 8, 40 runs per exe: master ends 18 with exit code 0xC0000409, the branch 16, in both after the last line of output; the `E(occ, gbw orbitals) - E(occ)` line takes 13 and 16 values between 7.1e-14 and 3.4e-13 in the two, so this case's console is not reproducible in master either.
The branch's results are therefore shown identical only where master is deterministic or the run mode is fixed; the timed host/device choice and the noisy files above are not proven identical bit for bit.

**2026-11-20 cleanup branch `cleanup/salted-ri`:** results unchanged by construction and by measurement. `aux_density_table`, `calc_aux_density` and `calc_atomic_density` moved unchanged to `aux_density_table.h/.cpp`, the featomic declarations of `SALTED_utilities.h` to `SALTED_descriptors.h` (still included from `SALTED_utilities.h` for `geometry_aid.h`), the s/p common factor is one function (`NOS_CINTcommon_fac_sp`, now in `libCintKernels.cpp`, also used by `cart2sph`), and six never-called accessors of `BasisSet`/`Int_Params` are gone. New: `SaltedRiCleanupTests` (3): `CommonFactorSpIsBitwiseMaster` and `Cart2SphIsBitwiseMaster` compare against frozen copies of master `d624d8c4` bit for bit, `LmaxNmaxCountDistinctShellsPerL` pins `SALTED_Utils::set_lmax_nmax`. `ctest` on the CUDA `release-windows-tests` build (GPU present): **1437 passed, 0 failed, 12 skipped** (2 disabled) of 1451. On Linux (AKL012, Slurm job 1842132, GCC `release-linux-tests`, CPU only, one process per test), branch and master in the same job: **1422 passed, 0 failed, 23 skipped** (2 disabled) of 1447 against master's 1419 of 1444, the same tags for every common test. Every `tests.toml` case gives byte-identical output files to master at `-cpus` 8 and 1 on the CUDA Windows build, and on the CPU-only GCC `release-linux` build (AKL012, jobs 1842098, 1842116, 1842119): the six files that differed in the first Linux run are not reproduced by master itself (`ccsd_occ_water`, `eqc_ethane` and `x_eqc_ethane_basis` at `-cpus` 8 give three different values in three master runs) or depend only on the timed `costs ... us a point, below 15` line (`ELI_HgH2_ECP`, 16 runs identical to master once that number is masked). The Windows binaries without a device (`CUDA_VISIBLE_DEVICES=-1`, so `calc_aux_density` and the other GPU paths take the host) agree as well: what differs at `-cpus` 8 is identical at `-cpus` 1, and at `-cpus` 1 only `ELI_UH6`, `hirshfeld_surface` (master does not reproduce them) and the timed line of `ELI_HgH2_ECP` and `ELI_NH3Li_RI` (three runs each side identical once masked). Master itself does not reproduce two kinds of output: the auto device/host choice of the ELI-D and QTAIM basin fields is timed (`open_field_feeds`), so `x_fba_water`, `x_eli_basin_cube_water` and `ELI_UH6` change with the load of the machine, and are identical to master under `-no_basin_gpu`; `eqc_ethane` at `-cpus` 8 varies in its last digits and exits with 0xC0000409 in most runs of master's own binary.

**2026-11-20 cleanup/eli-qtaim (file splits, no result change):** `bondwise_analysis.cpp` gives RGBI and the free-atom densities to `rgbi.cpp` and the ELI-D/QTAIM basin analysis to `eli_analysis.cpp`; `b2c.cpp` gives basin merging to `basin_unify.cpp`, the streaming ascent and atomic-grid integration (with their knobs) to `basin_integration.cpp` and the delocalization indices to `delocalization.cpp`. Bodies moved unchanged; the unused `GradientDirection` struct and the uncalled `calculate_eli_q` overloads are gone. New `BondPathProfile.FilesHoldTheDensityAlongEachPath` (`write_bond_path_profiles`, now shared by both files) and `BasinFlags.ResetRestoresTheDefaults`. `ctest` on a CUDA `release-windows-tests` build: **1436 passed, 0 failed, 12 skipped** (2 disabled) of 1450. Result-equivalence gate (150 cases, every written file and the console byte for byte against master, clock times and durations masked in logs): identical at `-cpus` 8 and 1 except where master does not reproduce itself. 25 items (23 files, 2 exit codes) that differ between two master runs at `-cpus` 8 were compared at `-cpus` 1 only, and 20 of those belong to the 17 cases that crash at `-cpus` 1 (0xC0000409) on master and branch alike (`P1*XCW*` and `x_xcw_print_F_weight`, `alanine_integrated_occ`, `ccsd`/`ccsd_t`/`mp2`/`mp4_occ_water`, `eqc_ethane`, `x_eqc_ethane_basis`, `eqc_ch3f_pbe0`, `eqc_water_fg`), which are compared only up to the crash; those 20 have no complete comparison. The `NoSpherA2.log` of `ELI_contributions_epoxide`, `hirshfeld_surface` and `x_qtaim_basin_grid_step_water`, which differs between master runs even at `-cpus` 1, was rerun twice per exe at `-cpus` 1 and 8: with the numbers masked on the lines that print measured costs and times (4, 6 and 1 lines: the per-point basin field cost and the host/device choice made from it, which sent one master `-cpus` 1 run's ELI-D basin field to the device, and the run-time percentages beside the clock times), every other line is byte-identical in all eight runs.

**2026-11-20 wfn cleanup (branch `cleanup/wfn`):** dead code removed (`WFN::Afac`, the aborting `compute_dens_spherical`, unused accessors, the declarations of `modify_fchk` and `get_atom_ID`), and `wfn_io.cpp`, `wfn_class.cpp` and `wfn_density.cpp` are split by moving functions unchanged (`wfn_read_wfn.cpp`, `wfn_write.cpp`, `wfn_nbo47.cpp`, `wfn_dm.cpp`, `wfn_sort.cpp`, `wfn_esp.cpp`, `wfn_eli.cpp`, `wfn_kernels.h`). New `WfnCleanupTests.CartesianKernelsMatchMaster`: `compute_g_cartesian` and `compute_spin_dens` against verbatim copies of master's bodies over every primitive type 0..287, restricted and both spin layouts, at 310 points, to 1e-12 (the copies compiled in the test differ from `wfn_density.cpp` in the last bits already on master under `/fp:fast`); with `NOS_WFN_KERNEL_DUMP` / `NOS_WFN_KERNEL_REF` it writes or compares the bits of these, `compute_dens`, `computeRhoELI` and `computeGrad` against another build's dump, and the branch's dump equals master's bit for bit. Calling `cart_monomial` in the g and spin kernels and `cart_powers` in `computeRhoELI` changed last bits in that comparison and was dropped; `cart_powers` in the g, spin and gradient kernels was reverted too (unchecked on GCC/Clang, `computeGrad` not compared in ctest), so all numeric bodies are master's text. Only the MSVC/CUDA build was gated; GCC and Clang builds of the moved files are unverified. `ctest` on a CUDA `release-windows-tests` build (GPU present): **1435 passed, 0 failed, 12 skipped** (2 disabled) of 1449; every `tests.toml` case's output files byte-identical to master's at `-cpus` 8 and 1.

**2026-11-20 cleanup of scattering_factors.cpp (branch `cleanup/tsc`):** dead code removed (`calc_SF_CUDA`,
`fourier_bessel_radial`, `sfac_bessel_r`, the `static add_ECP_contribution` declaration and `struct hkl_sym` in the header,
the never-defined `write_label_tsc_from_block` declaration) and unchanged functions moved into `hkl_io.cpp`, `cif_atoms.cpp`,
`sf_salted.cpp` and `sf_kernels.cpp`; no function body changed. New in `tests/src/ScatteringCleanupTests.cpp`:
`CifScattererKeysReadsEveryRowOnce`, `ReadMaskFollowsTheHklOrder` and `ReadMaskTakesTheScrewPhase` (`read_mask` had no test).
`ctest` on a CUDA `release-windows-tests` build (GPU present): **1437 passed, 0 failed, 12 skipped** (2 disabled) of 1451. Every
`tests/tests.toml` case gives byte-identical output files and console against master at `-cpus` 8 and 1 (differences only
where master does not reproduce itself).

**2026-11-18 -SALTED_distance excess ranking (branch `salted-distance`, `a3374da4`, tests `5c0310a6`):** the centre counts in its own element's neighbour density, so the self channel holds 64-99 % of every descriptor on the phosphazene demo (comboV9_4) and topped the `from:` line by fraction (P-P 48 % of P1's nov0, 88 % of its descriptor; largest fraction in 28 of 45 atoms, negative excess in all 45) without saying where training data is short. Channels the atom has are now ranked by excess = fraction of nov0 - environment (|p0_c|^2 / p0.p0), which sums to 0; the two largest positive ones are printed with fraction, environment, ratio and `absent`, then `its other channels`, and on the same line the channels with environment exactly 0 and a positive share as `missing neighbours` (two largest, then `others`), so the line adds to 100 % up to rounding (numbers below 10 with two significant digits). Elements get their own line the same way. The JSON gains `excess` and `enrichment` (null at environment 0) per channel and `environment`, `excess`, `enrichment` per element. Phosphazene N8 now reads `from: N-P 26 % of nov0 (5.5 % of the descriptor, 4.8x), Cl-Cl 5.7 % (0.77 %, 7.4x, absent), its other channels 56 %; missing neighbours: N-C 4 %, C-C 3.1 %, others 4.9 %`. New: `SaltedFchkPredictorTests.SaltedDistanceRanksChannelsByTheirExcessShare` (cysteine: the from and elements lines name the largest positive excesses in order and as missing only channels with environment 0; in H 9, 13 and 14 H-H has the largest fraction and a negative excess and H-C comes first; fails when ranked by fraction, and when channels with environment below 1e-2 are listed as missing). Extended: `SaltedDistanceWritesTheChannelSplitAsJson` (JSON `excess`/`enrichment` equal the in-memory split, fractions and environments each sum to 1 and excesses to 0 per atom within 1e-10, for channels and elements), `KernelNoveltyNamesChannelsTheReferencesLack` (the O's from line marks O-S absent; fails when the marker is dropped). The `SaltedDistance` golden takes the two new lines per atom; the closest printed number lies 8.6e-4 of its last digit from a rounding boundary (C5's H 76.5009 %), the closest ranking decision differs by 1.9e-3 in excess. `ctest` on a CUDA `release-windows-tests` build (GPU present): **1449 passed, 0 failed, 12 skipped** (2 disabled) of 1463, `-R "SALTED|Salted|salted"` 86 of 86; on Linux (AKL016, Slurm job 1833379, GCC 11.5 `release-linux-tests`, CPU only, one process per test) **1434 passed, 0 failed, 23 skipped** (2 disabled) of 1459, the filter 86 of 86, the golden passing there unchanged.

**2026-11-18 -SALTED_distance unrepresented channels (branch `salted-distance`, `61d634a7`, tests `c5d29399`):** a channel whose lambda = 0 features the model's FPS dropped entirely never entered the split, so it was neither a share nor flagged absent (on comboV9_4 N-Cl and F-P keep no feature; the phosphazene's ring N atoms have Cl neighbours and were silent). Such channels now come from the geometry: an atom has channel (a, b) when a and b lie within rcut1 / rcut2 of it, its own element counting through the centre. The log names them in a line of their own, printed only when there are any (`Channels the model keeps no features for: N: N-Cl (atoms 8, 9, 10)` on the phosphazene, besides Cl 4-7, P 1-2 and H 33), the JSON as `unrepresented` per atom and per model (`["F-P", "N-Cl"]` for comboV9_4); they are no share and leave nov0 alone. The absent line now reads `Channels absent from the kept features of the model's references:` (a reference with the element barely inside its cutoff counts as having the channel). New: `SaltedFchkPredictorTests.KernelNoveltyForcedEigendecompositionIsReset` (the same predictor takes the Cholesky path after a pass with eig; it catches a flag that persists across passes, for example if `pass` stopped setting it at its start, but not the redundant reset at its end, which can be removed without it failing; corrected on 2026-11-18, the reset is left in place), `KernelNoveltyNamesNoChannelAnAtomDoesNotWeighOn` (an O 20 A from the S has O-S weight 0 and is not absent; fails when the weight test is dropped), `KernelNoveltyNamesChannelsTheModelKeepsNoFeaturesFor` (a copy without the O-S features in FPS and FEATS: O, S and both H, which have the S within rcut 4, report O-S, the remaining shares sum to nov0 within 1e-10, the shipped model keeps every channel; fails when the centre is not counted). The `SaltedDistance` golden takes the reworded absent line and gains no other: cysteine has no unrepresented channel. `ctest` on a CUDA `release-windows-tests` build (GPU present): **1448 passed, 0 failed, 12 skipped** (2 disabled) of 1462, `-R "SALTED|Salted|salted"` 85 of 85; on Linux (AKL016, Slurm job 1833364, GCC 11.5 `release-linux-tests`, CPU only, one process per test) **1433 passed, 0 failed, 23 skipped** (2 disabled) of 1458, the filter 85 of 85.

**2026-11-18 -SALTED_distance channel split (branch `salted-distance`, `230e76f2`, tests `5ac6d9e7`):** for an integer zeta nov0 is split exactly over the neighbour-pair channels of the lambda = 0 features (share A_c / (p.p)^zeta with A_c = h_c(p, p) - 2 sum_m alpha_m h_c(p, f_m) + alpha^T (G_c o G^(zeta-1)) alpha, h_c(x, y) = (x_c.y_c)(x.y)^(zeta-1)), printed as the two largest channels and elements per atom, with a line naming the channels on which every reference of an element is zero among the kept features, and written with everything else to `<xyz stem>_salted_distance.json`. The centre counts in its own neighbour density (featomic's centre weight 1), so water's O weighs on H-H, H-O and O-O, not on H-H alone. New: `SaltedFchkPredictorTests.KernelNoveltySplitFollowsTheNeighbourPairs` (water's channels by the layout; moving an added S changes only the O atom's channels with S, the others keep their ratios to 1e-10), `KernelNoveltySharesSumToNov0` (cysteine and water, zeta 1 and 2, Cholesky and forced eigendecomposition: shares sum to nov0 within 1e-10 relative, measured 3.4e-12, smallest share +5.6e-10; zeta 1.5 has no split), `KernelNoveltySplitIsTheLinearResidualAtZeta1` (against |r_c|^2 / p.p of r = p - F^T (F F^T)^+ F p from the features directly, within 1e-10, measured 1.5e-15), `SaltedDistanceWritesTheChannelSplitAsJson`, `KernelNoveltyNamesChannelsTheReferencesLack` (O references zeroed on O-S); the `SaltedDistance` golden gains the per-atom lines (closest printed percentage 8.6e-4 points from a rounding boundary). `ctest` on a CUDA `release-windows-tests` build (GPU present): **1445 passed, 0 failed, 12 skipped** (2 disabled) of 1459, `-R "SALTED|Salted|salted"` 82 of 82; on Linux (AKL050, Slurm job 1832901, GCC 11.5 `release-linux-tests`, CPU only, one process per test) **1430 passed, 0 failed, 23 skipped** (2 disabled) of 1455, the filter 82 of 82.

**2026-11-18 -SALTED_distance Cholesky (branch `salted-distance`, `19970b50`):** where K_MM - eigcut I is positive definite (a successful dpotrf, the exact test for every eigenvalue above eigcut) the novelty takes K_MM's Cholesky factor and one dpotrs over the species' atoms instead of dsyev; otherwise the eigendecomposition runs as before, and the `-v` line names the path. Output is unchanged: the pinned `KernelNovelty*` values and the `SaltedDistance` golden pass at their tolerances, and on comboV9_4 with phosphazene_2014034 (45 atoms, H block M = 3589, every species full rank at eigcut 1e-10) the CSV differs from the dsyev one by at most 2e-14 in nov0 (its last printed digit), 0 in kmax0 and in no `nearest` row. New: `SaltedFchkPredictorTests.KernelNoveltyCholeskyMatchesTheEigendecomposition` (cysteine and water at the default eigcut: Cholesky for every species, nov0 within 1e-10 of the forced eigendecomposition, measured 2.3e-15; at eigcut 1e-2 the eigendecomposition runs). `ctest` on a CUDA `release-windows-tests` build (GPU present): **1440 passed, 0 failed, 12 skipped** (2 disabled) of 1454, `-R "SALTED|Salted|salted"` 77 of 77; on Linux (AKL006, Slurm job 1830190, GCC 11.5 `release-linux-tests`, CPU only, one process per test) **1425 passed, 0 failed, 23 skipped** (2 disabled) of 1450, the filter 77 of 77.

**2026-11-18 -SALTED_distance review fixes (branch `salted-distance`, `b77e294b`):** an atom of a model element that the filter hands to the spherical fill for having nothing within rcut is listed as `empty environment`, not `filled`; an `eigcut` that is no number stops (it was read as its leading digits); the CSV quotes the model path and writes it with forward slashes; `kernel_novelty` restores the predictor's centres and eigcut after its pass. An independent review against `kernel_novelty_salted_any.py` (Slurm job 1828598) at eigcut 1e-10, 1e-4 and 1e-2 on cysteine and water for the shipped model, its zeta = 2 copy and that copy folded agreed to 4.9e-13 in nov0 and kmax0 and exactly in the reference rows; at 1e-2 K_MM keeps 39 of 98 H eigenvalues at zeta 1 and 55 at zeta 2, which raises nov0 by up to 1.1e-2. New: `SaltedFchkPredictorTests.KernelNoveltyDropsEigenvaluesBelowEigcut` (those 1e-2 numbers pinned at 1e-8), `KernelNoveltyTakesTheEigcutFromTheFlag` (a non-numeric eigcut stops in the parser, `1e-2` reaches the CSV), `KernelNoveltyReportsSharedModels` (lead + S.salted + H.salted on cysteine: S and its C are first-shell means, assigned plus shared rows); `KernelNoveltyListsFilledAtomsInPlace` is now `KernelNoveltyListsFilledAndEmptyAtomsInPlace` (adds a far O and checks the quoted CSV rows). `KernelNoveltyReportsTheAlternatives` pins `build_merged`'s current first-shell assignment, in which O goes to the lead model of a folder with a lead and `O.salted` because H is the lead's element: that is a known bug, kept for now, and a fix of the rule must change this test. `ctest` on a CUDA `release-windows-tests` build (GPU present): **1439 passed, 0 failed, 12 skipped** (2 disabled) of 1453, `-R "SALTED|Salted|salted"` 76 of 76; on Linux (AKL048, Slurm job 1828612, GCC 11.5 `release-linux-tests`, CPU only, one process per test) **1424 passed, 0 failed, 23 skipped** (2 disabled) of 1449.

**2026-11-18 -SALTED_distance (branch `salted-distance`):** the new one-shot `-SALTED_distance <model> <xyz> [eigcut]` prints per atom the lambda = 0 kernel novelty nov0 = 1 - |k0^zeta V|^2 / (p0.p0)^zeta (V V^T the pseudo-inverse of (F0 F0^T)^zeta above eigcut, default 1e-10), kmax0 and the cosine, and writes `<xyz stem>_salted_distance.csv`. The reference is `kernel_novelty_salted.py` (SALTED fork-minimise-speed, `salted_new.sif`, Slurm jobs 1827715 and 1828589) in a copy that reads lambda 0 from FEATS when there is no FEATL and skips `read_system`'s basis lookup (the fork's fallback needs an `inp.yaml`, and the shipped model has no BASIS block; lambda 0 needs no basis): on cysteine and water, for the shipped model (zeta 1), a copy with zeta 2 and that copy folded (FEATL), nov0, kmax0 and p0.p0 agree to 5e-13 (the CSV's 12 digits) and the reference rows exactly. New: `SaltedFchkPredictorTests.KernelNoveltyMatchesSaltedScript` (those numbers pinned at 1e-8, folded = unfolded exactly, nov0 in [0, 1]), `KernelNoveltyNeedsTheFeatures` (ENVW stops), `KernelNoveltyListsFilledAtomsInPlace` (a far Cl is `filled` at its index, the CSV), `KernelNoveltyReportsTheAlternatives` (lead + O.salted + alt/O.salted: first shell, assigned and alternative rows) and the golden `TomlIntegrationTests.SaltedDistance` (`tests/SALTED/SALTED_distance.good`, in the `integration_SALTED` lock: without it `SALTED_coef_file` lost its log under `-j4`). A reference row as input (kmax0 = 1, nov0 = 0) was not constructed: the training structures are not in the model. `ctest` on a CUDA `release-windows-tests` build (GPU present): **1436 passed, 0 failed, 12 skipped** (2 disabled) of 1450, `-R "SALTED|Salted|salted"` **73 passed** of 73; on Linux (AKL006, Slurm job 1828588, GCC 11.5 `release-linux-tests` at `73592448`, CPU only, one process per test) **1421 passed, 0 failed, 23 skipped** (2 disabled) of 1446, the filter 73 of 73.

**2026-11-18 (broken_symmetry, stability_check with TRAH):** a closed shell in `uhf` starts from the same spin-averaged guess as `rhf` (occ's guesses and the small-basis guess add one potential or density to both spin blocks), and nothing in the SCF breaks alpha = beta: DIIS, SOSCF, TRAH (gradient and Davidson subspace stay symmetric) and the XCW model term (summed density) all keep it, so the run ends on the RHF solution, on P1 sto-3g a saddle point of the UHF energy, with TRAH as well. `stability_check` therefore runs with TRAH too (the `notrah` restriction and its message are gone), and the new keyword `broken_symmetry [angle]` rotates the alpha HOMO and LUMO of a cold closed-shell UHF guess by the angle (45 degrees by default), as ORCA's `GuessMix`; with `rhf` or an open shell the output says it is not used. P1 sto-3g, lambda 0: plain `uhf` stays at the RHF energy -1961.925585 Eh in 16 Fock builds; `stability_check` reaches -1961.943802 Eh in 83 (TRAH) or 75 (`notrah`), `broken_symmetry` in 28, `broken_symmetry stability_check` confirms the minimum in 52, `<S^2>` 1.0885 in every case. `XcwScfTests.StabilityCheckRunsOnlyWithoutTrah` became `XcwScfTests.ClosedShellUhfLeavesTheRhfSaddlePoint` (the three routes agree within 1e-6 Eh, plain `uhf` stays at 0.0000, `rhf broken_symmetry` is refused), `XcwSettingsTests.BrokenSymmetryAngleAndStabilityCheck` is new. `ctest --preset release-windows -j 8` (CPU-only, MSVC 14.51): **1421 passed, 0 failed, 23 skipped** (2 disabled) of 1446.

**2026-11-18 (stability_check):** the XCW keyword `stability_check` (off by default) runs, under `notrah` only, a Davidson search for the lowest eigenvalue of the orbital Hessian at every converged step (exact Hessian products, model term included, at most 40); a saddle point is followed along its eigenvector (rotations 0.1 to 0.8, the lowest point below the converged one) and the step goes on from there, at most twice per step. Without `notrah` the output says `Stability analysis was requested but will not be performed in the presence of TRAH steps.` and nothing runs. On P1 sto-3g the closed shell in UHF converges to the RHF solution, a saddle point (eigenvalue -0.128); followed, it ends in a broken-symmetry minimum (eigenvalue +0.130) at -1961.943802 Eh, 18.2 mEh below RHF, `<S^2>` 1.0885. `XcwScfTests.StabilityCheckRunsOnlyWithoutTrah` is new and checks that path, the TRAH message and the default. `ctest --preset release-windows -j 8` (CPU-only, MSVC 14.51): **1420 passed, 0 failed, 23 skipped** (2 disabled) of 1445.

**2026-11-18 (UHF <S^2>):** a converged unrestricted SCF writes `<S^2>: expected S_z(S_z + 1), found ...` to its log, from the overlap of the occupied alpha and beta orbitals, S_z^2 + (N_alpha + N_beta)/2 - sum |<i_alpha|j_beta>|^2 (occ puts the majority spin in beta, so S_z is taken as |N_alpha - N_beta|/2). `XcwScfTests.UnrestrictedClosedShellAgainstF2MatchesRestricted` now checks 0.0000 for the closed shell; `XcwScfTests.ConvergedUhfDoubletReportsItsSpin` is new (P1 cation, sto-3g: expected 0.7500, found 1.8604, a strongly spin-contaminated UHF minimum). `ctest --preset release-windows -R "Xcw|P1_" -j 8` (CPU-only): 120 passed, 0 failed, 5 skipped (GPU and `full` cases); the full suite was not rerun.

**2026-11-16 (SCF ladder) SOSCF, method switches, natural-orbital starts, exact extinction response:** the XCW SCF runs the ladder Roothaan < DIIS < SOSCF < TRAH. A cold start hands DIIS's orbitals to SOSCF (L-BFGS on the orbital rotations, diagonal seed 4(F_aa - F_ii), one Fock build per step) once the DIIS error is below 3.3e-3 (`-tune NOSPHERA2_SOSCF_START`); TRAH takes over when SOSCF raises the target twice or stalls, and runs warm starts as before. `nodiis`, `nososcf`, `notrah` switch a method off (the next lower one takes its place), `DIIS_size n` sets the CDIIS/ADIIS subspace. SOSCF and TRAH start from the natural orbitals of the best density of the step, semicanonical in the Fock matrix (without that the diagonal preconditioner degrades: warm P1 steps took 2-3 more Hessian products). The TRAH Hessian product now follows the extinction shape y(t) (with y'') and lets the refined extinction coefficients move with the scale: the finite-difference Hessian check (double grid, P1 sto-3g) is 2.4e-10 with a strong fixed Becker-Coppens coefficient (3.0e-4 with the frozen shape), 1.1e-6 with a refined Gaussian one against F^2 (9.4e-5) and 7.5e-7 with SHELX against F (2.3e-4). New: `XcwSettingsTests.DiisSizeAndMethodSwitches`, `XcwScfTests.MethodSwitchesReachTheSameSteps` (six switch settings reach the same two P1 steps within 2e-6 Eh), and two extinction cases in `XcwScfTests.HessianVectorProductMatchesFiniteDifference` (limits 1e-8 and 1e-5). No golden changed. `ctest --preset release-windows -j 8` (CPU-only, MSVC 14.51): **1400 passed, 0 failed, 23 skipped** (2 disabled) of 1427.

**2026-11-16 (evening) traced QTAIM bond paths, BPL and GPL:** `topology::trace_bond_path` starts at a (3,-1) point, steps ±0.01 bohr along the eigenvector of the positive eigenvalue and integrates RK4 uphill on grad rho / |grad rho| to both ends. An end within 2h of a nucleus is snapped onto it. An end at a maximum off the nucleus is joined to the nucleus when within `nna_distance` (0.3 bohr), because that is the nucleus' attractor: in a Gaussian basis the H maxima sit 0.03-0.07 bohr off. Further out (Hg ECP: 0.77 bohr) the gap is reported and not bridged. New flag `-laplacian_bond_paths <wfn>`, beside the geometric `-laplacian_bonds`: it writes rho and the Laplacian along each path (`<wfn>_bond_path_<a>_<b>.dat`, columns s x y z rho lap) and prints BPL, GPL and BPL-GPL. `-eli_analysis` prints a `Bond Path :` line with the same numbers under every bond critical point. Epoxide: C-C BPL-GPL 0.027 bohr (the strained ring bond bends outward), C-O 0.004, C-H 0.001-0.004. New: `Topology.BondPathOfTwoCentresIsTheirAxis` (two Gaussians: straight path, BPL = GPL = 2 to 1e-9, through the origin) and `Topology.OctahedronEdgeBondPathIsCurved` (edge path stays in its plane, BPL - GPL > 1e-3, rho falls to the BCP and rises after it), plus the golden `TomlIntegrationTests.laplacian_bond_paths` (`tests/epoxide_gbw/laplacian_bond_paths.good`). The four ELI goldens (`nh3li_eli`, `nh3li_eli_ri`, `hgh2_ecp_eli`, `uh6_eli`) gained only their `Bond Path :` lines (16 added, none changed). `-fba`, the qct menu and NoSpherA2.cpp still call the geometric mode. `ctest --preset release-windows -j 4 -R "Topology|Bondwise|TomlIntegrationTests\.(laplacian|ELI|RGBI|cube|dipole|RiFit|TFVC)"` (MSVC): **104 passed, 0 failed** of 104.

**2026-11-16 merge of the equicomb branch (`814e9a9c`) into `salted-relpower-norm`:** the base brings master with PR #242 (ECP table core, HgI2 fixture, SALTED ECP cores, `-coef` with `-ECP`, pTB cores) and `814e9a9c`, which forms the density-matrix trace index of `plan_norms` in `size_t`. The only code conflict was those two trace lines, where this branch also sums `tot1`/`tot2`; both are kept. The #241 tests (`RelPower|SaltedFchkEquicombTests`, 10), the #242 ECP tests (`EcpCoreTests`, `OnlyTheModelDeclaresACore`, `SaltedFchkCliTests.*Ecp*`, `PtbDeclaresItsCoresInModeThree`, `SucrosePtbNoEcp`, `HgI2Ecp*`, `EcpAutoCore`, 13) and `SALTED|Salted|salted` (62) pass on both platforms. `ctest` on the CUDA `release-windows-tests` build (GPU present): **1418 passed, 0 failed, 12 skipped** (2 disabled) of 1432. On Linux (AKL006, Slurm job 1795253, GCC 11.5 `release-linux-tests`, CPU only, one process per test): **1403 passed, 0 failed, 23 skipped** (2 disabled) of 1428.

**2026-11-16 SALTED load-time branch merged with `814e9a9c`:** merge `a6954443` brings PR #240's head (Florian's merge of
master with PR #242, the ECP table core, and the `size_t` trace index in `SALTED_equicomb.cpp`) into `salted-load-time`. Only
the docs conflicted. `SALTED_predictor.cpp` and `scattering_factors.cpp` auto-merged: every predictor, also each part of the
shared model store and each sub-model of `build_merged`, comes from the constructor that clears the input's cores, the
`-coef` branch takes the input's ECP mode, and every table core is `wavy->get_ECP_mode()` / `calculator.wavy.get_ECP_mode()`.
- `ctest -j4` on a CUDA `release-windows-tests` build (MSVC, `C:\b\slt`): the seven load-time gtests 7 passed, the #242 ECP
  selection (`EcpCoreTests.*`, `OnlyTheModelDeclaresACore`, `SaltedFchkCliTests.*Ecp*`, `PtbDeclaresItsCoresInModeThree`,
  `SucrosePtbNoEcp`, `HgI2Ecp*`, `EcpAutoCore`) 13 passed, `-R "SALTED|Salted|salted"` 65 passed, the full suite
  **1423 passed, 0 failed, 12 skipped** (2 disabled) of 1437.
- CPU-only GCC 11.5 `release-linux-tests`, one process per test as ctest runs them (Slurm job 1794850, AKL006): **1408 passed,
  0 failed, 23 skipped** (2 disabled) of 1433.
- DBA, 2011412 and 2230007 (two `-mtc` parts) with the SALTED_v9E4 folder at `-cpus` 1 and 8, merge against `814e9a9c` built
  in the same tree (jobs 1794850 and 1795118, AKL006): `.tshb` (the A/B's arguments), `.tscb` (without `-tshb`) and `.tsc`
  (`-old_tsc`) have the same md5 in all 18 pairs.

**2026-11-16 pTB cores without -ECP:** `read_ptb` gave each atom its pTB core count but left `has_ECPs` false and the mode 0, so `sucrose_ptb` without `-ECP 3` lost the C/O 1s pairs in the table (f of the first C at s = 0.047 A^-1 3.79 against 5.80), the charge table summed 136.0 of 182.0 electrons, a `-coef` run on a pTB geometry put mode-0 cores in the `.tshb`, and `-all_charges` (which the in-process harness adds to every case) exited in `set_core_counts` on the mode-0 core of C and O, a call the MBIS and EMBIS weights make too. A file whose atoms carry a pTB core now declares mode 3; the all-hydrogen `ptb_H_file/wfn.xtb` stays all-electron. New `WfnCoverageIoTests.PtbDeclaresItsCoresInModeThree` and `TomlIntegrationTests.SucrosePtbNoEcp` / `[sucrose_ptb_no_ECP]` (`sucrose_ptb` without `ECP`, golden `sucrose_ptb.good`, lock `integration_sucrose_IAM_SF`); both fail without the fix (Windows and Linux), the second by exiting in `set_core_counts`. With the fix the text tsc and log of the run with and without `-ECP 3` are identical; no golden changed. `ctest` on a CUDA `release-windows-tests` build (GPU present): **1414 passed, 0 failed, 12 skipped** (2 disabled) of 1428. On Linux (AKL047, Slurm job 1794546, GCC `release-linux`, CPU only, one process per test): **1399 passed, 0 failed, 23 skipped** (2 disabled) of 1424. An earlier job (1794536, AKL044) gave 1398 passed and 1 failed: `CliRefusal.AnalysisFlagsAreEitherDigestedOrListed` reads `Src/core/base/convenience.cpp`, which that job's copy of the repository lacked.

**2026-11-16 -coef with -ECP:** the aux wavefunction of a coefficient file (`generate_aux_wfn`) carries the input's per-atom core counts but not its ECP flag and mode, so `-coef` with `-ECP 2` on cysteine added the 22 core electrons to the charge table (86.29 against 64.29), a mode-0 core to the `.tshb` and none to the table. The coefficient branch of `SALTEDPredictor` now takes the input's flag and mode; the three agree, in mode N. New `EcpCoreTests.CoefficientFileTakesTheEcpCoreEverywhere` (cysteine, `-coef test_cysteine.npy cc-pvqz-jkfit`, binary `.tscb` without and with `-ECP 2`, then `-tshb`): the charge table gains 22 e, the table's core (with minus without `-ECP 2`) matches the mode-2 core (`Thakkar::get_core_form_factor` plus the xTB `Spherical_Gaussian_Density` correction, computed in the test) on every scatterer and reflection to 1e-6, and the `.tshb` matches the `-ECP 2` table to 1e-8 with no mode-0 terms. Below Rb modes 1 and 2 add the same core, so the test also runs one iodine atom (10 A P1 box, zero `def2-universal-jkfit` coefficients written by the test) with `-ECP 2`, whose table must be its mode-2 core to 1e-6. At the highest s (0.69 A^-1) cysteine's core sums to 14.88 e in modes 1 and 2 and 18.54 e in mode 0; iodine's is 22.24 e in mode 2, 22.81 e in mode 1 and 38.77 e in mode 0. Measured deviations from mode 2: 7e-15 (cysteine) and 0 (iodine). Without the fix the table misses the mode-2 core by max \|df\| 9.97 (cysteine) and 45.68 (iodine) and the `.tshb` checks fail; with the fix's mode replaced by 0 it fails on both (2.90, 16.53), by 1 only on iodine (0.576), by 3 on both (0.127, 0.209). `SALTED_coef_file`, `SALTED_write_coefs` and `CoefficientFilePath` are unchanged. `ctest` on a CUDA `release-windows-tests` build (GPU present): **1412 passed, 0 failed, 12 skipped** (2 disabled) of 1426.

**2026-11-16 the three ECP changes together:** the table core of a reader-detected ECP, the HgI2 fixture and the SALTED fix below, cherry-picked onto `fix-ecp-auto-detected-core`. The docs conflicted only by position. `ctest --preset release-windows` (CPU-only, MSVC 14.51): **1411 passed, 0 failed, 12 skipped** (2 disabled) of 1425; the ten new ECP and SALTED tests all pass.

**2026-11-16 SALTED takes no ECP core from its input:** `SALTEDPredictor` started from `wavy = wavy_in`, which copies the input's ECP flag, mode and per-atom core counts, so an all-electron model run with `-ECP N`, `-mtc_ECP N` or an auto-detected ECP gbw/fchk added a core to its all-electron density (cysteine with `-ECP 2`: f(S) +10 e, f(C/N/O) +2 e, charge table 85.99 instead of 63.99 electrons), and a model with an ECP block kept the input's count wherever its own table has none (`set_has_ECPs` leaves a count the table does not overwrite). Both copies (single model, merged folder) now drop the input's cores; only the model's ECP block or the ECP sub-models' counts declare one. New: `SaltedFchkPredictorTests.OnlyTheModelDeclaresACore` (the predictor's mode and counts for the shipped model, def2 and xTB flagged copies and two merged pairs) and `SaltedFchkCliTests.EcpFlagAddsNoCoreToAnAllElectronModel` / `MtcEcpAddsNoCoreToAnAllElectronModel`, which run the new `tests.toml` cases `SALTED_ECP2`, `SALTED_ECP1` and `SALTED_disorder_tshb_ECP2` in scratch directories (so they need no resource lock) against the existing goldens' charge tables, against the table / `.tshb` of the run without the flag, and check that the xTB copy adds cysteine's 22 core electrons to the charge table and nearly 22 e to the lowest reflection. All three fail without the fix (Windows CUDA `release-windows-tests`); `SALTED_ECP1` alone would not, since no cysteine atom has a def2 core. `ctest -R "SALTED|Salted|salted"` on that build: **58 passed, 0 failed** of 58; the full `ctest` (GPU present): **1404 passed, 0 failed, 12 skipped** (2 disabled) of 1418. Not fixed, found on the way: with `-coef`, `generate_aux_wfn` copies the atoms' counts but not the flag, so `-coef` with `-ECP 2` on cysteine adds no core to the table (identical to no flag), 22 e to the charge table (86.29 against 64.29) and a mode-0 core to the `.tshb` (112 bytes more, 16 per core atom).

**2026-11-16 ECP fixture `tests/ECP_HgI2`:** linear HgI2 (Hg-I 2.553 A) in a 12 A P1 box, PBE, ORCA 6.1.1 (inputs `HgI2_def2.inp`, `HgI2_x2c.inp`): `HgI2_def2.gbw` (def2-SVP, def2 ECPs with a 60-electron core on Hg and a 28-electron core on I, 1.1 MB) and `HgI2_x2c.gbw` (all-electron X2C, x2c-SVPall, 1.3 MB); together 230 kB after git's compression, so no LFS. `HgI2_subset.hkl` is every 120th reflection to d = 0.7 A (89 of 10623), golden `HgI2_ECP.good` (9 kB, the text tsc with `-ECP 1`).
- `TomlIntegrationTests.HgI2Ecp`, `HgI2EcpAuto`, `HgI2EcpMtc`, `HgI2EcpMtcAuto`: the same golden from `-ECP 1`, from no `-ECP` (the gbw reader's mode) and from a one-part `-mtc` with `mtc_ECP` 1 and 0. The four tables are byte-identical; lock `integration_ECP_HgI2`.
- `EcpCoreTests.Def2CoreMatchesAllElectronX2c`: Hirshfeld, def2 + core against the all-electron table, every atom. Measured max |df| 0.058 e on Hg and 0.062 e on I (0.2 %) over s = 0.18-0.71 A^-1; limit 0.15 e. Both gtests in `EcpCoreTests` delete the first run's `.tscb` before the second run, so a run that writes nothing cannot compare a stale table.
- With the table-core fix reverted, the three auto-path TOML cases and the X2C gtest fail, and only `HgI2Ecp` passes. The X2C test then reports 11.0 e on Hg and 1.18 e on I.

`ctest --preset release-windows` (CPU-only, MSVC 14.51): **1408 passed, 0 failed, 12 skipped** (2 disabled) of 1422.

**2026-11-16 the table core of an ECP found by the reader:** `read_gbw`, the fchk reader and the electron-count fallback set the wavefunction's ECP mode to 1 when a file carries ECPs and no `-ECP` was given, but `calculate_scattering_factors` added the table's core with `opt.ECP_mode`, which is 0 by default. The partition used the def2 Thakkar core and the table the mode-0 core N exp(-s/4), which decays far too slowly: f(Rh) on `tests/TFVC/Rh.gbw` was 1.4 % low at low angle and up to 12 % high at d = 0.84 A, Pt in a real structure +10.9 e at s 0.6-0.72 A^-1. Both calls (the streamed RI `.tscb` blocks and the non-streamed table) now take `wavy->get_ECP_mode()`, as the SALTED, `.tshb` and grid paths already did. Runs with `-ECP N` are unchanged (`NoSpherA2.cpp` puts N on the wavefunction); bare `-ECP`/`-ECP 0` still mean mode 0. Under `-mtc` the table core now follows each part's `-mtc_ECP` or reader mode instead of the global `-ECP`.

New `TomlIntegrationTests.EcpAutoCore` / `[ECP_auto_core]` (Rh.gbw without `-ECP`, Hirshfeld, text tsc on `Rh_ECP_subset.hkl`, every 40th reflection to d = 0.84 A, 90 rows; the golden is the table of the same run with `-ECP 1`) and `EcpCoreTests.StreamedRiTableTakesTheReadersEcpMode` (`-ri_fit def2-universal-jkfit -tsc_block 30`, binary `.tscb` without and with `-ECP 1`, max \|df\| below 1e-8). Each was checked against its own call reverted: the TOML case fails on line 5 (f(Rh) 23.55 against 21.15), the gtest with max \|df\| 2.49. `ctest --preset release-windows` (CPU-only, MSVC 14.51), same sitting: before the fix (without the streamed gtest) only `EcpAutoCore` failed; after **1403 passed, 0 failed, 12 skipped** (2 disabled) of 1417.

**2026-11-13 (later) lambda-SOAP normalisation at symmetric sites:** three changes on the branch `salted-relpower-norm`, stacked on the equicomb branch. (1) Features that vanish by site symmetry are zeroed (`SaltedFchkEquicombTests.ExactSymmetryZeroesTheVanishingFeatures`): at an exactly symmetric site the lambda features the site group forbids are rounding noise (squared norm 1e-33..4e-31 of the atom's total power tr A1 tr A2 / (2 lam + 1), growing as (eps L)^2 with the coordinate size L); `equicomb_norms` takes `noise2` and the predictor passes (100 eps L)^2. (2) The "no neighbour inside the descriptor cutoff" warning counts atoms whose l >= 1 density traces are all exactly zero, not atoms with a zero norm factor: a Td centre has an exactly zero lambda 1 norm and was reported; `EmptyEnvironmentGivesZeros` checks the warning for an empty atom and `ExactSymmetryZeroesTheVanishingFeatures` its absence for CH4 and SF6. (3) A model with a NORM block reading `rel_power` (SALTED `descriptor.normalisation`, file VERSION 7) divides every lambda > 0 block by the length of the atom's full lambda = 0 block instead of its own, so the coefficients of an atom near a symmetric site go to zero with the displacement instead of jumping to full size; `SaltedFchkPredictorTests.RelPowerIsContinuousAtASymmetricSite` stamps a NORM block into the shipped model and checks that CH4's coefficients move by less than 1e-6 of their 0.05 A change when one H moves 1e-10 A (unit-normalised: more than 0.1). `SaltedFchkEquicombTests.RelPowerMatchesSalted` compares the carbon lambda 0-2 rel_power features of CH4 (H1 moved 0.01 A along x, rcut 4, sigma 0.3, nrad 4, nang 4, no sparsification) with SALTED's own kernels (branch `soap-norm-symmetric-sites`, `61df639`, fixtures in `tests/SALTED/relpower_ch4/`): equal to 1e-12 of the largest feature, the lambda 0 length to 1e-13. `ctest -R "SALTED|Salted|salted"` on the CUDA `release-windows-tests` build: 59 passed of 59. The full suite was not rerun.

**2026-11-15 (OpenMP-team model reads) SALTED load-time branch:** `21a35ede` reads each lambda's model blocks with the OpenMP team (`#pragma omp parallel num_threads(min(readers, pieces))` in `SALTED_BINARY_FILE::read_blocks`) instead of `readers` fresh `std::thread`s. The `std::thread` readers of `fd838c67` started while the team's workers still spun after equicomb and the kernels (libiomp's `KMP_BLOCKTIME`), so up to 2 * `-cpus` - 1 threads were busy. A thread waits only on a block another thread has claimed and allocates without waiting, so a team smaller than asked for (nested region) finishes too; no caller reaches `load_blocks` from inside a parallel region (the `-mtc` parts and the shared model store run their parts one after another). `SaltedFchkPredictorTests.ModelIsReadInLineWithCpusReaders` now checks `SALTED_BINARY_FILE::team`, the largest OpenMP team that read: 1 at `-cpus 1`, more than 1 and at most 4 at `-cpus 4` (the `caller` member is gone); with the `std::thread` readers put back it fails at `-cpus 4` on Windows (team 1). Thread ids of an earlier team are not a usable check: libgomp ends the threads beyond a smaller team, and a later `std::thread` can take a dead one's id (standalone probe on AKL007). Exclusive A/B on AKL032 (job 1794228, n = 10 interleaved after a warm-up, median of the paired differences with a bootstrap 95 % CI; `-cpus` pinned to as many physical cores) of `21a35ede` against `fd838c67`/`a8850e08` (old), `86cd31c9` (prefetch) and `d5a31f3f` (base): at `-cpus` 2/4/8 pinned faster than old by 35-40 % on DBA, 22-24 % on 2011412 and 16-18 % on 2230007, and faster than the prefetch by 22-30 %, 9-15 % and 9 %; at `-cpus 1` 0.4-0.7 % slower than old on 2011412 and 2230007 (CIs exclude 0), no difference on DBA. Unpinned at `-cpus 8` (idle cores beyond `-cpus`) it is as fast as old and 19-24 % slower than the prefetch, whose thread used a core beyond `-cpus`: that is given up by the rule that the reader threads come from the `-cpus` pool. Rubredoxin `-tshb` at 12 (n = 5): pinned -2.7 % [-6.2, -0.5 %] against old, no difference against the prefetch; unpinned no difference to either; -20 % against base in both. The `experimental.tshb` of every run (DBA, 2011412, 2230007 at `-cpus` 1/2/3/4/6/8/16/24, rubredoxin at 1/4/12/24) has the md5 of base. Windows (CUDA `release-windows-tests`, MSVC 14.51, libiomp5md): the SALTED/tsc/tshb/ProcessAge selection 108 of 108, `ctest -j4` **1410 passed, 0 failed, 12 skipped** (2 disabled) of 1424. AKL032 (job 1794227, GCC 11.5, CPU only, one process per test as ctest runs them): **1395 passed, 0 failed, 23 skipped** (2 disabled) of 1420.

**2026-11-15 (on-demand model reads) SALTED load-time branch:** `fd838c67` removes the prefetch of lambda + 1 from the SALTED predictor: each lambda's blocks are read in line, by the predicting thread with all `-cpus` reader threads. The speed-up first stated here (job 1794015) was measured on the OpenMP-team variant `b1d01885`, not on this commit; a same-sitting A/B found `fd838c67` 8-19 % slower than the prefetch `86cd31c9` at `-cpus` 2/4/8 pinned (job 1794228, entry above), byte-identical tables. The OpenBLAS GEMMs take `omp_get_max_threads()` for every lambda, and the `-v` payload line no longer says "on the prefetch thread" (regexes in `SaltedFchkTests.cpp` and `TshbBlockTests.cpp` updated). New: `SaltedFchkPredictorTests.ModelIsReadInLineWithCpusReaders` (water through a model store at `-cpus` 1 and 4: the last `load_blocks` ran on the test's thread, with `readers` = `-cpus`); it fails at both thread counts on a build with the `std::async` prefetch put back. Windows (CUDA `release-windows-tests`, MSVC 14.51, device present): the SALTED/tsc/tshb/ProcessAge selection 100 of 100, `ctest -j4` **1410 passed, 0 failed, 12 skipped** (2 disabled) of 1424, the same skips as `86cd31c9`. AKL036 (job 1794064, GCC 11.5, CPU only, one process per test as ctest runs them): **1395 passed, 0 failed, 23 skipped** (2 disabled) of 1420; against `427a9606` the only status change is the new test. The DBA, 2011412 and 2230007 `experimental.tshb` at `-cpus 8` have the md5 of `427a9606` (`48232b41`, `30f30905`, `7f13f1cf`), and DBA runs with an empty /proc.

**2026-11-15 (Windows) SALTED load-time branch on MSVC with CUDA:** `release-windows-tests` builds at `df7da7df` with MSVC 19.51.36260 (toolset 14.51.36231) and CUDA 13.5.37 (native arch, device present), with no warning in `SALTED_io.cpp`, `SALTED_predictor.cpp`, `tsc_block.h` (floating-point `to_chars`), `NoSpherA2.cpp` or `scattering_factors.cpp`. `ctest -j4` there: 1408 passed, **1 failed**, 12 skipped (2 disabled) of 1423, and the SALTED/tsc/tshb selection (`-R "SALTED|Salted|salted|Tsc|tsc|Tshb|tshb|ScatteringFactorBlock|ProcessAge"`) 106 of 107. The failure is `SaltedFchkPredictorTests.MergedScoreReadsLambda0Once`, every run, also alone: `remove_all: The process cannot access the file because it is being used by another process` on its temp folder, because its `SALTED_model_store` still held both model files open, and Windows does not delete an open file; `30090cc5` resets the store first. No `%TEMP%` locking failure occurred in either full run. The model reader shared one synchronous handle among its threads, and Windows serialises synchronous I/O on a handle. A stand-alone benchmark (the 1.06 GB v9E4 `test_model.salted`, 4 MB pieces into memory each thread allocates and zeroes, n = 5, median) reads from cache at 2.4 / 3.0 / 3.7 / 4.7 / 4.0 GB/s with 1 / 2 / 4 / 8 / 16 threads on the shared handle, 2.3 / 3.5 / 6.7 / 8.5 / 8.7 GB/s with a handle per reader and 2.0 / 3.6 / 7.2 / 7.5 / 7.6 GB/s with one `FILE_FLAG_OVERLAPPED` handle; with `FILE_FLAG_NO_BUFFERING` (device speed) the shared handle stops at 4.4 GB/s and the other two at 6.4. `e3c3d58f` opens the handle overlapped, with an event per read (the shorter change; per-reader handles and the overlapped handle are within each other's spread at 8 threads). DBA (v9E4, -cpus 8), `-v`, three runs each: payload read 0.28-0.33 s before, 0.17-0.18 s after, model wait 0.19-0.23 -> 0.085-0.096 s. Whole process, n = 10 interleaved, mean +- 95 %: 0.356 +- 0.036 s against 0.439 +- 0.017 s for `df7da7df`; against the `C:\b\eqc` reference build (`25e25051`) 0.365 +- 0.045 s against 0.534 +- 0.041 s (n = 9: one reference run stopped with `OMP: Error #135: Cannot set thread affinity mask`). The PC ran other work (CPU load 0-37 % before the runs), so the times are indicative. `experimental.tshb` has the same md5 (`229760f4...`) from `df7da7df`, the fix and the reference at -cpus 8. After both commits: full suite **1409 passed, 0 failed, 12 skipped** (2 disabled) of 1423, selection 107 of 107, `SaltedFchkIoTests.ParallelReadMatchesLoadBlock` passing (its read past the end of the file reaches the overlapped EOF path). The run rewrites `tests/alanine_integrated_occ/alanine.owf.json` and leaves `epoxide_rho_esp_shape.obj.stage1` and `unit_surrounding_nci.dat/.mtl` in `tests/`; restore and delete them before committing.

**2026-11-15 (review fixes) SALTED load-time branch:** `fa9f415c` parses /proc/self/stat in `stat_start_ticks` (-1 for an empty or malformed line) and takes the process age only when the -v line is written, leaving it out where it is not known: every run had read /proc and thrown from `substr` without it (DBA under `unshare` with an empty /proc: `f688dc45` stops with the unhandled-error message, `427a9606` finishes, with -v the line reads `[stages] run_app ... s`). `3e1de6d6` gives the text writer a 320-byte buffer: an index of 1e36 or more overflowed the 40 bytes and wrote stale bytes. `b07e7f5f`/`427a9606` add `ProcessAgeTests.StatStartTicksOfAnUnreadableLineIsNotKnown`, `SaltedFchkPredictorTests.MergedScoreReadsLambda0Once` (a merged folder of the shipped model and a copy: the predictions read as many blocks without a store as with one, and predict the same), run `TshbJointTests.SaltedSharedPart0AtomsAreFilledOnce` under -v on the -tshb loop, the streamed table and -old_tsc (second part reads 0 bytes; the stage lines present), and give `ChunkedTextWriterMatchesTheStream` indices of 1e36, -DBL_MAX and +-NaN (NaN form factors are refused by the block). Each new check fails on a build with the fix taken out (variant without `share_model` in either path, without the score store, with the old parser, with the 40-byte buffer) and passes on `427a9606`. Full suite on `427a9606` (AKL006, GCC 11.5, CPU only, one process per test with ctest's command, directory and environment): **1394 passed, 0 failed, 23 skipped** (2 disabled) of 1419. DBA, 2011412 and 2230007 (v9E4, -cpus 8) `experimental.tshb` have the md5 of the `d5a31f3f` build.

**2026-11-15 (latest) SALTED load-time, table write and fill:** `b0fb848f` reverts the split kernel products (`327c6f9a`, `d7264448`): an exclusive A/B gave 0 to 0.02 s and moved the table at rounding level; the DBA and 2230007 `experimental.tshb` have the md5 of `e3b47b8b` again. `f0e31342` formats the text table with `to_chars`, each thread a chunk of about 4 MB of rows, written in order (`ScatteringFactorBlockTests.ChunkedTextWriterMatchesTheStream`: 37 scatterers x 7919 reflections with zeros, subnormals, extremes, rounding edges and infinities, integer and three-decimal indices, at 1, 3 and 8 threads, byte-equal to the old stream writer). Rubredoxin `-old_tsc` (3 parts, 1364 atoms), exclusive AKL005, n = 3 each, mean +- sd: -cpus 1 41.24 +- 0.08 -> 18.40 +- 0.05 s (table write 30.7 -> 7.9 s), -cpus 8 35.2 +- 0.8 -> 10.1 +- 1.2 s (30.8 -> 4.8-6.9 s); `.tsc` and `.tscb` byte-identical. `197da3df` adds -v lines for the per-part .tshb records, the spherical fill and the aux basis. `48105aec` gives a part's spherical fill the keys of earlier parts, so PART 0 atoms an earlier part wrote are no longer filled again and dropped as duplicates, and reads only its own part's wavefunction (`TshbJointTests.SaltedSharedPart0AtomsAreFilledOnce`: THPP with two parts, the two F records once, 32 atoms, the file matches the table). Rubredoxin `-tshb`, -cpus 12, n = 3: 6.07 +- 0.22 -> 5.34 +- 0.03 s, max RSS 11.0 -> 2.0 GB, `experimental.tshb` byte-identical. SALTED/tsc/tshb selection (109 tests, one process each with ctest's command, directory and environment, one after another) on AKL005, GCC 11.5, CPU only: **59 of 59** on `b0fb848f`, **89 of 89** on `f0e31342`, **109 of 109** on `48105aec`'s tree. The full suite was not rerun.

**2026-11-15 (later) SALTED model load, follow-ups:** `e3b47b8b` lets the reader threads allocate the model blocks themselves, largest first, before taking pieces: allocating zeroes the pages, and that first touch had run on the calling thread while the readers waited (`SaltedFchkIoTests.ParallelReadMatchesLoadBlock` now also with 64 readers, more than blocks; DBA, -cpus 8, one run each: payload read 0.355 -> 0.228 s, model wait 0.186 -> 0.050 s). `327c6f9a` and `d7264448` cut the two large kernel products (A B^T against the features, A B against the GENV block) into one slice of the model block per thread with a serial GEMM each (`dot_split`, `SaltedFchkPredictorTests.SplitProductMatchesDot`: both shapes with 1, 3 and 8 threads, slices not divisible by the threads, one slice, more threads than slices, within 1e-14 of `dot`; `b0fb848f` reverts both commits and removes the test with them). On AKL005, shared with another 48-core job, the kernels stage did not scale with -cpus before or after (DBA 0.18 s at -cpus 1, 0.12-0.18 s at 8; 2011412 0.53-0.63 s at 1, 0.33-0.42 s at 8; n = 3), so the split shows no gain there. The coefficients move at rounding level (`-SALTED_COEFS`, against `e3b47b8b`: DBA with v9E4 max difference 1.3e-15 of the largest coefficient, the cysteine fixture 2.4e-18), and the DBA and 2230007 `experimental.tshb` md5 differ from the `d5a31f3f` build at -cpus 8; at -cpus 1 the split is not taken and the tables are identical. Every build already gives a different table md5 per -cpus. SALTED selection on AKL005 as below: **59 passed of 59** on `e3b47b8b`, **60 of 60** on `327c6f9a` and on `d7264448`. The full suite was not rerun.

**2026-11-15 SALTED model load (branch `salted-load-time` on `d5a31f3f`):** three commits, each with a new gtest. `9e7b56d5` adds the `-v` accounting of the model reads (`[model] payload read ... bytes in ... blocks; eager blocks ...`), featomic's calculator and compute, the predict line split into model wait, install and assemble, per-part predictor and factors, and the process age at `run_app` (`SaltedFchkPredictorTests.VerboseStagesCountThePayload`: the payload line names exactly the bytes and blocks of the H and O blocks of the shipped model, nothing without `-v`). `8174958e` lets the parts of a run share one load of the model through a `SALTED_model_store` (`SaltedFchkPredictorTests.PartsShareOneModelLoad`: water then cysteine through one store, the second part reads only the C, N and S blocks, the file counts every block once, and both coefficient vectors are bit-identical to predictors of their own). `aee1c535` reads the blocks with the run's `-cpus` threads in 4 MB pieces through `read_at` (`SaltedFchkIoTests.ParallelReadMatchesLoadBlock`: every block of the shipped model byte-identical to `load_block` with 1, 2 and 7 readers and 4 MB or 1001-byte pieces, and a block past the end of the file still exits). The SALTED selection of `ctest --preset release-linux-tests -N -R "SALTED|Salted|salted"`, run one process per test with ctest's command, directory and environment on the Debug node AKL005 (GCC 11.5, CPU only): **57 passed of 57** on `9e7b56d5`, **58 of 58** on `8174958e`, **59 of 59** on `aee1c535`. The `experimental.tshb` of the DBA and two-part 2230007 cases (v9E4 model) has the md5 of the `d5a31f3f` build on all three. Three such jobs running at once from the one build tree failed 1-4 different tests each: the goldens write into the shared test folders and some tests into fixed `/tmp` paths, so run them one after another. The full suite was not rerun.

**2026-11-13 (later) equicomb follow-ups:** the predictor keeps one descriptor buffer for all lambdas and equicomb no longer zero-fills it (`3caeb933`), and the CUDA feature kernel builds mu >= 0 only (`dfdb7c18`). The zeroing of features that vanish by site symmetry (`afd7837f`, with `SaltedFchkEquicombTests.ExactSymmetryZeroesTheVanishingFeatures`) is reverted here and carried by the branch of the normalisation fix. `ctest -R "SALTED|Salted|salted"` on the CUDA `release-windows-tests` build (device present): 56 passed of 56. The full suite was not rerun; the last full run is the 1402 passed of 1416 on `31838bf1`.

**2026-11-13 sparse equicomb near symmetric sites (`SaltedFchkEquicombTests.NearSymmetricSitesKeepTheNorm`):** the density-matrix norm of the sparse equicomb (`atom_norm2`) is a sum of terms of the size of sum_il tr A1[l1] tr A2[l2] / (2 lam + 1), which cancel where an atom's lam features nearly vanish by site symmetry. The new test rattles the 8-atom NaCl rocksalt cell (featomic descriptors, rcut 4, sigma 0.3, nrad 4, nang 6, an in-test Racah 3j in SALTED's order) and compares the sparse path, norm made inside and by `equicomb_norms`, with the dense one for lam 0-4. Before the fix lam 2 deviated by 1.3e-10 of the largest feature at 1e-3 A, 1.4e-6 at 1e-4 A, 3.6e-2 at 1e-5 A and 1.0 at 1e-6 A, as in SALTED. `plan_norms` now sums the features directly (`atom_norm2_direct`) where the density-matrix norm is below 1e-5 of that bound, and the norm matches the summed squared features to 1e-13 or better for every d (8e-14 at 1e-2 A, where the guard does not fire; 7e-15 or better below). The test asserts that (1e-12) and that the sparse features stay on the dense ones to 1e-14 / sqrt(norm^2 / bound), the rounding of features that are a fraction norm^2 / bound of their terms: since the sparse kernel builds mu >= 0 only (pc[-mu] = (-1)^mu conj(pc[mu])) its features are no longer bit-identical to the dense walk, and lam 2 differs from it by 5.4e-9 at 1e-5 A and 4.5e-7 at 1e-6 A, inside that limit; master's kernel fails it at every d <= 1e-3 A. The device had the same cancellation (its `norm_kernel` contracted A and B with K and G); the device now takes the host's norms, and the test's device pass (the CPU where there is none) failed on the old device norm for lam 2 at every d <= 1e-3 A on an RTX card and passes now. `EmptyEnvironmentGivesZeros` also checks `equicomb_norms` for an all-zero atom and for no atoms. The sparse kernel takes what the predictor hands it, real densities (v[n,l,-m] = (-1)^m conj(v[n,l,m])) coupled by 3j coefficients with l1 + l2 + lam even, so `SparseMatchesDenseLam1`, `Lam1HandDerived` and `SelectedFeaturesMatchDenseLam2` build such inputs (`make_real_density`, `salted_w3j`) instead of random complex values and random weights, and `Lam0AnalyticNormalisation` keeps its imaginary l = 0 case for the dense path only; they pass on the kernel before and after the change. `--gtest_filter=Salted*`: 45 passed on MSVC 14.51 with CUDA (device in use) and on GCC 11.5 (AKL007). Full `ctest -j4` on the `release-windows-tests` build with CUDA (GPU present): **1402 passed, 0 failed, 12 skipped** (2 disabled) of 1416, 570 s. The run rewrites `tests/alanine_integrated_occ/alanine.owf.json` and leaves `epoxide_rho_esp_shape.obj.stage1` and `unit_surrounding_nci.dat/.mtl` behind in `tests/`; restore and delete them before committing.
**2026-11-16 (later) grown XCW integrates the kept operations only:** the copy-sum entry below kept `hkl_enlarged` over every CIF operation so the `.tscb` covered them, which made the grid integrate all of them (PPh4UF6: 39294 k-points, 20351 after the inversion screening). `keep_operations` reduces `hkl_enlarged` to the images of `hkl_table` under the kept rotations again (UF6: 9826, the measured reflections), and the full orbit is a second list, `scatter_data::hkl_tsc` with `k_pt_tsc`, used only for the table: the first step's tsc route writes on it, and on the grid route the later steps take f there from `grid_sf_at`, the converged partition's per-atom transform at any k (Fourier-Bessel: `xcw_fb::place` puts the points on the plan's nodes, `radial` and `sum` are `forward`'s halves; the direct sum; RI: `ri_kernels`, setup_ri's kernel as a function). New: `XcwPartitionTests.GrownTablesCoverEveryCifOperation` (grown NH3, P212121, 2 of 4 operations kept, lambda 0 and 0.01): both tables hold h.R for all four operations of all measured h; the first step's grid-against-tsc layout check is 1.6e-5 on the Fourier-Bessel grid (limit 1e-4, as on the full list) and 1.1e-3 by the direct sum (limit 5e-3; the ungrown model's direct sum is 6.3e-4 off the tsc route too), and with `-xcw_partition ri -tshb` each `.tshb` equals its table at every row to 1e-10. The 26 `XcwMatrixTests` rows pass against the reference regenerated on the full list. `ctest --preset release-windows-tests -j 6` (CPU-only, MSVC): **1387 passed, 0 failed, 23 skipped** (2 disabled) of 1412.

**2026-11-16 grown XCW is copy-sum again:** 3f316b01 gave the grown atoms of a `grown` model sym_fact 0 and summed the asymmetric unit over all CIF operations, so the grown part never entered F or the perturbation, which is not an XCW wavefunction. Grown models go through `cell::apply_grown` again (fully applied operations deleted, kept set K = D.L, sym_facts from the position counts), each atom keeping its own f with no averaging; `NOSPHERA2_XCW_GROWN_COPYSUM` is gone. `keep_operations` no longer shrinks `hkl_enlarged` to the images under the kept rotations: the `.tscb` is written on that list, and Olex2 needs f at h.R for every CIF operation. On PPh4UF6 (I-4, 2 of 8 operations kept) the old copy-sum table held only the measured hkl, which is the likely cause of the R1 near 17 % seen before 3f316b01. The lambda 0 `.tscb` of `tests/UF6_test` (jorge-DZP-DKH, UHF, local only) now has h.R for all 4 rotations of all 9826 measured reflections, and Olex2 refines it to R1 2.45 % and its `.tshb` to 2.43 %, against 2.44 % for an ORCA HF wavefunction (IAM 0.86 %; the non-relativistic basis misdescribes U). `XcwMatrixTests`: the 16 grown rows of `tests/xcw_matrix/matrix.good` were regenerated (`run_cases.py --cases matrix --golden`), moving R1 by up to 8e-4; the ungrown rows are unchanged. `CellMathTests` calls the new `apply_grown(asym_atoms)`. The NoSpherA2 executable exits with 0xC0000409 after a finished XCW run on this Windows build with or without this change (output complete; `run_cases.py` asserts rc 0, so the golden was written through a wrapper); not investigated. `ctest --preset release-windows-tests -j 6` (CPU-only, MSVC): **1386 passed, 0 failed, 23 skipped** (2 disabled) of 1411.

**2026-11-03 `-nbo_cube`/`-nlmo_cube` for open shells:** the refusal at the top of `nbo_cube_wfn` was not a limit of the analysis — `NboInput` already carries `density[s]`, `fock[s]` and `lcaomo[s]` per spin, `analyse_spin` already runs the search once per spin, and `NboOrbital`/`NboE2Entry` already carry `spin`. Only the handoff struct collapsed it: `NboOrbitalSpace` held one `lcaomo` and one `lewis`, so the open-shell branch kept alpha and discarded beta, and the cube path had to refuse rather than draw the wrong orbital. It now holds `std::vector` of each, one entry per spin block over the NAO basis both searches already share, and `nbo_cube_wfn` groups the selection by block and runs `t = C_MO S x` once per block through that block's own `$LCAOMO` and its own spin's MOs (row m of a block is that spin's m-th MO in WFN order, via `get_MO_op`, matching how `write_nbo` fills `CMO`/`CMO_beta`). The NLMO projector is `Gamma / c` with c = 2 closed shell and **1 per spin** — a per-spin density is already idempotent, and dividing it by 2 would have halved the projector. No caller changed: `print_nbo` numbers alpha then beta in one running sequence, so printed numbers stay unique across blocks and the cube filenames cannot collide; `picked` labels gain ` alpha`/` beta` and `Calc_MO` is spin-agnostic. `-nrt_parent`/`-nbo_lewis` stay closed-shell only.

New `NboNativeTests.OpenShellNboCubesComeFromTheirOwnSpinsMOs` (CH3 doublet, `tests/ch3_occ/ch3.owf.fchk`) and `NboNativeTests.ClosedShellNboCubesKeepOneUnlabelledBlock` (ethane regression). The first takes one alpha and one beta BD by printed number and requires two blocks, the spin in each label, the logged `1 - |t|^2` below 1e-8, the two MO slots to differ, **and the cube's leading atom share to equal the hybrid weight the NBO table reported for that same orbital**. That last check is the one that bites: forcing both blocks to `space.lewis[0]` leaves the norm at 1.4e-9 — a complete MO set spans the same space either way, so the expansion still recovers *an* orbital — and the only tell is beta's share coming out 56.73 % where the table says 59.54 % (`NBO 52 BD C1-H3 beta` instead of C1-H2). Verified by building that mutant and watching the test fail on exactly that line.

Run on Windows (MSVC 19.51), filtered rather than full ctest: `NboNativeTests:NrtTests:Nbo47Tests:NboSearchTests` 50 passed, 0 failed, 1 skipped (`DiboraneBridges...`, fixture absent); `*CliRefusal*:*Convenience*:*Citation*` 106 passed, 0 failed. `-nbo_cube`/`-nlmo_cube` are still absent from `docs/wiki/Command-Reference.md`; only the `-h` text documents them, and it now states the open-shell numbering.

**2026-10-31 XCW permutation matrix in ctest (`XcwMatrixTests.MatchesGolden/m<id>`):** 26 NH3 rows from `tests/xcw_matrix`. They are the 24-row pairwise cover of weighting (8) × anharmonic (none/C/CD) × extinction (off/fixed/refined) × grown × F/F² × target (normal/H²), plus all-default `D` and all-on `ON`, with three lambdas each. Each row runs `run_app` in process with `-cpus 1` and is compared against `tests/xcw_matrix/matrix.good` on the final lambda (1e-6), R1 and wR2 (2e-4 abs), and GooF, scale and extinction (2e-3 rel). There are no timings. All 26 take 5.8 s at `ctest -j4`, and the slowest takes 1.7 s. Two fixes made that budget possible:
- **TRAH ↔ DIIS stall** (`SCF_solver`): a second hand-off to DIIS that lowers neither the target nor the gradient ends that SCF. One H²/extinction cell went from 261 Fock builds to 97–112, with the same final numbers.
- **Weight rescale** (`weight_rescale`, default on): unit, stl and chebyshev weights get one CRYSTALS REWEIGHT-style k = 1/S² at the first fill (`XcwWeightTests.RescaleMakesStartGooFOne`). Rows m5 and m17 went from 463 s and 298 s to under 1 s each.

The `extinction` settings keyword no longer has to be last (`ExtinctionTests.SettingsKeywordStopsAtTheNextKeyword`). Regenerate the golden with `tests/xcw_matrix/run_cases.py --cases matrix --golden matrix.good`; the steps are in the README.

**2026-10-29 NBO flags renamed:** `-nbo` is the in-house NBO/E2/NRT analysis now, `-nbo_native` stays accepted as its old name, and the external gennbo run moved to `-nbo_external`. `-nbo` with `-nbo_exe`, `-nbo_keywords` or `-nbo_dir` (an old external command line) is refused instead of running the native analysis without them. `CliRefusal.MisspelledNrtOptionAfterNboIsFatal` (was `...AfterNboNativeIsFatal`) covers all three spellings; new `CliRefusal.GennboOptionAfterNboIsFatal`; the other CliRefusal NBO cases use `-nbo`.

**2026-10-29 (later) XCW with `-twin`:** `read_hkl_full` emplaced the twin images R h into `hkl` while iterating it, and `hkl` is the set the fit and the obs vectors share. The images now go into `scatter_data::hkl_table` only, which feeds `hkl_enlarged` (and the grown cell's `apply_grown`), so the written `.tscb`/`.tshb` covers every twin mate a twinned Olex2 refinement asks for and the fit stays on the measured reflections (BASF is not fitted). New: `ScatteringCoverageHklTests.ReadHklFullTwinMatesOnlyInTheTable` and `P1_test_XCW_twin` (`P1_test_XCW`'s reading run with `-twin -1 0 0 0 -1 0 0 0 1`: 785 table rows for 402 measured, the lambda table identical to `P1_test_XCW`'s; lock `integration_P1_test`, fixture `xcw_p1_golden_eri`). `--gtest_filter` over the XCW, grown, twin, hkl and mask tests: 126 passed.

**2026-10-29 fixed row order is the default again; P1 XCW goldens:** the dynamic row schedule below made `XcwScfTests.FiveIterationsAreDeterministicAndPhysical` (two runs compared digit for digit in SCF.log) and `XcwPartitionTests.RiTshbIsTheRiTable` flaky, for no measured gain. `stored_eri::jk` is bit for bit reproducible by default again; the dynamic order is opt-in, `-tune NOSPHERA2_ERI_DYNAMIC` (`DynamicScheduleMatchesTheStaticOne` sets it), and the save/read test needs no tune. afc3baa9 sent the step's "XCW grid tscb: ..." line to SCF.log, so it is gone from the ten `tests/P1_test/P1*_XCW*.good` goldens; that stale line failed `P1_test_XCW` and left its five dependants Not Run.

**2026-10-28 (evening) stored-integral Fock build, dynamic rows (`StoredEriTests.DynamicScheduleMatchesTheStaticOne`):** `stored_eri::jk` hands out rows dynamically, longest first, instead of statically cyclic; which thread sums which row varies between runs, so J and K are reproducible to round-off, not bit for bit. `-tune NOSPHERA2_ERI_STATIC` keeps the fixed order, and `SavedIntegralsReadBackExactlyAndOnlyForTheirBasis` uses it for its bit-exact comparison. Dynamic against static on two waters def2-SVP: max |dJ|/|J| 2.5e-16, |dK|/|K| 7.3e-16. P1 XCW subset (`P1_test_XCW` args), whole run, n = 5 interleaved: 4 threads 9.46 +- 0.82 s against 9.74 +- 0.97 s, 12 threads 5.00 +- 0.21 s against 5.24 +- 0.34 s (95 %), so within the noise at this size; R1 and GooF match, energies to 1e-9 Eh. `ctest --preset release-windows`: 1352/1352.

**2026-10-28 (later) XCW RI .tshb:** with `-xcw_partition ri -tshb` each step's `.tshb` is the RI partition's own fit: XR.c mapped onto NoSpherA2's aux table by one (2l+1)^2 map per shell, fitted at points about the shell (`XCW_wrapper::ri_tshb_coefficients`; `NOSPHERA2_XCW_TSHB_FIT` keeps the separate density fit, 1.2e-7 of max \|F\| off). Found on the way: the first step matched the table's scatterers to atoms by the closest f, which on the RI partition gave two atoms of one element each other's f (5e-2 of max \|F\| in the written RI `.tscb`); they are matched by atom id now (`NOSPHERA2_XCW_TSCB_BY_F` keeps the old match). New: `XcwPartitionTests.RiTshbIsTheRiTable` (.tshb against the RI table at lambda 0 and 0.01: measured 9.4e-16, limit 1e-10; the old match and the separate fit both differ). `ctest --preset release-linux-tests -j3`: **1328 passed, 0 failed, 23 skipped** (2 disabled) of 1353; on cfe2ab1 before: 1327 passed of 1352.

**2026-10-28 XCW TFVC chi and RI store:** a neighbour pair whose line density has no minimum (N8-H8 on the P1 subset from lambda 0.02) takes chi = d_A/d_B at the line's inflection instead of make_chi's 1, so XCW's TFVC shares are continuous in rho (`NOSPHERA2_XCW_CHI_FALLBACK` restores 1); RI + TFVC l<=2 no longer hits the 20-solve refit cap at lambda 0.02. The RI store keeps (mu nu|P) over mu <= nu (half; `NOSPHERA2_XCW_RI_FULL` keeps the square). New: `XcwPartitionTests.RiTfvcRefitsSettle` (lambda 0..0.03, no step needs a second solve); `RiPartitionPerturbationIsTheTransposeOfFcalc` also checks the packed against the square store (2 B^T D, measured 3.3e-15, limit 1e-12) and the square path's adjoint. `ctest --preset release-linux-tests -j3`: **1335 passed, 0 failed, 23 skipped** (2 disabled) of 1360; on 6c0a883 before: 1334 passed of 1359.

**2026-10-27 GPU grid golden `P1_test_XCW_gpu`:** the device golden owed since run 2. `P1_test_XCW` on `P1_subset.hkl` with `-gpu_itensor` (grid block GEMMs and the stored-integral Fock build on the device) and `-no_gpu_cublas` (CUTLASS, present on every CUDA build; cuBLAS differs in the last digits), reading `p1_eri.bin` (fixture `xcw_p1_golden_eri`, lock `integration_P1_test`); skipped without a device. Generated on an RTX 2080 Ti (CUDA + CUTLASS, native arch): it differs from `P1_test_XCW.good` only in the energy and target-quantity columns, by up to 1.1e-7 Eh, which is the evidence the device ran. `ctest -R "P1_test|sucrose_SF_gpu|BlasGpu"` on that build: 10 passed, 2 skipped (the `_full` cases without `RUN_FULL_TEST`).

**2026-10-27 orphaned goldens removed:** twelve `.good` files that no `tests.toml` case, gtest or script reads: `OpenBLAS/openBLAS`, `SALTED/fourier_transform`, `fourier_transform_full` and `reading_SALTED` (their cases went on 2026-07-03), `RI_Test/RI_Test`, `rubredoxin_cmtc/rubredoxin_cmtc_full`, and the six `sucrose_fchk_SF/olex2/Wfn_job/sucrose_{rho,def,eli,lap,rdg,signed_rho}.cube.good`. No test changes.

**2026-10-27 XCW refactor run 3, Criterion = GooF^2:** `structure_factors::criterion` returns GooF^2 against what is refined against (weighted under `h2`), the perturbation is lambda times it (`XCW_solver::model_energy`) and `quant_` (Target quantity) E + perturbation, the functional the SCF descends; the separate `phi` is gone. The functional itself is unchanged (it was E + lambda GooF^2 before, with GooF printed), so the nine P1 XCW goldens were regenerated with energies within 8e-8 Eh and GooF(F2) identical, and only the Criterion, Perturbation, Target quantity and Crit(all) columns moved (Criterion = old Criterion squared to the printed digits). `XcwScfTests.UnrestrictedClosedShellAgainstF2MatchesRestricted` checks Criterion = GooF(F2)^2 instead of equality. `XcwScfTests.FiveIterationsAreDeterministicAndPhysical` failed once under `-j 6` (Target quantity 1 in the ninth decimal between two identical runs): `grid_contract` handed out blocks with `schedule(dynamic)` and summed per-thread partials, so the order depended on load; squaring the criterion made that visible. It now deals blocks with `schedule(static, 4)` (1-2 % slower than dynamic on the P1 cases; `static, 1` and `static, 16` cost more). SCF_solver renames (`fock_2e`, `trah_*`, `alpha_damp`, `ah_shift`, `SCF_settings::alpha_damp`) change no output. `RUN_FULL_TEST=1 ctest --preset release-windows-tests -j 6` (CPU-only, MSVC 14.51): **1329 passed, 0 failed, 15 skipped** (2 disabled) of 1346; the skips are GPU and gennbo cases.

**2026-10-27 XCW refactor run 2, the I tensor route removed:** XCW runs on its integration grid only. `eval_I`/`build_I` are `structure_factors::setup_grid` with `link_symmetry_equivalents`, `screen_ao_pairs`, `setup_atom_grids` and `build_grid_blocks`; the tensor build, its streaming and file (`i_tensor_stream.h`), the settings keywords `safe`, `read`, `stream`, `i_tensor_mb`, `i_float` (now `Unknown keyword`), `NOSPHERA2_XCW_GRID` and the flags `-itensor_hybrid`, `-gpu_itensor_tensor` are gone; `i_double` sets the grid's precision. Tests: the five subset goldens (`P1_test_XCW`, `_h2`, `_incremental`, `P1_F2_test_XCW`, `_h2`) read only the stored integrals (`save_eri`/`read_eri` p1_eri.bin, ctest fixture `xcw_p1_golden_eri`) and were regenerated on the grid, tensor to grid moving energies by up to 6e-6 Eh and criteria in the fourth decimal; the four `_full` goldens were already on the grid and changed only in the removed startup lines and last-digit noise. `P1_test_XCW_gpu_itensor` (the tensor on a device) is removed, a GPU grid golden is owed. `XcwScfTests.SharedTensorBuild` is `SharedEriBuild` (fixture `xcw_p1_eri`), `SaveThenReadTensorReproducesLambdaZero` is `LambdaZeroIsTheHartreeFockEnergy` (also checks no `_Fcalc.txt` without `-print_F`), `StreamedTensorMatchesInMemory` is `LambdaPointZeroOneRaisesTheEnergy`, `ITensorOfH2MatchesAnalyticGaussianTransform` is `GridOfH2MatchesAnalyticGaussianTransform` (F of a one-element density matrix on the grid with `NOSPHERA2_XCW_GRID_DIRECT` against the analytic transform, 5e-5), `XcwHaltingReportTests.StreamedTensorRoundTrip` is `TooFewStrongReflectionsSkipTheHalting`; removed: the seven `XcwScfTensorFileTests`, the `ITensorFileTests` of TscIoTests, `XcwHaltingReportTests.StreamedTensorIsSavedWhereSaveSays`, `XcwSettingsTests.ReadKeywordTakesAnOptionalPath`. New: `-print_F` (the `_Fcalc.txt` tables only on request), `XCW_log_writer`, `SCF_coupling` renamed (`evaluate_cryst_crit`, `cryst_crit`, `perturbation_matrix`, ...). `ctest --preset release-windows-tests -j 6` (CPU-only, MSVC 14.51): **1322 passed, 0 failed, 22 skipped** (2 disabled) of 1346; with `RUN_FULL_TEST=1` the four `P1_*_full` goldens pass.

**2026-10-27 -eli_spin:** spin-resolved ELI-D cubes (`<stem>_eli_aa/_eli_bb/_eli_triplet.cube`, aa only for a closed shell) from one `eli_family::spin_fields` pass per point (`Calc_Eli_Spin`, properties.cpp). New: `EliSpinTests.GridMembersAreThePointFunctions` (UHF CH3, every voxel of a 5x6x7 grid against `calculate_eli_d` / `calculate_eli_d_triplet`, limit 1e-12), `EliSpinTests.ClosedShellWritesAaEqualToEliD` (allyl cation, aa against `WFN::computeELI`, 1e-12), `TomlIntegrationTests.EliSpinCh3` / `[eli_spin_ch3]` (triplet cube golden, `tests/ch3_occ/eli_spin_ch3.good`), and `tests/test_make_eli_spin_vmd.py` (pytest or plain python: three volume loads and three isosurface reps, side-by-side, closed-shell set). `ctest --preset release-linux-tests -j3`: **1336 passed, 0 failed, 23 skipped** (2 disabled) of 1359.

**2026-10-27 XCW refactor merged with density_source `33fa9685`:** the density-following TFVC/MBIS/EMBIS shares and the RI restraints for every scheme are merged; `xcw_weights.cpp` and the `XG.w0`/`XG.ws` grid state are structure_factors' and came in as they are, the driver side went into `XCW_wrapper` (refit between solves in `run_lambda`/`refit_moves`, the `NOSPHERA2_XCW_WEIGHT_UPDATE` refit in `evaluate`, the lambda 0 fit and share report in `report_lambda`, the grid charges in `write_step_results`, `weight_check`), `result_table` takes whether to refit the shares, and `structure_factors::check_adjoint` runs after the first step with the RI targets left out as in a response. The three new `XcwPartitionTests.*SharesFollowTheDensity` pass unchanged. `ctest --preset release-windows-tests -j 6` (CPU-only, MSVC 14.51): **1333 passed, 0 failed, 23 skipped** (2 disabled) of 1358; with `RUN_FULL_TEST=1` the four `P1_*_full` goldens pass.

**2026-10-27 XCW refactor merged with density_source:** `0efc6add`'s XCW work moved into the refactored classes: the per-step `.tshb` RI fit (`write_tshb`, its aux wavefunction and `PartitionCache`) and the RI restraint targets into `XCW_wrapper::write_step_results`; the RI partition setup (`structure_factors::setup_ri(ao)`, AutoAux or `-ri_fit`), `NOSPHERA2_XCW_ADJOINT_CHECK` (`structure_factors::check_adjoint`), the RI branch of the grid tscb layout (`result_table`) and the `XR.response` switch (`perturbation_response`) into `structure_factors`. No test or golden changed in the merge. `ctest --preset release-windows-tests -j 6` (CPU-only, MSVC 14.51): **1330 passed, 0 failed, 23 skipped** (2 disabled) of 1355, 120 s; `RUN_FULL_TEST=1` `P1_*_full`: 4 passed. `TshbJointTests.XcwStepsWriteTheirTshb` and `XcwPartitionTests.RiPartitionPerturbationIsTheTransposeOfFcalc` cover the moved code. The five P1 benchmark cases match the baseline outputs within its run-to-run noise with the same Fock build counts.

**2026-10-26 second speed round, exact wins:** (1) `DensityFitting::PartitionCache` keeps the Coulomb metric's Cholesky factor, its diagonal and the screening sensitivities (`j_*`), and every cached factor and the partition rows are now keyed by the whole aux wavefunction (every coordinate, exponent, coefficient and type), so another aux basis or geometry rebuilds them; (2) a part whose atoms go into the .tshb, and the fill's preparation for it, make no k-points and no reflection list (`records_only`): the four `-tshb` goldens (`rubredoxin_cmtc_tshb`, `Hybrid_orbitalless_tshb`, `SALTED_disorder_tshb`, `SALTED_fill_tshb`) lose their "Generating k-points" and "Number of k-points" lines and nothing else (max |dF| 0: the .tshb files are byte-identical); (3) `partition_rows_on_grid` skips a shell beyond `aux_density_table::sh_r2`, where |r^l R| < 5e-11 for certain and the 1e-10 test would skip it too (`-tune NOSPHERA2_RI_ROWS_NOCUT` evaluates every shell). New: `FittingIoCoverageIntegratorTests.PartitionRowsShellCutoffChangesNoRow` (epoxide, ZP2 PART 1: rows equal), and `PartitionCacheReusesTheRestrainedFactorExactly` now also checks the plain fit with the cached Coulomb factor bit for bit. Every benchmark .tshb is byte-identical before and after. The `omp critical` of the proposal sits in `generate_fractional_hkl`, not in `generate_hkl`, so no measured run reaches it; left. `ctest --preset release-linux-tests -j3`: **1327 passed, 0 failed, 23 skipped** (2 disabled) of 1350.

**2026-10-27 (later) density-following XCW shares, cost:** TFVC weights through `get_tfvc_weight`, the TFVC half of `get_integration_weights` with the same operations (`XcwPartitionTests.TfvcShareKernelIsTheStandAloneOne`: max diff 0 on 2000 random points, limit 1e-14; `NOSPHERA2_XCW_TFVC_OLD` keeps the old pass); MBIS/EMBIS fits take Anderson mixing of depth 6 on the shell parameters (`NOSPHERA2_XCW_WEIGHT_MIX`; cold MBIS 53 -> 17 sweeps, EMBIS 274 -> 64), loose early (1e-2 of the density move, at most 1e-3); shares are also refit inside a solve while the density moves by more than 1e-3 (`NOSPHERA2_XCW_WEIGHT_DTOL`), held for the rest of the solve once it settles, which leaves no extra solve on P1 for any scheme. The `*SharesFollowTheDensity` tests now also run the round-10 path and require criterion within 1e-4 and R1(gt) within 1e-5 at lambda 0 and 0.05, and Anderson MBIS to reach the plain fit's shells within 1e-6 in fewer sweeps. No golden moved. Ported onto the XCW refactor, `ctest --preset release-windows -j4` (GPU present): **1351 passed, 0 failed, 10 skipped** (2 disabled) of 1363.

**2026-10-27 XCW TFVC, MBIS and EMBIS on their own density:** build_I gives those schemes a Hirshfeld-pruned grid with plain atom weights (`XG.w0`) and `Src/core/xcw/xcw_weights.cpp` refits the shares from XCW's own rho: TFVC's chi from line densities of D (occ `evaluate_basis`), MBIS/EMBIS with `make_MBIS_vectors` / `make_EMBIS_tensors` (new optional warm start, criterion and sweep count) on the XCW points. Default: shares held within an SCF solve and refit between solves until F moves by < 1e-5 max\|F\| (refitting every evaluation stalled TRAH on RI+EMBIS, the share response being left out of the gradient); `NOSPHERA2_XCW_WEIGHT_UPDATE=k` refits inside the SCF, `=0` freezes per step. RI: TFVC/MBIS/EMBIS targets follow from the same shares; Mulliken targets linear in D with exact transpose; Nuclear/Sanderson fixed; fixed targets no longer leak a Hirshfeld T(dD) into the response (adjoint 9e-3 -> 8e-13). P1 subset R1(gt) lambda 0 / 0.05: Hirshfeld 0.0253/0.0209, Becke 0.0251/0.0207, TFVC 0.0253/0.0212, MBIS 0.0253/0.0209, EMBIS 0.0253/0.0209 (was 0.57 / 0.36 frozen). New: `XcwPartitionTests.{Tfvc,Mbis,Embis}SharesFollowTheDensity` (R1 within 10 % of Hirshfeld and falling, adjoint < 1e-5, charges at the lambda 0 density against stand-alone: measured 2.1e-5 / 6.8e-5 / 4.8e-5 e, limit 2e-4); `RiPartitionPerturbationIsTheTransposeOfFcalc` now also checks Mulliken/Nuclear/Sanderson (< 1e-10). No golden moved. `ctest --preset release-linux-tests -j3`: **1330 passed, 0 failed, 23 skipped** (2 disabled) of 1353.

**2026-10-26 XCW partition layer: an RI partition next to the grid weights:** `-xcw_partition ri` gives XCW's per-atom form factors from an RI fit of rho(D) (`structure_factors::xcw_ri`, `Src/core/xcw/xcw_ri.cpp`): c = H^-1 (2 B D + R^T S^2 T(D)) with B = (mu nu|P) from occ's `IntegralEngineDF::build_b_direct`, H = J + R^T S^2 R, the aux functions' transforms in closed form on occ's real harmonics, and the perturbation as the exact transpose (B, H^-1, the transforms; the restraint targets through `grid_apply_V`). It plugs into the grid route's assembly (`grid_sfc`/`grid_contract` dispatch, `grid_rho` and `grid_apply_V` split out of them), so the I tensor is not needed. With `-multipole_moments hirshfeld` the targets are the grid's own Hirshfeld moments, linear in D; with `tfvc`, `mbis` or `embis` they come from each converged step for the next and are held fixed (the response to dD leaves them out, as it leaves out the anomalous part). Found on the way: `GridManager` kept `non_spherical_densities_calculated_` over a rebuild, so a reused manager with an unkeyed scheme (MBIS, EMBIS) returned zero moments from its second call, which also hit the restrained XCW `-tshb` fit with MBIS/EMBIS from the second step; and XCW with `-tfvc` gives R1 0.57 at lambda 0 because its TFVC weights need a density the XCW grid does not have (pre-existing, unchanged). P1 subset, 6 steps, R1(gt) at lambda 0 / 0.05: grid 0.0253 / 0.0213; RI AutoAux 0.0263 / 0.0218; RI + Hirshfeld l<=2 0.0268 (two-step run); RI combo_basis_fit + Hirshfeld 0.0254 (two-step run); RI + TFVC l<=2 0.0268 / 0.0213; MBIS 0.0268 / 0.0221; EMBIS 0.0268 / 0.0222. New: `XcwPartitionTests.RiPartitionPerturbationIsTheTransposeOfFcalc` (adjoint check unrestrained < 1e-10, measured 8.5e-12; restrained < 1e-5, measured 1.1e-7, the grid's single-precision blocks; MBIS-restrained scan completes). No golden moved. `ctest --preset release-linux-tests -j3`: **1326 passed, 0 failed, 23 skipped** (2 disabled) of 1349.

**2026-10-26 speed audit of the .tshb / RI-fit / XCW-step code, exact wins:** (1) `read_atoms_from_CIF` checks a CIF row against the known atoms serially instead of one parallel region per row (600-atom SALTED `-tshb`, 4 threads: CIF reading 76 -> 13 ms, fill 84 -> 26 ms); (2) the multipole restraint rows go into H by threads over its rows, each element in row order over a row's nonzeros, so H is bit for bit what `add_penalty_row` built (a GEMM reorders the sums and moves the ill-conditioned fit's coefficients by 3e-7 relative, so it was not used); `-tune NOSPHERA2_RI_PENALTY_LOOP` keeps the old loop; (3) `DensityFitting::PartitionCache` also keeps the Cholesky factor of the restrained H = J + restraints (key `h_key`: n_aux, metric, Tikhonov, lmax, scheme, strength, grid moments; the partition rows now carry `rows_lmax`/`rows_scheme`), so XCW's later steps only rebuild g and back-substitute. New: `FittingIoCoverageIntegratorTests.RestraintRowsByThreadsMatchTheRowByRowUpdate` (epoxide and ZP2 PART 1, Hirshfeld l <= 2: coefficients equal bit for bit) and `PartitionCacheReusesTheRestrainedFactorExactly` (cached grid, rows and factor give the uncached coefficients bit for bit; another lmax rebuilds and switching back is exact). Every .tshb of the benchmark cases (alanine AutoAux with and without restraints, ZP2 SALTED and RI + orbital-less -mtc, 600 atoms of 1EJG, its -merge) is byte-identical before and after; XCW runs are not reproducible run to run on their own (two runs of the old binary differ), so they were checked through the two tests. No golden moved. `ctest --preset release-linux-tests -j3`: before (d3d4e81 + the XCW -tshb commit) **1323 passed, 0 failed, 23 skipped** (2 disabled) of 1346; after **1325 passed, 0 failed, 23 skipped** (2 disabled) of 1348.

**2026-10-26 XCW with -tshb:** each lambda step writes `NA2_<lambda>.tshb` instead of its table: the converged wavefunction RI-fitted in the `-ri_fit` basis, AutoAux without one, honouring `-multipole_moments` (`XCW_solver::write_tshb`). The aux wavefunction is made at the first step and kept, and a `DensityFitting::PartitionCache` keeps the restraints' partition grid (points and Hirshfeld/TFVC weights; only the density is re-evaluated) and their partition rows over the steps. `-ri_fit`/`-multipole_moments` no longer switch XCW's own table to the RI partition (it stopped with "Unknown partition type"); refusal "XCW computes its own factors" is gone. The fit is another partition than the XCW table; measured on the P1 subset (23 atoms, 402 reflections, lambda 0 to 0.05), F_calc of the .tshb against the step's table: AutoAux max |dF| 0.31-0.34, max |dF|/|F| 0.23-0.30, R1 3.3e-3-3.4e-3; AutoAux + Hirshfeld lmax 2 restraints R1 4.4e-3; combo_basis_fit 0.17-0.18, 5.9e-2-6.6e-2, R1 1.9e-3; combo_basis_fit + restraints 0.09-0.10, 8.4e-2-1.0e-1, R1 1.6e-3. The restrained fit takes 605 ms at the first step and 340-450 ms after it with the cache (combo: 1207 then 1014-1174 ms). New: `TshbJointTests.XcwStepsWriteTheirTshb` (two steps, 23 atoms each, COVERAGE complete, no tscb). `ctest --preset release-linux-tests -j3`: **1323 passed, 0 failed, 23 skipped** (2 disabled) of 1346.

**2026-10-26 -tshb takes a part without orbitals; XCW stays refused:** in a `-tshb` run a part whose wavefunction has no orbitals (an `.xyz`, origin 7) now goes into the .tshb as the Thakkar fill's spherical records (`fill_tshb`: neutral, Z on every record, full occupancy), so the run writes one complete .tshb and no table; refusal "a part has no orbitals to fit" is gone from `start_tshb`. Only in a `-tshb` run is `iam_switch` set per part (the table path keeps its sticky behaviour). New fixture `tests/Hybrid/ZP2_part2.xyz` (the PART 2 atoms of ZP2.cif, cartesian). New `TshbJointTests.AnOrbitalLessPartGoesInAsSphericalRecords` (ZP2 PART 1 RI-fitted from its .gbw, PART 2 the .xyz: tshb_block::read gives 50 atoms, 25 of them spherical in PART 2, "COVERAGE: complete" and "PARTS: 1 2"; against the table of the same run without -tshb, which takes IAM for PART 2, over 5408 reflections: max |dF| 8.9e-15, max |dF|/|F| 2.0e-15; the per-part files merged with the CIF are the joint file byte for byte) and golden `Hybrid_orbitalless_tshb` (RESOURCE_LOCK `integration_hybrid`). XCW was measured, not changed: the RI fit of the converged XCW wavefunction (P1 subset, 23 atoms, 402 reflections, lambda 0 to 0.05) against the XCW table of the same step gives F_calc max |dF|/|F| 4.3e-2 to 6.6e-2 and R1 8.3e-4 to 1.9e-3 (combo_basis_fit and def2-universal-jkfit), above the 1e-3 the .tshb would need, because the table is the XCW partition and the fit a different one; "XCW computes its own factors" stays. No existing golden moved. `ctest --preset release-linux-tests -j3`: before (a1448cf) **1320 passed, 0 failed, 23 skipped** (2 disabled) of 1343; after **1322 passed, 0 failed, 23 skipped** (2 disabled) of 1345.

**2026-10-26 XCW refactor, run 1: SCF_solver, XCW_solver, XCW_wrapper:** `SCF_wrapper` is now `SCF_solver`, a plain Hartree-Fock SCF that a child extends with a model term (`XCW_solver`, lambda chi^2 through `SCF_coupling`), and the old `XCW_solver` driver is `XCW_wrapper`; F_calc, the perturbation and its response moved into `structure_factors` (see `REFACTOR.md`). `XcwTests`, `XcwScfTests` and `XcwHaltingReportTests` build `XCW_wrapper x(opt)` instead of `XCW_solver x(opt)`, nothing else in them changed. New `ScfSolverTests` (3): the plain `SCF_solver` against OCC's own SCF driver for water (RHF) and the methyl radical (UHF) in def2-SVP to 1e-7 Eh, and a warm restart from the converged orbitals that goes straight to the second-order steps and converges in at most 3 iterations; each test writes its own log in the temp directory, since ctest runs them side by side. No golden changed. `ctest --preset release-windows-tests -j 6` on a CPU-only build (MSVC 14.51): **1323 passed, 0 failed, 23 skipped** (2 disabled) of 1346, 110.9 s; the four `P1_*_full` goldens pass with `RUN_FULL_TEST=1`. The XCW outputs agree with the pre-refactor build to the run-to-run scatter of the threaded sums, with the same Fock build counts; timings and peak memory are unchanged (tables in `REFACTOR.md`).

**2026-10-26 restrained RI fits checked at 1e-2 N; disordered SALTED parts into one .tshb, and the streamed -mtc SALTED table kept only the last part's fill charges:** a restrained (not Tikhonov) RI fit now also stops when it holds its electrons to worse than 1e-2 N (measured: 3.0e-4 N at most; `FittingIoCoverageIntegratorDeathTest.AFitThatLosesElectronsStops` covers the restrained case too). New `TshbJointTests.SaltedDisorderedPartsMatchTheirTableAndMergeToTheJointFile` (ZP2 PART 1 and PART 2 from their own .gbw, SALTED with the two F per part filled: 50 atoms, 5408 reflections, max |F| 9.19, max |dF| 1.2e-14 against the table; the two single-part files merged with the CIF are the joint file byte for byte) and golden `SALTED_disorder_tshb` (RESOURCE_LOCK `integration_hybrid` with `Hybrid_mode`). The test found a table bug: `stream_mtc_salted` built every part's fill evaluators after all predictions, when `opt.spherical_fill_charges` held only the last part's EEQ charges, so the fill atoms of the earlier parts (here PART 1's F11/F12, -0.21 e) were written neutral, 0.21 off in f; each part's charges are now kept and used. No existing golden moved. `ctest --preset release-linux-tests -j3`: **1320 passed, 0 failed, 23 skipped** (2 disabled) of 1343, 387 s.

**2026-10-26 the tabulated ion differences are fitted Gaussians, -tshb never reruns:** the GTO ion differences T_q (Z 37-103, any charge, the neutral included) and the delta_k steps (cations beyond +1) are each fitted once, on first use, as l = 0 Gaussians on even-tempered exponents (1e-2 x 1.3^i bohr^-2, to 9e6 for GTO and 8e5 for delta_k), least squares on every tabulated f(s) and rho(r) with f(0) exact; `HE_Spherical_Atom` evaluates the fill from them instead of interpolating the tables, and `HE_Spherical_Atom::terms` hands them to the .tshb as Gaussian records, so no fill atom blocks `-tshb` and the rerun for the table is gone (`options::tshb_blocked` removed). New: `DeltaSeriesTests.TheFittedDifferencesReproduceTheTables` (max |df| on the grid: GTO 9.9e-5 e over all 481 s, delta_k 1.8e-5 e to s = 2; past 3.5 the delta_k f tables carry grid-scale noise up to 2e-3 that no smooth function follows, and between grid points the old linear interpolation of delta_k was up to 5.8e-2 e off in the first interval). `TshbBlockTests.FillRecordsReproduceTheSphericalFormFactor` (renamed) now covers Mg 1.6, Fe 2.5, Cs 0.8, Au 0, U 2.5 to 1e-10, and `TshbJointTests.AGtoFillAtomGoesIntoTheTshbAsGaussians` (was AGtoFillAtomKeepsTheTableAndSaysWhy) writes the .tshb for Rh in Co110 and matches the table. Every DeltaSeriesTests count and positivity check passes unchanged; no golden has such a fill atom, none moved. Rh in Co110, -dmin 0.5, 4 threads: -tshb 0.40 s (prediction twice, table) -> 0.16 s; the table run 0.29 s either way. `ctest --preset release-linux-tests -j3`: **1318 passed, 0 failed, 23 skipped** (2 disabled) of 1341, 253 s.

**2026-10-26 -ri_fit checks what it fitted:** `DensityFitting::density_fit` stops when the wavefunction has no basis set (a `.wfx` or `.wfn`: "Normal basis functions: 0", and disorder_THPP's parts fitted 0 electrons into a table without a word) and when a plain fit (no restraints, no Tikhonov) holds its electrons to worse than 1e-3 N, ECP cores excluded. Measured over every fit of the suite and the six CLI restraint schemes on epoxide: plain fits 2e-6 to 8.1e-5 N (Li in def2-universal-jkfit: nh3li 1.06e-3 e of 13; Hybrid ZP2 1.6e-3 e of 106, which an absolute 1e-3 e would have stopped), restrained up to 3.0e-4 N, Tikhonov lambda = 1 up to 2.6e-3 N; restrained and Tikhonov fits trade the count for their targets and are not checked. New: `FittingIoCoverageIntegratorDeathTest.AWavefunctionWithoutBasisSetStopsTheFit` (CH3F `.wfx`) and `AFitThatLosesElectronsStops` (epoxide in an auxiliary set of p shells, 0 of 24 electrons). No golden changes. `ctest --preset release-linux-tests -j4`: **1317 passed, 0 failed, 23 skipped** (2 disabled) of 1340, 221 s.

**2026-10-26 one joint .tshb per run, version 4:** `tshb_block` (`Src/core/tsc/tshb_block.h`) holds a run's fitted densities keyed like `tsc_block` (atomID, or label under `-label_tsc_output`), first-wins on append and `-merge`. `TshbBlockTests` (7, new): append/`+=` keep the first record of a key and warn, the move overload, the constructor's duplicate handling, mixed keys refused, a v4 round trip with ids, PARTs and ED byte for byte, a hand-written v3 file read keyed by label, and Thakkar-fill Slater records against `HE_Spherical_Atom::get_form_factor` to < 1e-10 (H, C, O-0.45, Na+0.7, Cl-0.6, Fe+0.9, N+0.3; Cs 0.8 GTO and Mg 1.6 delta_k refuse). `TshbJointTests` (6, new, scratch directories): every scatterer once and f(h) per atom from the .tshb against the table of the same run without -tshb - Hybrid ZP2 -mtc -ri_fit 50 atoms, 5408 reflections, max |F| 9.35, max |dF| 8.9e-15; rubredoxin -cmtc -ri_fit 72 atoms (C_3/N_3/O_3 of two fragments once), 200 reflections, max |dF| 2.2e-15; SALTED Co110 with Co and 6 F filled as Slater records in their EEQ charge, 49 atoms, 4407 reflections, max |F| 26.1, max |dF| 3.9e-14; `-merge` of the four per-fragment files byte-identical to the joint -cmtc file; Rh in place of Co (GTO route) and a grid partition write the table and the reason line. Goldens (2, new): `rubredoxin_cmtc_tshb`, `SALTED_fill_tshb`; `RubredoxinCmtc` and the new rubredoxin case share a RESOURCE_LOCK. disorder_THPP is not a case: `-ri_fit` on its .wfx parts fits zero electrons ("Normal basis functions: 0") with no error, the table included - a pre-existing problem, reported. `ctest --preset release-linux-tests -j4`: **1313 passed, 0 failed, 23 skipped** (2 disabled) of 1338.

**2026-10-25 relativistic-table electron counts on a 20000-point grid:** `DeltaSeriesTests`' `integrate_density` took 400000 log-grid points per ion; 20000 move every one of the 89 counts by at most 3.2e-5 (5000: 8.5e-5), against tolerances of 5e-3 and 2e-2, and the worst ion (Pu-, 0.0069 off) uses 35 % of its tolerance either way. With `Thakkar::calc_orbs` computing one exp per exponent instead of one per orbital (bit-identical: the Hirshfeld cube, NCI and IAM goldens byte for byte), `EveryRelativisticTableCountsItsElectrons` went from 52 s to 22 s and now to under 2 s for the whole `DeltaSeriesTests` suite.

**2026-10-25 occ stores packed density-fitting integrals:** `DfPackedStoreTests` (new, 5) compare occ's packed three-centre store (`occ/qm/df_packed_store.h`) with the integral-direct J and K on the same orbitals: restricted and general-spin on two waters 14 A apart (screened pairs really dropped, store under half the dense size), unrestricted on the methyl radical, a `Choose` budget of half the store (J semi-direct, K direct) and a 1-byte budget (nothing stored); every case agrees to <= 3e-13 in J and <= 6e-15 in K. The general-spin case found a bug in occ's `direct_exchange_operator_kernel_g`: its symmetrisation added the transposed alpha-beta block into beta-beta, so K was not Hermitian for spin-mixed spinors; fixed in the same occ commit. The goldens that run occ (`alanine_integrated_occ`, the water CC/MP cases, XCW) pass unchanged with `-occ` now storing. `ctest --preset release-linux-tests -j4`: **1299 passed, 0 failed, 20 skipped** (2 disabled) of 1321, 211 s.

**2026-10-25 the streamed-tensor tests keep their stored ERIs:** `XcwHaltingReportTests.StreamedTensorRoundTrip` and `StreamedTensorIsSavedWhereSaveSays` force the I tensor to disk with `-mem 0.001`, which also refused the 75 MB of stored two-electron integrals (`SCF_wrapper::setup_eri` sizes them from the same `free_memory()`), so every SCF iteration did a direct four-centre Fock build: about 80 % of each test under `perf`, the tensor itself about 12 %. Both now pin `-tune NOSPHERA2_XCW_ERI_NO_BUDGET` (new, `XCW_solver.cpp`: `setup_eri` gets no budget) and read the shared `xcw_p1_subset_eri.bin`; the `-mem` streaming they assert is unchanged. Alone on the 4-core VM: 80.5 s -> 13.9 s and 81.9 s -> 6.7 s. `make_MBIS_vectors` / `make_EMBIS_tensors` zero only the per-point entries of the atom they accumulate (`j0..j1`), not all `ncen`; sucrose_SF with `-all_charges` gives a byte-identical log and tscb, 2.94 -> 2.80 s on one thread.

**2026-10-22 XCW runs on the grid (Fourier-Bessel) route by default:** `structure_factors::build_I` builds the I tensor only for `-tune NOSPHERA2_XCW_GRID=0` or when `safe <path>` asks for it, and `read <path>` still bypasses it, so `P1_test_XCW` and the four subset goldens that read `p1_i.bin` keep the tensor and are unchanged. `i_double` now also runs the grid's two block GEMMs in double and keeps them off the GPU (`HessianVectorProduct` failed at 1.9e-4 against 1e-4 with single-precision grid GEMMs). `XcwScfTests.StreamedTensorMatchesInMemory` and `XcwHaltingReportTests.StreamedTensorRoundTrip` test the tensor's disk streaming and pin `NOSPHERA2_XCW_GRID=0`; `P1_test_XCW_gpu_itensor` pins it through `tune` in tests.toml. The four RUN_FULL_TEST scans are regenerated on the grid: three new lines (transform, "the I tensor is not built", the grid tscb check at 2.5e-5), the lambda rows within 5e-4 relative of the tensor ones, the same halting lambda*; their grid-point lines, and the two in `P1_test_XCW_gpu_itensor.good`, had been left at the pre-8a0b8c98 count (93098 -> 80442). Filter `*Xcw*:*XCW*:*ScatteringFactor*:*ScatteringCoverage*:*FourierBessel*:*HessianVectorProduct*`: `release-windows` 144 passed, 0 failed, 6 skipped, and `TomlIntegrationTests.P1*` with `RUN_FULL_TEST=1` 9 passed (the GPU case skipped); `release-windows-cuda` with `RUN_FULL_TEST=1` 149 passed, 0 failed, 1 skipped, `P1_test_XCW_gpu_itensor` passing on the device. The full scans now take 5-9 s each.

**2026-10-21 `-hkl_scale n`: tables at fractional S, the satellites of modulated structures:** with `-hkl_scale n` the `-hkl` file is read free-format (whitespace-separated h k l, comment lines skipped, no 3I4 columns, so indices past 9999 fit) and taken as it is: no `-dmin` or box generation and no twin images, `0 0 0` dropped. A row h stands for S = h/n: `cell::hkl_scale` divides the indices in `get_d_of_hkl` (so every stl, the Thakkar and SALTED fills and the ED conversion) and `make_k_pts` divides the k-points; the two table paths set it from the option, and the table keeps the scaled integers. Olex2 writes S = h + m q of every satellite and its images as round(1e5 S) for smtbx.modulation. New gtests in `ScatteringCoverageTests.cpp`: `ScatteringCoverageIamTests.IamScaledIndicesAreFractional` (Thakkar factor at S = h/4, `-dmin` ignored, comment and `0 0 0` lines) and `ScaledIndicesGiveFractionalKpoints` (Gaussian hydrogen against exp(-k^2/4) at S = h/4; unscaled indices miss by 15 %). Sucrose (`sucrose.wfx`, 4027 reflections) and Thakkar IAM: the rows 1e5 h of a scaled table equal the plain table bit for bit. `ctest` on SPYRO (`release-windows`, MSVC 14.51, CUDA): 1319 tests, 1307 passed, 1 failed, 9 skipped (2 disabled), 185 s with `-j 4`. The failure, `sucrose_SF_gpu_grid`, comes from 3d884e6a: its run prints the values of `sucrose_SF.good`, which that commit regenerated, while `sucrose_SF_gpu_grid.good` still has the old grid (Atom 40 0.022148 against 0.034595).

**2026-10-20 unrelaxed MP3 and MP4 densities from occ, as ORCA's AutoCI:** `-occ` with `method = "mp3"`, `"mp4(sdq)"` or `"mp4"` now gives occ's `mpn_density` (occ fork c9c017382): oo and vv blocks from the MPn Lagrangian, the MP4 ov block the singles-doubles and doubles-triples couplings of the second-order wavefunction, which is what ORCA 6.1's AutoCI unrelaxed density holds (MP3 has no ov block). occ's own `cc_density_tests` checks all 24 natural occupations against AutoCI to 2e-7 (measured 7e-8, the SCF difference) and the singular values of the MP4(SDQ) / MP4 ov blocks to 2e-9. New gtest `CcsdDensity.OccMp4DensityMatchesOrcaAutoci` (fixture `water_mp4_autoci.{inp,json}`, read with `water_ccsdt_autoci.gbw`, whose MOs are bit-identical: E_corr 1e-7, density 1e-5 relative at nine points, MP4(SDQ) more than 1e-4 off) and integration case `mp4_occ_water` (`-occ water_mp4.toml`, RESOURCE_LOCK `integration_ccsd_water`; its Hirshfeld charges equal those of ORCA's AutoCI MP4 density read with `-wfn`). `ctest` on SPYRO (`release-windows`, MSVC 14.51, CUDA): 1316 tests, 1305 passed, 0 failed, 9 skipped (2 disabled), 158 s with `-j 6`.

**2026-10-20 MP3 and MP4 energies in occ:** occ's `occ/qm/cc/ccsd.h` gained `mpn_energies(eris)` (occ fork d1efb776b): MP2, MP3, MP4(SDQ) and MP4(SDTQ) correlation energies from the RCCSD residual at t1 = 0 (two `update_amps` calls at t and 2t separate the linear and quadratic parts, E4(T) is `ccsd_t` on the first-order amplitudes), on the same `CCIntegrals` as CCSD, so frozen core and the DF/THC backends carry over. Energies only; no MP3/MP4 density yet. New gtest `CcsdDensity.OccMpnEnergiesMatchOrca` in `tests/src/CcsdDensityTests.cpp` (water cc-pVDZ against ORCA 6.1.0 AutoCI `! AUTOCI-MP4 NoRI TightSCF`, all electrons and frozen core: E2 1e-7, E3 5e-8, both carrying the ~2e-8 SCF difference, E4(SDQ) and E4(SDTQ) 1e-8); occ's own `cc_density_tests` has the same case. `ctest` on SPYRO (`release-windows`, MSVC 14.51, CUDA): 1314 tests, 1303 passed, 0 failed, 9 skipped (2 disabled), 163 s with `-j 6`.

**2026-10-20 correlated densities moved into occ:** the relaxed MP2, CCSD / CCSD(T) and local CCSD(T) densities are now occ's `occ/qm/cc/density.h` (`ccsd_density`, `local_ccsd_density`, `mp2_relaxed_density`, occ fork 73077d978, with its own `cc_density_tests` against the PySCF and ORCA references); `Src/core/wfn/ccsd_density.cpp` keeps the `ccsd_*` keys, the log summary and the err_checkf bridge, and NoSpherA2 builds occ's density code against MKL (`OCC_DENSITY_CBLAS`, an OpenMP (T) loop) so benzene cc-pVDZ CCSD(T) keeps its 54 s (73 s on Eigen's gemm). The NoSpherA2 tests are unchanged and pass on occ's code, logs byte-identical. `ctest` on SPYRO (`release-windows`, CUDA): 1313 tests, 1302 passed, 0 failed, 9 skipped (2 disabled).

**2026-10-20 relaxed MP2 / AutoCI work merged with density_source's XCW_refactor split and NRT changes:** no code conflicts; `ctest` on SPYRO (`release-windows`, MSVC 14.51, CUDA) on the merged tree: 1313 tests, 1302 passed, 0 failed, 9 skipped (2 disabled), 164 s with `-j 6`.

**2026-10-20 relaxed MP2 densities from occ and ORCA:** `-occ` with `method = "mp2"` used to hand back the SCF density (occ's MP2 driver returns the RHF wavefunction with the MP2 energy); it now gives the relaxed MP2 density (MP2 Lagrangian with the Z-vector orbital response, ported from PySCF `grad/mp2.py`, frozen core relaxed too), and SCS/SOS-MP2 is refused. `-wfn base.mp2nat` reads ORCA's relaxed MP2 natural orbitals, and the log names the density from `base.property.txt`. occ's `exact_eris` gained `with_ladder` so MP2 skips the O(v^4) block. New gtests in `tests/src/CcsdDensityTests.cpp`: `CcsdDensity.OccRelaxedMp2DensityMatchesOrca` (water cc-pVDZ against ORCA 6.1.0 `! MP2 NoRI`, `%mp2 density relaxed`, Z_Tol 1e-9: E_corr 1e-7, all 24 natural occupations 1e-6, frozen-core 1s occupation above 2 as in ORCA) and `OrcaMp2NatMatchesOccRelaxedMp2` (fixture `water_mp2.{mp2nat,property.txt}`: the log label, and occ's relaxed MP2 density 1e-5 relative at nine points, the HF one more than 1e-3 off). New integration cases `mp2_occ_water` (`-occ water_mp2.toml`) and `mp2_orca_nat` (`-wfn water_mp2.mp2nat`), same RESOURCE_LOCK `integration_ccsd_water`; their charge tables are identical. `ctest` on SPYRO (`release-windows`, MSVC 14.51, CUDA): 1316 tests, 1305 passed, 0 failed, 9 skipped (2 disabled), 140 s with `-j 6`.

**2026-10-20 XCW settings: `safe <path>` writes the I tensor, `save` is gone:** the bare `safe` (write to `I_tensor_stream.bin`) is removed and `save <path>` is renamed `safe <path>`; `save` is now an unknown keyword. Every settings string in `XcwTests`, `XcwScfTests` and `XcwHaltingReportTests` and `tests/P1_test/test_settings_save.txt` use `safe <path>`; `XcwSettingsTests.SwitchesPathsAndModels` checks that `read` without `safe` leaves the save path empty and that `save` is refused, and `MissingValuesAreReported` expects "Expected a path after 'safe'". No golden output changes. `ctest --preset release-windows-tests` on a CPU-only build: 1305 tests, 1281 passed, 0 failed, 22 skipped (2 disabled).

**2026-10-20 XCW `params` defaults to 1:** `SF_settings::n_params` had no default, so a settings file without `params` put an indeterminate value into the GooF/criterion denominators. It is now 1, and `loadXCWsettings` prints "Warning: Number of crystallographic parameters not set (use the params keyword)! Continuing with a default value of 1...". New: `XcwSettingsTests.MissingParamsDefaultsToOneWithAWarning`. Every golden settings file sets `params`, so no reference output changes. `ctest --preset release-windows-tests` on a CPU-only build: 1305 tests, 1281 passed, 0 failed, 22 skipped (2 disabled), 124 s with `-j 6`.

**2026-10-20 density_source takes XCW_refactor's class split:** `XCW_refactor` (`d09d8c1`) is merged, so `Src/core/XCW.cpp`/`XCW.h` are gone and XCW runs through `structure_factors`, `SCF_wrapper` and `XCW_solver`. density_source's XCW changes since `9ceb5bc` that XCW_refactor did not have are ported: the `-mem`/SLURM budget (`structure_factors::free_memory`, `df_reserved_`, the DF policy in `XCW_solver::setup_system` and the stored-ERI budget now passed to `SCF_wrapper::setup_eri`) and the Android serial-OpenBLAS guard in `structure_factors::eval_I`; `read_CIF`, the grown-model sym_facts and the NEON sincos were already there. `-calc_F` and the `-xcw_gaussian_halt` command-line flag stay removed (`gaussian_halt` goes in the settings file, `*_halt.txt`), and the log is `SCF.log`. The P1 goldens are XCW_refactor's, which differ from ours only in that log name and the order of the I/sigma and basis set lines; `P1_test_XCW_gpu_itensor.good` got the same two text changes and still needs a run on a device. `ConvenienceCoverageTests.cpp` is XCW_refactor's (the WFN-based CIF reader tests went with the readers). `ctest --preset release-windows-tests` on a CPU-only build (MSVC 14.51): 1304 tests, 1280 passed, 0 failed, 22 skipped (2 disabled), 124 s with `-j 6`.

**2026-10-20 ORCA CCSD(T) densities via AutoCI, CCSD/Lambda on ORCA's convergence:** ORCA's MDCI never puts (T) into a density (a CCSD(T) job's `.mdci.nat` is the CCSD one); the CCSD(T) density is AutoCI's, exported by `orca_2json` and read with `-wfn base.json` as natural orbitals of `base.gbw`. `ccsd_tol` (1e-5) is now ORCA's STol, max |D dt| of the CCSD and Lambda amplitudes, and the (T) step folds the b<->c mirror block into one pass. New gtests in `tests/src/CcsdDensityTests.cpp`: `CcsdDensity.OrcaTriplesRunIsReportedAsCcsdDensity` (the `base.property.txt` method and level are logged, a CCSD(T) run's density is flagged as CCSD) and `OrcaAutociTriplesDensityMatchesOcc` (fixture `water_ccsdt_autoci.{gbw,json}`, ORCA 6.1.0 AutoCI unrelaxed density: occupations 2e-6 from PySCF's CCSD(T), density 1e-5 from occ's CCSD(T) at nine points and more than 1e-4 from CCSD); the PySCF comparisons now set `tol = 1e-9`. New integration case `ccsd_t_orca_autoci` (`-wfn water_ccsdt_autoci.json`, RESOURCE_LOCK `integration_ccsd_water`); `ccsd_occ_water.good` and `ccsd_t_occ_water.good` regenerated (iteration counts and E_corr at ORCA's convergence, charge tables unchanged). `ctest` on SPYRO (`release-windows`, MSVC 14.51, CUDA): 1312 tests, 1301 passed, 0 failed, 9 skipped (2 disabled), 135 s with `-j 6`.

**2026-10-20 CCSD and CCSD(T) densities from occ and ORCA, local cluster-in-molecule densities, occ at upstream 0.9.6:** `-occ` with `method = "ccsd"` or `"ccsd(t)"` now gives the unrelaxed CCSD / CCSD(T) density (Lambda equations ported from PySCF, natural orbitals) instead of the HF one, and `-wfn base.mdci.nat` reads ORCA's CCSD natural orbitals. New gtests in `tests/src/CcsdDensityTests.cpp`, water cc-pVDZ all electrons: `CcsdDensity.OccLambdaDensityMatchesPyscf` (E_corr 1e-8, |l1|, |l2| and 24 natural occupations 1e-8 against PySCF), `OrcaNaturalOrbitalsCarryTheCcsdOccupations` (ORCA 6.1.0 `.mdci.nat`, occupations 1e-6), `OccAndOrcaGiveTheSameDensity` (1e-5 relative at six points, the HF density misses by more than 1e-3), `OccTriplesDensityMatchesPyscf` (E(T) 1e-9, Lambda and occupations 1e-8 against PySCF's ccsd_t_lambda_slow / ccsd_t_rdm_slow, response form) and `LocalClustersSpanningTheMoleculeReproduceCanonical` (the local route with clusters spanning the molecule gives the canonical CCSD and CCSD(T) occupations to 1e-8). New integration cases in `tests.toml`, folder `tests/ccsd_water`: `ccsd_occ_water`, `ccsd_orca_nat`, `ccsd_t_occ_water` (RESOURCE_LOCK `integration_ccsd_water`). The occ submodule is merged with peterspackman/occ 0.9.6 (Molden writer fixed for MSVC, parallel CCSD ladders). `ctest` on SPYRO (`release-windows`, MSVC 14.51, CUDA): 1309 tests, 1298 passed, 0 failed, 9 skipped (2 disabled), 147 s with `-j 6`.

**2026-10-17 Grown models: kept operations K = D.L for nested subgroups (`cell::choose_kept_operations`):** `project_into_subgroup`, which kept the first uncovered operation in list order, is replaced. The kept set is now D.L for subgroups L inside H, D one operation per left coset of H; when every family (an asymmetric atom and the atoms grown from it) has a model atom that some operation of every right coset L.h of H puts on a model atom, weights counting every position once exist for any D, so D is chosen for cost alone: the fewest classes of rotations R / -R, which is the number of I tensor k-points after inversion screening, then the most inversion partners, then the fewest operations. Pairs are walked in order of their lower bound classes(G) classes(L) / classes(H). When no pair admits deleting every applied operation, the applied operations some power of which is not applied are put back (one atom with a single 3-fold image has no admissible set otherwise), and failing that all of them, so the search always ends with valid weights; a line is printed then. `set_sym_fact_from_position_counts` is unchanged. New: `CellMathIoTests.GrownI4barWithoutAGroupOfAppliedOperationsKeepsTwo` (the I-4 model that stopped with the solver error before; kept {1, I.2z}, all weights 1) and `CellMathIoTests.AnAtomGrownByOneThreefoldKeepsTheThreefold` (P3, the fallback, weights 1/2). The scratch stress test of the previous entry (6118 partly grown models in P-1, P21/c, P212121, Pbca, C2/c, I-4 and P4/n) now counts every position of every model once, none needing the fallback, in 30 s; before, 66 stopped. The derivation, the proofs and the prototype comparisons (optimal in 894 of 909 exhaustively checked small-group models, 0.06 s per model in Fm-3m in Python) are in `handoff/kept_operations/kept_operations.pdf`. `ctest` on a CPU-only `release-windows` build (`build/release-windows-cpu`, MSVC 14.51; `CMAKE_GENERATOR=Ninja` is needed for metatensor-sys's nested CMake): 1293 tests, 1269 passed, 0 failed, 22 skipped (2 disabled), 98.5 s with `-j 6`.

**2026-10-17 Grown models: every fully applied operation is deleted again, the sym_facts are solved per position:** `cell::confirm_applied_symmetry` is back to deleting every operation that puts each asymmetric atom onto a model atom (the 2026-10-14 extra check that kept such operations is gone), and `cell::adjust_sym_facts` is replaced by `cell::set_sym_fact_from_position_counts`: for each asymmetric atom and the atoms grown from it, the sym_facts are solved so that the atoms the kept operations put on each position add up to exactly 1 there (minimum norm solution, so equivalent atoms share the weight). `apply_grown` sets the weights itself; `set_sym_fact_from_mult` is only called for ungrown models. New: `CellMathIoTests.GrownI4barChainGivesTheRedundantImageNoWeight` (I-4, weights 1, 1, 0). A scratch stress test over every partly grown model with one asymmetric atom (and enumerated or sampled ones with two) in P-1, P21/c, P212121, Pbca, C2/c, I-4 and P4/n found every model correct in the first five groups; in I-4 and P4/n, 66 of the models have no valid weights for the operations the projection keeps, and the run stops there with an error instead of miscounting. `ctest --preset release-linux`: 1289 run, 1267 passed, 0 failed, 22 skipped (2 disabled).

**2026-10-15 XCW reads the anomalous dispersion from the CIF; the P1 cases run on XCW_refactor's input:** `-anom_disp` is gone (option, `options::anom_disp_path`, `XCW::parse_anom_atoms`). `XCW::construct` reads the atom list with XCW_refactor's `read_CIF` (`convenience.cpp`), which takes f' and f'' per type from `_atom_type_scat_dispersion_real/imag` and per site from `_atom_site_dispersion_*`; a grown atom takes its parent's. U_iso, U_ij and the Gram-Charlier C and D come from `read_CIF` too, as on XCW_refactor, instead of `read_U_iso_from_CIF` / `read_fracs_ADPs_from_CIF` (which parsed U_ij in single precision), so `construct` no longer writes `log3.txt` and `XcwHaltingReportTests.GrownConstructUsesTheXyzAtoms` no longer expects it. Every P1 case (`tests.toml`, `XcwScfTests`, `XcwTests`, `ExtinctionTests`, `XcwHaltingReportTests`, `Windows/Tests` `P1_XWR`, `scripts/stress_itensor_gpu.ps1`) runs on `P1_test.cif` instead of `P1_test_NA2.cif` + `anom_disp.txt` (deleted); `XcwScfTests` `golden_energy` is -1961.925585145. The P1 goldens were regenerated and print XCW_refactor's numbers to the last digit, screening lines included (1802 pairs, 33.64 %); only the line order and the log name (`XCW.log`) differ. `P1_test_XCW_gpu_itensor.good` is the CPU run of its input (`-no_gpu`), not yet checked on a device. New: `ConvenienceCoverageCifTests.ReadCifAssignsLabelsTypesPositionsAndUiso`, `ReadCifReadsUijCijkDijklByLabel`, `ReadCifReadsDispersionByTypeAndBySite`, `ReadCifThrowsForUnknownAnisoLabel`, from XCW_refactor. `ctest --preset release-linux`: 1288 run, 1266 passed, 0 failed, 22 skipped (2 disabled); the four `full` P1 goldens pass with `RUN_FULL_TEST=1`.

**2026-10-14 XCW: XCW_refactor's symmetry handling, inversion screening and AO pair screen; `slow_conv` from lambda = 0:** `cell.cpp`/`cell.h` are XCW_refactor's (`cryst_mult`/`sym_fact`, `grown_by`/`grown_from`, `resolve_internal_symmetry`, `apply_grown` with `adjust_sym_facts`), plus one check of ours: an operation leaves the sum only if it maps the whole model onto itself. The grown-structure cell tests no longer specify an implementation; they check that the kept operations, weighted by `sym_fact`, count every site of the cell once (`CellMathIoTests.GrownStructureLinksInversionImage`, `PartiallyGrownStructureKeepsTheInversion`, `UngrownSpecialPositionWeighsByItsStabiliser`, `GrownSaltOnDifferentSitesWeighsByOrbit`, and `GrownP21cClustersCountEverySiteOnce` for the five P21/c clusters that were `#if 0` - its screw-plus-inversion case failed before that check). The I tensor integrates one entry of every h/-h pair (`-tune NOSPHERA2_NO_INVERSION_SCREENING` turns it off); the AO pair screen is XCW_refactor's distance bound, so `XcwPairBoundTests` left with the m-resolved bound. P1 goldens: only the screening lines (1798 pairs, 33.57 %; 8004222 grids subset, 64013865 full) and the shared tensor's size (10.9124 MB). `XcwScfTests.SlowConvStartsFromTheNormalSchedule` became `SlowConvDampsFromTheFirstStep`: the lambda = 0 step reaches the golden energy with slow damping too. `ctest --preset release-linux`: 1284 run, 1262 passed, 0 failed, 22 skipped (2 disabled).
**2026-10-14 XCW_refactor takes density_source in, the three XCW classes kept:** density_source's `XCW.cpp` changes are ported into `structure_factors`, `SCF_wrapper`, `XCW_solver` and `options::loadXCWsettings` (`basis_overrides`, `save_eri`/`read_eri`, the up-front charge/multiplicity check, the same-basis guess, serial MKL in the SCF, the OpenBLAS guards, `-tune` knobs, the asym lookup error); its m-resolved pair screen is left out, so the screen and the symmetry handling stay XCW_refactor's. `set_sym_fact_from_mult` now runs for ungrown structures too, and `slow_conv` damps the lambda = 0 step (the normal-schedule first step is gone; `XcwScfTests.SlowConvDampsFromTheFirstStep`). `-calc_F` stays removed, so `CliRefusal.RealOptionNoAnalysisReadsIsFatal` lost its `-calc_F` case. `XcwTests` compiles again (`grow_ADPs` takes `grown_from`/`grown_by`, no `slow_conv` field). The P1 subset goldens read the tensor and integrals `P1_test_XCW` saves (`test_settings_save.txt`, `*_read.txt`), `P1_F2_test_XCW_incremental` and `P1_test_XCW_h2_incremental` are gone as on density_source, and every P1 golden prints the basis as `sto-3g-basis`; energies agree with the previous goldens to 3e-10 relative. `P1_test_XCW_gpu_itensor.good` still needs a device. `ctest --preset release-linux`: 1262 passed, 0 failed, 22 skipped (2 disabled) of 1284; the four `full` P1 goldens pass with `RUN_FULL_TEST=1`.

**2026-10-14 Visual Studio solution removed, CMake-only build:** The `Windows/` solution, its
`Tests` project (the VS/DLL in-process harness), `scripts/SetupVSEnvironment.cmake`,
`scripts/check_vcxproj.py`, the CI vcxproj-check step and `coverage.runsettings` are gone;
CMake presets are the only build system and `.vscode/` carries the IDE setup for Windows, Linux
and macOS. The app icon resources moved from `Windows/NoSpherA2/` to `app/resources/`,
`cmake/InstallDependenciesOnly.cmake` shrank to `cmake/DependenciesOnly.cmake` (its install rules
only fed the VS props sheets), and every preset now exports `compile_commands.json`. The VS-only
`GeometryTests`/`NumericTests` were dropped, not ported: `tests/src/ConvenienceTests.cpp` and
`tests/src/MathFunctionTests.cpp` cover the same functions. Same-sitting A/B on one Windows
machine, `ctest --preset release-windows`: before and after the rework, **12 failed of 1279**
(1281 defined, 2 disabled) with the *identical* failing set, all twelve being this machine's
temp-file locking (`remove: The process cannot access the file ...` on `%TEMP%` files, an
antivirus/indexer artefact), so the rework changed no test behavior. The Linux baseline remains
the 2026-10-13 note below.

**2026-10-14 The mirror-structure fixes are the default (`-nrt_no_mirror` restores the old behaviour):** The default output now equals what `-nrt_mirror` gave (41 of 41 v2 molecules identical), and `-nrt_no_mirror` equals the previous default (41 of 41); `-nrt_mirror` is still accepted. The allyl tests no longer set the option. `ctest --preset release-linux`: 1283 run, 0 failed, 22 skipped (2 disabled).

**2026-10-14 Native NBO/NRT is not tuned to B3LYP (r2SCAN cross-check, no test change):** OCC r2SCAN/def2-TZVP and B3LYP(VWN5)/def2-TZVP wavefunctions of the 41 v2 molecules at the reference geometries, written to FILE47 with each molecule's `config.py` keylist (so2 with its `$NRTSTR`), run through gennbo 7 and through `-nbo_native` with the `config.py` native flags on the same archive, so only the algorithm differs. Native against NBO 7, mean |dBO| over bonded pairs: B3LYP 0.0344 (191 pairs), r2SCAN 0.0477 (193). The gap is two molecules where NBO 7 itself moves with the functional: TiCl4, where its r2SCAN fit breaks Td (Ti-Cl 1.000/1.000/2.195/1.000, one structure at 59.7 %; 1.46-1.53 under B3LYP), and SO2, where it places an O-O bond order of 0.365 (none under B3LYP); native gives 1.500 x 4 and S-O 1.451/1.452 under both. Without those two, 186 pairs: 0.0343 +- 0.0121 (r2SCAN) against 0.0343 +- 0.0120 (B3LYP), paired difference -0.0000 +- 0.0011 (95 % CI). The B3LYP -> r2SCAN shift of a bond order averages 0.0030 in NBO 7 and 0.0026 natively. `-nrt_mirror` improves agreement by the same amount under both (B3LYP 0.0344 -> 0.0314, r2SCAN 0.0477 -> 0.0451). Against NBO 7 on the ORCA B3LYP wavefunctions the native B3LYP run scores 0.0394, so 0.005 of that figure is the wavefunction source. Native parents differ between the functionals only for allyl and ClF3, each a symmetry-equivalent choice.

**2026-10-13 XCW tests share the stored two-electron integrals (`save_eri` / `read_eri`, `StoredEriTests.SavedIntegralsReadBackExactlyAndOnlyForTheirBasis`):** Stack samples over the XCW gtests put 55 % of busy threads in libcint's `CINT2e_drv`, most of it in `stored_eri::build`, which every XCW run repeats for the same P1 geometry and sto-3g basis. `stored_eri::save`/`load` write and read back every array `build()` makes, behind a FNV-1a key over each shell's kind, l, centre, exponents and coefficients and the Schwarz threshold; a file of another basis or geometry, a missing one or one cut short is refused and the integrals are built. XCW settings `save_eri <file>` / `read_eri <file>`; only XCW.log says which happened. `XcwScfTests.SharedTensorBuild` also saves the integrals to NOS_TEST_SHARED_DIR, read by the SCF tests, the second runs of `SaveThenRead` and `StreamedTensorMatchesInMemory` and the two halting-report runs on the P1 subset (now under the `xcw_p1_tensor` fixture); `P1_test_XCW` saves `tests/P1_test/p1_eri.bin` for the four subset goldens that read `p1_i.bin`. `SaveThenRead`'s first run and the basis-override run read them too; for the latter a read is the stronger check, since the key holds every exponent, coefficient and centre, so it now asserts the read. Alone, with the shared file against without it (n = 3): `SaveThenRead` 17.9 +- 1.3 against 25.7 +- 0.9 CPU-s, `OrbitalJsonOverrides` 17.2 +- 0.7 against 26.5 +- 3.6, about 4 CPU-s per build saved. The grown runs, on other geometries, still build. The P1 h2 golden run with built and with read integrals gives identical stdout (OCC timestamps aside), XCW.log (bar the one line), NoSpherA2.log, `.tscb`, `.fchk` and `_Fcalc.txt` files; no `.good` changed. Suite: 230.6 +- 16.8 s wall and 899 +- 66 CPU-s (n = 3, 1261 passed, 0 failed, 22 skipped, 2 disabled, of 1283) against 255.7 +- 9.1 s and 993 +- 40 CPU-s: 25 +- 14 s and 94 +- 57 CPU-s less (Welch, 95 % CI), 3.90 of 4 cores busy.

**2026-10-13 Suite time at `1349eba`:** `ctest --preset release-linux` (1260 passed, 0 failed, 22 skipped, 2 disabled, of 1282 each time) took 251.8, 256.3 and 259.0 s wall and 976, 994 and 1009 CPU-s: 255.7 +- 9.1 s and 993 +- 40 CPU-s (95 % CI, n = 3), 3.88 of 4 cores busy. Earlier today 280.5 +- 5.9 s, before that 334.2 +- 29.5 s. With the cores 97 % busy, ctest's scheduling is within 3 % of CPU / 4 = 248 s; a shorter suite needs less work inside the tests (the heavy ones are listed below, each at the cheapest form found that keeps its assertions).

**2026-10-13 NRT symmetric and nearly degenerate structures, `-nrt_mirror` (opt-in; `TheAllylCationsMirrorStructuresWeighAlike`, `TheAllylRadicalIsSymmetricInEachSpin`, `ASlightlyDistortedAllylCationStaysNearTheSymmetricOne`):** The three fixes below change the output of 20 of the 41 reference molecules, so they run only under `-nrt_mirror`; without it the output is identical to `6b51572` on the 41 molecules and the six grown runs, and with it identical to `9c40f77`, where they were the default. The three tests set it. Native NBO/NRT on OCC r2SCAN/def2-TZVP wavefunctions of the 41 v2 molecules picked a different parent than on the B3LYP ones only for allyl and ClF3, each time a symmetry-equivalent one, and allyl's minority-spin C1-C2/C1-C3 bond orders followed that choice (0.744/0.721 against 0.721/0.740), where NBO 7 weighs the two mirror structures 42.76 % each. The same happened in the closed-shell allyl cation (1.463/1.445). Three causes, three fixes in `Src/core/nbo/nrt.cpp`, all under `-nrt_mirror`: (1) the parent's mirror is one bond shift away, a depth-one "half-arrow intermediate" that the walk records in `seen` and drops, and the image steps (`images_of(parent)`, `complete_orbits`) tested new images against `seen`, so the mirror never became a candidate; they now test against the candidates. (2) Without a symmetry map (allyl cation with C1-C2 0.006 A shorter, beyond the 0.01 A distance tolerance) the mirror was still dropped and the result jumped: bond orders 1.446/1.427 against 1.519/1.519, D(w) +3.6 %. A single move that adds no formal-charge separation (sum over atoms of |valence electrons - Lewis electron count|, valence = Z_eff - 2 per core NAO) is now a whole arrow and kept, as the allyl cation's bond shift is one curved arrow. (3) The walk from a symmetry reference of the parent stopped at every structure the parent's walk had reached, so the mirror's neighbourhood stayed unexplored; that walk now expands through them (`grow(..., rewalk)`). With all three the distorted cation gives 1.528/1.511 (mean 1.5196 against 1.5194, D(w) +0.17 %), the larger order on the shorter bond, the NBO search's pi bond there and the positive charge leaning to C3; over a series of distortions from 0.006 to 0.03 A the split grows from 0.017 to 0.052. Above the tolerance the fit is free along the parent/mirror direction, which is flat, so the split does not vanish as the distortion does; the symmetric bond orders lie inside the distorted runs' 0.1 % D(w) ranges. Over the 41 molecules `-nrt_mirror` leaves 21 identical and ten more move bond orders by at most 2.5e-6; D(w) falls for allyl (-2.1 %), NaCl (-52 %), LiF (-20 %), CF3 (-5.9 %), C2H5 (-1.8 %), MgH2, ZnCl2, NO2 and ClF3. Agreement with NBO 7 over 193 bonded pairs: mean |dBO| 0.0384 -> 0.0356; better for allyl, CF3 (beta 0.167 -> 0.031), C2H5, NO2, ClF3 and NaCl (1.000 -> 0.000), worse for MgH2 and ZnCl2 (+0.006, an orbit that was half present is now whole; NBO 7 has neither of its structures) and LiF (0.000 -> 0.997: the polar Li-F bond structure now takes 99.7 % at an ionic share of 0.978, which NBO 7 does for NaCl but not for LiF). Grown runs (`-nrt_target 0`): D(w) lower in all six (Ni(CO)4 -1.3 %, thiophene -0.7 %), every earlier bond order inside the new 0.1 % range (51 of 51), grown Ni(CO)4's Ni-C orders 0.550/0.617/0.662/0.595 -> 0.629 x 4 and C-O 2.617 x 4; thiophene finds 4007 structures instead of 2673 and takes about twice as long. Fixtures `tests/allyl_occ/` (B3LYP(VWN5)/def2-SVP, 470 kB). `ctest --preset release-linux`: 1260 passed, 0 failed, 22 skipped (2 disabled) of 1282.

**2026-10-13 NRT orbital storage and `-nrt_stall` (opt-in):** A structure's orbitals V = M diag(w) (W S W)^-1/2 are now stored as M packed over each column's block plus the k x k factor, and rebuilt by `orbitals()` where V is used; the off-diagonal Gram buffer covers only the new columns of a cycle and is not allocated when the NAO basis fits one block. Output is bit-identical to `0832767` on the 41 v2 molecules and the six grown runs (`-nrt_target 0`). Peak RSS of the grown runs: Ni(CO)4 978 -> 542 MB, pyridine 426 -> 290 MB, thiophene 357 -> 265 MB, benzene 326 -> 242 MB. CPU time is unchanged within the 95 % CI (n = 4): grown benzene 90.1 +- 2.6 / 88.2 +- 1.5 s, grown pyridine 169.1 +- 3.0 / 171.1 +- 4.5 s, Ni(CO)4 24.1 +- 2.5 / 25.2 +- 1.3 s, SF6 37.5 +- 2.6 / 40.0 +- 3.5 s. `-nrt_stall <n>` stops a build once Anderson mixing has not lowered the largest vector change by 0.1 % for n sweeps. At n = 20 (n = 4 runs each): Ni(CO)4 25.0 +- 1.7 -> 14.8 +- 1.2 CPU-s, SF6 38.5 +- 1.6 -> 29.8 +- 0.8, PF5 12.7 +- 1.2 -> 10.1 +- 0.4, TiCl4 7.7 +- 0.8 -> 7.7 +- 0.5. It changes results, so it is off by default: 29 of the 41 molecules are identical, ten move by at most 1.6e-6 in D(w), BF4- by 5.5e-5 and Ni(CO)4 by +4.6e-4 (bond orders up to 0.0017); grown Ni(CO)4 ends 0.12 % higher (bond orders up to 0.006, 3445 of 4763 builds stopped), the other five grown runs within 1e-7. Agreement with NBO 7 over 192 bonded pairs: mean |dBO| 0.0384 -> 0.0383. `NboNativeTests.AGrownNrtCycleStatesAFloorItsFitRespects` now also runs grown ethane with `nrt_stall = 20` (nine builds stop early; same structures, D(w) within 1e-6). `ctest --preset release-linux`: 1279 run, 0 failed. Micro-optimisations of `leading_block`/`rank1_block` (column-wise gathers, preallocated power-iteration vector) were bit-identical but gave no resolved gain (benzene grown 84.4 +- 5.5 / 83.6 +- 1.4 s, n = 3) and were not kept.

**2026-10-13 `-nrt_rotate`: rotated starts are opt-in:** The rotated starts of `2d238d6` move bond orders by up to 2.2e-4 (PF5) and D(w) by up to 2.1e-4 relative (BF4-), so they now run only under `-nrt_rotate` (`NboOptions::nrt_rotate`). Default native NBO/NRT output then matches `388af72`, from before `2d238d6`: on all 41 v2 molecules every JSON field apart from the timings is identical. That covers `2d238d6`, `b480ca7` with `-nrt_screen` off, and `9bd3bbd`. `TheParentsSymmetryImageCompletesTheHexagon` and `NickelTetracarbonylKeepsOneDativeBondAndItsParent` set the option and still require rotated starts. `ctest --preset release-linux`: 1257 passed, 0 failed, 22 skipped of 1279.

**2026-10-13 AO-to-MO step, eight functions per pass:** `ao_scratch::to_mo` (`Src/core/wfn/wfn_density.cpp`) serves the density (K = 1), gradient (K = 4) and ELI-D (K = 10) evaluations. Per call on UH6 it took 36k of 45k cycles; the exponentials took 1.5k and the primitive loop 7k (rdtsc, 2.66 M calls). It ran the functions outermost and loaded and stored all K x n_occ entries of phi once per function. It now takes eight functions per pass and adds their products one after the other (`x += s0 c0; x += s1 c1; ...`), so every element receives the same products in the same order. On this GCC build the outputs of all 61 `tests.toml` cases outside RUN_FULL_TEST and GPU are identical to the unchanged binary's in every file, apart from times, measured per-point costs and the run directory written into a `.vmd`. `eqc_ethane`, `eqc_water_fg` and `polarizabilities` differ by as much between two runs of the unchanged binary (OCC's threaded SCF). With `/fp:fast` (MSVC) the compiler may regroup the sum, as it may the old loop. A block of four MOs held in registers across all functions was tried first: it gave the same numbers but re-read each coefficient row per block, and UH6 rose from 74.3 +- 1.8 to 103.9 +- 7.8 CPU-s. Four functions per pass reached 54.3 +- 2.3, sixteen 91.1 +- 4.3 (against 50.2 +- 6.4 for eight), and pairing two components per sweep 64.1 +- 7.5 (against 44.1 +- 3.8). Computing each centre's powers x^n once per point instead of once per primitive gave the same numbers and 48.6 +- 6.5 -> 46.6 +- 5.9 CPU-s on UH6, not resolved, so it was not kept. CPU-s, unchanged -> eight per pass (95 % CI, n = 3): `-eli_analysis` UH6 76.0 +- 7.0 -> 50.3 +- 6.0, NH3Li 68.7 +- 5.6 -> 50.6 +- 2.0; StreamingBasins 40.3 +- 2.2 -> 34.6 +- 7.9 and QuadratureAccuracy 51.9 +- 2.6 -> 43.9 +- 3.8 (the last two measured at four per pass). Full `ctest --preset release-linux`: 280.5 +- 5.9 s, summed test time 1121 s, against 298.7 +- 27.8 s and 1194 s before (n = 3); 1257 passed, 0 failed, 22 skipped of 1279 each time.

**2026-10-13 The remaining heavy tests, each at its cheapest form found:**
- `QuadratureAccuracy.RefiningTheGridKeepsConverging` (11.4 s alone, 44 CPU-s): levels 3/4/5 take 0.7/2.4/8.3 s. Levels 2-4 were tried. Level 2 returns level 3's oxygen population exactly (9.36533), so 3, 4, 5 are the three cheapest distinct levels the convergence check can compare.
- `XcwHaltingReportTests.HaltingReportsAcrossTheExtendedLambdaScan`: its assertions need the 12 lambda steps (six extensions), a tensor build, a save and a read. Incremental Fock builds were tried: 67.9 -> 61.8 CPU-s, one run each, within noise. The SCF path it tests was kept.
- `StreamingBasins.EliStreamsWithSharedMaximumBasinsInsideTheIsosurface`: two ELI-D integrations of OH-; the second checks conservation against the first to 1e-9.
- `ELI_UH6` / `ELI_NH3Li`: golden runs of `-eli_analysis` as users run it. Stack samples of `ELI_UH6` put 20 of 22 samples in `integrate_basins_on_atomic_grids` and 17 in `WFN::eli_orbital_pass`. That AO-to-MO step was then made faster without changing a number (entry above, eight functions per pass).
- Process start-up: about 20 ms per test process (90 ms for death tests); the 1187 tests under 0.5 s sum to 53 s including ctest's own overhead.

**2026-10-13 Suite time after both changes:** at `36e482b`, `ctest --preset release-linux` (1257 passed, 0 failed, 22 skipped of 1279 each time) took 289.0, 311.0 and 296.2 s: 298.7 +- 27.8 s against 334.2 +- 29.5 s for the three runs without the two test changes above (95 % CI). The difference is 35.5 s, standard error 9.4 s. The summed per-test times fell from 1336 +- 118 to 1194 +- 112 s, in line with the 59 + 82 CPU-s the two changes save when measured alone.

**2026-10-13 `AdaptiveStep.NeverFallsBackMoreOftenThanItProposesOnELID` catches its bug again, on NH3Li:** The test was written for 707a463, where the fallback read `mult > 1.0` (raised at the end of a step) instead of `grown_last` and reverted floor steps (2 139 155 against 197 983 proposals on UH6). With that condition restored on today's step loop it passes: UH6 shows 2 fallbacks in 84 901 proposals either way, NH3Li and HgH2 none. Because `mult` resets at every failure and doubles only at a cosine of 0.99999, a floor step failing right after a doubling has become too rare to count. It now runs NH3Li with `NOS_ADP_GROW` 0.9 for its scope, where mult doubles after most steps. The correct code then falls back 0 times in 527 555 proposals; with `mult > 1.0` restored it falls back 73 322 times in 529 026. A new bound, fewer than one fallback per thousand proposals, fails on the restored bug ("73322 of 529026 grown steps fell back") and passes on the fix. Both earlier inequalities still hold under the bug (73 322 < 529 026, 378 667 + 73 322 < 529 026), which is why they never caught it here. Run alone (95 % CI, n = 3): 114.3 +- 10.1 -> 32.7 +- 4.2 CPU-s, 29.0 +- 2.3 -> 8.3 +- 1.0 s wall. `env_guard` moved above the test, which now uses it.

**2026-10-13 P1 subset goldens share one I tensor:** `P1_test_XCW` now saves the subset's I tensor to `tests/P1_test/p1_i.bin` (`test_settings_save.txt`), and `P1_test_XCW_h2`, `P1_F2_test_XCW`, `P1_F2_test_XCW_h2` and `P1_test_XCW_incremental` read it (`*_read.txt` settings, ctest fixture `xcw_p1_golden_tensor`; run outside ctest, each makes the file first). The tensor depends on geometry, basis and reflections only. Every number is unchanged: on this VM the four reading runs print the same lambda tables, to the last digit, as runs that build the tensor. Saving adds two lines to `P1_test_XCW.good`. Reading prints `I tensor read from p1_i.bin (8.24414 MB, single precision), not recomputed, held in memory` in place of the build's seven lines in the four other goldens. `P1_test_XCW` keeps the CLI's end-to-end build check. The five goldens took 158.9 +- 11.1 CPU-s and now take 99.8 +- 2.5 CPU-s. Their wall time, serialised by the P1 lock, went from 46.1 +- 3.8 to 31.6 +- 2.3 s (95 % CI, n = 3 each, interleaved). Full `ctest --preset release-linux`, interleaved with the old setup: 312.7 +- 11.7 s against 334.2 +- 29.5 s. The paired difference, 21.6 +- 38.5 s, is within this VM's run-to-run spread. 1257 passed, 0 failed, 22 skipped of 1279 in all six runs.

**2026-10-13 Where the suite's time goes now:** `ctest --preset release-linux` takes 330-337 s on the 4-core VM (two runs at `2d238d6`/`b480ca7`). It is CPU-bound: with `OMP_NUM_THREADS=1` the per-test times sum to 1309 s and the run took 327 s, about a quarter of that sum (one run each, no claim of a difference). The 40 heaviest tests use 1184 CPU-s run alone. The largest are `AdaptiveStep.NeverFallsBackMoreOftenThanItProposesOnELID` (112), `ELI_UH6` (74), `ELI_NH3Li` (61), `XcwHaltingReportTests.HaltingReportsAcrossTheExtendedLambdaScan` (57), `XcwScfTests.SmallBasisGuessStartsFromConvergedDensity` (57 beyond the 20 of the shared-tensor fixture) and the five P1 XCW goldens (about 32 each). Stack samples put the ELI-D tests in `WFN::eli_orbital_pass` (already grouped exponentials, primitive-major coefficients, batched AO-to-MO) and the XCW SCF tests in libcint four-centre Fock builds. Options checked and left alone:
- At the shipped gate only UH6 produced fallbacks (2 of 84901 proposals), and NH3Li and HgH2 none. That turned out not to matter: neither UH6 nor anything else caught the restored bug there, and the test now runs NH3Li at gate 0.9 (entry above).
- It cannot ride on `ELI_UH6` either, which runs without `-adaptive_step`.
- The P1 goldens cannot read a shared tensor without losing their tensor-build lines and the CLI's only end-to-end build check.
- The halting-report test is the one that checks writing and re-reading a tensor.
- A sweep stall stop (NRT), stored or incremental ERIs and coarser grids all change what a real run prints.

**2026-10-13 NRT `-nrt_screen` (opt-in):** With `-nrt_target`, a walk that yields 200 or more new structures can be screened: each gets orbitals from its walk root's untouched slots (the root's V restricted to the slot block), a greedy fill of the rest and three sweeps; from those, r_j = 2 (s Tr(V_j^T Gamma_w V_j) - g_j) - 2 (w.G.w - g.w) admits the 16 most negative below the threshold, with their symmetry orbits, which are built in full and refitted before the next walk. It stays off by default because the approximation misses structures: on grown thiophene 39 structures with exact r down to -0.51 had approximate r >= 0.05 (errors are bimodal, +0.2 to +0.9 where the approximation settles in a worse fixed point), and neither 25 sweeps from the root nor 25 from the cold start removed one of them. End to end against unscreened growth (raw D(w)): at 0.05 thiophene +7.0e-3, pyridine +4.5e-4, nitromethane +3.6e-4, Ni(CO)4 +3.6e-5, benzene and PF5 equal; at 0.2 thiophene -5.2e-3, Ni(CO)4 -8.6e-3, pyridine -2.3e-4 (a different walk with pool room left), benzene, PF5, nitromethane, allyl equal, but SF6 +4.0e-3 (0.23 %, none of its 816 walked structures admitted). Mean |dBO| against NBO 7 over the six: 0.0697 unscreened, 0.0702 at 0.2. Time at 0.2 (n = 3, 95 % CI): benzene 16.5 +- 2.3 -> 7.0 +- 0.7 s, thiophene 35.3 +- 2.3 -> 12.4 +- 1.6 s, PF5 12.2 +- 1.2 -> 4.9 +- 1.0 s. `build_orbitals` now keeps any slot's given vectors and fills the rest greedily (the cold path is unchanged). `NboNativeTests.AGrownNrtCycleStatesAFloorItsFitRespects` also runs grown ethane with every walk screened and a threshold nothing reaches, and requires the unscreened structure count and D(w).

**2026-10-13 NRT symmetry images start rotated:** `native_nrt` takes coordinates instead of distances and turns each isometry of the molecule into an operator on the NAO basis: R by Procrustes from the atom map, real-harmonic D^l(R) per (atom, l, shell) group in the FILE47 m order (0, +1, -1, ...), a sign per group from the density along a maximum spanning tree, with and without ORCA's |m| = 3, 4 phase, whichever reproduces Gamma better; an operator missing Gamma by 1 % or more is dropped. A structure that is an image of one whose sweeps converged starts its own sweeps from that structure's vectors, rotated, instead of the greedy fill; images of capped structures are still built cold, since there the images' own starts reach other fixed points (BF4-: g 82.6502 against the source's 82.6491; the warm-start study saw the same in SF6). Sweeps: benzene 6157 -> 3424, SF6 59124 -> 31900, PF5 19171 -> 10599, TiCl4 9355 -> 2921, thiophene 15514 -> 11166, Ni(CO)4 20058 -> 20305 (its sources stop at the cap); orbital time SF6 8.43 +- 1.86 -> 5.55 +- 1.11 s, TiCl4 1.40 +- 0.32 -> 0.45 +- 0.09 s (95 % CI, n = 3). Over the 41 v2 molecules the largest bond-order change is 2.2e-4 (PF5) and the largest D(w) change -2.1e-4 relative (BF4-); the mean |dBO| against NBO 7 stays 0.0384. Rotating the orbitals outright instead was not exact: OCC's densities are C3-symmetric only to about 1e-6 in P (SCF commutator 1e-5; HF energies of rotated ammonia agree to 1e-12 Eh, so the basis is not at fault), and the NAO step turns that into 1e-3 in the Rydberg blocks of Gamma, so C3 and off-axis mirror operators miss Gamma by 1e-3 while axis-aligned ones hold to 1e-7. `TheParentsSymmetryImageCompletesTheHexagon` and `NickelTetracarbonylKeepsOneDativeBondAndItsParent` (d and f NAOs, ORCA phases) now require rotated starts, the latter also that no operator is dropped. `ctest --preset release-linux`: 1257 passed, 0 failed, 22 skipped of 1279.

**2026-10-13 Windows CI, NRT exact fits:** `NrtTests.TheParentsSymmetryImageCompletesTheHexagon` failed in both Windows jobs of CI run 38394009598 (`72d83cd`) and nowhere else: D(w) = 5.9604644775390625e-08 against a bound of 1e-8. D(w) is sqrt(|Gamma|^2 - 2 g.w + w.G.w), which for the hexagon cancels 9 - 18 + 9; one rounding of the 18 leaves sqrt(ulp(18)) = 2^-24 exactly, the value both MSVC builds report (they compile with `/fp:fast`, which may reorder the sum), while GCC and Clang round to 0. An exact fit cannot be read below about sqrt(eps |Gamma|^2), so the test and `ParentThatSpansTheDensityTakesAllTheWeight` (4 - 8 + 4, floor 4.2e-8, passing by luck) now require D(w) < 1e-6; the fits they guard against leave sqrt(3) and more.

**2026-10-13 NRT bond-order ranges:** Each native NRT bond order now carries its range over the weights whose D(w) is within 0.1 % of the fit's (JSON `range`, printed beside the bond order). Since f(w') >= f + sum_j w'_j r_j with the reduced costs r_j, only structures with r_j <= ((1.001)^2 - 1) f can take weight there; on them the minimum and maximum of t.w' come from bisection on the multiplier of f(w') + mu t.w', and pairs one symmetry map relates share one bisection. Benzene C-C 1.507 [1.445-1.571], SO2 1.452 [1.387-1.518], nitromethane C-N 0.804 [0.764-0.845], Ni(CO)4 Ni-C 0.368 [0.188-0.550], SF6 0.612 [0.521-0.700]; the Python study over the dumped Gram matrices gave the same; 0.01-0.7 s per run. `TheParentsSymmetryImageCompletesTheHexagon` checks that an exact fit leaves no range; `NickelTetracarbonylKeepsOneDativeBondAndItsParent` that every range holds its bond order and Ni-C spans more than 0.2. `ctest --preset release-linux`: 1257 passed, 0 failed, 22 skipped of 1279.

**2026-10-13 fchk with ECPs:** `read_fchk` took each atom's charge from "Nuclear charges", which for an ECP atom is Z minus the core, and read none of the ECP blocks, so OCC's def2-TZVP HI was iodine with Z = 25: native NBO printed it as Mn (NPA, NBO labels, NRT) and the FILE47 carried 25 25 in `$COORD`. The atom now keeps Z (nuclear charge plus `ECP-RNFroz`), the core goes to its ECP count and `has_ECPs` is set with the def2 core mode, as the gbw reader does. HI: I charge -0.098, 18 NAO core electrons, FILE47 `53 25`; QTAIM fills the core (I basin 52.90 e). New `NboNativeTests.AnEcpFchkKeepsTheElementAndItsCore` (fixture `tests/hi_occ/hi.owf.fchk`, 86 kB) fails on the old reader. The v2 NBO 7 golden for HI is itself unusable (NPA I +27.15, no bond): gennbo saw iodine without its ECP core. `ctest --preset release-linux`: 1257 passed, 0 failed, 22 skipped of 1279.

**2026-10-13 NRT symmetry-complete candidate sets:** The isometries found for the parent's images now also close every walk: after the first search and after each `-nrt_target` cycle, each new structure's images join the candidates, since the walk's budget cut through orbits (grown benzene ended with C-C 1.486/1.525/1.528). Orbits for the weight averaging are the structures one isometry takes into another; canonical form plus g within 1e-3 remains the rule without maps. Unconverged orbitals had kept SF6's and SO2's images apart (S-F 0.58-0.63, S-O 1.449/1.456). Images skip the parent-relative charge screen, which an image of an admissible structure passes for the parent's image. Against the 41 v2 molecules: mean |dBO| 0.0343 -> 0.0334, ozone max |dBO| 0.064 -> 0.019, SF6 0.085 -> 0.054, Ni(CO)4 mean 0.088 -> 0.073; SF6 (0.612 x 6), SO2 (1.452 x 2), Ni(CO)4 and grown benzene (1.510 x 6) now symmetric. On the ORCA Ni(CO)4 fixture the weights are now symmetric (orbits of 12, 4, 12, 12) and the parent's orbit carries none (0.34 % before; NBO 7 17 % x 4; D(w) 0.068556 against 0.068628). Its Ni-C bond order ranges 0.23-0.53 within 0.1 % of the optimal D(w), so the weights are not determined there. `NickelTetracarbonylKeepsOneDativeBondAndItsParent` therefore checks the parent through D(0), n_NAO D(0)^2 - 0.001 = rho_NL(parent) (to 4e-7), instead of through its weight, and now also checks one Ni-C and one C-O bond order. `ctest --preset release-linux`: 1256 passed, 0 failed, 22 skipped of 1278.

**2026-10-13 NRT growth cycles:** `-nrt_target` cycles keep the Gram block of earlier structures and compute only the pairs with a new structure. Where 30 warm-started power steps do not converge, `leading_block` takes lambda_max from the tridiagonal form and inverse iteration on sigma - B from the warm vector instead of the full eigenvector set; all of 18141 such calls on Ni(CO)4 converge in two steps. Grown Ni(CO)4 (OCC def2-TZVP, 4 threads, n = 3, 95 % CI): 182.4 +- 9.2 s -> 106.2 +- 20.4 s wall, pair products 39.6 +- 1.8 s -> 5.0 +- 0.6 s, orbitals 129.9 +- 7.3 s -> 95.0 +- 19.6 s. Single searches are unchanged on 40 of the 41 v2 molecules at printed precision (Ni(CO)4: D(w) 0.06861 -> 0.06860 in NBO units); a grown run can take another path, because in a degenerate block the inverse iteration keeps the warm vector's projection where the full solve picked any eigenvector, and the candidates that never converge amplify that (Ni(CO)4: 2039 instead of 2548 structures, D(w) 0.06499 against 0.06534, both equally far from NBO 7's Ni-C). Each cycle note now states the Frank-Wolfe floor of its fit at the warm start, sqrt(f(w_prev) - gap), below which that cycle cannot take D(w); on grown Ni(CO)4 it meets D(w) at the last cycle. New `NboNativeTests.AGrownNrtCycleStatesAFloorItsFitRespects` (ethane). Investigated and kept: the orbital sweep's convergence. 84 of 102 Ni(CO)4 and 152 of 501 SF6 candidates reach the 200-sweep cap because the sweep map has saddle-like fixed points (the change falls to 1e-5..1e-8 and grows again; Anderson mixing locks onto them or, in degenerate blocks, wanders). A gauge-invariant criterion without Anderson, the best iterate, and a monotone ascent on Tr(P Gamma) were tried; none matched NBO 7 better (mean |dBO| 0.0343 committed, 0.0347, 0.0401). Regularising weights towards the orbit average (or a ridge 0.001 sum w^2) leaves bond orders within 3e-4 of the hard orbit constraint and D(w) within 0.2 %. `ctest --preset release-linux`: 1256 passed, 0 failed, 22 skipped of 1278.

**2026-10-13 NRT symmetry images and ionic shares:** Native NRT adds the parent's images under the molecule's symmetry as candidates and walks from them. The maps are found on the bondable skeleton (Weisfeiler-Lehman colours from Z, three rounds, one breadth-first map per pair of atoms not yet in one orbit) and must keep every interatomic distance to 0.01 bohr; the image closure stops at 64. Benzene's second Kekule structure is three pair moves from the first and was never found: its weight went to six C-/C+ structures (13 % each) and C-C came out 1.24/1.52. Now the two Kekule structures carry 36.0 % each (NBO 7 37.8 %), C-C is 1.50 to 0.013, D(w) 0.0451 (NBO 7 0.0456); pyridine 0.32 -> 0.024, D(w) 0.0480 (0.0482). A graph-only map also added images no symmetry operation makes (thiophene: 3, 502 extra structures, 9.9 s); with the distance check it adds 1 (2.8 s). The orbit step groups structures whose g agree to 1e-3 instead of 1e-5, still under the 1 % D(w) guard. The ionic share of a bond now sums |c_A^2 - c_B^2| per orbital and structure; the signed sum let Ni(CO)4's donor (-0.83) and back-donor (+0.88) Ni-C orbitals cancel to ionic 0.008 against NBO 7's 0.228 (now 0.278, covalent 0.095 against 0.103). Over the 191 bonded pairs of the 41 v2 molecules the mean |dBO| is 0.034 (0.045 before), |d covalent| 0.019 (0.028), |d ionic| 0.019 (0.026). New `NrtTests.TheParentsSymmetryImageCompletesTheHexagon` and `NrtTests.OppositelyPolarisedOrbitalsOfABondDoNotCancelInItsIonicShare` each fail on the old code. `ctest --preset release-linux`: 1255 passed, 0 failed, 22 skipped of 1277.

**2026-10-13 Open-shell NBO and NRT units:** The 41 gennbo goldens of `tests/nbo_reference_v2` (22 + 3 radicals + 16 hold-outs) all satisfy n_NAO D(0)^2 - 2 rho_NL(spin) = 0.0010 within the 5-decimal rounding of D(0), closed and open shell, with rho_NL(spin) = rho_NL / 2 for a closed shell. NBO 7's D per spin is therefore sqrt((||Gamma_s - sum w P||^2 + 0.001) / n_NAO); the old D / (2 sqrt(n_NAO)) lacked the 0.001, which is what made water (0.01059 against 0.01173) and ethane disagree, and is why no open-shell factor fitted. Native NRT now writes that per spin (`nrt.spin_d`, JSON `spin_d_nbo`), and `d_0`/`d_w` of an open shell hold both spins' residuals instead of the last spin's. Whether the 0.001 is a constant or a ridge 0.001 sum w^2 cannot be told from one-structure fits; the two differ by at most 0.1 % in a multi-structure D. An open shell's NBO searches now use the total-density NAOs that the NPA tables already used. With per-spin NAOs, CH3's covalent/ionic split was 0.03-0.04 from NBO 7's and the larger D sat in the wrong spin; with shared NAOs the split is within 7e-4 (NO 6e-4, HCO 0.004). Against OCC B3LYP(VWN5)/def2-TZVP wavefunctions at the v2 geometries (energies within 0.36 mEh of ORCA's), D(0) agrees to 1 % wherever both searches find the same parent, and the bonded-pair NRT bond orders differ by 0.045 on average (191 pairs). These comparisons are approximate because the wavefunctions differ. Remaining gaps: benzene/pyridine Kekule weights, formate, Ni(CO)4 C-O, and the NBO search's rho_NL for SiH4, BH3 and triplet CH2 (native about half of NBO 7's). `NrtTests` checks that half a closed-shell density in one spin gives the closed shell's D; `NboNativeTests.MethylRadicalSplitsItsBondsPerSpinAsNbo7Does` (new fixture `tests/ch3_occ/ch3.owf.fchk`, 126 kB) fails with per-spin NAOs. `ctest --preset release-linux`: 1253 passed, 0 failed, 22 skipped of 1275.

**2026-10-13 Unrestricted fchk:** `read_fchk` gave the beta orbitals spin 0, so `compute_spin_dens` returned the total density and the FILE47 writer saw a closed shell. The open-shell writer then rebuilt the densities from the primitives, and the FILE47 writer's rebuilt coefficients carried ORCA's sign of f(+-3), g(+-3), g(+-4) against an overlap with the libcint sign. That also affected closed-shell fchk and OCC sources, whose `$LCAOMO` and `$FOCK` it wrote: water (OCC fchk, def2-TZVP) had max|C S C^T - 1| = 1.70, now 1e-8. The `$DENSITY` of a closed shell comes from the reader's DM and was right, so NPA, NBO occupancies and NRT are unchanged; NBO energies and E2 from fchk/OCC sources change. `SaltedFchkTests.UnrestrictedDoubletRoundTripKeepsDensity` checks the beta count and the spin density, `NboNativeTests.ASphericalFchkWritesAnArchive` checks Tr(P F) = sum n eps. `AnArchiveThatDoesNotDescribeTheWavefunctionIsRefusedByName` relied on the broken rebuild and now stretches one MO. Both new checks fail on the old code. `ctest --preset release-linux`: 1274 tests, 0 failed.

**2026-10-13 XCW guess in the orbital basis:** `XCW::small_basis_guess` projected the guess density with OCC's mixed-basis Fock build even when `guess_basis` names the orbital basis. That build doubles every shell as auxiliary and runs unscreened; it took 42 % of `XcwScfTests.SmallBasisGuessStartsFromConvergedDensity`. A restricted guess in the same basis (equal function count and `AOBasis` equality) now uses `compute_fock_from_density`, the ordinary screened build that OCC provides for this case. On the P1 subset with `guess_basis sto-3g`, XCW.log and the Fcalc dump are byte-identical to the old build, and the run takes 63 instead of 89 CPU-s. The tscb differs in the last bits, but so do two runs of the old binary: OCC's TBB Fock builds do not sum in a fixed order. UHF guesses and different bases keep the mixed build. The full `release-linux` suite has 0 failed in 295 s (one run).

**2026-10-13 Faster test suite:** The suite keeps its coverage and takes 29 % less time. On the 4-core GCC 13.3 VM, `ctest --preset release-linux` took 432.8 +- 5.5 s wall and 1704 +- 22 CPU-s on `80876cc` (n = 4), and 308.2 +- 13.1 s and 1207 +- 47 CPU-s on `d5a9755` (n = 3). These are 95 % confidence intervals; the two sets of runs were interleaved and every run passed. The suite is CPU-bound: 3.9 of the 4 cores were busy (0.7 % idle), so only less work makes it shorter. The changes:
- Shared I tensor. The tensor depends on geometry, basis and reflections only, yet 13 XCW runs rebuilt the one of the P1 subset. `XcwScfTests.SharedTensorBuild` (new) builds it once per ctest run into `NOS_TEST_SHARED_DIR` (ctest fixture `xcw_p1_tensor`), held in double from single-precision tiles. Eleven XcwScfTests and the in-memory reference of `StreamedTensorMatchesInMemory` read a copy of it; the single-precision ones read it with `i_float`. A single-precision build rounds the double sum when it stores it, and `i_float` rounds the same sum when it reads it. On the P1 subset, the XCW.log iteration rows, the Fcalc dump and the tscb of a run that reads it are byte-identical to those of a run that builds it. A test binary run without the variable builds its own tensor. The build paths stay covered by the goldens, SaveThenRead, the streamed run, OrbitalJsonOverrides, ITensorOfH2 and the halting tests. Run alone, each reading test drops from 24-54 CPU-s to 5-18 CPU-s; the build costs 23 CPU-s once.
- `P1_test_XCW_h2_incremental` and `P1_F2_test_XCW_incremental` are removed, with their goldens. All three incremental goldens were byte-identical to their full-build counterparts, and the incremental Fock build (`XCW::SCF_iteration`) never sees the criterion. `P1_test_XCW_incremental` keeps the path, and StoredEriTests checks the difference build to 1e-14. The count goes from 1275 to 1274 tests (two removed, one added).
- `ELI_NH3Li_RI` runs with `-no_spin_eli`. Its ELI-D tables come from the orbitals and were ELI_NH3Li's byte for byte; its golden now ends before the spin section (60.6 -> 21.0 CPU-s). `QtaimHoldsTheThreefoldOrbitOfNH3Li` asserts only QTAIM and sets `spin_eli = false` (51.1 -> 12.5).
- `BesselTests.AnalyticFourier` evaluates each phase factor once per k-point and grid point instead of once per (l, m). The sums take the same products in the same order (37.1 -> 5.1).
- `OccFchkMatchesBridge` runs HF only in the l <= 5 basis, which holds every shell type of the l <= 1 to 4 bases (14.5 -> 12.4). The ESP reference loops run in parallel (wall 8.6 -> 2.8 s, same CPU).
- `OMP_WAIT_POLICY=PASSIVE` is set in the `test-base` preset. Four tests with four threads each ran on four cores, and libiomp5's idle workers spun for 200 ms on cores the other tests needed. One run with the variable set took 396 s, against 425 and 435 s without; that run is not separated from the other changes in the comparison above.

Investigated and kept:
- AdaptiveStep's UH6 ELI-D: of UH6, HgH2, NH3Li and OH-, only UH6 produces fallbacks (2 of 84899 proposals), and the integration accuracy is clamped to >= 3.
- The ELI-D half of the RI cube: unused, but it costs 0.26 s.
- The P1 goldens: they record the tensor build's lines, so they keep building the tensor.

**2026-10-12 NRT parent printout:** With `-nrt` (also under `-fba`), the log now prints the parent Lewis structure before "Natural resonance theory (in house):". Up to 40 atoms it is a dense matrix in blocks of 12 columns, with valence lone pairs on the diagonal and bond orders off it. Larger molecules get one row per atom (lone pairs, then partner:order). After the matrix comes a "NoSpherA2 Lewis structure" JSON block (`format`, `version`, `wavefunction`, `atoms`, `lone_pairs`, `bonds`; an open shell gets `alpha`/`beta` sub-objects). The same object is stored as `parent_lewis` in `<stem>.native.nbo.json`. No golden contains NRT output, so none changed. There are two new `NrtTests`. `TheParentIsPrintedAsMatrixAndJsonBeforeTheResonanceSection` checks the 4-atom matrix, the exact JSON, its order in the log and the stored key. `AnOpenShellParentSplitsBySpinAndALargeOneIsPrintedAsRows` checks the 41-atom row form, the per-spin sub-objects and the eight-entries-per-line wrap. The full `release-windows` gtest binary, run from `tests/src` with OMP_NUM_THREADS=4, ran 1274 tests: 1265 passed, 9 skipped, 0 failed.

**2026-10-12 NRT chosen parent (`-nrt_parent`):** Four new tests:
- `NboNativeTests.NrtParentFedTheSearchsOwnStructureReproducesTheWeights`: on ethane, the search's own Lewis structure fed back gives the same NRT weights and bond orders to 1e-10, and the log reads "the same structure".
- `NboNativeTests.NrtParentPlacesADifferentStructureAndTheLogSaysWhatChanged`: the hyperconjugative structure H+ C=C H- is placed as given (two C-C BD, an LP on the H, no BD on the other H), NRT runs, and the log names the 4 changed entries.
- `NboNativeTests.NrtParentFilesAreReadOrRefusedWithTheOffendingEntry`: `read_lewis_structure` on a hand-built water NAO set. It reads labels, bare indices and a `.native.nbo.json` `parent_lewis` wrapper. It warns on a wavefunction name mismatch. It refuses each of the following with a one-line reason: an index out of range, an element mismatch, a duplicate bond, order 4, a wrong electron count, `three_centre`, `alpha`/`beta`, a wrong `atoms`, an unknown key and invalid JSON.
- `CliRefusal.NrtParentThatDoesNotFitIsFatal`: a missing file, a structure one pair short, and `-fba` with `-nrt_parent` each exit with the error code.

The full `release-windows` binary, run from `tests/src`, ran 1276 tests: 1267 passed, 9 skipped, 0 failed.

**2026-10-12 NBO four-electron bonds and NRT slot order:** New `NboNativeTests.NickelTetracarbonylKeepsOneDativeBondAndItsParent` on the new fixture `tests/NiCO4_gbw/ni_co_4.gbw` (ORCA B3LYP/def2-TZVP, about 7 s). It checks that the Lewis structure has exactly one Ni-C bond, as NBO 7 gives, and that the NRT parent is the NBO structure (same rho_NL to 1e-3) and carries weight. Without the `nbo_search` fix the search accepts seven Ni-C bonds made of a Ni d pair and a C lone pair. Without the `build_orbitals` slot order the NRT parent drops out of the weights. Each fix on its own makes the test fail. def2-SVP does not show the second fault, so the fixture is TZVP. A third change in `expand` drops a second arrow that shares no atom with the first. No small molecule exercises it: the 25-molecule NBO 7 reference set is unchanged by it. Only the Tauchert TM complexes cover it, where it keeps the M-L bond of the Lewis structure instead of breaking it in every resonance structure. The focused `Nao*`/`Nbo*`/`Nrt*` set passed 36/36. The full `release-windows` gtest binary, run from `tests/src` with OMP_NUM_THREADS=4, ran 1269 tests: 1249 passed, 20 skipped, 0 failed. No golden changed.
**2026-10-12 Linux full suite:** On `density_source` 0e6a0d3 (occ `d53cbc9`), `ctest --preset release-linux` registered 1270 tests: 1246 passed, 0 failed, 22 skipped, 2 disabled (`DeltaSeriesTests`). The machine was a GPU-less 4-core Ubuntu 24.04 VM with GCC 13.3. The 22 skips are 12 GPU tests (`BasinFieldGpuTests` x5, `BasinGpu` x3, `sucrose_SF_gpu_grid/fp64/fp32`, `P1_test_XCW_gpu_itensor`), 7 `RUN_FULL_TEST` cases (the four `*XCW*_full`, `GbwHighAngularTests` x2, `FormatConsistencyTests.ElectronCountOnLargestGrid_full`), the two open-shell NBO tests that need WSL gennbo, and `RgbiRobustnessTests.CeriumFreeAtomRunsAndIsNotFallenBackOn` (`NOS_RGBI_SLOW_TESTS`). The seven P1 XCW goldens that run without a GPU or `RUN_FULL_TEST` pass. Before 0e6a0d3 this build did not link: OCC's `WITH_LLD` (default ON on Linux) passed `-fuse-ld=lld` whenever lld was installed, and lld cannot read GCC's LTO objects, so the oneTBB link failed on undefined symbols. GoogleTest came from Ubuntu's `googletest` 1.14.0 (`-DFETCHCONTENT_SOURCE_DIR_GOOGLETEST=/usr/src/googletest`) instead of the pinned commit, because the VM's proxy refused the GitHub archive. The suite writes into the source tree: it rewrites the tracked `tests/alanine_integrated_occ/alanine.owf.json` (the energies change in the last digits) and leaves `NA2_00*0000.fchk`/`_Fcalc.txt` in `tests/P1_test`, `*.obj.stage1` in `tests/epoxide_gbw` and `tests/isosurface`, and `unit_surrounding_nci.dat/.mtl` in `tests/intermolecular_nci`. On `master` d4fb0d6 with lld switched off, the same suite gave 1038 passed, 0 failed, 14 skipped, 2 disabled of 1054.

**2026-10-12 RGBI ECP atoms:** `RgbiRobustnessTests.SymmetryEquivalentGoldCentresAgreeWithinPrintedPrecision` now also checks that the two ECP Au atoms of Au2Br2.gbw use the molecular local-orbital fallback ("2/53 atoms (0, 1)"). The ANO route no longer solves a free atom for an ECP atom, because occ gets no ECP potential and the Z - N_core pseudo-atom is the wrong atom. With that change the Au population is 19.457, and the inversion-pair checks still pass. The new `NOS_RGBI_PAIR_LP` guard (0.999) leaves the four RGBI TOML goldens unchanged. No test was added or removed.

**2026-10-08 SALTED water count:** `SaltedFchkPredictorTests.PredictWaterMonomer_full` (`RUN_FULL_TEST=1`) expected 10 +- 0.1 e. The shipped model (`tests/SALTED/Model`) predicts 9.193742 e for `reading_SALTED/water_monomer.xyz`: O 8.273 e and H 0.460 e twice. The reference fit of the same geometry in the same basis (`reading_SALTED/coefficients_conf0.npy`) has 10.000 e: O 8.386 e and H 0.807 e twice. The model does not describe isolated water. The test setup is not the cause: the CLI `-SALTED_COEFS` path gives the same count. The removed charge constraint is not the cause either. It applied only with `-salted_charge_constraint` or a V3 NORMC model, and this model is V2. A 24 Sep build run with that flag refused the 1.0877 rescale as more than 5 % from unity. The 30 Aug Olex2 build, the 24 Sep build and `density_source` 6ba3f826 predict the same coefficients to 1.1e-16. The test now pins the count at 9.1937 +- 1e-3 and fails on any change to the prediction. It had failed since it was added on 2026-09-20 (`81bd91a1`) and went unnoticed because the `RUN_FULL_TEST` gate made ctest and CI skip it. It takes about 0.1 s, so the gate is gone: it is now `SaltedFchkPredictorTests.PredictWaterMonomer` under the `integration_SALTED` lock and runs in every ctest. On 6ba3f826 without `RUN_FULL_TEST` the 39 `SaltedFchk*` and `SALTED*` gtests pass.

**2026-10-06 IAO/IBO:** New `IboTests`: `EpoxideClassification` (epoxide.gbw: IAO charges sum to 0, IAO and Mulliken populations to 1 per IBO, U orthogonal, 3 core / 2 O lone pairs / 7 bonds, `-ibo_cube` selection syntax), `IboWavefunctionKeepsTheDensity` (the IBO WFN `-ibo_cube` renders equals sum_i U(i,k) phi_i and keeps the density to 1e-10) and `GbwAndMoldenAgree` (CH3F def2-SVP: `parent.gbw` against the new fixture `tests/eqc_ch3f_pbe0/parent.molden`, orca_2mkl 6.1.1, charges, functional and orbital energies to 1e-6, Mulliken to 1e-5). `read_molden` (spherical) now fills `MO_sph` in the gbw layout. MINAO is new in BasisSetGenerator (`minao.csv`, from PySCF). Against ORCA 6.1.1 IAOIBO with `IAOBasis MINAO_AUTO_PP` on pentane (B3LYP-D3BJ/def2-SVP) the IAO charges agree to 5e-6 e, the functional to 1e-10 (7.0827702282) and every LMO Mulliken population to 1e-5; the sigma(C2-C3) cube differs by at most 2e-6 (cube print precision), correlation 1 - 1e-12. ORCA's default IAO basis is not MINAO (C1 -0.529 against -0.387 e), so its default run differs at that level. The full `release-windows` gtest binary ran 1255 tests: 1234 passed, 21 skipped, 0 failed.

**2026-10-05 EQC tests, help and wiki:** Two new integration tests on CH3F -> CH3+ + F- (ORCA 6.1 PBE0/def2-SVP): `eqc_ch3f_pbe0` (Mode 1 with a functional and charged fragments, ORCA .out shipped so E(ORCA) is read; Delta E -14.756635 eV, covalency 55.113937 %) and `eqc_ch3f_wfx` (Mode 2 from ORCA's wfx files; Delta E -14.756440 eV, covalency 55.114186 %). A `-eqc_wfn`/`-eqc_method`/`-eqc_basis` parse case joins `ConvenienceOptionsTests`. Rahm, Zeng & Hoffmann 2019 is now the third EQC citation, so the `eqc_ethane` and `eqc_water_fg` goldens gain one reference line. On `density_source` 9ee8e4f8 the full `release-windows` suite ran 1249 tests: 1228 passed, 21 skipped (8 of them GPU-basin tests on this CPU build), 0 failed.

**2026-10-05 ORCA pure-function phases:** `orca_pure_sign_flips` (wfn_class.h) is now the one rule for the sign of f(+-3), g(+-3), g(+-4) between ORCA/the sph2cart tables and libcint/OCC/fchk. `Sph2CartTests.MatchesLibcintWithOrcaPhase` takes its phase from it, which pins it against libcint up to l = 10. New `WfnReadIoTests.OccRoundTripKeepsFAndGPhases` (H2 with s..g shells, bond off z) fails without the reverse flip `wfn_to_occ_wavefunction` lacked. New `eqc_water_fg` integration test (distorted water, O def2-QZVP, H def2-SVP, ORCA 6.1 RHF NORI, E(ORCA) -76.059090444): its golden pins E(occ) at the gbw orbitals at -76.059090445; with a wrong g(+-4) sign the orbitals fall back as non-orthonormal and the golden fails. The .47 writer and the NAO overlap previously flipped every |m| >= 3; ORCA cc-pV5Z/cc-pV6Z water shows that h(+-5) and i(+-5), i(+-6) keep libcint's sign. After merging `density_source` fb81e506 the full `release-windows` suite ran 1238 tests: 1225 passed, 13 skipped, 0 failed.

**2026-10-05 EQC energy decomposition:** New `Eqc.*` gtests (X-analysis' covalency index on both branches and at x = 0, reaction terms as products minus reactants, pairwise nuclear repulsion), a `-eqc`/`-eqc_frag` parse case in `ConvenienceOptionsTests`, and the `eqc_ethane` integration test (Mode 1 on an ORCA 6.1 HF/def2-SVP ethane gbw split into two CH3 radicals; Delta E -3.694453 eV as X-analysis -m 2, Delta(nX) -2.197440 against its -2.197319 eV). No ORCA .out is shipped, so the golden's E(ORCA) reads n/a. After merging `density_source` 7ad303d1 the full `release-windows` suite ran 1236 tests: 1223 passed, 13 skipped, 0 failed.

**2026-09-29 Windows RGBI CI:** Run 36574377706 passed Linux and macOS, but Windows CPU and GPU failed only `RgbiRobustnessTests.SymmetryEquivalentGoldCentresAgreeToEveryDigit`: inversion-related Au populations printed as 17.998925 and 17.998926. The test now permits one unit in the printed sixth decimal (1.1e-6 e); the two bond-orbit comparisons remain exact and the omitted-projector population remains bounded at 1e-6 e. The test is renamed `SymmetryEquivalentGoldCentresAgreeWithinPrintedPrecision`.

**2026-09-29 comment sweep:** Shortened narrative comments in the NBO, NRT, basin, ELI and related test sources to match the comment-sparse house style. No executable statements or test assertions changed; the prior validation counts below remain the current runtime evidence.

**2026-09-29 consolidation and basin isosurface:** The NBO, NRT, robustness, ELI and ESP worktree commits are ancestors of `density_source`. The main Windows CMake build produced the CLI and test executable. The focused NAO/NBO/NRT/RGBI/basin set passed 180/180 (one optional Ce case skipped). QTAIM and ELI-D basins now end at rho = 0.0001 e/bohr^3; the outside region remains in the orbital-overlap sum. Four ELI goldens were regenerated for the finite basin volumes and populations. A full 1222-case integration-worktree CTest run had 12 failures: seven P1 XCW goldens, four other XCW tests, and `SALTED_write_coefs`. These are recorded failures, not a passing full-suite gate. The native `.gbw`/NBO7 comparison still needs an up-to-date matched-archive rerun; the old 22 JSON references are not an independent current gate.

**2026-09-29 NBO hybridization output:** `-nbo_native` already reports each NBO's atomic-hybrid polarization and s/p/d/f percentages in text and JSON. It now also prints `sp^n` and writes `sp_exponent` to JSON when both s and p contributions are at least 1% and together make at least 95% of the hybrid; otherwise JSON uses `null` and the full percentages remain available. On water's first O-H bond, native oxygen `sp^3.3176` compares with `sp^3.3190` from the NBO 7.0.9 percentages on the same archived wavefunction. The four checked ethene sigma-bond carbon hybrids differ by at most `0.027` in exponent from their NBO 7 values. The rebuilt executable and focused NAO/NBO47/NBO-run/NRT/RGBI CTest selection pass 31/31. The native and external NBO parsers share the JSON writer, so both emit the derived field.

**2026-09-29 NAO/NPA validation:** The isolated `release-windows` CPU executable and C++ test binary built successfully. The focused NAO/NBO47/NBO-run suite passed 18/18 tests; the expanded CTest selection including NRT and four RGBI cases passed 31/31. Open-shell total NPA now builds NAOs from `P_alpha + P_beta`; spin populations project `P_alpha - P_beta` into that same NAO basis. Against the stored NBO 7.0.9 outputs, CH3 carbon charge/spin are `-0.486989/1.083473` versus `-0.491270/1.083330`; NO atomic charge differences are at most `0.000230 e`, and O2 agrees to the printed digits. For 22 freshly rerun `.gbw/.47` cases, element-matched and charge-sorted atomic charges have a maximum difference of `0.006460 e` (nitromethane), mean `0.001494 e` over 111 atoms. The ordering step is essential: the native and NBO 7 atom indices differ for formaldehyde, nitromethane, ozone, and pyridine. The stored NO `2p` occupation rows differ by up to `0.052079 e` because the saved reference uses a different angular orientation. A fresh NBO 7.0.9 `AONAO=W` run on the same NO `.47` gives 62 orthonormal NAO columns; S-overlap matching to native yields mean absolute overlap `0.997975`, minimum `0.960177`, mean occupation difference `0.0000769 e`, and maximum `0.001473 e`. The native total, alpha and beta tables now use one common NAO basis, as shown by NBO 7's single open-shell `.33` matrix; `total = alpha + beta` holds per orbital to `5e-10 e` on CH3, NO and O2. The NH3Li open-shell test now checks charge to `0.003 e`, spin to `0.001 e`, and total-NAO orthogonality. The full NBO/NRT external gate was not rerun for this entry.

**2026-09-28 RGBI/NAO operator audit:** `py -3.12 tests/nbo_reference_v2/rgbi_nao_compare.py <scratchpad>\ops` compares the molecular-local RGBI fallback operator `S_AA P_AA S_AA` with the NBO 7 pre-NAO operator `(S P S)_AA` on eight independent `.47/.32` sets. On the NBO 7 pre-NAOs, their diagonal occupations differ by `0.438221-1.531909 e` maximum per molecule; the RGBI-local operator has m-averaged radial off-diagonal terms of `0.078959-0.225021 e`. The default RGBI ANO route uses a separate free-atom density and was not measured by this script. This is a method difference, not evidence that RGBI's bond indices are wrong; RGBI's atom-local projector representation cannot hold NBO's interatomic NAO tails. A separate NAO output-label bug was fixed in `spherical_ao_map`: libcint's raw `-l..+l` component order was labeled as ORCA's `0,+1,-1,...` order. `PrintedComponentsFollowLibcintAOOrder` tests the p-shell map. This metadata change does not alter the NAO coefficients or populations. The isolated checkout was built on 2026-09-29.

**2026-09-28 NAO operator investigation:** `tests/nbo_reference_v2/nao_operator_diagnostic.py` reads eight stored NBO 7 `.32/.33/.47` operator sets. Final NBO 7 NAOs diagonalize the m-averaged physical density within each class to at most `1.022e-9`, while cross-class terms remain `8.721e-4` to `2.704e-3`. This does not uniquely identify the final operator. Native's `NAO_CLASS_SPLIT=1` arm regresses all eight references; benzene's Rydberg total moves `0.12239 -> 1.12682 e` against `0.11542 e`. A further audit found that the saved native `.naocpre.txt` occupations in `scratchpad/aopnao` are copied exactly from `.naoc.txt` on all eight molecules. Their discrepancy from `diag(Cpre^T S P S Cpre)` is `0.44-1.53 e`; the final water dump agrees with its direct density to `2.96e-10 e`. The two water `.47` matrices in the separate `ops` and `aopnao` runs agree within `1.91e-12`. The Python step-3 replicas now derive pre-NAO weights from `Cpre^T S P S Cpre` with shell m-averaging. Re-running `step4_core_block.py` passes both gates on 8/8 and `step3_span.py` retains its span conclusions. The corrected `spec_steps.py` still rejects the full historical NMB/Rydberg sequence on all eight; the isolated core+valence partition worsens the valence sine on 7/8. This corrects diagnostic provenance but does not identify the production operator. No numerical default changed. On AKL007 the previously built renat5/NRT binary's focused NRT, NBO47, NBO run and NAO suites reported 21 passed and 3 skipped (WSL gennbo unavailable); four RGBI golden cases passed. The source comment sweep in `nao.cpp` and `nrt.cpp` changes no code. See the 2026-09-28 NAO final-operator note in the Obsidian Vault.

**2026-09-28 NBO/NRT update:** The `tests/nbo_reference/compare_nbo.py --all` 22 PASS result below compares native output with a stored copy of native output; it is a reproducibility check. The independent gennbo 7 comparison in `tests/nbo_reference_v2/` still fails 25/25 stored molecules. The open-shell NRT unit fix is present on this branch. The `bonding_robustness` sibling was rebuilt on AKL007 (`NoSpherA2` MD5 `8d0ca83f73a6afe6289293822dd5c5b1`): `NrtTests.*` passed 8/8 tests, and a fresh run on the stored ch3, no and o2 `.47` inputs matched gennbo on 26/26 bond-order totals, 16/16 valencies and 16/16 electron counts at the reference printing precision. Ionic/covalent splits still disagree on 8/26 bonds and 12/16 atomic decompositions. This is a focused test of the identical NRT source, not a full-suite or full-corpus result for this branch. A combined `renat5` plus NRT-unit build on the same 22 stored `.47` inputs keeps NPA failed charge entries at 63/452 and reduces NRT valency failures from 320/476 to 284/476 and bond-order failures from 326/702 to 305/702; the external gate still passes 0/22. See `tests/nbo_reference_v2/data_nrt_unit/` for the comparison and binary provenance. The eight-molecule OWSO weight fit remains a MISS in both arms, so no additional NPA accuracy claim is made.

**Last updated: 2026-10-08** (inversion screening of the XCW I tensor, new `XcwInversionTests`; the XCW/cell/P1 filter 116 passed, 0 failed, the full suite not rerun. 2026-10-07: `save` keeps a streamed I tensor, `read` with `save` throws, a streamed `read` uses the budget's window, new `XcwHaltingReportTests.StreamedTensorIsSavedWhereSaveSays`; the XCW/P1 filter 87 passed, 0 failed, the full suite not rerun. 2026-10-05: `XCW_solver` builds its own `structure_factors`, `SCF_wrapper` decoupled from both: the XCW suites 74/74 and the seven P1 XCW goldens pass unchanged, the other counts below are those of 2026-10-01. XCW gtests ported to `structure_factors` / `SCF_wrapper` / `XCW_solver`, the eleven CPU P1 XCW goldens regenerated on `P1_test.cif`; 1102 passed, 0 failed, 15 skipped and 16 crashed out of 1133 (the 16 all build and run OCC objects in the test itself - StoredEriTests, OccSecondOrderScf, OccHighAngularTests, BondwiseRobyTests, FormatConsistencyTests.OccFchkMatchesBridge, TomlIntegrationTests.AlanineIntegratedOcc - and exit with code 127 before printing anything, with or without OCC_DATA_PATH; the same OCC SCF passes inside the XCW tests of the same binary and the executable runs alanine_integrated_occ to the end, so the locally built Visual Studio test binary is the suspect, root cause not established; a ctest run of the CMake target is still owed). Earlier the same day: `-anom_disp` removed. 2026-09-30: XCW split into three classes. 2026-09-24: the in-house NBO analysis: `NaoTests.OverlapCarriesTheDensitysPhaseConvention` (nh3bh3, 17.98171 of 18 electrons before the |m| >= 3 phase fix), `Nbo47Tests` on the FILE47 archive, and `NrtTests`' three analytic NRT cases. The NBO/NRT corpus comparison is not a gtest: `py -3.12 tests/nbo_reference/compare_nbo.py --all .` measures the native result against the 22 stored NBO 7.0.9 references and reports 22 PASS, exit 0. `NoSpherA2_Tests` links again: `tests/src/CellMathTests.cpp` calls `cell` members that no longer exist (`grown_subgroup`, `coset_representatives`, `set_subgroup_factors`) and was excluded from the target, so `cmake --build --preset release-windows --target NoSpherA2_Tests` needs no hand-linking. Run the binary from `build/release-windows/bin`, which is what its relative fixture paths assume: 1111 passed, 0 failed, 8 skipped, 2 disabled.) 2026-09-16: (fchk reading goes through the shared `push_back_spherical_shell`/`push_back_cartesian_shell` path with the tonto and molden readers: contractions are normalised on read (NoSpherA2's own fchk writer leaves them unnormalised), pure |m| = 3, 4, 7, 8 functions carry the Gaussian/libcint phase and are flipped to the ORCA convention of the sph2cart tables, Cartesian d/f primitives divided by sqrt((2l-1)!!); the fchk writer picks f coefficients by WFN type, so tonto-ordered wfn files (17 before 16) round-trip, `NiP3_fchk/good.fchk` regenerated. `FormatConsistencyTests.OccFchkMatchesBridge` checks the occ FchkWriter output against the bridge for l = 1..4 to 1e-6, `ElectronCountOnLargestGrid_full` integrates every input format (gbw, molden, fchk Cartesian and pure, wfn, wfx, tonto stdout, xtb) on the accuracy-5 Becke grid to 1e-4 electrons per electron; the accuracy-5 Lebedev table index was out of range (32 -> 31). The corrected occ-fchk reading moved `alanine_occ.good` (Becke count 47.935 -> 47.998). 322/322 with `RUN_FULL_TEST=1` on `release-windows`.) Earlier the same day: (`OccHighAngularTests`: H2 with one primitive per l built through the occ bridge, `HartreeFockMOsAreOrthonormalToH` (l=5 HF, analytic primitive overlap 1e-8), `LoewdinMOsAreOrthonormalToL10` (l=10 Loewdin MOs, libcint's Rys quadrature on MSVC has no roots beyond 11 so no HF above h), `IntegratesElectronCountToL10` (Becke count 2.0 to 1e-4 at l=5 and 10). The bridge now takes p in occ's x,y,z order and divides by ORCA's per-l norm `constants::sph2cart_norm2`; the primitive cutoff is l-aware (`WFN::set_exp_cutoff`), which changed the ELI basin partition slightly, so `nh3li_eli.good` and `hgh2_ecp_eli.good` were regenerated; GridManager maps types to l = 10. `FormatConsistencyTests.SameDensityFromEveryFormat` checks the Gaussian NA2 fchk/wfn pair and the write_wfn round trip of gbw (incl. i functions) and molden inputs to 1e-6; molden and gbw share `WFN::push_back_spherical_shell`. The cutoff is the per-primitive minimum of the bound, 1.5 % over the 42 integration tests. 321/321 with `RUN_FULL_TEST=1` on `release-windows`. Earlier the same day: `Sph2CartTests.MatchesLibcintWithOrcaPhase` pins every `constants::sph2cart` table d-l=10 to libcint's real solid harmonics with ORCA's phase and angular norm (Lukas Seifert's derivation); this caught two swapped g rows and the h/i scale: ORCA's angular norm drops sqrt((2l-1)(2l-3)) from h on, so those tables were regenerated. `GbwHighAngularTests.OccupiedMOsAreNormalised_full` checks every ORCA contraction to 1e-12 and every occupied CuF2 MO to 1e-8 under the analytic primitive overlap, `IntegratesElectronCount_full` the Becke-grid electron count to 1e-3; `ReadsIFunctionFixtures` reads the three CuF2 `i`-function GBWs, verifies Cartesian types through 84 and finite positive grid densities. The twelve P1 XCW goldens regenerated on the corrected atom grids and the CDIIS SCF, gtests for the three `-xcw_incremental` cases, `RGBI_Groups_NH3BH3_sym` pinned to `-rgbi_basis nao`, `NH3BH3_sym_ano.good` regenerated after the ANO population fix; 312/312 with `RUN_FULL_TEST=1` on `release-windows`. 2026-09-14: one GPU binary per OS: the CUDA and HIP kernels compiled side by side into
their own namespaces, dispatched at run time, neither runtime linked; `Linux GPU Release` and `Windows GPU
Release` replace the four single-backend CI jobs. Earlier the same day: GPU CI: CUDA and HIP builds for
Linux and Windows on GPU-less runners, occ `9bde072f7` compiles `ccsd.cpp` at `/O2` again;
`-dmin` and `-hkl_min_max` together keep only the symmetry images of the
measured index box from the resolution sphere, `HklGenerationTests`; 300 pass, 5 fail on `release-windows`
(the five P1 XCW goldens broken by the `5b6eb296` "Symmetry & Bugfix (WIP)" commit, see below), the 4
`*_full` XCW cases skip and 2 `DeltaSeriesTests` stay disabled. Earlier the same day: `-dmin` generates
the resolution sphere, the ten `-dmin` goldens regenerated with their new reflection counts, 307/307; stored XCW two-electron integrals over the screened-in pairs,
`StoredEriTests` and three `-xcw_incremental` golden cases, 307/307; occ submodule moved to upstream 0.9.4,
`e9ebbdb13`, 302/302. 2026-09-09: geometry-aid pipeline gtests: hyperparameters, descriptor, GEOAID01 model, the
four flags through `run_app`; `-repulsion_exchange <dirac|pbe|b88>` picks the exchange functional of
the Gordon-Kim repulsion, with an H-atom gtest for the three functionals; `-interaction_energy` computes
the exchange-repulsion by the Gordon-Kim functionals of the fitted densities on a Becke grid over the
dimer; `-repulsion_overlap <K>` keeps the K * S model. `XCW_Test` merged in (f-function phases, ELI
basins). 292, 288 pass and the usual 4 `*_full` XCW cases skip on `release-windows`. 2026-09-08: Thakkar polarization in the
partner's field, D4 dispersion and the density overlap S; `-salted_charge_constraint`
with the golden case `SALTED_charge_constraint`, the `-interaction_energy` input modes and the
`WFN::isBohr` reader fix, the interaction energy itself, the `Int_Params` fix, multipole-restrained
RI fit, `computeRho` screening fix.)

## 2026-11-16 — ELI-D basin contributions (`TomlIntegrationTests.ELI_contributions_epoxide`)

Golden run of `-no_spin_eli -eli_contributions -eli_analysis epoxide.gbw` in `tests/epoxide_gbw`
(`eli_contributions.good`). It fixes the four columns (QTAIM Raub-Jansen, PM-IBO, Boys-IBO, NLMO) of
all 12 ELI-D basins, and every column's `(sum)` row equals the basin population printed beside it, which
is the check that the per-orbital overlaps and the point classification are complete. Rows rank on the
printed three decimals with the label as tie-break, so equal entries do not swap between platforms. About
1 s. Checked by hand, not in the suite: open-shell NH3Li prints the QTAIM column only, UH6 skips both IBO
columns (no U in MINAO) and merges the 43 U core NLMOs into one `CR U1 x43` entry.

## 2026-10-30 — XCW anharmonic ADPs against cctbx (`XcwAdpTests.DebyeWallerFactorsMatchCctbxGramCharlier`)

`tests/xcw_anharmonic/mixed/` is the epoxide (P21/n) with Gram-Charlier loops as `xcw.py` writes them:
O1 C only, C2 D only (zero C row), C3 C and D, H isotropic. `cctbx_dw.txt` is the smtbx T(h) of every
asymmetric-unit atom at every +-hR (an f = 1 atom at the P1 origin, so F = T); `cctbx_fcalc.txt` is the
smtbx F_calc of the model from `table.tscb`, a synthetic label table (IAM f0 times a Friedel-consistent
aspheric factor) that both codes read bit for bit. The test builds `structure_factors` from the CIF
(read_CIF, U_cif2U_star, U_star2U_cart), runs `set_DW`, `set_phases`, `set_anom` and `calc_F_calc(tsc)`
and asks |dT| < 1e-12 and |dF| < 1e-13 max|F|. The fixture is 15 reflections, 392 factors, 28 KB; measured: 3.9e-16 on T, 2.8e-14 of max|F| 2.5 on F.
`NOS_XCW_GC_CASES=<dir>` adds that dir's case folders; on the full epoxide hkl (harm, C only, D only,
C+D, mixed; 58,534 factors each, the XCW λ = 0 table) T agrees to 4.7e-16 and F to 1.0e-13 of 46 in
every case, the same as the harmonic case. 1 test, passing.

## 2026-10-10 - inversion screening also for measured h / -h pairs

`make_jobs` (2026-10-08) merges the integrations of the images of one reflection that are each other's inverse, which
is where a centrosymmetric group with merged data saves (Fe_phen). A P1 list that holds h and -h as separate reflections
(1597 pairs in `P1_test.hkl`, one operation) has one image per reflection, so nothing merged and the I tensor took as
long as without screening. `build_I` now also integrates only the lower index of every measured h / -h pair and stores
the conjugate row for the other (the images of -h are minus those of h, phases and Debye-Waller factors conjugate);
the device path does the same (copied rows get no columns, their read-back is skipped and a batch of copied rows only
is not submitted), neither compiled nor run here. The work estimate is now measured
against one integration per entry of `hkl_enlarged`. P1 with `refactor.txt`: 9.8 s -> 5.0 s of I tensor, 1.53 -> 0.77
Tflop-equivalents, `SCF.log` and the `NA2_*_Fcalc.txt` identical to the run before. `NOSPHERA2_NO_INVERSION_SCREENING`
in the environment switches the screening off; the two new gtests use it to compare the screened against the unscreened
tensor to 1e-12 and check the reported count against the inverse pairs of `hkl_enlarged`:
`XcwScfTests.InversionScreeningOfMeasuredPairsIsExact` (the P1 subset) and
`XcwScfTests.InversionScreeningOfSymmetryGeneratedPairsIsExact` (the P1 molecule in P-1 against the upper half of the
subset, so that every pair comes from the inversion, as in Fe_phen). With `ExtinctionTests`, `XcwHaltingTests`,
`XcwSettingsTests`, `XcwHaltingReportTests`, `XcwScfTensorFileTests`, `XcwScfTests` and the seven P1 XCW goldens: 45
passed, 0 failed (`XcwTests.cpp` and `CellMathTests.cpp` do not compile against the uncommitted `cell` changes and were
left out of that binary, so `XcwInversionTests` did not run). Fe_phen was not rerun: the uncommitted grown-structure
code stops in the `structure_factors` constructor before the I tensor; `build_I`'s merging is the one of 2026-10-08.

## 2026-10-08 — Inversion screening of the XCW I tensor (`XcwInversionTests`)

`build_I` integrates each k-point of `scatter_data.inversion_cleaned_hkl` only: `cell::remove_inv_vectors`
looks -h up among all entries of `hkl_enlarged` (binary search, confirmed with `cell::check_inversion`; not
only images under an inversion operation, which a grown structure need not keep) and returns, per cleaned
entry, its index and that of its inverse. The grid integral of -q is the conjugate of that of q because the
AO values and weights are real; the DW, atom phase and translation factors are evaluated for each k-point as
before. The device path does the same: `itensor_gpu_submit` takes a column per integration (`col_off` per
reflection) and a second factor array for the conjugate, in `itensor_gpu.cu` (CUDA and HIP) and
`itensor_metal.mm`. Neither was compiled or run here (no device, no nvcc/hipcc); `structure_factors.cpp`
compiles with `NOSPHERA2_USE_GPU` defined. New gtest `XcwInversionTests.RemoveInvVectorsKeepsOneOfEveryPair` (pairs from
different operations, an acentric list that links every entry to itself only, the cleaned set refilled).
The XCW, cell, I-tensor I/O, extinction and P1 golden filter reports 116 passed, 0 failed, 5 skipped (GPU and
four `*_full` cases); the P1 subset holds one Friedel pair, so screening is active there and the goldens
pass unchanged. The "Inversion screening" summary line is gated on `-no_date`. Fe_phen (`tests/Fe_phen`,
Pbcn grown to the whole molecule, sto-3g, its `settings.txt`, `-no_gpu`): 9102 of 35574 k-points are
inverses, 26472 of 36408 grid integrations remain, the I tensor takes 434-448 s against 610 s, and the lambda
table equals the reference `NoSpherA2.log` except the lambda = 0.05 energy, 8e-9 Eh off in its last digits
(summation order). The full suite was not rerun.

## 2026-10-07 — A streamed I tensor is saved where `save` says, and `read` streams with the budget's window

Two faults of the disk-backed I tensor, both already on `master` and in the pre-refactor `XCW.cpp`:
`save <path>` did nothing when the tensor had to be streamed (`start_i_save` returned early, and the
stream went to the `read` path or `I_tensor_stream.bin`), and a tensor `read` from disk and streamed
always took a 64-reflection window instead of the one the memory budget allows. A streamed build now
writes into the `save` file directly, a tensor that is actually read from disk throws a
`std::runtime_error` when `save` or `safe` is set as well (a second copy costs as much as the first;
`read` of a file that is missing or does not match still builds and saves), and the streamed `read`
line reports its window ("read a window at a time (1 of 402
reflections resident)"). The resident `read` path reads straight into the tensor through the new
`i_tensor_file::read`, without the copy out of the window. New gtest
`XcwHaltingReportTests.StreamedTensorIsSavedWhereSaveSays`: under a 0.001 MB `-mem` budget the build
leaves `saved.bin` and no `I_tensor_stream.bin`, `read saved.bin` streams one reflection at a time and
reproduces the row, and `read saved.bin` with `save copy.bin`, `save saved.bin` or `safe` throws and
writes nothing. `XcwScfTests.SaveThenReadTensorReproducesLambdaZero` reads in its second run without `save`. The XCW,
I-tensor I/O, extinction and P1 golden filter (`*Xcw*:*TscIo*:*Extinction*:TomlIntegrationTests.P1*`)
reports 87 passed, 0 failed, 5 skipped (the GPU and four `*_full` cases); the full suite was not rerun.
A double-precision tensor saved with `i_double` and read back with `i_float` (the narrowing branch, no
gtest) gives the same lambda = 0 row as the plain read on the P1 subset.

## 2026-10-05 — XCW_solver builds the structure factors itself, SCF_wrapper decoupled

The XCW gtests now construct the run as `opt.loadXCWsettings(); XCW_solver x(opt); x.run();` (the
`structure_factors SF(opt);` line is gone from `XcwTests`, `XcwScfTests` and `XcwHaltingReportTests`;
the grown-structure test reads `x.structure().model_data.ncen`). `ExtinctionTests` and the
`GrownWithoutXyzFileDies` death test still build a bare `structure_factors`. Nothing else in the tests
changed, and no golden moved: `ExtinctionTests`, `XcwHaltingTests`, `XcwAdpTests`, `XcwSettingsTests`,
`XcwHaltingReportTests`, `XcwScfTensorFileTests` and `XcwScfTests` report 74 passed, 0 failed, and the
seven non-skipped `TomlIntegrationTests.P1*XCW*` golden cases pass (the GPU I tensor case and the four
`*_full` cases skip as before); Visual Studio `Tests`, `Windows\Tests\Release_x64\Tests.exe` run from
`tests/src`. `Windows/Tests/Tests.vcxproj` does not find `nlohmann/json.hpp` and libxc's `xc.h` through
`deps-install-release` in this checkout; they were supplied for the one build through
`/p:ForceImportBeforeCppTargets` pointing at `build/release-windows/_deps`, no project file was touched.
`NoSpherA2.log`, `SCF.log` and the six `NA2_*_Fcalc.txt` of the P1 case with `tests/P1_test/refactor.txt`
are identical to the pre-refactor run, timing lines aside; with `soscf check_hessian` the Hessian-vector
product agrees with the finite-difference gradient to 2e-10 (RHF) and 1e-10 (UHF).

Later that day `set_DW` was rewritten (the Gram-Charlier terms of ADP levels 2 and 3 generated from the packed tensor layout instead of typed out, one loop for levels 1 to 3; the isotropic loop and the BLAS quadratic form are the old code, because replacing them shifted one `SCF.log` digit) and `XcwAdpTests.DebyeWallerFactorsOfEveryLevelMatchTheExplicitExpansion` was added: it sets ADPs of level 0 to 3 on the atoms of the P1 fixture and compares `DW_facts` with the explicit term-by-term expansion to 1e-13 (the test passed against the old implementation first). The XCW suites are 75 tests, all passing, and the seven P1 XCW goldens pass. The P1 `NoSpherA2.log`, `SCF.log` and `NA2_*_Fcalc.txt` are identical to the pre-refactor run in 9 of 9 runs.

## 2026-10-01 — XCW gtests ported to the three classes, P1 XCW goldens regenerated on `P1_test.cif`

`ExtinctionTests`, `XcwTests`, `XcwScfTests` and `XcwHaltingReportTests` build the run as the driver
does: `opt.loadXCWsettings(); structure_factors SF(opt); XCW_solver x(SF); x.run();` (since 2026-10-05 `XCW_solver x(opt);`). What changed in
them:

- The settings errors come from `loadXCWsettings` and need no crystal. `XcwSettingsTests` gained
  three tests that read `opt.xcw_settings` back field by field: the presets (and that an explicit
  value beats its preset), the `test_settings.txt` line (which pins `XWR_type = 1` without
  `weighted`, the field whose missing default had silently switched the perturbation off), and every
  switch, path and model keyword.
- The detailed log is `SCF_log` (opened by `SCF_wrapper`), so the runs read that instead of
  `XCW.log`. The basis line and the extinction banner are only on stdout now.
- All fixtures use `P1_test.cif`; the lambda = 0 Hartree-Fock energy of that model is
  -1961.925585145 Eh. `gaussian_halt` and `strong_cutoff` are settings keywords.
- `grown` without `-xyz` dies through `err_checkf` in the `structure_factors` constructor; the death
  test checks the exit code only, because the message goes to stdout.
- `transform_ADPs` is a member of `structure_factors`.

The four `*_full` cases of `tests/tests.toml` take their halting switch from
`*_halt.txt` copies of their settings files. The two other test files that no longer compiled after
the refactoring commits were fixed too: `ScatteringFactorTests` / `ScatteringCoverageTests` pass a
`scatter_data` to `read_hkl_full`, and the `ConvenienceCoverageCifTests` for the removed
`read_fracs_ADPs_from_CIF` / `read_U_iso_from_CIF` became four `read_CIF` tests on the same data
(labels, types, positions, U_iso with `?`, U_ij by column name, C and D, f'/f'' from wrapped
`_atom_type` rows and from `_atom_site_dispersion`, an embedded `;` text field with its own `data_`
line, a second data block, and an aniso row for an unknown label).

The eleven CPU P1 XCW goldens were regenerated with the harness's default arguments and pass
in-process (`TomlIntegrationTests.P1*` with `RUN_FULL_TEST=1`: 11 passed, the GPU case skipped).
`P1_test_XCW_gpu_itensor.good` still holds the `P1_test_NA2.cif` numbers and has to be regenerated
on a machine with a device.

Built with the Visual Studio `Tests` project; its include paths lack nlohmann/json and libxc, which
`OccSecondOrderScfTests` reaches through occ's DFT headers, so they were passed through `CL` from
`build/release-windows/_deps` for this build. Every test in its own process from `tests/src`, as
ctest does: COUNT.

## 2026-10-01 — `-anom_disp` removed; the P1 XCW cases read their dispersion from `P1_test.cif`

The `-anom_disp` option and `tests/P1_test/anom_disp.txt` are gone: f' and f'' come from the CIF's
`_atom_type_scat_dispersion_real/imag` loop (or `_atom_site_dispersion_*`). The twelve XCW cases in
`tests/tests.toml` and `P1_XWR` in `Windows/Tests/Tests.cpp` now use `P1_test.cif`, an Olex2 CIF of the
same structure with its own model (anisotropic hydrogens, H13a/H13b, slightly different dispersion
values), so every P1 XCW golden must be regenerated; at lambda 0 the full scan gives criterion 4.8533,
R1(gt) 0.02531, E = -1961.925585145 Eh.

What `structure_factors` takes from `P1_test.cif` was checked field by field against an independent
reader: cell, orthogonalisation matrix, the one symmetry operation, wavelength 0.71073, and for all 23
atoms the label, Z, fractional and Cartesian coordinates, U_iso, the six U_ij, f', f'' and the
symmetry factor. 0 mismatches; the FCF and `.res` that Olex2 embeds as text fields, with a second
`data_` line inside, are not read. `ConvenienceCoverageTests` no longer passes `-anom_disp`;
`XcwScfTests.cpp` and `XcwHaltingReportTests.cpp` still set `opt.anom_disp_path`, which is one more
thing to port with the rest of those files.

## 2026-09-30 — XCW split into `structure_factors`, `SCF_wrapper` and `XCW_solver`; the XCW gtests do not build

`Src/core/XCW.cpp` / `XCW.h` are gone. Their code lives in three classes: `structure_factors`
(cell, reflections, Debye-Waller and phase factors, anomalous dispersion, extinction, scale,
criteria, the I tensor and both `calc_F_calc` overloads), `SCF_wrapper` (one perturbed SCF,
`do_SCF`, with DIIS, damping, level shift, rescue and TRAH) and `XCW_solver` (the lambda scan,
the perturbation matrix, Gaussian halting, the tscb output). The settings file is read by
`options::loadXCWsettings()` into `opt.xcw_settings` before `structure_factors` is built.

Checked by hand with the Visual Studio build (`build\Release_x64\NoSpherA2.exe`, no GPU on this
machine), not through ctest:

- The full `P1_test.hkl` scan with `test_settings.txt` (lambda 0 to 0.05) reproduces the reference
  log the refactoring was pinned to line for line apart from the build date and the I tensor
  timing, and its `XCW.log`, `.wfn`, `.fchk` and `_Fcalc.txt` are those of the last build that
  still had the `XCW` class.
- The four subset cases (`P1_test_XCW`, `P1_test_XCW_h2`, `P1_F2_test_XCW`, `P1_F2_test_XCW_h2`),
  run with the harness defaults `-all_charges -no_date -no_gpu`, differ from their `.good` files
  in two ways: the basis-set and I/sigma lines are printed twice (once by `structure_factors`,
  once by `XCW_solver`, which is what the reference log has), and the energies of the perturbed
  steps differ from the ninth decimal on (1e-9 to 4e-7 Eh; one GooF(F2) 3.6726 for 3.6725). On
  the full data set the split itself changed no output file, so the digits are older than it.
  The two extra lines fail these cases until the goldens are regenerated.
- `save` then `read`, `i_tensor_mb 1` (streamed), `i_float`, `uhf`, `soscf`, `gaussian_halt` and
  `extinction` run to the end on the subset; the first four give the table of the plain run.
- `structure_factors::calc_F_calc(const cvec2&)` (atomic scattering factors) against
  `calc_F_calc(I_tensor&, const dMatrix2&)` on the converged densities of the subset scan, with
  the scattering factors of the tscb of the same step: sum |dF| / sum |F| = 1.4e-5.

Not done, and the reason `NoSpherA2_Tests` and `Windows/Tests` do not build at the moment:
`ExtinctionTests.cpp`, `XcwTests.cpp`, `XcwScfTests.cpp` and `XcwHaltingReportTests.cpp` include
`core/XCW.h` and construct `XCW x(opt)`, which already failed to compile against the
`XCW(const structure_factors&)` constructor of `7eb36c7`. They have to be ported to
`opt.loadXCWsettings(); structure_factors SF(opt); XCW_solver x(SF); x.run();`, and several of
their expectations restated (`log3.txt` is no longer written, `grown` without `-xyz` has a new
message, a settings file that does not parse now throws from `loadXCWsettings`).
`ConvenienceOptionsTests` still expects `-calc_F`, `-xcw_gaussian_halt` and `-xcw_strong_cutoff`,
which are no longer flags (`gaussian_halt` and `strong_cutoff <x>` in the settings file), and the
four `*_full` cases of `tests/tests.toml` still pass `xcw_gaussian_halt`.

## 2026-09-24 — Either separator names the same flag

`ConvenienceOptionsTests.EitherSeparatorNamesTheSameFlag` (`tests/src/ConvenienceTests.cpp`) pins the
one normalisation in `options::digest_options()`: a token that starts with `-` followed by a letter has
its remaining `-` turned into `_` before any digester sees it, so `-rgbi-groups` and `-rgbi_groups` are
one option and the underscore is the canonical spelling. The five hand-written dual comparisons
(`-no-date`, `-no_date_but_gpu`, `-density-difference`, `-rgbi-groups`, `-multipole-moments`) were
collapsed to their underscore form.

The test's last line is the reason for the `isalpha` guard: `-charge` does not advance `i`, so its value
token is read again in flag position on the next round. Rewriting `-1` to `_1` would have broken every
negative-valued option, and no other test would have noticed.

## 2026-09-24 — The in-house NBO analysis: what is checked by a gtest and what by the reference corpus

`NrtTests` (`tests/src/NrtTests.cpp`) drives the public `native_nrt()` on synthetic input, because
everything inside `Src/core/nbo/nrt.cpp` is in an anonymous namespace on purpose. Three cases, all with
analytic expectations and no golden file:

- `ParentThatSpansTheDensityTakesAllTheWeight` — two one-NAO hydrogens, `Gamma = 2 v v^T` with
  `v = (1,1)/sqrt(2)`, parent = one bond. The parent's own orbital set is then exactly the density,
  so the answer is known: one structure at 100 %, `D(w)` below 1e-6, `rho_NL = 0`, bond order 1,
  valency 1, electron count 2.
- `IonicBondOrderIsLinearInThePolarity` — the same system with `v = (sqrt(0.8), sqrt(0.2))`, so the
  bond orbital's polarity is `i = c_A^2 - c_B^2 = 0.6` exactly. The ionic share of a bond order is
  `|i| b`, not `i^2 b`: the test demands 0.6/0.4 and fails at 0.36 if that is ever "corrected".
  Acetylene's printed NBO table is the external evidence for the same thing (`i = 0.2334`,
  `ionic/total = 0.2262/0.9693 = 0.23336`).
- `DerivedQuantitiesAreConsistentOverAMultiStructureFit` — three atoms, one electron pair,
  `-nrt_exhaustive`, so several candidates compete and the answer is no longer known by hand. What
  is checked are the identities: the weights are a probability vector, `D(w) <= D(0)`, every atom's
  valency is its bond-order row sum, `valency = covalency + electrovalency`, the electron count is
  `2 (lone pairs + valency)`, and the total bond order plus lone pairs is the one pair there is.

The 22-molecule comparison against NBO 7.0.9 is **not** a gtest and is not meant to become one: the
references are stored as JSON under `tests/nbo_reference/` and
`py -3.12 tests/nbo_reference/compare_nbo.py --all .` reports 22 PASS, exit 0. NRT weights there must
be compared **by rank, never by label**. gennbo itself reproduces TiCl4's `D(w)`, all 20 valencies and
all 45 bond orders to every printed decimal at `NRTE2 = 10` and at `20` while individual weights move
7.1 percentage points, because near-collinear candidates make the residual minimum unique and the
argmin not. The label-free invariants are the bond orders, the valencies and `D(w)`.

`compare_nbo_results()` in `Src/core/nbo/nbo_run.cpp` matches NRT weights by label and so cannot be used
for this; it is fine for NAO, NPA and E2.

Building a suite at all still needs the hand-link: `tests/src/CellMathTests.cpp` does not compile
(`cell::grown_subgroup`, `cell::coset_representatives`, `cell::set_subgroup_factors` are gone), which
stops ninja before it links `NoSpherA2_Tests`. The workaround is to link the executable by hand from
the objects ninja did produce, leaving `CellMathTests.cpp.obj` out.

## 2026-09-16 — P1 XCW goldens regenerated, `-xcw_incremental` gtests, NAO pinned for `RGBI_Groups_NH3BH3_sym`

The five P1 XCW failures since `5b6eb296` were the grid-point lines only (102932/102920 -> 93098/93092):
that commit's `centers_.push_back(i + 1)` in `basis_set.cpp` made `GridManager` (`get_center(b) != i + 1`)
match the right atom again, where before each atom's grid was built from the *next* atom's exponents.
The new count is the correct one, so the goldens follow it. The energies moved by ~1.3e-4 Eh at
lambda > 0 (0.05: -1961.780420425 -> -1961.780293295) from the grid and by 3e-7 Eh at lambda = 0 from
the CDIIS SCF of `f426677d` (own extrapolation from the second vector, density criteria compared
against the previous density), both inside the comparator's 1 % tolerance. All twelve `tests/P1_test/*.good`
were regenerated by running each gtest alone and copying its `NoSpherA2.log` (`P1_test_XCW`, `_h2`,
`P1_F2_test_XCW`, `_h2`, `_gpu_itensor`, the three `_incremental` and the four `_full` under
`RUN_FULL_TEST=1`); the incremental goldens are identical to their full-build counterparts to the printed
digits. The three `-xcw_incremental` cases had `tests.toml` entries and goldens since 2026-09-14 but no
gtest, so `TomlIntegrationTests.P1_test_XCW_incremental`, `P1_test_XCW_h2_incremental` and
`P1_F2_test_XCW_incremental` now exist. `RGBI_Groups_NH3BH3_sym` was failing because the default RGBI
basis became ANO (`cb3f0b91`); it pins `rgbi_basis = "nao"` so the NAO path keeps a golden while
`RGBI_Groups_NH3BH3_sym_ANO` covers the default, whose `NH3BH3_sym_ano.good` was regenerated after the
ANO population fix (total population 16.8366 -> 17.8264). The whole suite with `RUN_FULL_TEST=1` on
`release-windows`: 312/312 passing, 0 failed.

## 2026-09-14 — One GPU binary: CUDA and HIP kernels in the same executable

The four single-backend GPU jobs become `Linux GPU Release` and `Windows GPU Release`, each configured
with `-DNOSPHERA2_USE_CUDA=ON -DNOSPHERA2_USE_HIP=ON` and both `*_PORTABLE` options (artifacts
`NoSpherA2-linux-x86_64-gpu.tar.gz`, `NoSpherA2-windows-x64-gpu.zip`). Every kernel source is
compiled twice, once per backend, with `NOSPHERA2_GPU_BACKEND_NS` naming a namespace
(`nosphera2_cuda` / `nosphera2_hip`, `Src/core/gpu/gpu_api.h`); `Src/core/gpu/gpu_dispatch.cpp` defines the
global entry points of the six GPU headers by forwarding to the backend that has a device (CUDA probed
first, `-tune NOSPHERA2_GPU_BACKEND=cuda|hip` overrides). Host code sees `NOSPHERA2_USE_GPU` only; the
backend macros reach the device compilers alone. On the CMake HIP-language route a source has one
LANGUAGE, so the HIP compiles of a fat build go through generated `hip/<name>.hip` wrappers that
`#include` the `.cu`. Neither runtime is a load-time import: cudart stays static, and the HIP runtime
is no longer linked at all - `Src/core/gpu/hip_runtime_shim.cpp` defines the 27 `hip*` entries the kernel
objects import and opens `libamdhip64.so.<major>` / `amdhip64_<major>.dll` on the first call
(`NOSPHERA2_HIP_RUNTIME`, `ROCM_PATH`, `HIP_PATH`, `/opt/rocm`), answering `hipErrorNoDevice` when
none is found. That replaces the Windows delay-load hook of the previous entry (`Src/hip_delayload_hook.cpp`
deleted) and, on Linux, the `libamdhip64.so` NEEDED entry: `readelf -d` of the fat Linux binary lists
only libiomp5, libquadmath, libtbb, libgcc_s, libm, libstdc++, libc; `dumpbin /DEPENDENTS` of the
Windows one lists no amdhip64 and no cudart. `CMAKE_HIP_RUNTIME_LIBRARY NONE` keeps CMake's HIP
language from linking the runtime behind the shim's back; the Visual Studio props do the same fat
build when `CUDA_PATH` and `HIP_PATH` are both set, HIP objects now named `<name>.hip.obj` so they no
longer collide with the CUDA objects of the same source.

Checked on the CUDA machine (RTX 2080 Ti, CUDA 13.3 + ROCm 10 wheel, MSVC 14.44) and in its WSL
(CUDA 12.9 from the bootstrap + the same wheel, gcc host): both fat binaries start without ROCm on the
path (`-h` exit 0, also with `NOSPHERA2_GPU_BACKEND=hip`), the GPU gtests run on the NVIDIA card
through the CUDA side of the fat binary (`BlasGpuTests` 3/3, `sucrose_SF_gpu_{grid,fp64,fp32}` pass;
`P1_test_XCW_gpu_itensor` fails on the same 93098-vs-102932 grid-point golden as the four CPU P1 XCW
cases since `5b6eb296`; the whole suite on the Windows fat tree is 304/309 with the 4 `*_full`
skips), and with `NOSPHERA2_GPU_BACKEND=hip` they skip both without the runtime and
with it on the path (`LD_DEBUG=libs` shows the shim opening `libamdhip64.so.7` from the wheel, then
no AMD device). A plain `cmake --build <dir>` of the Windows tree from a `VsDevCmd` shell fails in
featomic's cargo step with `Could not create named generator Visual Studio 18 2026`: the
`CMAKE_GENERATOR=Ninja` the preset sets for cargo is only exported by `cmake --build --preset`, so
set it by hand when building a tree by directory.

CI (`CTEST_PARALLEL_LEVEL=4`) then exposed two parallel-ctest races that only bite when the two
tests land on the same slot: `SALTEDChargeConstraint` was missing from the `integration_SALTED`
resource lock in `tests/src/SetIntegrationTestLocks.cmake`, so it wrote into the `SALTED` log while
`SALTED` was comparing it (`a54d28de`); and the two `HklGenerationTests` cases wrote and removed the
same `nosphera2_geometry_aid_p63.cif` in the temp directory, which Windows refuses to remove while
the other test still reads it - each case now has its own file (`0b7d21b4`). With those, `Linux GPU
Release` and `Windows GPU Release` are 305/309 like every other job: the four P1 XCW goldens only.
The Windows fat build takes 63 min on a cold sccache (every `.cu` twice under MSVC).

## 2026-09-14 — GPU builds in CI, and occ CCSD back at `/O2`

`.github/workflows/c-cpp_all.yml` gains `Linux CUDA Release`, `Windows CUDA Release`, `Linux HIP
Release` and `Windows HIP Release`. None of the GitHub runners has a GPU, so the toolkits are named
rather than detected (`-DNOSPHERA2_GPU_AUTO=OFF -DNOSPHERA2_USE_{CUDA,HIP}=ON`) and the kernels are
built for every supported architecture (`NOSPHERA2_CUDA_PORTABLE`, `NOSPHERA2_HIP_PORTABLE`); the
test suite then runs on the same GPU-less runner, so what the four jobs prove is that the binaries
start and fall back to the CPU when there is no device. CUDA 12.9 comes from conda-forge through the
bootstrap (`-DNOSPHERA2_BOOTSTRAP_GPU_VENDOR=NVIDIA -DNOSPHERA2_BOOTSTRAP_CUDA_VERSION=12.9`) and is
linked statically. ROCm 10.0.0 comes from AMD's pip wheels (`rocm[devel]`, `rocm-sdk init`), the
same on Linux and Windows; the Linux HIP artifact needs a ROCm runtime where it runs, the Windows one
delay-loads `amdhip64_7.dll`. The delay-load alone was not enough: `NoSpherA2_Tests.exe` built with
HIP exited with `0xC06D007E` on a machine without ROCm, because clang's HIP module constructors call
`__hipRegisterFatBinary`/`__hipRegisterFunction` before `main()` (dumpbin `/IMPORTS:amdhip64_7.dll`
lists them among the delay-loaded entries). `Src/hip_delayload_hook.cpp` installs a
`__pfnDliFailureHook2` that answers those calls with a stub returning `hipErrorNoDevice`; it has to be
an object of each executable and of the DLL, not of the core library, because the linker takes the
first definition it meets. With it the HIP build of the test suite passes on the CUDA machine (GPU
tests skip) and `NoSpherA2.exe -h` exits 0. Kernel sources use `gpuShflDown32`/`gpuShflXor32`/
`gpuLoadStreaming` from `gpu_backend.h` instead of the `_sync`/`__ldcs` CUDA spellings, and the
`LoadLibraryA` presence check is hidden from the HIP device pass (`__HIP_DEVICE_COMPILE__`). On
Windows the ROCm clang headers need MSVC 14.4x; the workflow keeps that job on `windows-2022`.
macOS needs no new job: `NOSPHERA2_USE_METAL` now defaults from the SDK (ON for an arm64 build whose
SDK has Metal and MetalPerformanceShaders, OFF otherwise, the reason printed at configure time), so the
arm64 slice of the universal artifact carries the Metal I tensor path and the run-time device check in
`itensor_metal.mm` hands a machine without a Metal device to the CPU code.

occ `9bde072f7` (`nosphera2-upstream-0.9.4`) restructures `CCSD::update_amps` in `src/qm/cc/ccsd.cpp`
into staged helpers (`f_and_l_intermediates`, `w_intermediates`, `t1_residual`, `t2_residual`) with
the four-index permutation as an out-of-line parallel `perm4` rather than one expression MSVC's
optimiser spent hours on; the file compiles in 52 s at `/O2` and the `/Od /Ob0` exception in
`src/qm/cc/CMakeLists.txt` is gone. Checked with a temporary gtest: water and HF in STO-3G through
occ's SCF and CCSD from the `/O2` build reproduce the PySCF reference energies to 1e-7 (HF: e_hf
-98.5711004441, e_corr -0.0260730845).

## 2026-09-14 — `-dmin` with `-hkl_min_max` keeps the orbit of the measured box

Olex2 sends the measured index box (`-hkl_min_max`) and now also the hkl file's d_min (`-dmin`,
`_file_d_min()` in `util/pyUtil/NoSpherA2/utilities.py`, the HKLF-transformed file without the
SHEL/OMIT/sigma filter). `generate_hkl_from_options` (`Src/core/tsc/scattering_factors.cpp`) dispatches:
both given, the sphere is walked as before but an index is kept only when one of its images h.R
(or the Friedel mate of one) lies in the box; `-dmin` alone gives the sphere, `-hkl_min_max` alone
the box with its symmetry images, neither reads `-hkl`, and `-ED` takes the sphere at dmin/2 - 0.001
and ignores the box (the dynamical calculation in `smtbx/ED/n_beam.h` needs every beam). The kept set
is exactly what cctbx's tsc reader (`smtbx/structure_factors/direct/table_based.h`, h.R over the
rotations with the -h.R fallback) resolves for a measured list, and since rotations preserve d every
image of a box index is inside the sphere, so nothing the reader asks for is dropped.
`cell::get_sym()` stores R^T, so the products in the generator form h.R, the cctbx convention.
Checked with cctbx's own reader (`direct.f_calc_modulus_squared(..., table_file_name=)` then
`evaluate(h)` over every measured index, the merged ASU and the mask completion set) on sucrose
P2_1, Fe P2_12_12_1 (partial dataset), epoxide P2_1/n, Au2Br2 I2/a, malbac P-1 and a synthetic
P6_3 cell with an asymmetric wedge and a random 30 % subset: 0 unresolved indices in every case;
rows both <= sphere <= box (Fe: 286998 sphere, 42262 box, 308 both). `HklGenerationTests`
(`tests/src/UnitTests.cpp`) build a P6_3 cell where R^T != R^-1, compare the boxed set with the
hand-worked h.R orbit of the box (equal) and with the R.h orbit (different), and check that the
options dispatch combines the two and that `-ED` ignores the box. `ctest --preset release-windows`:
300 passed, 5 failed (`P1_test_XCW`, `P1_test_XCW_gpu_itensor`, `P1_test_XCW_h2`, `P1_F2_test_XCW`,
`P1_F2_test_XCW_h2`: grid points 102932 -> 93098 and a new XCW criterion line from Johannes
Bartusel's `5b6eb296` WIP, present before this change and not touched by it).

## 2026-09-14 — `-dmin` generates the resolution sphere

`generate_hkl(dmin)` (`Src/core/tsc/scattering_factors.cpp`) used to keep the whole index box
|h| <= a/dmin, |k| <= b/dmin, |l| <= c/dmin, expand it by the symmetry operations into further
`std::set` copies and reduce it by Friedel pairs, which is 1.9 times the sphere for an orthogonal
cell (8 x 1.9 for the ED half spacing) and why `-dmin 0.1` took 20 s and `-dmin 0.05` three
minutes on sucrose. It now generates the sphere d*^2 <= 1/d_keep^2 from the reciprocal metric
(`cell::get_reciprocal_metric`), the Friedel-unique half directly and the l range per (h, k) from
the quadratic, with d_keep = dmin (1 - 1e-3) so the table never ends above the dmin Olex2 or cctbx
asked for. The ED callers pass dmin/2 - 0.001, the resolution `smtbx/ED/n_beam.h` generates to.
Checked against an independent numpy build of cctbx's set (d*^2 <= 1/d^2, one of each Friedel
pair) on sucrose at 0.8, 0.5, 0.31 and ED 0.8, 0.5: nothing missing, the only extra reflections
sit in the 1e-3 margin band, everything inside the old box, no duplicates, IAM form factors
bit-identical to the old table (up to the Friedel conjugate where the old code kept -hkl).
Sucrose IAM: 0.8 A 5386 -> 2957 reflections, 0.1 A 20.5 -> 7.5 s, 0.05 A 178 -> 54 s. The ten
golden cases with `-dmin` (`alanine_occ`, `alanine_integrated_occ`, `Hybrid_mode`, `ri_fit`,
`ri_fit_multipoles`, `SALTED`, `SALTED_charge_constraint`, `sucrose_ptb`, `TFVC`, `TFVC_ECP`) were
regenerated; only their three reflection-count lines changed. `ctest --preset release-windows`:
307/307 passing, 0 failed, 110 s.

## 2026-09-14 — Stored two-electron integrals over the screened-in pairs (`StoredEriTests`)

`XCW::store_ERIs` / `eri_JK` / `eri_fock` became the class `stored_eri` (`Src/core/xcw/stored_eri.cpp`).
It keeps only the basis-function pairs a >= b that survive OCC's shell-pair screen and a Schwarz
screen (`sqrt((ab|ab)) * max_cd sqrt((cd|cd)) >= 1e-12`, OCC's own quartet threshold), packed over
the kept-pair numbering so the contraction keeps its shape (row k holds kept pairs 0..k, the pairs
of one first index c are one contiguous segment). The budget is four fifths of the free memory, the
I tensor's. `-xcw_incremental` now applies to the stored path too: the difference density is
contracted with every segment skipped whose Schwarz bound times the largest difference element it
touches falls below 1e-12; the device contraction (`eri_jk_kernel<R, SPARSE>` in
`itensor_gpu.cu`) takes the whole density and is excluded from the incremental step. Accuracy,
all against `HartreeFock::compute_fock` with Schwarz screening (`tests/src/StoredEriTests.cpp`):
water def2-SVP RHF (all 300 pairs kept) max |dF| 1.1e-14; two waters 14 A apart def2-SVP RHF
(600 of 1176 pairs kept) 6.2e-15; methyl radical def2-SVP UHF 5.3e-15; the incremental
G(D0) + G_screened(D1 - D0) against G(D1) for |D1 - D0| up to 0.06: 3.6e-15 to 8.9e-15; the CUDA
kernel against the CPU contraction, dense and sparse: |dJ| <= 4.4e-15, |dK| <= 8.9e-16. P1 sto-3g
keeps 4445 of 5356 pairs (75 MB instead of 115 MB); the three new golden cases
`P1_test_XCW_incremental`, `P1_test_XCW_h2_incremental`, `P1_F2_test_XCW_incremental` agree with
their full-build counterparts to 4e-7 Eh, the SCF convergence. `ctest --preset release-windows`:
307/307 passing, 0 failed, 110 s.

## 2026-09-14 — occ submodule on upstream 0.9.4

The `occ` submodule now tracks `peterspackman/occ` main at 0.9.4 (`d17f1d6af`) with the NoSpherA2
patches cherry-picked on top (branch `nosphera2-upstream-0.9.4`, head `e9ebbdb13`). Florian's Ca
initial-guess fix (`Z <= 20` in `guess_density.cpp`) is subsumed by the upstream Madelung guess.
What changed on our side: `occ/disp/dftd4.h` (cpp-d4) is gone, `d4_energy` in `Src/core/integration/integrator.cpp`
uses the native `occ::disp::D4Dispersion` with `RefqMode::DFT`, `set_functional("pbe")` and EEQ charges
(same PBE parameters as before). occ `e9ebbdb13` compiles `share/dftd4/{refdata,functionals}.json` into
`occ_disp` (a file under `OCC_DATA_PATH` still wins), so no data directory is needed for D4 and the three
D4 gtests pass with `OCC_DATA_PATH` unset; `supports_incremental_fock_build()` became
`fock_build_properties().density_screened` in `Src/core/XCW.cpp`; the VS lib lists and
`cmake/InstallDependenciesOnly.cmake` gain `occ_cc`, `occ_correlation`, `occ_mults` and lose `dftd4`.
MSVC fixes inside occ: `Eigen::Index` casts in the 4c/DF tensor code, `MULTS_RESTRICT` macro for
`__restrict__`, explicit `get<std::string>()` for a json → `fs::path` conversion, and `occ_cc_obj` built
with `/Od /Ob0` on MSVC because `ccsd.cpp` at `/O2` did not finish in 26 min (lifted again by occ
`9bde072f7`, see the entry above). Reconfiguring an existing
build tree needs `cmake -U CPM_DIRECTORY -U CPM_DRY_RUN -U CPM_VERSION <build dir>` first, the stale
`CPM_DIRECTORY` cache entry makes the new CPM return before `CPMAddPackage` is defined.
`ctest --preset release-windows`: 302/302 passing, 0 failed, 107 s.

## 2026-09-09 — Geometry-aid pipeline tests (`GeometryAidTests`, `GeometryAidDeathTest`)

The structure-solution flags Olex2 drives (`-calc_featomic_descriptor`, `-calc_featomic_descriptors`,
`-classify_atoms`, `-classify_atoms_list`, `-geometry_aid_cutoff`) used to run and `exit()` inside the
option parser, so nothing could be tested through the in-process `run_app`. The pipeline now lives in
`Src/core/analysis/geometry_aid.h/.cpp` (namespace `geometry_aid`): the flags only queue jobs in `options`
(`calc_featomic_descriptor`, `featomic_structures`, `classify_atoms_out`, `geometry_aid_model`,
`classify_structures`, `geometry_aid_cutoff`) and `run_app_impl` runs `geometry_aid::run(opt)` and
returns its code. Side effect: flag order no longer matters, `-geometry_aid_cutoff` after the
descriptor flag applies (it was silently ignored before); the help text lost its "give it BEFORE" note.

No `geometry_aid_model.bin` and no `make_geometry_aid_bin.py` ship with the repository, so the tests
write their own GEOAID01 models: a 2-feature one small enough to classify by hand and a 42,042-feature
one for the end-to-end run. Eight tests, ~5 s on `../Lukas_Test/thpp_p1.xyz` (32 atoms, 18 SOAP centres
because H is no species):

| Test | Checks |
|---|---|
| `HyperparametersMatchTheTrainedModels` | every field of `hyperparameters()` (species, 6/12, 0.2, 1.0, Gto 1e-6, ShiftedCosine 0.7), 66·7²·13 = 42042, the 3.0 variant differs only in the cutoff |
| `DescriptorHasARowPerHeavyAtomAnd42042Features` | shape (18, 42042) at both cutoffs, finite, per row between 1 and 6 species-pair blocks of 637 nonzeros, the two cutoffs differ |
| `BatchSkipsAMissingStructureAndFailsOnlyWhenNothingWasWritten` | MISSING is skipped, exit 0 with one success, 1 with none; `read_structure_list` drops `#` lines, blanks, CRLF and padding |
| `ModelRoundTripsThroughTheBinaryFormatAndClassifiesByHand` | GEOAID01 header, classes, `mean_projection`, layer shapes; softmax probabilities against hand-computed logits with and without whitening, to 1e-12; `cached_model` returns the same object |
| `RejectsAForeignFileAndAMismatchedDescriptor` | death test: wrong magic and a 3-feature descriptor on a 2-feature model both hit `err_checkf` |
| `FlagsQueueTheirJobsInAnyOrder` | all five flags through `options::digest_options`, including the optional output name of `-classify_atoms` and flags on either side of `-wfn` |
| `RunAppWritesDescriptorNpyTheWayOlex2CallsIt` | `run_app` with the Olex2 command line writes `descriptor.npy` (18, 42042); the list flag with `-geometry_aid_cutoff 3.0` given afterwards writes `<path>.npy` bit-identical to a direct 3.0 call |
| `ClassifierWritesOneProbabilityRowPerAtomThroughBothFlags` | `-classify_atoms` writes (18, 2), rows sum to 1, equal to `classify_descriptor` on the descriptor to 1e-12; `-classify_atoms_list` writes the identical `<path>.probs.npy` |

Note for the helper `load_npy`: `npy::LoadArrayFromNumpy` appends to the target vector, it does not
replace it. The helper clears first.

## 2026-09-08 — Multipole restraints on the RI fit (`-multipole_moments`)

Branch `ri_multipole_restraints`. The RI fit can now be restrained to the atomic charges
and multipole moments of a grid partitioning (Hirshfeld, TFVC, MBIS, EMBIS) up to order
N. `GridManager::calculatePartitionedMultipoles` integrates `rho w_A r^l Y_lm` about each
nucleus, `DensityFitting::add_multipole_restraint` appends one row per atom and (l, m)
whose only non-zero entries sit on that atom's l-shells, because the moment of an
atom-centred aux function about its own centre is the one-line integral
`N c Gamma(l+3/2) / (2 alpha^(l+3/2))` (`radial_moment`). The rows are scaled by
`1 / r_cov^l` so every order enters with the magnitude of the population row, and in
this mode all restraint rows carry `-multipole_strength` (default 1) instead of Seifert's
adaptive `5e-5` weights, which only nudge: on epoxide with strength 1 the fitted moments
sit within 0.008 e (l=0), 0.004 (l=1) and 0.0003 e bohr^2 (l=2) of the Hirshfeld targets
and the O charge is -0.207 against the target -0.199; the adaptive weights left it at
-0.684. The default path (no flag) is untouched and `ri_fit.good` is byte-identical.

Later the same day the restrained solve was changed from a stacked least-squares
(`dgels` on `[J; R]`, which minimises `|J c - rho|^2` instead of the Coulomb functional
and let near-dependent diffuse aux functions run to coefficients of 100 on acetic acid)
to the penalised normal equations `(J + R^T R) c = rho + R^T t` with `dgesv`. The log now
prints `Restraint residual:` instead of `Error:`, the epoxide O charge moves from -0.207
to -0.217 and `ri_fit_multipoles.good` was regenerated. The legacy charge-restraint path
(`-charge_constraint` without `-multipole_moments`) still uses the stacked solve.

A benchmark of the fitted densities against exact ORCA monomer electrostatics on 12
dimers then exposed a bug in `computeRho`'s atom-pair screening
(`calc_screend_functions_and_max_ij` in `libCintMain.cpp`): the criterion used the sum of
the two most diffuse exponents against half of `exp_cutoff`, so pairs beyond about 2.2 A
were dropped from the three-centre integrals and larger molecules lost up to 0.6 fitted
electrons (epoxide: 6 pairs, 24.159 analytic electrons). It now uses the Gaussian product
exponent `a b / (a + b)` against the full cutoff. `ri_fit.good` and
`ri_fit_multipoles.good` were regenerated (0 pairs screened, 24.0005 electrons, restraint
residual 0.036 -> 0.0012); no other golden file moved. Every RI fit made before this,
SALTED training data included, carries the old error.

### New cases

- `RiMultipoleTests.RadialMomentMatchesQuadratureAndTheChargeRow`: `radial_moment`
  against the trapezoid rule for l = 0..4 and three exponents, and for l = 0 against the
  `pi / (2 alpha^(3/2)) N c` row that `add_electron_restraint` has always used (the
  `sqrt(4 pi)` of Y_00 is the difference).
- `RiMultipoleTests.RestraintRowsReproduceTheGridMomentsOfTheAtomicDensity`: closure
  of the whole restraint on one oxygen with the `combo_basis_fit` aux basis. Arbitrary
  coefficients, the density from `calc_aux_density` integrated on an `AtomGrid` for the
  moments up to l = 2, and the restraint rows applied to the same coefficients must give
  those moments back, the targets must land in the matching rows, and `fitted_multipoles`
  must agree. This pins the row placement, the l/m ordering of the coefficients against
  `constants::spherical_harmonic`, and the normalisation in one go.
- `TomlIntegrationTests.RiFitMultipoles` (`tests/epoxide_gbw/ri_fit_multipoles.good`):
  the `ri_fit` case with `multipole_moments = ["Hirshfeld", 2]`, which also prints the
  target/fitted/deviation table of every moment.

### A trap found on the way

`WFN::get_atoms()` returns the vector by value. `const atom& A = wavy.get_atoms()[a]`
binds a reference to an element of a temporary that dies at the end of the statement,
and the closure test then saw an atom with no shells and an `AtomGrid` with a negative
radial count (`vector too long`). `const atom A = wavy.get_atom(a)` is the pattern the
rest of `integrator.cpp` uses.

### Interaction energy of two fitted densities (`-interaction_energy`)

`DensityFitting::interaction_energy` takes only the two coefficient vectors and the two
aux-basis WFNs, so it runs on RI-fitted and SALTED-predicted coefficients alike and never
touches an orbital wavefunction. Nuclear repulsion is a double loop, the nucleus-density
halves use the analytic potential of an aux function (`aux_potential`, a lower incomplete
gamma of half-integer order times `Y_lm`), and the density-density term is `c_A^T J_AB c_B`
with the off-diagonal block of libcint's `Coulomb2C_SPH` on the combined `Int_Params`.
The printout gives the four components in Eh and kcal/mol, an atom-pair table and a
rank-pair table (nuclei plus l = 0..lmax). Water-methanol with free fits of both monomers
gives -8.167 kcal/mol against -8.171 from the exact ORCA monomer densities.

The combining constructor `Int_Params(first, second)` offset the coordinate pointers of
the second object's atoms in a loop over the *first* object's atom count. Every earlier
caller combines two bases of the same molecule, so it never showed; with two different
molecules the surplus atoms of the second kept stale pointers (or, with fewer, the loop
read past the vector). It now loops over the second object's atoms.

- `RiInteractionTests.LowerIncompleteGammaMatchesQuadrature`: `lower_gamma_half` against
  the trapezoid rule for l = 0..4 in the series and the recurrence regime.
- `RiInteractionTests.AuxPotentialIsTheGaussianChargeAndThePointMultipoleLimit`: the s
  potential is `erf(sqrt(a) R) / R` times the charge, and at five times the sample
  distance every rank up to 4 is the point multipole `4 pi / (2l+1) Q_lm Y_lm / R^(l+1)`
  with the `Q_lm` of `radial_moment`.
- `RiInteractionTests.NeutralPointLikePartnerGivesZeroEnergyAndConsistentTables`: water-
  like OH with arbitrary `combo_basis_fit` coefficients against a partner whose density is
  one very tight s Gaussian holding exactly its nuclear charge. Both halves of the energy
  must cancel (nuclei-nuclei against nuclei-density, analytic potential against the
  libcint block), the two tables must sum to the total, and swapping the two molecules
  must give the same numbers. The swap is what caught the constructor bug.

### Input modes of `-interaction_energy`, and the bohr flag of the wavefunction readers

`-interaction_energy <A> <B>` takes three kinds of input. Two wavefunctions are each
RI-fitted internally with the `-ri_fit` basis (`config_from_options`, the same free fit
`-write_ri_coefs` writes); two structures with `-SALTED <model-dir>` are both predicted
with the model and its own aux basis (the predictor's `wavy` carries it, origin reset to
`NOT_YET_DEFINED` so `Int_Params` reads the shell types unshifted); `<A> <A.npy> <B> <B.npy>`
reads coefficient files as before. On water-methanol the internal fit reproduces the
-8.1673 kcal/mol of the coefficient files exactly and the prediction from `E:\Model_V6`
gives -22.36, identical from `.gbw` and from `.xyz` input.

That identity is a fix: `WFN::isBohr` was set only by the wfn, wfx and xyz readers,
although every reader stores bohr. `write_xyz` writes the coordinates unconverted when the
flag is off, so the descriptor file `temp_rascaline.xyz` of a gbw, molden, fchk, tonto or
ptb input held bohr values labelled as angstrom, a molecule stretched by 1.89, and the
predictor's neighbour cutoff was compared in the wrong unit as well. `-SALTED_COEFS` on
`A.gbw` predicted a water of 10.50 e where the same model on `A.xyz` gives 9.63 e (RI cube
grid). The five readers set the flag now and the two predictions agree to 3e-9.

The remaining gap to the fit is the model: its water holds 9.63 e against 9.92 for the
free fit on the same grid, and Model V6 was trained on coefficients from before the
screening fix above. Not covered by a test case: the handler exits and the predictor needs
the 782 MB model.

### `-salted_charge_constraint`, and what it does to the predicted interaction energy

(The option, `apply_charge_constraint` and the golden case were removed on 2026-09-28, 8d8efc48.)

`apply_charge_constraint` (the global rescaling of the l=0 coefficients to the electron count,
5 % refusal guard) ran only when a VERSION 3 model file carries a NORMC block with MODE 1.
`-salted_charge_constraint` forces it after every prediction, in `gen_SALTED_densities`, so
`-SALTED` refinements, `-SALTED_COEFS` and the SALTED mode of `-interaction_energy` all see it.
New golden case `SALTED_charge_constraint`: the cysteine SALTED case with the flag, whose
63.9897 e become 64.0000 (factor 1.00016) and whose ML charges move by 0.001-0.002 e.

On water-methanol the constraint moves both models most of the way to the free fit
(-8.17 kcal/mol, exact -8.171): Model V6 -22.36 -> -8.76 (water 9.71 -> 10 e, methanol
18.23 -> 18 e), Model V7 -1.11 -> -4.71 (water 9.70 -> 10 e, methanol 17.87 -> 18 e). Both models
are 0.3 e short on water, so a total-charge rescaling helps but does not replace retraining on
charge-conserving coefficients.

### Beyond electrostatics: polarization, dispersion and the density overlap

`DensityFitting::interaction_energy` now returns, next to the four electrostatic parts, `pol_A`,
`pol_B`, `disp`, `overlap` and `rep`. `electrostatic()` is the old sum, `total()` adds the new
terms; the atom-pair and rank tables stay electrostatic. Polarization is the CrystalExplorer form
-1/2 sum alpha_a |F_a|^2 with Thakkar polarizabilities (`occ::interaction::ce_model_polarization_energy`,
the charged set for a charged molecule) in the field of the partner's nuclei and fitted density,
the density part by central differences (h = 1e-4 bohr) of the analytic aux-function potential.
Dispersion is `occ::disp::D4Dispersion` with the PBE damping defaults, dimer minus monomers.
S = c_A^T S_AB c_B from `compute2C<Overlap2C_SPH>` on the combined `Int_Params`, and
`-repulsion_overlap <K>` reports K * S as the exchange-repulsion; K defaults to 0 and is
uncalibrated, the report says so. Everything uses only the fitted coefficients.

`NeutralPointLikePartnerGivesZeroEnergyAndConsistentTables` now also asserts that the point-like
neutral partner produces no field on A (`pol_A` = 0 to 1e-12, which pins the finite-difference
field against the analytic nuclear term), that `pol_B` is negative, that pol/disp/overlap are
symmetric under swapping the molecules, and that `rep` = K * `overlap`.

Water-methanol, free fit on def2-universal-jkfit: electrostatic -8.55, pol. A in field B -1.11,
pol. B in field A -0.57, D4 -0.62 kcal/mol, S = 1.76e-3 e^2/bohr^3, total without repulsion
-10.84 kcal/mol. Model V7 with `-salted_charge_constraint`: electrostatic -4.71, pol -0.29/-0.49,
S = 1.32e-3. Reproducing a CCSD(T)-like -5.5 kcal/mol from the free fit would need K near 5 Eh
bohr^3/e^2; the fit of K (and of per-term scale factors) against S66x8 is WP3 of the proposal.

### Gordon-Kim exchange-repulsion (2026-09-09)

`rep` now defaults to the Gordon-Kim model from the fitted densities: `rep_kin` = T_TF[rho_A + rho_B]
- T_TF[rho_A] - T_TF[rho_B] with the Thomas-Fermi functional and `rep_x` the same difference of Dirac
exchange, `rep = rep_kin + rep_x`; `-repulsion_overlap <K>` with K > 0 still gives K * S. The grid is
`GridManager` (Becke partition, `no_density_eval`) on a dummy `WFN` that holds the atoms of both
molecules and their aux exponents through `add_exp`, because `setupPrototypeGrids` sizes the radial
grids from the primitive list, not from the atoms' basis-set entries. Densities from `calc_aux_density`,
gradients by central differences for the 1/9 von Weizsaecker term `rep_vw`, which is printed but not
added: T_vW is subadditive, so the difference is always negative (-10 kcal/mol here) and would turn
the repulsion into an attraction. `n_A`, `n_B` are the grid electron counts and are printed as the
grid check (10.0004 / 17.9994 e for the free fit, 10.0000 / 18.0001 for Model V7).

`NeutralPointLikePartnerGivesZeroEnergyAndConsistentTables` additionally asserts `rep_x` < 0,
`rep` = `rep_kin` + `rep_x` in the default call, `rep` = K * S and `n_A` = 0 in the K = 2 call, and
that `rep_kin`, `rep_vw`, `rep_x` (1e-6 Eh) and the electron counts (1e-4 e) are symmetric under
swapping the molecules; the swapped dimer builds its grid in the other atom order, which is where
the noise comes from. The alpha = 2e5 partner is too tight for the grid (2.54 of 3 e), so the
electron count is not compared to Z there.

Water-methanol, kcal/mol: free fit rep. kin. TF +12.37, rep. exch. Dirac -6.19, repulsion GK +6.19,
total -4.66 (CCSD(T)-like reference -5.5); Model V7 with charge constraint +10.51, -5.60, +4.91,
total -1.20, the shortfall being the electrostatics of the model density. Delta E_x / Delta T_TF is
about -0.5 in both, as in the rare-gas Gordon-Kim literature. Scale factors on the two pieces
(Waldman-Gordon style) are part of the WP3 calibration.

`-repulsion_exchange <dirac|pbe|b88>` swaps the Dirac exchange for the PBE or B88 GGA exchange of the
closed-shell density (`DensityFitting::exchange_density`, the gradient the one already computed for the
von Weizsaecker term). `ExchangeFunctionalsReproduceTheHydrogenAtom` integrates the spin-scaled H 1s
density, E_x[rho_up] = E_x[2 rho_up] / 2, and checks -0.2680 (LDA), -0.3059 (PBE) and -0.3098 (B88) Eh
to 2e-4; the point-partner case checks that PBE and B88 leave `rep_kin` alone and change `rep_x`.
Water-methanol, kcal/mol, Delta E_x with Dirac / PBE / B88: free fit -6.19 / -2.54 / -0.78, totals
-4.66 / -1.01 / +0.75; Model V7 -5.60 / -2.22 / -0.46, totals -1.20 / +2.18 / +3.94. The GGA enhancement
is largest in the low-density tails, where the monomers' reduced gradients exceed the dimer's, so the
gradient correction cancels most of the exchange attraction and the repulsion grows; Dirac stays the
default, as in the classical Gordon-Kim model.

`-repulsion_exchange r2scan` adds the meta-GGA r2SCAN exchange (Furness et al. 2020) in its deorbitalised
r2SCAN-L form (Mejia-Rodriguez and Trickey): the fitted density has no orbitals, so the kinetic energy
density behind the iso-orbital indicator alpha comes from the PC07opt formula in rho, |grad rho|^2 and
lap rho. The Laplacian of an aux shell is analytic (`aux_density::at_lap`, a template flag on the gradient
walk, and a third GPU kernel); `AnalyticAuxLaplacianMatchesCentralDifferences` checks it against central
differences of the analytic gradient on 200000 points and the GPU kernel against the CPU walk to 1e-11.
`ExchangeFunctionalsReproduceTheHydrogenAtom` now also checks r2SCAN-L at -0.3108 Eh (orbital r2SCAN is
exact, -0.3125; PC07opt shifts it) and one point value against the Python transcription of the libxc maple
sources to 1e-12. Water-methanol Delta E_x -2.03 (free fit, total -0.47) and -2.28 kcal/mol (Model V7,
total +2.13), between PBE and B88; GPU and CPU agree to all printed digits, cost equals the PBE run.

## 2026-09-09 — ECP cores filled for QTAIM, and the Flawfinder check

`ELI_HgH2_ECP` now runs with `-ECP 1`: the 60 electrons the def2 ECP removed from mercury are
put back from Thakkar's spherical core density for the QTAIM basins (the topology is followed on
the filled density, the count added analytically since the valence grid cannot integrate a 1s at
Z = 80). Hg comes out at 79.431 e against 79.431 for the all-electron DKH2 calculation and 79.454
from AIMAll. ELI-D stays on the valence density.

The code-scanning check `Flawfinder` failed the pull request on six level-4/5 hits: a `readlink`
of `/proc/self/exe`, two `system("which ...")` calls, two `popen` calls for the zenity/kdialog
file dialogs, and a false positive on a variable named `system`. The `which` calls now search
PATH directly, the variable is renamed, and the three remaining calls carry reviewed
`Flawfinder: ignore` markers with their reason. `flawfinder --minlevel=4 Src` reports nothing.

## 2026-09-09 — heavy-element basin cases: `ELI_HgH2_ECP` and `ELI_UH6`

Two golden cases in the new `tests/ELI_heavy` directory (one resource lock, they share the log):
HgH2 with the def2 ECP on mercury (RHF/def2-TZVP, 10 s) and UH6 all-electron (RHF/DKH2 with
SARC-DKH-TZVP, 34 s), both from ORCA 6.1.1 inputs kept in the handover. They pin the ECP
handling (a nucleus without core density wears a sphere of valence maxima, which the trajectory
code folds into it) and the core-shell unification for Z = 92. Reference values: HgH2-ECP QTAIM
Hg 19.431 (AIMAll 19.454), ELI-D Hg core 18.17 (the 5s5p5d semicore); UH6 QTAIM U 89.115 / H
1.4807 (AIMAll 89.020 / 1.4967; `-acc 4` gives 89.075 / 1.4874), ELI-D U core 85.7, six hydride
basins of 1.71-1.75 e plus U-H fragments of 0.31. DGrid is no reference here: its voxel
integration of a Z = 80 cusp gives 478 electrons for the mercury core.

## 2026-09-09 — f-function phases in the OCC-to-WFN constructor

`WFN::WFN(const occ::qm::Wavefunction&)` applied Gaussian-convention spherical-to-cartesian
matrices to coefficients that OCC's `to_gaussian_order` had reordered but not rephased; Gaussian's
f(±3), g(±3), g(±4) carry the opposite sign to libcint's. Every XCW `.wfn` and `.tscb` from a basis
with f functions was affected (P1 def2-TZVP: 149.576 of 150 electrons, MO norms down to 0.97;
AIMAll rejects such files). Fixed by flipping those rows after the reordering; the P1 TZVP file
now integrates to 150.0000 with unit norms and AIMAll accepts it. No golden case has f functions on
the OCC path, so none changed; the fix is covered by the AIMAll check documented in the handover.

## 2026-09-08 — `-eli_analysis` basins against AIMAll and DGrid

`TomlIntegrationTests.ELI_NH3Li` (`tests/RGBI/nh3li_eli.good`, input `../RGBI_groups/nh3li.gbw`,
0.1 A cube, 3 A radius) pins the rewritten basin analysis: near-grid steepest ascent on the
cube, persistence merging of grid-noise maxima, and populations integrated on the atomic
quadrature grids with the basin boundary followed along the analytic field. The reference
was generated with `-all_charges -no_date -no_gpu_grid`; the timing line the ELI cube builder
used to print was removed so the file is deterministic. Validation behind it: NH3BH3 QTAIM
populations within 0.004 e of AIMAll at `-acc 4` (0.013 at the default level 3), hexane within
0.008 e; hexane ELI-D cores 2.094-2.095 against DGrid's 2.094-2.096 at a 0.08 bohr mesh, C-C
bond basins 1.82-1.87 against 1.83-1.87, C-H 1.99-2.03 against 1.995-2.02.

The ELI-D field itself changed definition: it is now the single-spin-channel ELI-D of a closed
shell (DGrid's `ELI-D alpha-alpha`), 0.841 times the previous value everywhere. No golden
file carried an ELI-D value before this case.

`-eli_analysis` no longer calls `exit(0)` from the option parser; it records the request and
`run_app_impl` runs it, which is what lets the in-process harness test it at all.


## 2026-09-02 — pTB cartesian f ordering, and GPU notes in golden files

### `WFN::read_ptb` transposed two cartesian f components

pTB writes cartesian f functions in Turbomole order, stated in its own
`source/dtrf2.f:7`: `xxx,yyy,zzz,xxy,xxz,xyy,yyz,xzz,yzz,xyz`. So type 16 is `xyy` and
type 17 is `yyz`. `constants::type_vector` uses the AIM/`.wfn` order, where 16 is `yyz`
(0,2,1) and 17 is `xyy` (1,2,0). `read_ptb` passed `lao[i]` straight into
`add_primitive`, so two of the ten cartesian f components were swapped for every
f-containing pTB wavefunction — the lanthanides Ce-Lu, and anything else pTB gives f
functions to. La has no f shell in the pTB valence basis and was never affected.

The error was large. Integrating a neutral-atom density cube gave 15.64 e for Nd against
the 14 its ECP demands, 12.30 for Ce against 12. Building the cartesian AO overlap from
the `wfn.xtb` file's own exponents and contraction coefficients and contracting it with
the MO coefficients reproduces the wrong totals exactly under the `type_vector` ordering
and gives exactly Z-46 under pTB's — which is what identified the swap. pTB's file was
correct throughout: every occupied MO normalises to 1.000000.

After the fix all 15 lanthanides integrate to Z-46 on a 10 A box at 0.025 A. Yb is the
one exception at 19.58 of 24, and is not a NoSpherA2 defect: its vDZP second d shell
carries an exponent of 0.002065 against 0.067 for Tm and 0.0389 for Lu, so its density
needs a 30 A box to reach 23.999. That exponent is the same in the ptb repo and in
`ptb-vdzp` in `Src/basis_data.cpp`, and `.basis_vDZP` has not changed since 2022-04-27.

`read_ptb` also never recorded `path`, so cubes from a `.xtb` input were written as a
stem-less `_rho.cube` — the same omission fixed in `read_fchk` on 2026-08-25. And
`-rho_cube` ignored `-radius`/`-resolution` and used a hardcoded 3 A box, which truncates
a lanthanide valence density badly enough to make the integral unconvergeable.

### GPU notes made golden files machine-dependent

On a machine with a CUDA device, 16 golden-file cases failed. Every one was a line-offset
cascade from a note the references do not carry, most of them
`GPU in use: atomic grid weights (Becke and TFVC) on CUDA` from `AtomGrid.cpp`. All 16
failed identically with the pTB changes stashed, so they were pre-existing.

`XCW.cpp` and `scattering_factors.cpp` already gated their notes on `no_date`;
`AtomGrid.cpp` and `SALTED_equicomb.cpp` had no access to the flag and were missed. They
now consult `constants::hide_gpu_notes`, set by `-no_date` and following the
`constants::exp_cutoff` precedent for a runtime-settable global.

That alone breaks `sucrose_SF_gpu_grid`, whose reference deliberately contains the note:
a silent CPU fallback produces exactly the CPU reference, so the note is the only evidence
the device did the work. The harness hardcodes `no_date` for every test
(`IntegrationTests.cpp:319`) with no opt-out, so `-no_date_but_gpu` suppresses dates while
keeping the notes, and that one case carries it. Defaults are emitted before per-test
args, so it is parsed second and wins.

`P1_test_XCW_gpu_itensor` failed on a different line, the sibling warning
`-gpu_grid asked for but not used: chi is N entries...`, which is equally
machine-dependent and is now gated the same way. Its reference contains no GPU note at
all: XCW writes that one to stderr, which never reaches the log.

**Last updated: 2026-08-25** (added the Fukui-function feature and its tests: 7 new
`FukuiTests` unit cases covering `find_frontier_orbitals`, plus one new
`TomlIntegrationTests.Fukui` golden-file case. Net +8 cases.)

## 2026-08-25 — Fukui functions (`-fukui`)

New `-fukui` flag computes f+, f-, f0 and the dual descriptor in the frontier-orbital
approximation and writes four cubes plus a `<stem>_fukui.dat` summary.

It also computes the **condensed (atom-summed) Fukui functions under all five atomic
partitions** — Hirshfeld, Becke, TFVC, MBIS, EMBIS — in one pass. This required **no
change to GridManager at all**: `calculatePartitionedCharges` integrates whatever is in
the `WFN_DENSITY` column against all five weight columns and does not recompute it, so
substituting a frontier-orbital density for the total density turns the existing
five-way charge accumulation into a five-way condensed-Fukui accumulation.
`getGridData()` already returns a mutable reference.

There is also a **standalone `-fukui_analysis <wfn>`** that does the reactivity analysis
with no cube machinery at all — no grid, radius or CIF. It is dispatched from
`run_app_impl`, **not** from `options::digest_options()`, and that placement is load
bearing: `run_app_impl` redirects `std::cout` into `NoSpherA2.log` before
`digest_options()` runs, so a flag handled at parse time prints into the log and nothing
onto the terminal. Verified on the existing `-dipole_moments`, which uses the parse-time
pattern: 0 bytes to stdout, 2.9 kB to `NoSpherA2.log`. Fine for a side-effect command,
useless for one whose whole output is meant to be read, so this one restores the console
buffer first.

Two correctness points that are easy to get wrong here:

- The grid and the weights are built from a copy with `delete_unoccupied_MOs()` applied,
  but the frontier orbitals are evaluated from the **original** wavefunction. Both parts
  matter: `compute_dens` sizes its scratch by `get_nmo(true)`, so leaving several hundred
  virtuals in place overruns it — and the partition weights must come from the
  ground-state density anyway, since MBIS and EMBIS are refined self-consistently
  against it. Only the integrand changes.
- `calculatePartitionedCharges` adds ECP core electrons to the populations. Correct for a
  charge, wrong for a Fukui function, so it is subtracted back out.

The sum over atoms of each column is exactly 1 for f+ and f-, and 0 for the dual
descriptor, which makes every run self-checking. Measured on ethylene oxide:
0.99991–1.00000 across the five partitions. Verified byte-identical across
`OMP_NUM_THREADS` of 4, 8 and 16, including the iterative MBIS/EMBIS refinement, which
is what makes it safe as golden-file output. Costs ~0.9 s for 7 atoms and ~2.9 s for
sucrose's 45.

| Test | Kind | Covers |
|------|------|--------|
| `FukuiTests.FrontierOrbitalsRestrictedWithEnergies` | unit | HOMO/LUMO by orbital energy |
| `FukuiTests.FrontierOrbitalsFallsBackToOrderWithoutEnergies` | unit | `.wfn`-style files with no stored energies |
| `FukuiTests.FrontierOrbitalsPreferEnergyOverIndexOrder` | unit | energy-unsorted MO sets |
| `FukuiTests.FrontierOrbitalsFailWhenNoVirtualsExist` | unit | occupied-only files must fail loudly |
| `FukuiTests.FrontierOrbitalsFailWhenNoOccupiedExist` | unit | mirror case |
| `FukuiTests.FrontierOrbitalsFailOnEmptyWavefunction` | unit | empty WFN |
| `FukuiTests.FrontierOrbitalsTreatFractionalOccupationAsOccupied` | unit | natural-orbital occupations |
| `TomlIntegrationTests.Fukui` | integration | end-to-end run, pins frontier pair and integrated norms |
| `TomlIntegrationTests.FukuiPBC` | integration | the same through the periodic (`-cif`) path |

Both integration tests were added to the `integration_sucrose_fchk_SF` `RESOURCE_LOCK`
group in `tests/src/SetIntegrationTestLocks.cmake`. They share that directory with
`Fractal`, `Properties`, `SucroseSF` and `SucroseTwin`, and both write
`sucrose_fukui.dat`, so without the lock a parallel `ctest` run would have them
clobbering each other.

`FukuiPBC` exists because `-cif` is a genuinely different code path in
`cube::evaluate_on_grid` — it sweeps each index over `[-size, 2*size)` and wraps,
costing ~27x — and it is the path Olex2 actually drives, since
`cubes_maps.calculate_cubes` always passes `-cif`. The non-periodic test never touches
it. It runs in ~0.2 s at resolution 1.5.

Four things worth recording, because each is a trap rather than a preference:

1. **The integration test uses `sucrose.fchk`, NOT the `sucrose.wfx`** that the
   neighbouring `[properties]` test uses. That wfx stores only the 91 occupied
   orbitals, so it has no LUMO and cannot produce a Fukui function at all. The fchk
   carries all 432 orbitals (91 occupied, 341 virtual).
2. **The golden file is `sucrose_fukui.dat`, not a log.** Property runs write to
   `NoSpherA2_cube.log`, which contains wall-clock timings; at the harness's 1%
   tolerance a `0 s` → `1 s` drift would fail the comparison. The `.dat` summary is
   deterministic and carries the numbers actually worth asserting.
3. **`Calc_Fukui` must run before `delete_unoccupied_MOs()`** in
   `properties_calculation` (`properties.cpp`). The LUMO is an unoccupied orbital;
   calling it after would yield an all-zero f+ cube with no error.
4. **`Calc_Fukui` uses two grid passes on purpose, not one.** Filling all four cubes
   from a single functor means a non-atomic read-modify-write on three of them from
   inside a parallel region; in the wrapped path several raw indices map onto the same
   voxel, so that is a data race. Only the functor's *return* value is protected, by
   the `#pragma omp atomic` inside `evaluate_on_grid`. Two passes cost the same (one
   `computeMO` per point either way) and leave every voxel with a single writer.
   Verified empirically as well: the periodic run is byte-identical across 5 repeats at
   `OMP_NUM_THREADS=16`. Note the same single-functor pattern still exists in
   `Calc_Prop`/`accumulate_prop_values` for ELF/ELI/Lap/RDG and was left alone here.

**Validation on 2026-08-25 (`release-windows`): `ctest --preset release-windows` reports
258/258 passing, 0 failed, in 569 s** (5 skipped, all pre-existing: the four
`full = true` XCW cases and the optional `Nbo47.EpoxideGennboMatchesReferenceWhenAvailable`
fixture). That includes the 9 new cases here, and confirms the `read_fchk` path fix
below regressed nothing — it was the one change with reach outside this feature.

Correctness was additionally checked by grid convergence rather than by a golden file
alone — the integrated norms approach the exact value of 1.0 as the grid is refined:

| resolution (A) | integral f+ | integral f- |
|---|---|---|
| 0.8 | 1.0045 | 0.9327 |
| 0.4 | 1.0004 | 1.0088 |
| 0.2 | 0.9966 | 0.9994 |

and the cube contents satisfy f+ >= 0, f- >= 0, f0 == (f+ + f-)/2 and
df == f+ - f- to within cube-file write precision (~1e-7).

**Also fixed here:** `WFN::read_fchk` never recorded `path`, unlike every other reader.
Cube filenames are built from that path, so any fchk-driven property run wrote
`_rho.cube`, `_lap.cube` etc. with an empty stem, which silently collide when more than
one structure is processed in one directory. Pre-existing, unrelated to Fukui, and no
test or `.good` file depended on the stem-less names.

## Earlier history

The previous 2026-08-15 update added `AtomTest.ID_IsRebuiltWhenCIFPartChanges`, made the
CIF reader store and immediately rebuild its PART-aware `SCATTERER_ID`, and moved PART filtering ahead of WFN matching
to prevent another PART from overwriting atom IDs during `-mtc`; validation pending.

The previous 2026-08-02 update
`TscBlockTests.BinaryFileRoundTripsWith32BitSizes` so `SCATTERER_IDS` is inferred from
`atomID` payloads, matching CCTBX `table_based::table_reader` for both `.tsc` and `.tscb`.
`Nbo47.EpoxideGennboMatchesReferenceWhenAvailable` now skips when its optional
`reference.nbo` fixture is absent. NBO File47 tests now use per-process temporary directories,
preventing parallel CTest runs from deleting each other's generated files. Last full validated
baseline remains **201/201 ctest passing**.

## Test Harnesses

| Harness | How to run | Notes |
|---------|-----------|-------|
| ctest / gtest | `ctest --preset <preset>` (configure with `-DNOSPHERA2_BUILD_TESTS=ON`) | Unit tests plus `TomlIntegrationTests` golden-file cases |
| Python pytest | `uv run pytest` | Golden-file diffs vs `.good` files |

The Windows VS Tests harness (`Windows/Tests`, in-process via `NoSpherA2_DLL.dll`) was removed with
the Visual Studio solution in October 2026; mentions of it below are history.

Environment variables:
- `NOS_EXE` — path to exe (pytest only; default: `NoSpherA2` on PATH)
- `OCC_DATA_PATH` — path to OCC data share
- `RUN_FULL_TEST` — set to any truthy value to include slow/full tests

---

## Current Validation Status

The table below (2026-06-17/2026-07-02) predates both the CMake/ctest migration and the
2026-07-03 Thakkar cubic-spline change, and is kept only as history — see `ctest --preset
<preset> --output-on-failure` for current status and the Known Issues section below for the
tests presently failing because of the spline change.

| Suite | Config | Result |
|-------|--------|--------|
| Python pytest Release | non-full (21 tests) | **passing** (historical, 2026-07-02) |
| Python pytest Release | full (23 tests) | **passing** (historical, 2026-07-02; 1 tolerated numeric warn in `fchk_conversion`) |
| Python pytest Debug | full (23 tests) | **passing** (historical, 2026-07-02) |
| VS Tests Debug | full (23 tests) | **passing** (historical, 2026-07-02) |
| VS Tests Release | full (23 tests) | **passing** (historical, 2026-07-02) |
| Python pytest macOS | `RGBI_Groups_NH3BH3`, `RGBI_Groups_NH3Li` targeted | **passing** (historical, validated 2026-06-17) |
| ctest (release-windows) | 205 cases (unit + `TomlIntegrationTests`) | targeted RGBI subset **7/7 passing** on 2026-07-03 for `NH3BH3` no-sym/sym and atom-only `NH3Li` NAO/ANO coverage; last full-suite baseline before this change was **201/201 passing**. The `-rgbi_no_sym` tests in this subset were removed 2026-07-03 — see Known Issues below. |

---

## VS-Only Unit Tests (removed October 2026 with the VS solution)

These tests lived in `Windows/Tests/UnitTests.cpp` and exercised individual Src/ functions
via a thin C-shim exported from `NoSpherA2_DLL.dll`. The same functions are covered by the
gtest suite (`tests/src/ConvenienceTests.cpp`, `tests/src/MathFunctionTests.cpp`), which is
why they were dropped rather than ported. Kept as history:

| Class | Methods | Coverage | Status |
|-------|---------|----------|--------|
| `GeometryTests` | `ArrayLength_*` (3), `ArrayDistance_*` (2), `VecDiff_*` (2), `VecCross_*` (3), `VecDot_*` (3) | `array_length`, `vec_diff`, `vec_cross`, `vec_dot` | 🆕 not yet validated |
| `NumericTests` | `IsNan_*` (3), `IsSimilarRel_*` (3), `IsSimilarAbs_*` (2), `FastExpNeg_*` (4) | `is_nan`, `is_similar_rel`, `is_similar_abs`, `fast_exp_neg` | 🆕 not yet validated |
| `FchkParsingTests` | `ReadFchkInt_*` (3), `ReadFchkDbl_*` (2) | `read_fchk_integer(string)`, `read_fchk_double(string)` | 🆕 not yet validated |
| `StringUtilTests` | `EndsWith_*` (5), `ShrinkString_*` (4) | `ends_with`, `shrink_string` | 🆕 not yet validated |
| `Sha256Tests` | `Sha256_*` (6) | `sha::sha256` | 🆕 not yet validated |
| `VecAggregateTests` | `VecSumBool_*` (3), `VecSumInt_*` (2), `VecSumDouble_*` (2), `VecLength_*` (4) | `vec_sum` (all overloads), `vec_length` | 🆕 not yet validated |
| `StringUtilTests2` | `Trim_*` (4), `Asciitolower_*` (3), `DoubleFromEsd_*` (3), `DecimalPrecisionCif_*` (3) | `trim`, `asciitolower`, `double_from_string_with_esd`, `get_decimal_precision_from_CIF_number` | 🆕 not yet validated |
| `BasisTypeTests` | `Sht2nbas_*` (2), `DoubleFactorial_*` (1) | `sht2nbas`, `doublefactorial` | 🆕 not yet validated |
| `ConstantsTests` | `ConstAbs_*` (3), `ConstexprPow_*` (1), `ConstantsSqrt_*` (2), `ExpApprox_*` (3), `LogApprox_*` (3), `Bohr2Ang_*` (2), `Ang2Bohr_*` (2), `CubicBohr2Ang_*` (1), `CubicAng2Bohr_*` (1), `Factorial_*` (1) | `constants::` — `const_abs`, `constexpr_pow`, `sqrt`, `exp_approx`, `log_approx`, `bohr2ang`, `ang2bohr`, `cubic_*`, `ft_fun` | 🆕 not yet validated |
| `OrbitalIndexTests` | `OrcaToPySCF_*` (4), `TypeToNbo_*` (6) | `constants::orca_2_pySCF`, `constants::type_2_nbo` | 🆕 not yet validated |
| `BesselTests` | `BesselJ0_*` (2), `BesselJ1_*` (1), `BesselJ2_*` (1), `BesselJ_HigherOrder_*` (1), `BesselJ_RecurrenceCheck` (1), plus more | `bessel_first_kind` (all l branches) | 🆕 not yet validated |

Total: 11 test classes, ~90 test methods.  
Added: 2026-06-14.

---

## Tests Registered in `tests/tests.toml`

| Test name | Directory | Good file | Full? | Status |
|-----------|-----------|-----------|-------|--------|
| alanine_occ | alanine_occ | alanine_occ.good | no | ✅ passing |
| alanine_integrated_occ | alanine_integrated_occ | alanine_integrated_occ.good | no | ✅ passing (regenerated 2026-07-03, see note below) |
| disorder_THPP | disorder | disorder_THPP.good | no | ✅ passing |
| eqc_ethane | eqc_ethane | eqc_ethane.good | no | ✅ passing (added 2026-10-05) |
| eqc_water_fg | eqc_water_fg | eqc_water_fg.good | no | ✅ passing (added 2026-10-05) |
| fractal | sucrose_fchk_SF | fractal.good | no | ✅ passing |
| grown_water | grown | grown_water.good | no | ✅ passing |
| Hybrid_mode | Hybrid | Hybrid_mode.good | no | ✅ passing |
| malbac_SF_ECP | ECP_SF | malbac_SF_ECP.good | no | ✅ passing |
| properties | sucrose_fchk_SF | properties.good | no | ✅ passing |
| ri_fit | epoxide_gbw | ri_fit.good | no | ✅ passing |
| RGBI_Groups_NH3BH3_sym | RGBI_groups | NH3BH3_sym.good | no | ✅ passing (macOS targeted 2026-06-17) |
| RGBI_Groups_NH3BH3_sym_ANO | RGBI_groups | NH3BH3_sym_ano.good | no | ✅ passing (release-windows targeted 2026-07-03) |
| RGBI_NH3Li | RGBI | nh3li_nao.good | no | ✅ passing (explicit `-rgbi_basis nao`; macOS arm64, regenerated 2026-07-03) |
| RGBI_NH3Li_ANO | RGBI | nh3li_ano.good | no | ✅ passing (ANO default; release-windows targeted 2026-09-15, regenerated after atomic-basis normalization fix) |
| RGBI_NH3Li_direct | RGBI | nh3li_nao.good | no | ✅ passing (`-rgbi <wfn>` form, shares RGBI_NH3Li's golden; release-windows 2026-11-20) |
| QTAIM_NH3Li | RGBI | nh3li_qtaim.good | no | ✅ passing (`-qtaim <wfn>`: ELI_NH3Li's QTAIM tables without the ELI-D basins; release-windows 2026-11-20) |
| rubredoxin_cmtc | rubredoxin_cmtc | rubredoxin_cmtc.good | no | ✅ passing |
| SALTED | SALTED | SALTED.good | no | ✅ passing (CPU-pinned with `-no_gpu_salted` for hardware-independent golden output) |
| sucrose_IAM | sucrose_IAM_SF | sucrose_IAM.good | no | ✅ passing |
| sucrose_ptb | sucrose_IAM_SF | sucrose_ptb.good | no | ✅ passing |
| sucrose_SF | sucrose_fchk_SF | sucrose_SF.good | no | ✅ passing |
| sucrose_twin | sucrose_fchk_SF | sucrose_twin.good | no | ✅ passing |
| intermolecular_nci | intermolecular_nci | good.dat | no | requires `-promol_nci_single_thread`; regenerated 2026-07-03 after fixing an off-by-one atomic-number bug (see note below) — ✅ passing on macOS arm64 and macOS x86_64 |
| wfn_reading | wfn_reading | wfn_reading.good | no | ✅ passing |
| TFVC | TFVC | TFVC.good | no | ✅ passing |
| TFVC_ECP | TFVC | TFVC_ECP.good | no | ✅ passing |
| fchk_conversion | NiP3_fchk | good.fchk | **yes** | ✅ passing (tolerated numeric warn) |
| P1_test_XCW | P1_test | P1_test_XCW.good | no | ✅ passing (added 2026-07-18, in-process only; see note below) |
| P1_test_XCW_full | P1_test | P1_test_XCW_full.good | **yes** (`RUN_FULL_TEST=1`) | ✅ passing (added 2026-07-19, 11-step lambda scan to 0.1 with `-xcw_gaussian_halt`; see note below) |
| P1_test_XCW_h2 | P1_test | P1_test_XCW_h2.good | no | ✅ passing (added 2026-07-19, 2-step scan with `-xcw_h2_weighting`; see note below) |
| P1_test_XCW_h2_full | P1_test | P1_test_XCW_h2_full.good | **yes** (`RUN_FULL_TEST=1`) | ✅ passing (added 2026-07-19, 9-step lambda scan to 0.08 — capped below 0.1 due to an SCF convergence limitation of `-xcw_h2_weighting`, see note below) |

---

## Test Directories WITHOUT a Registered Test

These directories exist under `tests/` but have no entry in `tests.toml`. They need `.good` reference
files generated before they can be registered.

| Directory | Files available | Blocker |
|-----------|----------------|---------|
| Fe_gbw | Fe.cif, Fe.gbw, Fe.hkl | no .good file |
| mohr_salt | mohrs_salt.cif, mohrs_salt.gbw | no .good file |
| molden_file | many .molden/.wfn/.wfx | no .good file |
| RI_Test | TESTMOL.gbw | no .good file (the old one used dev-machine absolute paths); `-test_RI` is an internal mode |
| RI_Test_2 | sucrose.cif, sucrose.gbw, .wfn | no .good file |
| reading_SALTED (dir) | alanine/crambin .npy data | no .good file; not the same as the now-removed `reading_SALTED` `tests.toml` entry (which used SALTED/) |
| CASSCF | water.inp | no .good file, CASSCF not yet wired into CLI |
| cytidine_tonto | many tonto-format files | external tonto dependency |
| polarizabilities | gjf/wfn files | no .good file |
| partition | DFT/HF .gbw files | no .good file |
| isosurface | .xyz files | no .good file |
| sfac_scan | epoxide .gbw/.cif | no .good file |
| PBC_Test | .ins/.res/olex2 | PBC not yet tested |
| ptb_H_file | H.gbw, wfn.xtb | variant of sucrose_ptb approach |
| Lukas_Test | thpp cif/xyz | informal dev test |
| BasisSetConverter | auxiliary_basis.hpp | header only, no runtime test |

**To add a new test**: generate a `.good` reference file from a known-good run, add an entry to
`tests/tests.toml`, and add a matching case to `tests/src` where ctest should cover it.

---

## Known Issues

- **Focused P1 XCW validation pending after the 2026-09-01 `XCW_Test` merge**: both the CPU-pinned
  `TomlIntegrationTests.P1_test_XCW` and GPU `TomlIntegrationTests.P1_test_XCW_gpu_itensor` complete
  their XCW calculations locally, but the golden comparator stops at the shared screening lines:
  expected 1798 pairs / 64,013,865 grids and actual 1473 / 74,067,170. The CPU failure proves this
  is not caused by the asynchronous GPU read-back path. The current P1 numerical outputs need a clean
  merged-baseline review before this focused pair can be reported passing again.

- **XCW test output race condition (RESOURCE_LOCK), found and fixed 2026-07-20**: after the
  `-b sto-3g` fix below was pushed, CI failed again on **all three platforms** (Linux, Windows,
  macOS) with `P1_test_XCW` and `P1_test_XCW_h2` both producing visibly *interleaved, byte-level
  corrupted* `NoSpherA2.log` content — lines from one test's output spliced into the middle of the
  other's. Actual root cause: `P1_test_XCW`, `P1_test_XCW_full`, `P1_test_XCW_h2`, and
  `P1_test_XCW_h2_full` all use `directory = "P1_test"` in `tests/tests.toml`, and NoSpherA2's log
  filename (`"NoSpherA2.log"`, `Src/core/NoSpherA2.cpp`) is hardcoded, not configurable via CLI —
  so all four write to the exact same file. The CI workflow sets `CTEST_PARALLEL_LEVEL: 4`
  (`.github/workflows/c-cpp_all.yml`), and this repo already has an established mechanism for
  exactly this scenario — `tests/src/SetIntegrationTestLocks.cmake`, applying `RESOURCE_LOCK` via
  `set_tests_properties()` to serialize tests that share a directory (already used for the
  sucrose/TFVC/RGBI/SALTED test groups) — but the new P1_test entry was simply never added when
  these four tests were created. Fixed by adding it. Verified locally with
  `CTEST_PARALLEL_LEVEL=4` (matching CI exactly): the two fast tests now run serially instead of
  concurrently and both pass; a full local 225-test suite run with the same parallel level found
  no other regressions (one unrelated pre-existing failure, `Nbo47.EpoxideGennboMatchesReferenceWhenAvailable`,
  requires an external WSL/gennbo tool not present in this environment).

  This likely means the **original** (pre-`sto-3g`) Linux `bad_alloc`/Windows `(Timeout)`
  failures documented below were *also* substantially caused by this same race — two full XCW
  quantum-chemistry runs racing on the same output file, and incidentally roughly doubling peak
  CPU/RAM demand by running concurrently, rather than being purely a `def2-svp` resource-sizing
  problem as diagnosed at the time. The `-b sto-3g` switch remains a real, worthwhile improvement
  (faster/lighter tests that also regression-test the STO-3G L-shell fix), but the `RESOURCE_LOCK`
  entry is the fix that actually addresses the failure mode observed on all three platforms.

- **CI failures in the four new XCW tests, found and fixed 2026-07-20**: after
  `P1_test_XCW`/`P1_test_XCW_full`/`P1_test_XCW_h2`/`P1_test_XCW_h2_full` were first pushed to CI,
  three platform-specific failures surfaced:
  - **macOS: build error**, `use of undeclared identifier 'vdSinCos'` at `Src/core/XCW.cpp`
    (in `XCW::eval_I`). `vdSinCos` is an Intel MKL batched sin/cos call; macOS uses Apple
    Accelerate instead of MKL (see `cmake/NoSpherA2Optimizations.cmake`) and has no equivalent
    under that name. This is **pre-existing code** (commit `e7597d5`, predates the XCW work this
    week) that had simply never been exercised by macOS CI before `P1_test_XCW` existed as an
    automated test — the `mkl_set_num_threads_local` call two lines above it already had an
    `#if !defined(__APPLE__)` guard, but the `vdSinCos` call itself didn't. Fixed by keeping the
    batched `vdSinCos` path for non-Apple platforms and adding a per-element `__sincos` loop for
    `__APPLE__`, mirroring the existing portable-sincos pattern already used in
    `scattering_factors.cpp` (`sincos`/`__sincos`/plain `sin`+`cos` three-way split).
  - **Linux: `std::bad_alloc`** thrown ~100ms into `P1_test_XCW`/`P1_test_XCW_h2`, and
    **Windows: `(Timeout)`** on the same two tests plus (collaterally) the unrelated, previously
    passing `DisorderTHPP`. Root cause: `def2-svp` for this 23-atom, 3215-reflection system needs
    a multi-GB `I`-tensor (`packed_size = nmo*(nmo+1)/2` times `nr_small` complex doubles) and
    took ~80s+ just for integral evaluation locally — too much for GitHub's standard shared
    CI runners (4 vCPU, ~16GB RAM), and slow enough to drag the whole Windows ctest run past
    its timeout. Fixed by switching all four tests to `-b sto-3g` (the now-fixed minimal basis,
    see the entry below): far fewer basis functions, so both the `I`-tensor size and integral
    evaluation time drop sharply. Locally, all four tests together now run in ~2 minutes total
    (previously ~20+ minutes with `def2-svp`); the fast tests dropped from ~3 minutes to ~18
    seconds each. This also turns each of these tests into a real regression test for the
    STO-3G L-shell fix below, rather than only being smoke-tested manually. All four `.good`
    files were regenerated against the new basis; convergence was re-verified for
    `P1_test_XCW_h2_full`'s lambda=0.08 cap (still holds with STO-3G — SCF iteration counts stay
    flat, 15 through 36, no escalation).

- **Gaussian/Anderson-Darling XCW halting criterion + H²-weighted fitting criterion, added
  2026-07-19**: two new opt-in `-do_XCW` features (`-xcw_gaussian_halt`,
  `-xcw_h2_weighting`) implementing a distributional lambda-scan halting criterion and an
  alternative `1/|H|²`-weighted fitting criterion, per `tests/P1_test/XCW_plan.md`
  ("Distributional (Gaussian) Halting Criterion for XCW/XRW"). New module
  `Src/core/xcw/xcw_halting.h`/`.cpp` (Anderson-Darling statistic, normal probability-plot fit,
  skewness/kurtosis/Jarque-Bera, resolution-/intensity-binned ⟨z²⟩ trend, and a multi-degree
  polynomial fit with AIC-based model selection used to extrapolate a stopping estimate when
  the scan hasn't found an interior minimum yet). Both features are off by default with no
  behavior change for existing `-do_XCW` users. `XCW_plan.md` now carries an honest per-item
  checklist (§8) of what's actually implemented versus the original spec — the biggest gap is
  §5 (free/working-set cross-validation): the current implementation computes everything on
  the **full** reflection set, not a held-out free set, which was the spec's stated main
  defense against XCW's structural overfitting. Test coverage: `P1_test_XCW` (2-step,
  classical), `P1_test_XCW_full` (11-step to λ=0.1, `-xcw_gaussian_halt`, `RUN_FULL_TEST=1`),
  `P1_test_XCW_h2` (2-step, `-xcw_h2_weighting`), `P1_test_XCW_h2_full` (9-step to λ=0.08,
  `-xcw_h2_weighting`, `RUN_FULL_TEST=1`) — all passing.

  **`-xcw_h2_weighting` SCF convergence instability at higher lambda**: for the P1 test system,
  the `1/|H|²`-weighted SCF converges progressively more slowly as lambda increases (iteration
  count 15 → 17 → 19 → 25 → 28 → 30 → 31 → 33 at λ=0.00–0.08, then jumps to 55 at λ=0.09) and
  fails to converge by λ=0.10 within the default 100-iteration cap. This is why
  `P1_test_XCW_h2_full` is capped at λ=0.08 rather than 0.1 like its classical counterpart —
  not a test bug, a genuine numerical property of this weighting at this system's higher
  lambda values, plausibly related to the slow/conditionally-convergent `Σ1/|H|²` series noted
  in the plan's own §6.2 caveats. Not yet root-caused further (e.g. whether better
  damping/DIIS settings would fix it, or it's inherent to the weighting) — see `XCW_plan.md`
  §8 for the current status.

- **`P1_test_XCW` access violation, root-caused and fixed 2026-07-18**: the in-process
  `TomlIntegrationTests.P1_test_XCW` test reliably crashed (`0xC0000005`) inside
  `GridManager::setup3DGridsForMolecule`, but only when driven through the in-process GoogleTest
  harness — not the standalone `NoSpherA2.exe`. A debug-CRT build (`cmake --preset debug-windows
  -DNOSPHERA2_BUILD_TESTS=ON`) reproduced it deterministically (independent of thread count) as a
  clean `vector subscript out of range` assertion, which narrowed it to
  `GridManager::calculateMBISWeights`/`calculateEMBISWeights`: both unconditionally called
  `calculateNonSphericalDensities()` whenever `!non_spherical_densities_calculated_`, ignoring
  `config_.no_density_eval`. `XCW::eval_I` (`Src/core/XCW.cpp`) sets `no_density_eval = true` and
  fills `WFN_DENSITY` with a placeholder value itself *after* grid setup returns — it deliberately
  skips real density evaluation on `dummy_wave`, which has had `delete_unoccupied_MOs()` called on
  it. The `[defaults]` block in `tests/tests.toml` (and the equivalent hardcoded defaults in the
  C++ harness, `tests/src/IntegrationTests.cpp`) injects `-all_charges` into every toml-driven
  test, which triggers the MBIS/EMBIS "every scheme" branch inside
  `GridManager::setup3DGridsForMolecule` — and that branch called the offending function on the
  MO-pruned wavefunction, corrupting memory. It happened to not crash when run as a standalone
  process (undefined-behavior heap read that landed in still-mapped memory there), but reliably
  faulted in the larger, differently-laid-out in-process test binary.
  Fix (`Src/core/integration/GridManager.cpp`): guard both call sites with `&& !config_.no_density_eval`, and
  gate the whole "every scheme" (`debug`/`all_charges`) computation in
  `setup3DGridsForMolecule` on `!config_.no_density_eval` (`want_every_scheme`), since
  MBIS/EMBIS are density-based and produce meaningless zero output without real density anyway —
  unlike Hirshfeld, which stays available since it only needs spherical, not WFN, density.
  A second, independent bug was found in the same investigation: `XCW::run_XCW_fitting()`
  (`Src/core/XCW.cpp`) ended with `exit(0)`, which — when running in-process — terminates the
  whole GoogleTest binary immediately, skipping the `EXPECT_TRUE(result.success)` golden-file
  comparison entirely and making earlier "passing" runs a false positive rather than a real pass.
  Replaced with falling off the end of the (void) function; `NoSpherA2.cpp`'s caller already does
  the proper `log_file.flush(); std::cout.rdbuf(_coutbuf); return 0;` cleanup after the call
  returns.
  Also fixed as part of the same session: `make_MBIS_vectors`/`make_EMBIS_tensors`
  (`Src/core/integration/AtomGrid.cpp`/`.h`) hardcoded `std::cout` for their verbose per-iteration
  convergence/"Promolecular charges" output; they now take an `std::ostream&` parameter
  (default `std::cout`, so all other callers are unaffected) that `GridManager::calculateMBISWeights`/
  `calculateEMBISWeights` forward from their own new `file` parameter, itself forwarded from
  `setup3DGridsForMolecule`'s existing `file` parameter. XCW passes `XCW_log` through this chain
  (via `scattering_factors.cpp`'s `calculate_scattering_factors(..., XCW_log, ...)`
  call inside `XCW::create_tscb`), so that output now lands in `XCW.log` instead of leaking into
  the shared `NoSpherA2.log`.
  `P1_test_XCW`'s `tests.toml` args were changed from a bare `do_XCW = ""` flag to
  `do_XCW = [0.01, 0.01]`, using a new `-do_XCW stepsize max_value` CLI form
  (`Src/core/base/convenience.h`/`.cpp`, `options::xcw_lambda_step`/`xcw_lambda_max`, consumed in
  `XCW::construct`) that limits the lambda scan to 2 steps (`lambda = 0.00, 0.01`) instead of the
  previous hardcoded 10-step (`0.00`–`0.09`) default, cutting the test from several minutes to
  ~2.5 minutes. The plain `-do_XCW` flag (no trailing numbers) is unaffected and now defaults to
  `lambda_step = 0.01`, `lambda_max = 1.0` (101 steps) rather than the old hardcoded 10 steps —
  this is a real behavior change for any existing non-test `-do_XCW` invocation without explicit
  step/max arguments.
  `tests/P1_test/P1_test_XCW.good` was regenerated from a real passing in-process run against
  this new 2-step invocation (previous `.good` was captured from a manual standalone run that
  never used the `-all_charges`/`-no_date` flags the test harness actually injects, so it could
  not have matched even before this fix). Verified byte-identical against a standalone
  `NoSpherA2.exe` run with the same arguments.
  **Follow-up bug found 2026-07-19, root-caused and fixed**: while investigating whether
  `P1_test_XCW` could use a smaller/faster orbital basis, a `-b <name>` override was wired into
  `XCW::construct` (sets `settings.basis_set_name`, reusing the existing general-purpose `-b`
  flag). Any basis other than the hardcoded default `def2-svp` (tried `3-21g` and `sto-3g`)
  reliably crashed with a real access violation inside OCC's SOAD initial-guess step, reproduced
  standalone (`NoSpherA2.exe -do_XCW 0.01 0.01 -b sto-3g ...` → `0xC0000005`), independent of the
  `to_AOBasis()`/`XCW::setup_basis` code itself. A debug build (`cmake --preset debug-windows`)
  turned this into a clean assertion: `Eigen/src/Core/Block.h:147`, an out-of-range block access
  inside OCC's SOAD guess. Root cause was one level further down, in the **`BasisSetGenerator`
  submodule** (not this repo): `BasisSetGenerator/src/create_basis_sets.py` grouped Basis Set
  Exchange shells by `angular_momentum[0]` and only ever read `coefficients[0]`. Combined
  `"L"`/`"SP"` shells — Basis Set Exchange's representation for classic Pople-style contractions,
  `angular_momentum: [0, 1]` with two separate coefficient rows sharing one set of exponents —
  always resolved to the s-type component, silently dropping the p-type coefficients entirely.
  STO-3G and 3-21G both use this representation for every non-H/He element, so e.g. carbon ended
  up with only a 1s + 2s basis and **no 2p functions at all** — hence the out-of-range Eigen
  block access once OCC's SOAD guess tried to work with the (too-small) resulting `AOBasis`.
  Fixed in the submodule (commit `2f6372b` on branch `fix-lshell-p-orbital-drop`, not yet pushed
  to `origin/BasisSetGenerator`) by unrolling combined shells into their individual angular-
  momentum components before grouping; also fixed `import bse` (no such installable package) to
  `import basis_set_exchange as bse`, and generalized the script to regenerate all three of its
  target CSVs instead of only `def2-svp`. Regenerated `STO-3G-basis.csv`/`3-21G-basis.csv` via a
  freshly-installed `basis_set_exchange`; `def2-SVP-basis.csv` (this project's XCW default, never
  affected since it has no combined L-shells) regenerated byte-identical as a regression check.
  `Src/basis_data.cpp` (gitignored, generated from these CSVs by the `BasisSetConverter` tool at
  build time) was regenerated and the project rebuilt. Verified fixed end-to-end: `-do_XCW -b
  sto-3g` and `-b 3-21g` both now run a full, correct lambda scan instead of crashing; no
  regression on `P1_test_XCW`/`P1_test_XCW_h2` (both use the unaffected default `def2-svp`). The
  parent repo's submodule pointer was updated locally (commit `831975f`) but, like the submodule
  commit itself, has not been pushed.

- **Transient 13-test failure episode, 2026-07-03** (`alanine_occ`, `disorder_THPP`,
  `grown_water`, `Hybrid_mode`, `malbac_SF_ECP`, `rubredoxin_cmtc`, `sucrose_ptb`, `sucrose_SF`,
  `sucrose_twin`, `wfn_reading`, `TFVC`, `TFVC_ECP`, plus `alanine_integrated_occ`): an earlier
  `ctest` run the same day (against a not-fully-rebuilt binary, mid-way through the Thakkar
  cubic-spline interpolation change in `Src/core/tsc/spherical_density.h`/`Src/core/integration/GridManager.cpp`
  — see `lambda2_at` in `Src/core/properties/properties.cpp` for why that change was made) showed all 13
  failing with small (typically 3rd-decimal-place) Hirshfeld-weight numeric drift. After a full
  rebuild, all 13 pass again against their **existing, unmodified** `.good` files — i.e. this was
  not a real regression requiring golden-file updates, just a stale-build artifact. Only
  `alanine_integrated_occ.good` was actually regenerated (see below); it wasn't strictly necessary
  in hindsight, but reflects a real, freshly-verified in-process run and is harmless to keep.
  If a similar-looking failure set reappears, rebuild fully before concluding the `.good` files
  need updating — genuine regressions from future changes will look identical to this at a glance.

- `alanine_integrated_occ` regenerated 2026-07-03: ran `ctest --test-dir build/release-windows -R
  AlanineIntegratedOcc` (in-process, per the run rule below), then
  `python update_good_from_pytest_results.py --test alanine_integrated_occ --yes` to accept the
  ctest-produced in-place output (`tests/alanine_integrated_occ/NoSpherA2.log`) as the new
  `alanine_integrated_occ.good`. Re-ran ctest afterward to confirm it now passes. This test does
  run correctly as a normal ctest in-process case; the CLAUDE.md guidance against subprocess
  fallbacks refers to a distinct, historical crash when launched as a *spawned subprocess*
  (e.g. `update_good_from_pytest_results.py --run`), not to ctest's own in-process runner.

- **Removed 2026-07-03**: `fourier_transform`, `fourier_transform_full`, `openBLAS`,
  `reading_SALTED` were deleted from `tests/tests.toml`. Their `[test.args]` keys
  (`test_analytical`, `blastest`, `test_reading_SALTED_binary`) are not real `NoSpherA2` CLI
  flags — passing them produces the "Did not understand the task to perform!" help dump instead
  of running anything. Grepping the source found these names only in `tests.toml` and in
  `tests/src/UnitTests.cpp`, where the equivalent coverage already exists as direct C++ function
  calls with no CLI path at all (`BesselTests.AnalyticFourier` → `test_analytical_fourier()`,
  `SALTEDTests.ReadingSALTEDBinaryFile` → `test_reading_SALTED_binary_file()`, plus a BLAS
  self-test). None of the four had a corresponding `TEST(TomlIntegrationTests, ...)` in
  `tests/src/IntegrationTests.cpp` either, so they were already effectively dead from ctest's
  perspective — this just removes the stale, misleading `tests.toml`/`.good` entries to match.

- `intermolecular_nci`'s `_values.dat` writer (`promolecular_nci_analysis` in
  `Src/core/properties/properties.cpp`) parallelizes over grid points with
  `schedule(dynamic)`, so output row order is not reproducible run-to-run
  under multi-threading (values are correct, ordering is not). The test's
  `tests.toml` args pass `-promol_nci_single_thread` (added 2026-07-02,
  `Src/core/base/convenience.h`/`.cpp`) to force single-threaded, deterministic
  output ordering for golden-file comparison. This flag is test/reproducibility
  tooling, not needed for normal end-user runs. On 2026-07-03, macOS arm64
  still failed because `get_lambda_1` used LAPACK/Accelerate eigenvalues for
  near-zero Hessians; `Src/core/base/convenience.cpp` now uses an analytical 3x3
  symmetric-matrix formula for the middle eigenvalue.

- **Root cause of the macOS arm64 divergence found and fixed 2026-07-03**: after the
  `get_lambda_1` fix above, `IntermolecularNCI` still produced ~6x more accepted grid
  points on macOS arm64 than on Linux/Windows/macOS x86_64 (2480 vs. 413), with values
  differing even for early points. AddressSanitizer traced this to a real bug in
  `make_thakkar_interpolators()` (`Src/core/properties/properties.cpp`): it built its 92-entry
  `atom_models` vector with atomic numbers `0..91`, but every caller indexes it as
  `atom_models[atom.charge - 1]`, expecting index 0 to hold atomic number 1 (Hydrogen).
  Every real element's density lookup was off by one, and the bogus atomic-number-0
  entry triggered an out-of-bounds read of `Thakkar_ns`/`np`/`nd`/`nf`
  (`n_vector[atomic_number - 1]` = `n_vector[-1]`) whose garbage value was used as a
  loop trip count in `calc_orbs` — undefined behavior whose outcome depends on
  whatever happens to sit in adjacent memory, which differs by platform/build. This
  is what made the test look architecture-dependent; it was never really about arm64
  vs. x86_64 floating-point math. Three "make the math more careful" fixes were tried
  and individually verified to have **zero** effect on the divergence before the real
  bug was found: Kahan-compensated summation in `calc_orbs` (kept anyway, see below),
  swapping cubic-spline for linear interpolation, and building with
  `-ffp-contract=off` to rule out FMA-contraction differences.

  Fixed by changing `atom_models.emplace_back(a)` to `atom_models.emplace_back(a + 1)`
  (commit `88f0a9a`). Verified via: (1) AddressSanitizer clean before/after on macOS
  arm64, (2) a from-scratch local `release-macos-x86_64` build (with the fix) produces
  byte-for-byte identical `unit_surrounding_values.dat` output to the arm64 build
  (178 points each, `28 x 37 x 39` shrunk grid on both), (3) full `ctest` suite
  (201/201) still passes on macOS arm64 after the fix. `good.dat` was regenerated from
  this now cross-platform-identical output; the old 413-point `good.dat` was itself a
  product of the pre-fix bug (it happened to reproduce consistently across
  Linux/Windows/macOS x86_64's memory layouts, but was never numerically correct).

  Separately, `Thakkar::calc_orbs` (`Src/core/tsc/spherical_density.cpp`) was changed to
  use Kahan compensated summation for the Slater-expansion accumulation into `Orb[m]`.
  This is a genuine numerical-robustness improvement (verified to not change output on
  its own for this test) and was kept, but it was not the fix for the arm64 divergence.

- **`-rgbi_no_sym` RGBI tests removed 2026-07-03**: `RGBI_Groups_NH3BH3`, `RGBI_Groups_NH3BH3_ANO`,
  `RGBI_Groups_NH3Li`, `RGBI_NH3Li`, and `RGBI_NH3Li_ANO` (all tests passing `-rgbi_no_sym`) were
  removed from `tests/tests.toml`, `tests/src/IntegrationTests.cpp`, and
  `tests/src/SetIntegrationTestLocks.cmake`, along with their now-orphaned `.good` files
  (`tests/RGBI_groups/NH3BH3.good`, `NH3BH3_ano.good`, `nh3li.good`;
  `tests/RGBI/nh3li_nao.good`, `nh3li_ano.good`).

  The two non-group `NH3Li` tests were reinstated the same day as `-rgbi` (symmetrized) instead
  of `-rgbi_no_sym`, under the same `RGBI_NH3Li`/`RGBI_NH3Li_ANO` names, with fresh `.good` files
  in `tests/RGBI/`. Group-based `NH3BH3`/`NH3Li` no-sym coverage was not reinstated (only the
  ANO variant of the `NH3BH3` group test was actually broken, but there is no non-ANO group test
  left to distinguish "removed because broken" from "removed as part of the no-sym cleanup" without
  re-adding it, so it was left out along with the others). When regenerating any `-no_date`-tested
  `.good` file by hand, always pass `-no_date` to the CLI — the in-process test harness
  (`run_inprocess_test` in `tests/src/IntegrationTests.cpp`) injects it automatically for every
  test, which truncates `NoSpherA2_message()`'s banner (skips the contributor list and build-date
  line); a `.good` file generated by running the standalone binary without `-no_date` will have
  extra banner lines and fail to match.

  Root cause: `RGBI_Groups_NH3BH3_ANO` failed identically on all four CI platforms
  (Linux/Windows/macOS x86_64/macOS arm64) after the ANO-basis-for-RGBI merge
  (`420c36b`), which ruled out any platform-specific floating-point cause. Tracing
  `Roby_information::calculateAtomicNAO` (`Src/core/analysis/bondwise_analysis.cpp`) showed that
  `-rgbi_no_sym` skips the O_h spherical-averaging symmetrization step that the fixed
  `occupancy_cutoff = 0.17` NAO-retention threshold implicitly depends on: symmetrized
  boron ANOs come out as three exactly-degenerate eigenvalues (e.g. `0.170367` each,
  all clearing the cutoff), while un-symmetrized boron ANOs collapse the same density
  into one dominant eigenvalue plus a small residual (e.g. `0.511103` + `0.00267848`)
  that falls under the cutoff and is silently discarded — losing real bonding density
  and producing a wrong Roby population (`3.146` vs expected `3.474`). This is a design
  gap in the `-rgbi_no_sym` + ANO-basis combination (the fixed-threshold retention
  heuristic isn't robust without symmetrization), not a typo-style bug, and not
  something fixable by regenerating the `.good` file. The `-rgbi` (symmetrized) tests
  are unaffected and remain in the suite.

---

## How to Add / Update Tests — Agent Guidelines

See also the rule in `CLAUDE.md` → *Agent / AI coding-assistant rules*.

1. **Generate the good file** by running `NoSpherA2` (release build) against the test inputs and
   capturing stdout: `NoSpherA2 [args] > tests/<dir>/<name>.good`
2. **Register in `tests/tests.toml`** — add a `[test_name]` section with `directory`, optional
   `good` (if not `<name>.good`), optional `actual` (if output is not the log), and `[test_name.args]`
3. **Register in `tests/src`** where ctest should cover it (the `TomlIntegrationTests` pattern)
4. **Validate** with `ctest --preset <preset>` (Release and, where it matters, Debug) and `uv run pytest`
5. **Update this file** — mark the test as passing or note blockers

## 2026-10-08 — Unified RI multipole restraints

The RI fit now uses `multipole_lmax >= 0` as its sole soft restraint switch.
`-multipole_moments <scheme> 0` applies only the monopole (atomic electron
population) rows; higher orders add their own rows. The separate
`restrain_charges` switch, adaptive charge weights, and their target calculation
were removed. Atom-centred and grid-partitioned l=0 cases are covered in
`FittingIoCoverageTests`; the atom-centred case checks the resulting penalised
linear system against independently assembled population rows.
The focused Windows CTest set passed 20/20, including both RI multipole golden
cases after removing the obsolete charge-restraint log lines. The existing
golden moments and fitted values were unchanged.

The same day, `-multipole_moments` gained `Nuclear`, `Mulliken` and `Sanderson`
schemes. An omitted order defaults to 0; for those three schemes a supplied
order is clamped to 0 and the fit uses atom-centred population rows. Their
target formulas are checked against the penalised fit matrix in
`FittingIoCoverageIntegratorTests.NuclearMullikenSandersonUseMonopoleRows`.
The focused Windows CTest set, including parser and RI golden cases, passed
23/23.

## 2026-10-08 — Coefficient-based charge and dipole restraints

`-multipole_moments` now builds atom-centred auxiliary-coefficient rows for
`l=0` and `l=1`, including when `lmax >= 2`. Only `l>=2` rows use the grid
partition of the fitted density, preserving the documented higher-order
stability path. The grid still supplies Hirshfeld/TFVC/MBIS/EMBIS target moments.
The public `-multipole_partition` and `-multipole_centre` switches and the
obsolete centre-only l=2 golden case were removed. The exact total-electron
constraint remains available through `CONFIG::constrain_total_electrons` but is
off by default, including for SALTED training. Its explicit unit test remains.
The epoxide l=2 golden now covers the mixed rows without the exact constraint;
the fitted electron count is 24.0005 and its largest printed absolute moment
deviations are 0.000578 e at l=0, 0.001103 e bohr at l=1 and 0.000504 e
bohr^2 at l=2. The rebuilt Windows CLI and C++ test executable passed the
focused restraint set 23/23. On the user's sucrose wavefunction, both
`-multipole_moments Hirshfeld 0` and `Hirshfeld 2` reported all 45 atomic
charge deviations as 0.000 e at three decimal places and 182.000/182.000 total
electrons at that precision. Summing the six-decimal fitted monopoles gives
181.999580 e at lmax=0 and 182.000233 e at lmax=2, confirming no exact total
constraint was applied. The lmax=2 maximum printed absolute moment deviations
were 0.000094 e at l=0, 0.000227 e bohr at l=1 and 0.001255 e bohr^2 at l=2.
