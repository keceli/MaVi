# MaVi anharmonic vibrational structure design

Proposed architecture • December 2026 • MaVi 4fef8bf • IQC 6c4f960

## Decision

Build a Python package with a small Rust numerical core. Preserve the Fortran executable as an independent comparison during migration. Deliver one end-to-end calculation in Python before porting measured bottlenecks. Keep the scientific interfaces identical across backends.

The first physical model is an isolated molecule near a stable minimum on one electronic surface, rectilinear mass-weighted coordinates and a separable vibrational kinetic energy. Report zero-point energies relative to the specified reference and transition energies relative to the computed ground state. Track state character and residuals. Rotation-vibration terms, curvilinear kinetic operators, periodic phonons and large-amplitude torsions need explicit extensions. Label results with the actual Hamiltonian.

| Component | Choice and rationale |
|---|---|
| Public API, CLI, reference equations | Python 3.11+, NumPy, SciPy, pytest. Python connects directly to ASE and IQC and makes small reference problems easy to inspect. |
| Compiled kernels | Rust, Rayon, PyO3, rust-numpy and maturin. Pass contiguous arrays and whole batches across the boundary. Release the GIL during long calls. Use Rust for configuration indexing, screened traversal and block contractions. |
| Parallelism | IQC/Parsl for independent geometries. Optional MPI with PETSc/SLEPc for a single distributed eigensolve. Keep solver builds independent of Torch, IQC and scheduler installations. |
| Persistence | Versioned JSON metadata, Parquet campaign tables via PyArrow, HDF5 via h5py for modes, potentials, modals and checkpoints. Single writer or per-rank shards with atomic manifest publication. |
| Legacy | Keep src/ and test/ intact. Use a subprocess for comparison. Wrap only independently tested kernels via ISO_C_BINDING if reuse pays off. |

Modern Fortran is a credible alternative for dense numerical kernels. Use Rust for irregular configuration spaces and parallel traversal. Start distributed experiments with petsc4py and slepc4py. If HPC integration becomes a bottleneck, use a narrow C interface or a C/C++ backend and benchmark the same operators. Python alone is sufficient for vectorized prototypes. Avoid maintaining equivalent production kernels in three languages. Defer accelerator-specific code until profiling separates memory traffic, contraction time and communication.

## Module boundaries

```text
system → modes → sampling → campaign → samples → PES fit
legacy .hs ───────────────────────────────────→ PES
PES + kinetic model + primitive bases → operators → VSCF → modal operators
PES derivatives → XVSCF / VPT2                 modal operators → VMP2 / VCI / VCC
                                      all solvers → states, diagnostics, restart
```

| Proposed module | Owns | Contract |
|---|---|---|
| mavi.system | Geometry, masses, atom ordering, charge, multiplicity, Hessian and frame | ModeSet maps Q to Cartesian coordinates and gradients back to Q. Store eigenvectors, phases, ordering and any localization rotation. |
| mavi.sampling | Displacement stencils, cut grids, requested properties, refinement | A plan emits unique geometry requests and a many-to-one map from stencil or grid entries to evaluations. Estimate cost before launch. |
| mavi.campaign | ASE evaluator, IQC exporter/importer, retries and provenance | Immutable requests and validated results. The fitter can run offline. |
| mavi.pes | Derivatives, cut surfaces, interpolation, fitting, compression | Evaluate batches of Q. Advertise derivative orders, validity domain, units and fit error. |
| mavi.basis | Harmonic functions, DVR nodes, weights, transforms, kinetic matrices and optimized one-mode functions (modals) | Variable basis size per mode. Cache integrals by basis and potential version. |
| mavi.operators | Kinetic and potential terms in a chosen basis | Provide diagonal, block application, connected states, mean fields and local tensor access. |
| mavi.spaces | Product states, truncations, selected spaces and distributed ownership | Stable occupation keys, mutable contiguous indices per generation. Remap vectors explicitly on growth. |
| mavi.methods | Reference optimization, perturbation partitions, CI selection and CC equations | Return energies, labels, dominant components, convergence history and approximation settings. |
| mavi.linalg | Dense, sparse and matrix-free solvers | Same operator tests across NumPy/SciPy and optional distributed backends. |

Use atomic units internally, including electron masses and bohr. For mass-weighted orthonormal eigenvectors L, use R = R₀ + M⁻¹ᐟ² L Q. Project translations and rotations and check rank (five external modes for a linear molecule, six for nonlinear). Reject unexpected imaginary modes for this model. Retain off-diagonal quadratic terms after localization. Freeze the frame throughout sampling, including degenerate subspaces. Save unit conversions and the energy origin.

## PES and basis decisions

Treat polynomial degree, number of coupled modes and one-mode basis size as independent controls. Interpret nFF here as a force field through arbitrary polynomial order n. A sixth-degree term Q₁⁴Q₂² is still only a two-mode interaction.

1. **Sparse Taylor series.** Store sorted (mode, power) tuples with coefficients equal to derivatives divided by the product of multiplicity factorials. For example the Qᵢ²Qⱼ² coefficient is Fᵢᵢⱼⱼ/4 for distinct modes. Convert once at import. Support linear terms, full QFF and higher orders without allocating a dense rank-n array. Distinguish missing derivatives from intentional truncations. Fit by scaled least squares or finite differences with step-size checks. Use analytic derivatives where available.
2. **Anchored n-mode expansion.** For each subset S sample the PES with other coordinates fixed at zero. Subtract the reference and every proper lower-order increment exactly once. Require a downward-closed set of cuts. Start with all singles and pairs, then add selected triples. Interpolate small cuts directly. Use density-guided refinement and withheld points to decide where to sample next. High-level corrections can be fitted as differences on top of a cheaper baseline with a common frame and consistent zero.
3. **DVR and harmonic bases.** A DVR specifies a grid, quadrature and kinetic operator. A fitted PES may be evaluated on several DVRs. Use harmonic integrals for polynomial terms and quadrature for general cuts. Compute projected powers before truncating the primitive basis. Taking powers of a truncated coordinate matrix loses boundary contributions.
4. **Operator storage.** Compile separable terms to weighted products of one-mode matrices. Keep small nonseparable cuts as local blocks or apply them by successive transforms to and from the grid. Never require a full-dimensional grid. Permit CP or tensor-train compression when validated against withheld energies and target transitions. Keep the original representation for error checks. An MLIP can supply samples directly, but repeated solver iterations should use cached local operators.

Index terms by their active modes. A term only connects products identical outside its support. Accumulate all contributions to the same destination, including spectator diagonal factors. Preserve Hermiticity under screening. Rebuild affected caches after modal rotations. Derivative-based methods must reject incompatible surfaces or request an explicit local derivative fit.

## IQC and ASE campaign protocol

Integration target is [IQC](https://github.com/Autonomous-Scientific-Agents/IQC/tree/6c4f960) at ~/git/asa/IQC. The following adapter is proposed for MaVi. IQC already provides the dispatch machinery in iqc/parsl_dispatch.py and iqc/parsl_config.py, tabular input in iqc/cli.py and single points in iqc/asetools.py.

1. Generate a manifest with point_id, XYZ in Å at round-trip precision, mode-set ID, Q, requested properties, electronic state, method, calculator settings and model version or weights digest. Derive the evaluation ID from canonical geometry and calculation inputs. Store the grid-to-evaluation map separately so shared origins and lower cuts are evaluated once. Never deduplicate merely by molecular formula.
2. For local work use ASE Atoms with a calculator factory, isolated scratch paths and explicit property checks. For HPC group rows by common calculator, state and resource profile. Export one Parquet shard per group. Example local dispatch with IQC's ASE EMT calculator for a supported test system, pending smoke testing:

   ```sh
   iqc-parsl --parsl-local --parsl-workers 2 --input points.parquet \
     --xyz geometry --uid-column point_id --task single --calculator emt
   ```

3. Reuse IQC's Aurora PBS or existing-allocation configuration for production. Validate device pinning and calculator reuse with scripts/aurora_parsl_smoke.sh. Budget threads per worker. Give multi-rank electronic calculations separate resource profiles and validate launcher support before scaling them.
4. Join JSONL or Parquet results by unique_name_base. Check error fields, calculator identity, geometry, finite energy_eV and required properties. Forces may be absent. Convert eV and eV/Å once and negate forces to obtain gradients. Never optimize displaced geometries. IQC's synthesized exhausted-retry rows can lack unique_name_base. Use the immutable shard and data_row_index for diagnosis and reissue unmatched requests. Reject conflicting duplicate successes.
5. Publish complete validated cuts only. Resume by subtracting validated IDs from the manifest. IQC skip-existing is an optimization. Keep failures, attempts and settings for audit. New adaptive rounds append requests. Never run an electronic calculation inside a Hamiltonian application.

For 60 modes with eight nonzero nodes per mode and a shared origin, all pairs require 1 + 60×8 + 1,770×64 = 113,761 points. All triples add 34,220×512 = 17,520,640. Screen mode groups before requesting triples and sample omitted groups to check the approximation. Validate MLIP displacements against higher-level energies and forces, especially at the grid edges.

## Method roadmap

| Method | First implementation | Extension and correctness check |
|---|---|---|
| VSCF | Contract occupied spectator modals to build each effective one-mode Hamiltonian. Update active terms, mix densities and monitor energy and residuals. | State-specific excited solutions by overlap tracking. Keep a common orthonormal modal set for ordinary VCI and VCC. |
| XVSCF | Implement the size-extensive QFF effective-frequency iteration using the harmonic and paired quartic derivatives. Check diagonal multiplicities independently against the paper and src/6xvscf.f90. | Report unstable curvature and nonconvergence. Keep virtual VSCF distinct. Test additivity on separated fragments. |
| VMP2 | Use the chosen VSCF mean-field partition, residual interaction and modal energy denominators. Stream external products. | Separate state-specific references. Report intruders and use a declared quasi-degenerate treatment when necessary. |
| VPT | Start with vibrational-only VPT2 in normal coordinates, first-order quartic and second-order cubic contributions. | Detect resonances, remove resonant contributions from perturbative sums and diagonalize effective polyad blocks without double counting. Distinguish this expansion from generic second order in the entire anharmonic potential. |
| VCI | Generate capped spaces recursively using per-mode, total-quanta and excited-mode limits. Diagonalize tiny cases explicitly. | Selected multiroot VCI, optional external-space PT2, then semistochastic tails with uncertainties. Track roots by overlap and inspect near-degenerate subspaces. |
| VCC | Ground-state VCC[2] with one- and two-mode excitations, connected residual contractions, diagonal updates and DIIS. | Add response via non-Hermitian Jacobian actions for excitation energies, then screened triples and compressed amplitudes. Verify the Jacobian against finite differences of residuals. |

### Large VCI

The current src/7vci.f90 allocates ham(CIsize,CIsize) and scans bra/ket pairs. Replace both operations. Generate only reachable occupations and look up selected destinations. For selection, score external candidates across requested roots, deduplicate, enlarge the space and warm-start. Use heat-bath bounds for separable terms and block norms for grids. Verify screened selection against exact small-space enumeration. Freeze the selected space and screening during each linear solve.

Use SciPy LinearOperator and a small dense oracle first. Benchmark assembled CSR against matrix-free application on the same space. For distributed runs expose PETSc AIJ or MatShell to SLEPc, starting with Krylov-Schur for low roots and preconditioned generalized Davidson for targeted states. Supply the diagonal, guard near-zero preconditioner denominators and test interior convergence. Partition rows by measured work, precompute remote vector dependencies and exchange only needed coefficients. Measure halo size before caching connectivity. Repartition after significant space growth.

At 10⁷ configurations, dense float64 storage is 800 TB. At 500 stored entries per row, 64-bit indices and doubles require about 80 GB for CSR entries alone. Forty real vectors take 3.2 GB before workspace, indices and replicas. These are illustrative decimal estimates. Matrix-free saves storage only if connectivity caches and communication remain bounded. Record setup time, repeated applications, peak memory, communication and total time to converged roots.

### Large VCC

Store amplitudes by sorted excited mode tuple with dense local virtual indices. For 60 modes and eight virtuals each, doubles have 113,280 elements and triples 17,520,640 before intermediates. Distribute blocks by estimated contraction cost. Cache reusable intermediates within a memory budget. Screen weak couplings with an explicit convergence sweep. Compare BLAS-backed contractions with NumPy einsum references before adding a tensor runtime.

Define residuals by projecting exp(−T) H exp(T) on excitations. Evaluate the full expression only in tiny test spaces. Production uses connected equations. Reuse local integrals and mode indexing from VCI. A sparse CI matrix cannot substitute for the nonlinear amplitude equations. Test full-rank CC against full CI for small systems with nonzero reference overlap and check fragment additivity at each truncation.

## Implementation gates

1. **Reference calculation.** Import test/001.hs and test/mavi.inp. Check the Hartree, Å and amu conventions, permutation factors and nonzero gradient. Compare harmonic, XVSCF, VSCF and small VCI with independent one-mode and two-mode examples and legacy output where reproducible. Record discrepancies before treating old numbers as regression targets.
2. **Second route to the same spectrum.** Sample a known coupled polynomial through an ASE test calculator. Reconstruct anchored cuts and compare harmonic-basis and converged DVR spectra. Separately run a real calculator through ASE and local IQC. Test reordered rows, a failed worker, duplicate points and a resumed run.
3. **Correlation and resonance tests.** Check VMP2 and VPT2 against weak-coupling series and a resonant two-mode model. Implement VCC[2] and response on tiny systems before optimizing. For exact small operators require relative action errors below 10⁻¹¹ and converged eigenpair residuals below 10⁻¹⁰ hartree.
4. **Scale by measurement.** Benchmark selected versus capped VCI and block VCC on realistic mode graphs. Use ethylene for cross-method comparisons and a larger localized-mode system for scaling. Sweep PES order, grid, modal size, selection and solver thresholds separately. Initial numerical target is a change below 0.1 cm⁻¹ in tracked fundamentals on refinement, independent of electronic-structure accuracy. Publish resource estimates before requesting a large allocation.

## Reading list and design connections

The local Zotero catalog includes the XVSCF, active-term VSCF, VCC response and ethylene benchmark records. The following sources motivate specific choices.

- [Size-extensive VSCF](https://doi.org/10.1063/1.3644895) and [active-term VSCF](https://doi.org/10.1021/ct9004454) motivate distinct optimized reference paths.
- [Heat-bath VCI with harmonic or VSCF modals](https://doi.org/10.1063/5.0172702) motivates selection and semistochastic PT2 for sum-of-products potentials.
- [Tensor decomposition and VCC](https://doi.org/10.1021/jp401153q) motivates optional compression by coupling block.
- [ASE energy and force interface](https://docs.ase-lib.org/_modules/ase/atoms.html), [PETSc shell matrices](https://petsc.org/release/manualpages/Mat/MatCreateShell/) and [SLEPc generalized Davidson](https://slepc.upv.es/release/manualpages/EPS/EPSGD.html) define backend boundaries.
- [Adaptive density-guided PES construction](https://doi.org/10.1063/5.0004686) motivates iterative cut refinement.
- [VCC response theory](https://doi.org/10.1063/1.2734970) provides the excitation-energy formulation.
