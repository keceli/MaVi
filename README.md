# MaVi

Anharmonic molecular vibrations with Python, SciPy and a Rust matrix-free product-space kernel. The original Fortran source is preserved under the tag `legacy-fortran` (4fef8bf) and remains in `src/`. See [architecture and references](docs/architecture.md) for the roadmap.

## Install and test

Use a Rust toolchain with Cargo and a Python virtual environment. Development was tested with Python 3.12 on macOS arm64.

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install '.[campaign,test]'
pytest -q
```

For editable development install maturin and run `maturin develop --release` after Rust changes. Set `RAYON_NUM_THREADS` to the CPU allocation per process. Keep BLAS threads within the same budget.

## Reproduce the three-mode example

Run from the repository root. The caps below correspond to `test/mavi.inp`. The package reads the force field directly and does not parse the Fortran namelist.

```python
from mavi import CM, ForceField, Operator, vci, vmp2, xvscf

pes = ForceField.read("test/001.hs")
h = Operator.harmonic_basis(pes, size=8)
energy, modals = h.vscf()
modal = h.rotate(modals)
print("XVSCF, VSCF, VMP2 (cm^-1)", xvscf(pes)[0]*CM, energy*CM, vmp2(modal)*CM)
for op in (h, modal):
    space = op.project(total=8, active=2, max_quanta=6)
    result = vci(space, roots=5)
    print(len(space), result.energies[0]*CM, result.transitions, result.residuals)
```

| Energy above the supplied electronic reference (cm⁻¹) | Fortran | Python/Rust |
|---|---:|---:|
| XVSCF | 4710.861274 | 4710.861943 |
| VSCF | 4649.748248 | 4649.748908 |
| VMP2 | 4633.640281 | 4633.640938 |
| VCI, harmonic basis | 4634.065567 | 4634.066224 |
| VCI, VSCF modals | 4634.018703 | 4634.019360 |

These are regression checks for a particular finite basis. The input includes linear and mixed quadratic terms. The sorted transitions include an overtone between the first and second fundamentals. Assign states using the vectors and `space.states()` before comparing frequencies.

To reproduce the Fortran results from this checkout on macOS, run in a new scratch directory under the project. On Linux replace the SDK and framework options with the site's LAPACK and BLAS link flags.

```sh
mkdir -p .cache/legacy
cp test/001.hs test/mavi.inp .cache/legacy/
cd .cache/legacy
gfortran -isysroot "$(xcrun --show-sdk-path)" -std=legacy -ffree-line-length-none \
  -fallow-argument-mismatch ../../src/*.f90 -framework Accelerate -o mavi
./mavi < mavi.inp > out
```

## Selected VCI and second-order corrections

For the harmonic operator `h` above, compare four low roots against the same 97-product capped space.

```python
from mavi import CM, selected_vci

result = selected_vci(h, roots=4, total=8, active=2, max_quanta=6,
                      seed_total=1, threshold=1e-4)
print(result.dimensions)  # (4, 44, 59, 61)
print(result.spectrum.energies * CM)
print(result.corrected_energies * CM)
```

Start with all products through `seed_total` within the caps. Rust generates directly connected external products, sums terms for each parent–destination pair and selects a destination if any |H_ai C_ir| exceeds the threshold in hartree. Recompute the lowest roots in the enlarged space until no additions remain. With PT2 enabled, a coupled denominator within `denominator_tol` also triggers inclusion. The final Epstein–Nesbet correction sums squared total couplings over external products divided by the root energy minus the product diagonal. Corrections are separate from variational energies and exclude states beyond the caps.

On this example the ground energy is 4634.069331 cm⁻¹ before PT2 and 4634.066426 cm⁻¹ after PT2, compared with 4634.066224 cm⁻¹ in the entire capped space. Check each root under tighter thresholds. A loose threshold of 1e-3 misses the low overtone in this example. Include all desired symmetry sectors in the seed. Even a zero threshold cannot discover disconnected sectors. The solver orders roots by energy and does not track character through crossings.

This first implementation scans all direct connections and stores the external frontier in memory. `max_states` bounds the variational dimension only. It raises if the seed or an expansion would exceed the limit. `maxiter` limits the number of eigensolves. Set `pt2=False` to disable the perturbative correction and intruder promotion.

## Interfaces and limits

- Use mass-weighted atomic units internally. `ForceField(modes, terms, reference)` takes Taylor coefficients including inverse factorials. For example `(0,0,1)` is the key for Q₀²Q₁. The optional absolute electronic energy is separate. The legacy reader accepts the zero-origin energy format in the fixture. Absent terms are zero.
- `Operator.harmonic_basis` supports higher powers and unequal sizes. `vscf()` optimizes the ground product. Pass the rotated operator to ground-state `vmp2`. `xvscf` follows the legacy paired-quartic approximation.
- `vpt2(pes, state)` implements nonresonant vibrational second-order theory at a stationary point with diagonal harmonic Hessian. It rejects the legacy example's nonzero gradient. It raises on coupled near-zero denominators and has no polyad treatment yet.
- `mavi.reference.pair_dvr(potential, frequencies, size)` samples anchored one- and two-mode cuts on harmonic DVR grids and decomposes pair grids with SciPy SVD. Rotate to modals before occupation truncation, since raw DVR indices label nodes. Grid convergence must be checked independently.
- `mavi.reference.vcc_reference(modal, order=2)` uses the full space and SciPy exponential actions to test projected CC residuals. The 512-product limit is intentional. Verify the root against full VCI for small full-rank cases.
- VCI uses Rust and Rayon for projected matrix-vector products and SciPy ARPACK for low roots. The basis, hash index and vectors must fit in local memory. Start with tight caps. Distributed PETSc/SLEPc, production VCC and excited-state CC response remain planned.

## ASE and IQC smoke test

Run in the repository root with IQC's CLI on PATH and the campaign extras installed. IQC can use a separate environment. The example generates five displaced H₂ geometries, then checks IQC JSONL output by ID against ASE EMT and fits a quartic. Use a clean output directory or specify only matching result files.

```sh
python examples/iqc_h2.py
iqc-parsl --parsl-local --parsl-workers 2 --input points.parquet \
  --xyz geometry --uid-column point_id --task single --calculator emt
python examples/iqc_h2.py iqc_single_results_*.jsonl
```

For serial execution replace `iqc-parsl --parsl-local --parsl-workers 2` with `iqc`. Both paths were checked locally with IQC 6c4f960. This is a transport test, not a spectroscopic benchmark.

Campaign modes have shape (modes, atoms, 3) and include inverse square-root masses in amu. Displacements are in atomic units. Supply a unique profile string encoding the calculator, model, charge, multiplicity and settings. Apply the matching settings in IQC. The importer checks IDs, failures and finite energies. It does not independently verify calculator settings. Campaigns currently hold all geometries in memory. Use small shards and separate scratch directories for external calculators.
