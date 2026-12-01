# Complete WIEN2k-24 stress and response patch bundle

Updated 1 December 2026 for WIEN2k 24.1. The bundle covers the 40 audited
Fortran sources in LAPW0, LAPW1, LAPW2, LCORE and MIXER, the LAPW0 and LAPW2
build rules, the screened DFT force and stress hooks in `run_lapw`, and
the sources and build procedure for four WIEN response executables. Two FFTW
interface changes for 3ddens and HF are available separately.

## Install or upgrade

Start in this bundle directory. Set `WIENROOT` to a **complete, private and
configured WIEN2k 24.1 source/build tree**. It must contain the component
sources, Makefiles and `SRC_Globals`. On RUPC, first run
`source ~/wmodules.sh` to load the compilers and libraries, then set `WIENROOT`
explicitly because that module selects the system installation. Set
`WIEN_DMFT_ROOT` to the directory containing the installed eDMFT programs.
For example, after installing eDMFT in `~/dbin`:

```bash
export WIEN_DMFT_ROOT="$HOME/dbin"
export WIENROOT=/path/to/private/configured/wien2k_24
./apply_wien2k24_stress_patches.sh --check --with-run-lapw \
    --install-response-workers "$WIEN_DMFT_ROOT" "$WIENROOT"
./apply_wien2k24_stress_patches.sh --apply --with-run-lapw --install \
    --install-response-workers "$WIEN_DMFT_ROOT" "$WIENROOT"
./verify_wien2k24_stress_patches.sh --with-run-lapw \
    --install-response-workers "$WIEN_DMFT_ROOT" "$WIENROOT"
```

The middle command updates the sources and driver, rebuilds the ordinary
executables, then builds the four response workers in a clean temporary tree.
The first and third commands are read-only source checks. Verification checks
the proposed worker source hashes. The install step also checks that all four
new binaries exist and are executable before replacing any workers in the
destination. Backups of replaced sources, scripts and workers have their own
transaction records. If a compiler or linker fails, correct the build settings
and repeat the install command.

For ordinary stress alone, omit the driver and worker options. Running the
installer with only the source-tree argument performs a read-only preflight.

Recognition is **per file**, so documented mixtures of pristine, legacy
required/full, pre-cache, cached, and supplement/audit states can be upgraded
without guessing the historical application order. An unknown edit aborts the
entire preflight before any production source changes. Concurrent edits detected
after preflight also abort. Failed replacements are rolled back from backups.
Do not force a raw patch onto a tree rejected by the installer.

The installer adds `gga_metric_tensor.o` to LAPW0 and `val_rela_kinstrmt.o`
and `native_g2.o` to LAPW2. LAPW2 also needs the real/complex object entries
for `native_g2.o` and `val_corr_stress.o` and the Fortran module dependencies.
The installer updates the LAPW2 Makefile template when present and preserves
the compiler, MPI settings and library paths of the destination. The source
check verifies these build rules on previously patched trees as well.

Optional commands, after a source check:

```bash
./apply_wien2k24_stress_patches.sh --apply --build /path/to/private/wien2k_24
./apply_wien2k24_stress_patches.sh --install /path/to/private/wien2k_24
./apply_wien2k24_stress_patches.sh --install-helpers ~/dbin /path/to/private/wien2k_24
```

Builds use `make -j1` because upstream Fortran module dependencies are
incomplete. LAPW1 and LAPW2 real/complex targets are built in order. On sites
with MPI-configured LAPW0 Makefiles, add `--with-lapw0-mpi` to the install
command to build and install `lapw0_mpi` as well. The four response workers
are serial native exporters. The eDMFT Python driver distributes the response
over k points. Build platform-specific executables and libraries on each host.

`WIEN_STRESS_BACKUP_DIR` can select the parent of the unique backup directory.
`PYTHON` can select the Python 3 interpreter. The installer uses the standard
library and the system `patch` program, with zero context fuzz for recognized
per-file transitions. The default-off native debug controls remain included;
`--with-debug` is accepted for older invocations.

## Corrections now included

| Program | Current corrections and capabilities |
|---|---|
| LAPW0 | Built-in PBE/PBEsol stress derivatives; complete GGA metric tensor; signed/cubic harmonic and precision fixes; correct spin/atom indexing; FFTW interface hardening; earlier allocation/declaration prerequisites |
| LAPW1 | Fixed-G diagnostic; complete explicit `FIXED_NBANDS` parsing and serial/parallel selection; matching radial data; native H/O exports and radial-response probe controls |
| LAPW2 | Final G1 product-rule and LO multiplicity corrections; deterministic radial derivatives; full spherical and nonspherical G2 with APW and genuine local orbitals; safe bounds; RELA corrections/cache; complete local-orbital radial diagnostic export; FORT, STRT and STRFT input modes |
| LCORE | Correct integration boundary, normalization, harmonic handling and precision; fresh RELA stress output |
| MIXER | Correct total stress sign and assembly; existing debug output |

**The earlier G1 half-coefficient correction was superseded.** The current
`val_kinstrmt.F` uses the audited `2*R1-R0` product rule and no extra LO--LO
multiplicity. Historical documentation claiming the earlier half coefficient
was correct must not be used as the current implementation specification.
`WIEN_STRESS_G1_PREAUDIT` exists only to reproduce the earlier defects.

`FIXED_NBANDS` is opt-in and separate from historical `nemax_it` behavior. The
bundle contains all four necessary LAPW1 source changes; merely applying the
old response-probe supplement did not supply the declaration/parser/solver
prerequisites. Source hashes pin the complete implementation.

Radial diagnostics, H/O dumps and fixed-G controls remain dormant unless
requested. The installed eDMFT response implementation is needed for the full
screened stress; this WIEN bundle alone is not a claim of complete DFT/eDMFT
stress accuracy for every cell, occupation policy or strain component.

## Parallel LAPW2

On sites using the MPI LAPW2 executables, add `--with-lapw2-mpi` to the
`--build` or `--install` command. This uses the site's real (`rp`) and complex
(`cp`) make targets. Configure `MPF`, `DParallel` and your MPI compiler flags (`FPOPT`) in the LAPW2 Makefile
as for a normal WIEN2k MPI build. They can also be supplied to make with
`MAKEFLAGS='MPF=mpif90 DParallel=-DParallel'` on a system using that wrapper.
Both the atom and plane-wave decompositions support ordinary stress.

## Ordinary LAPW2 strain tensor

The nonspherical augmentation contribution (G2) uses its full tensor by default.
Set `WIEN_STRESS_G2_MODE=TRACE` to select its isotropic part. Both modes share
the corrected APW and local-orbital matching. The screened stress is computed
from the derivative of the converged electronic free energy.

## Ordinary LAPW2 valence forces

The nonspherical muffin-tin force includes coupling of a differentiated local
orbital to the ordinary radial functions on the other angular channel,
including when that other channel has zero local orbitals. The correction in
`SRC_lapw2/fomai1.f` applies to both real and complex LAPW2. The independent
`dftRho` already contracts the full radial matrix.

## Additional compatibility changes

Two portable FFTW C-interface changes in `SRC_3ddens/3ddens.F` and
`SRC_hf/hf.F` are included as an optional group:

```bash
./apply_wien2k24_stress_patches.sh --check --with-fftw-compat /path/to/WIENROOT
./apply_wien2k24_stress_patches.sh --apply --with-fftw-compat /path/to/WIENROOT
./verify_wien2k24_stress_patches.sh --with-fftw-compat /path/to/WIENROOT
```

With that option, `--build`/`--install` additionally handle 3ddens and real/complex
HF. The default stress installation does not require those source directories.
LAPW0's own FFTW changes are already part of the mandatory set.

Local `ssh`/`rsh`, tty and shell-wrapper customizations and compiler Makefiles
are site settings, not portable stress fixes. A blank-line-only change in
`SRC_mixer/AtomsDiag.f` is also excluded. These exclusions are recorded in
`COVERAGE.json`; no functional stress correction is excluded for those reasons.

## Bundle contents and history

- `sources.json`: current hashes and reviewed older per-file versions.
- `TARGET_SOURCES.sha256`: exact mandatory target source hashes (40 files).
- `OPTIONAL_FFTW_TARGET_SOURCES.sha256`: the two optional target hashes.
- `BASE_SOURCES.sha256`: pristine sources; the three new sources have no base file.
- `MANIFEST.sha256`: all distributable bundle files except itself and caches.
- `patches/current/`: reviewable source-only cumulative upgrades from five
  historical states. Makefile object additions are handled by the installer.
- `patches/files/`: the exact per-file transitions used by the installer.
- `patches/build/`: reviewable Makefile object-list patch and the separate XC/core response-worker patch.
- `tests/test_bundle.py`: reproducibility, idempotence, preservation and refusal
  tests against a supplied pristine tree; no installed source is changed.
- `VALIDATION.txt`: results of the local packaging validation.
- `history/` and `patches/history/20261105/`: earlier installer/documentation and
  cumulative patches, retained for provenance rather than deployment.

The legacy stress patches and older supplements are retained for provenance.
The current installer applies all selected changes itself. The
`*_legacy.sh` entry points delegate to it.

## Screened response and its dependencies

`--with-run-lapw` installs the screened response in the active WIEN2k
24.1 driver and its `SRC/run_lapw` distribution template, when present.
The installer recognizes the distributed and previously supported private
scripts. The source transitions are in `supplements/native_screen/`.
In a split installation, deploy the updated `x_lapw`, `run_lapw` and
LAPW2 executables to the runtime tree.

For ordinary scalar `STR` and `STRF`, `x lapw2` calls the installed eDMFT
fixed-input worker after native vector assembly and before updating the IN1
reference energy. The worker uses the actual LAPW1 vectors, potential, FFT,
thermal occupations and radial search convention. It retains the frozen
valence rows as `:STR_FROZEN_VAL` and publishes one effective `:STR_VAL`
block. The native MIXER then assembles the fixed-input total with its own
LAPW0 and LCORE rows. The tensor and compression-positive pressure are in
`case.output2_response`. The per-case copies `case.lapw0_input_clmsum`
and `case.lapw1_input_in1[c]` retain the inputs that produced the fields
and bands and are reused on each stress cycle.

This mode requires the eDMFT runtime, `TEMPS` occupations, and scalar
LDA, PBE, or PBEsol. Other occupation rules, spin-dependent Hamiltonians,
and runs without the eDMFT worker retain native frozen augmentation.
Set `WIEN_LAPW2_STRESS=FROZEN` to request the frozen result explicitly.
Running the Fortran executable directly also produces the native frozen rows.

For a screened calculation, set the first field in `case.in2[c]` according
to the table. For example, use `FORT` with `TOT` in `case.in0` for force
only. Keep `TEMPS` on the third line of `case.in2[c]`.

| IN2 mode | LAPW2 calculation each cycle | Screened measurement |
|---|---|---|
| `FORT` | `FOR` | Atomic forces |
| `STRT` | `STR` | Stress, with `STR` in IN0 |
| `STRFT` | `STRF` | Stress and atomic forces, with `STR` in IN0 |

Use the scalar WIEN2k driver with the updated eDMFT Python runtime in
`WIEN_DMFT_ROOT` and the native export workers described below. For
fixed positions, the driver calls `dft_stress_step.py --field-backend wien2k`
at convergence. The replay reads the charge and structure supplied to
LAPW0 and the entire input read by LAPW1, including its reference energy.
The launcher saves these as `case.lapw0_input_clmsum`,
`case.lapw0_input_struct` and `case.lapw1_input_in1[c]` after a successful
step. A screened restart at an intermediate program begins at LAPW0 to
regenerate the inputs together. Set the stopping tolerance with `-cc`
or `-ec`. The native `-fc` and `-str` switches compare ordinary per-cycle
quantities and are rejected for screened requests before any inputs are changed.

For an internal relaxation, use `FORT` or `STRFT` with `run_lapw -min`
or an atomic `case.inm`. The dayfile labels each moving-mode cycle
`held`, `screened` or `predicted`. A held cycle uses electronic-only mixing
at fixed positions. When that geometry's previous charge distance is below
`-cc` (default 0.01 for atomic mixing), the next cycle solves the screened
response and supplies the force to MIXER before it moves the atoms.
Between exact measurements the driver can use one eligible nearby force
correction from the same invocation, then waits for a fresh exact solve.
Only exact cycles count toward native MSR1a convergence. The final report
comes from a converged fixed-position cycle after the return to ordinary
electronic mixing.

`--install-response-workers DIR` builds the following executables with the
configured native compiler. The XC/core exporter changes are applied **only
in the temporary worker build**.

| Executable installed in DIR | Data used by screened response |
|---|---|
| `lapw0_response` | Native XC potential, muffin-tin XC quadrature, and interstitial FFT data |
| `lcore_response` | Core radial mesh, potential and large/small components |
| `lapw1_response`, `lapw1c_response` | Real/complex LAPW1 Hamiltonian and overlap exports |

The source patch is `patches/build/response-workers.patch`. These exports were
originally documented under `src/doc/stress/xc_core_response_20261108/`.
That development archive is no longer needed to build the WIEN workers.

eDMFT installs its response drivers, `liblapw_response.so`, and `dmft2`.
For screened eDMFT calculations, the driver uses the installed `dmft2` for
both the ordinary charge calculation and the response export, with or without
spin–orbit coupling. The installation commands above supply the four additional
WIEN workers. Users testing a different eDMFT executable can set `solver.dmft2`
in the case response JSON to its path.

The optional `--install-helpers` installs two standalone radial diagnostics.

In matched DFT finite-difference tests, the mean-stress discrepancy decreased
from 0.226 to 0.00126 GPa for cubic SrVO3 (NREL) and from 0.112 to
0.000574 GPa for tetragonal FeSe (RELA). The response includes the
Fermi-level-relative IN1 radial-energy path. These are tested cases, not a
general error bound. See `src/doc/stress/DFT_screened_response_validation_20261118.md`
in the local development tree for inputs and response reports.

### Portable internal-coordinate relaxation inputs

The standard installer updates the installed WIEN2k relaxation scripts and
their SRC templates to use `case.inMx` for atomic minimization controls.
`case.inm` continues to select the charge mixer and normalization. Run
`x -f CASE pairhess` to generate the atomic controls from the structure.
Existing legacy Linux controls are imported on first use when the two
paths are distinct. Keep editing `case.inMx` after import. WIEN2k's
`case.inM_st` retains its established name for the generated template.
For split source/runtime deployments, install the rebuilt mixer, mini,
pairhess, eigenhess and IRelast setupc along with the updated wrappers, template and
`inmx_migrate_lapw`. The eDMFT case-copy helper recognizes both layouts.
