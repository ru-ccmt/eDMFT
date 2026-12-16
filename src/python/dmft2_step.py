#!/usr/bin/env python3
"""Execute prepared dmft2, then an optional frozen-Sigma response.

The callers own input preparation and sigma splitting. This module never
regenerates those inputs. run_dmft defers response until a single final pass;
a standalone x_dmft execution may respond immediately. The present response
analytic backend saves a complete tensor for publication during SCF assembly.
For collinear DMFT on a shared scalar KS potential, FORT and STRFT use
both spin branches and one charge adjoint. A number search uses both spectra.
For supported second-variational SOC inputs, STRT publishes the symmetry-allowed
tensor and STRFT also evaluates the allowed atomic forces with the same adjoint.
PRES in the active IN2 requests the scalar
hydrostatic pressure. The native charge pass uses TOT. At the final charge,
the response writes the compression-positive result to case.outputdmf2_response
and the archived report. Pressure alone cannot supply a tensor to the mixer.
Analytic stress conserves the particle number to first order, including when
recomputeEF=0 holds EF.dat fixed for the central charge calculation. To hold
the chemical potential fixed during differentiation as well, set
{"solver": {"stress_ensemble": "fixed-mu"}} in case.stress_response.json.
An explicit legacy physical_policy.fixed_number flag retains its meaning for
both stages unless stress_ensemble specifies the derivative separately.
The optional legacy native backend exports density/potential tangents only.
"""
from __future__ import annotations

from contextlib import contextmanager
import csv
import fcntl
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
import uuid

FIXED_INPUT_STRESS = {"STR", "STRF"}
SCREENED_FORCES = {"FORT", "STRFT"}
ALIASES = {"STRT": "STR", "STRFT": "STRF", "FORT": "FOR", "PRES": "TOT"}
SOLVER_KEYS = {
    "backend",
    "field_backend",
    "physical_policy",
    "stress_ensemble",
    "lapw0_worker",
    "lapw1_worker",
    "lcore_worker",
    "library",
    "charge_integration",
    "strain",
    "probe_step",
    "tolerance",
    "max_iterations",
    "mpi",
    "native_mpi",
    "cache_mb",
    "basis_cache_mb",
    "kpoint_cache_mb",
    "soc_frequency_rtol",
    "frequency_rtol",
    "disk_matching",
    "dmft2",
    "wien_root",
    "force_atoms",
    "force_steps_Bohr",
    "force_source",
    "soc_operator_force",
}
SNAPSHOT_SUFFIXES = {
    ".struct",
    ".in0",
    ".in1",
    ".in1c",
    ".in2",
    ".in2c",
    ".inc",
    ".klist",
    ".kgen",
    ".rotlm",
    ".indmfl",
    ".indmfi",
    ".indmf2",
    ".indmfldn",
    ".indmf2dn",
    ".clmsum",
    ".vsp",
    ".vns",
}


def entries(text):
    """Read DEF filenames structurally; never replace arbitrary '_x' text."""
    result = {}
    for line in text.splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        fields = next(csv.reader([line], quotechar="'", skipinitialspace=True))
        if len(fields) < 5:
            raise ValueError(f"invalid DEF record: {line}")
        unit = int(fields[0])
        if unit in result:
            raise ValueError(f"duplicate DEF unit {unit}")
        result[unit] = fields[1].strip()
    return result


def replace_filenames(text, changes):
    lines = []
    for line in text.splitlines(True):
        match = re.match(r"(\s*(\d+)\s*,\s*)'([^']+)'", line)
        if match and int(match[2]) in changes:
            name = str(changes[int(match[2])])
            if "'" in name or "\n" in name:
                raise ValueError("DEF filenames cannot contain quotes or newlines")
            line = line[: match.start(3)] + name + line[match.end(3) :]
        lines.append(line)
    return "".join(lines)


def local_definition(text):
    """Isolated response runs use local files and unsplit WIEN vectors.

    Preserve case names containing '_x'. Only the output-file suffix '_x'
    is removed. All output paths are rebased into the response workspace;
    this prevents inherited absolute DEF paths overwriting the parent run.
    """
    names = {}
    for unit, filename in entries(text).items():
        name = Path(filename).name
        if name in {".", "..", ""}:
            raise ValueError(f"invalid DEF filename {filename!r}")
        names[unit] = name[:-2] if name.endswith("_x") else name
    return replace_filenames(text, names)


def input_mode(path):
    lines = Path(path).read_text().splitlines()
    if not lines or not lines[0].split():
        raise ValueError(f"empty IN2 mode: {path}")
    return lines[0].split()[0].upper()


def charge_mode(path):
    for line in Path(path).read_text().splitlines():
        if line.strip() and not line.lstrip().startswith("#"):
            return line.split()[0].lower()
    raise ValueError(f"empty dmft2 input: {path}")


def final_force_mode(value):
    """Decode the fixed-geometry measurement requested by params.dat."""
    if isinstance(value, (bool, int)) and value in (0, 1):
        return "FOR" if value else None
    if isinstance(value, str):
        mode = value.strip().upper()
        if mode in {"FOR", "FORT", "STR", "STRT", "STRF", "STRFT"}:
            return mode
    raise ValueError("force_last must be False, True (= FOR), 'FOR', 'FORT', 'STR', 'STRT', 'STRF', or 'STRFT'")


def request(case, definition="dmft2.def", config_path=None, disabled=False, *, final_force=False):
    """Read live controls; an explicit disabled setting overrides IN2 aliases."""
    defs = entries(Path(definition).read_text())
    mode = input_mode(defs[5])
    if final_force and mode == "TOT" and charge_mode(defs[2]) == "c":
        mode = final_force_mode(final_force)
    path = Path(config_path) if config_path else Path(case + ".stress_response.json")
    if config_path and not path.is_file():
        raise ValueError(f"response configuration does not exist: {path}")
    config = json.loads(path.read_text()) if path.is_file() else {}
    if not isinstance(config, dict):
        raise ValueError("response configuration must be a JSON object")
    unknown = set(config) - {"enabled", "solver", "workspace_root", "keep_temporary_files"}
    if unknown:
        raise ValueError(f"unknown response settings: {sorted(unknown)}")
    if type(config.get("keep_temporary_files", False)) is not bool:
        raise ValueError("response keep_temporary_files must be true or false")
    enabled = config.get("enabled", mode in ALIASES or mode in FIXED_INPUT_STRESS)
    if not isinstance(enabled, bool):
        raise ValueError("response enabled must be true or false")
    return {
        "enabled": enabled and not disabled,
        "mode": mode,
        "config": config,
        "config_path": str(path.resolve()) if path.is_file() else None,
        "definition": str(Path(definition).resolve()),
        "files": defs,
    }


def requested(case, definition="dmft2.def"):
    return request(case, definition)["enabled"]


def atomic_json(path, record):
    path = Path(path)
    with tempfile.NamedTemporaryFile(
        mode="w", dir=path.parent, prefix=path.name + ".", delete=False
    ) as stream:
        temporary = Path(stream.name)
        try:
            json.dump(record, stream, indent=2, allow_nan=False)
            stream.write("\n")
        except BaseException:
            temporary.unlink(missing_ok=True)
            raise
    temporary.replace(path)


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


@contextmanager
def execution_definition(definition, final_force=False):
    """Translate response aliases for native executables without editing IN2.

    Native WIEN/dmft2 readers have four-character modes. STRFT and FORT are
    wrapper requests, not new Fortran input formats. Temporary definitions
    are in the original working directory so other relative paths retain
    their meaning, and are removed even on subprocess failure.
    """
    text = Path(definition).read_text()
    source = Path(entries(text)[5])
    mode = input_mode(source)
    effective = final_force_mode(final_force) if final_force and mode == "TOT" else mode
    native_mode = ALIASES.get(effective, effective)
    if native_mode == mode:
        yield str(definition)
        return
    with tempfile.TemporaryDirectory(prefix=".dmft2-response-input-", dir=".") as temp:
        folder = Path(temp)
        native = folder / source.name
        lines = source.read_text().splitlines(True)
        lines[0] = re.sub(r"^\s*\S+", f"{native_mode:4s}", lines[0], count=1)
        native.write_text("".join(lines))
        df = folder / "dmft2.def"
        df.write_text(replace_filenames(text, {5: native}))
        yield str(df)


def run_core(root, mpi, definition, output, *, extra_env=None):
    """Fail on nonzero exits AND Fortran STOP errors that return zero.

    Keep arbitrary site MPI launch prefixes, as the historical launchers do;
    quote executable and DEF paths. Stream merged output so users see progress.
    """
    command = (
        (mpi + " " if mpi else "")
        + shlex.quote(str(Path(root) / "dmft2"))
        + " "
        + shlex.quote(str(definition))
    )
    print("DMFT2 ..... running:", command, file=output, flush=True)
    finished = False
    with subprocess.Popen(
        command,
        shell=True,
        env=None if extra_env is None else os.environ | extra_env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        bufsize=1,
    ) as child:
        for line in child.stdout:
            print(line, end="", file=output, flush=True)
            if "DMFT2 END" in line:
                finished = True
        code = child.wait()
    if code:
        raise RuntimeError(f"dmft2 exited with status {code}")
    errors = [
        str(p)
        for p in Path(".").glob("dmft2*.error*")
        if p.is_file() and p.stat().st_size
    ]
    if errors or not finished:
        raise RuntimeError(
            "dmft2 did not finish successfully: "
            + ", ".join(errors or ["missing DMFT2 END"])
        )


def soc_operator_scope(case, files):
    """Eligibility for the explicit second-variational operator in a native FOR.

    Read the actual DEF and scalar output. A leftover case.inso alone does
    not identify a spinor calculation. Unsupported workflows retain their
    native FOR unless the operator is explicitly required in the config.
    """
    if any(Path(files.get(unit, "")).name.removesuffix("_x") != case + suffix
           for unit, suffix in ((9, ".vectorso"), (10, ".vectorsodn"))):
        return "the native definition does not use both spinor components"
    for suffix in (".clmup", ".clmdn", ".incup", ".incdn", ".indmfldn"):
        path = Path(case + suffix)
        if path.is_file() and path.stat().st_size:
            return "spin-polarized KS or separate DMFT spin channels"
    from lapw_response_policy import control_fields

    if int(control_fields(files[2])[2][2]) not in (0, 1):
        return "the native chemical-potential mode is outside 0 or 1"
    with Path(files[7]).open() as inp:
        first, second = inp.readline().split(), inp.readline().split()
    if len(first) < 4 or int(first[2]) != 1 or abs(int(first[3])) != 5 or not int(second[0]):
        return "the spinor derivative requires normalized projector 5 on Matsubara frequencies"
    for name in ("lapw1.def", "lapwso.def"):
        if not Path(name).is_file():
            return "missing central " + name
    so = entries(Path("lapwso.def").read_text())
    if 12 in so:
        return "LAPWSO orbital potential"
    # The normalized spinor projector currently represents an unshifted
    # atomic shell in each impurity block, with fixed local axes.
    from indmffile import Indmfl
    inl = Indmfl(case)
    inl.read()
    if any(len(shells) != 1 for shells in inl.cix.values()):
        return "several correlated shells in a single impurity block"
    if any(shift is not None or len(axes) not in (0, 3)
           for _, axes, shift, _ in inl.atoms.values()):
        return "shifted shell or incomplete local axes"
    projector = Path("projectorw.dat")
    if not projector.is_file():
        return "missing projectorw.dat"
    with projector.open() as fh:
        nsets = int(fh.readline().split()[1])
        for _ in range(nsets):
            n, inside = map(int, fh.readline().split()[1:3])
            if n != inside:
                return "radial projector extends outside its muffin tin"
            for _ in range(n):
                next(fh)
    inso = Path(so[5]).read_text().splitlines()
    if len(inso) > 4 and inso[4].split() and int(inso[4].split()[0]):
        return "relativistic p1/2 local orbitals"
    scalar = entries(Path("lapw1.def").read_text())
    output = Path(scalar[6])
    candidates = [output]
    if output.name.endswith("_x"):
        candidates += [output.with_name(output.name[:-1] + "1")]
    for name in candidates:
        if name.is_file():
            with name.open(errors="replace") as stream:
                if stream.readline().strip().lower() in {"complex lapw1c version", "real lapw1 version"}:
                    return None
    return "the central scalar output does not identify dftKS"


def analytic_workers(case, req, root, wi, solver, spinor, direct_soc):
    """Replay the potential and scalar-band conventions selected for this measurement."""
    from dft_field_steps import _band_inputs

    native_steps = req.get("w2k_steps", ())
    # User-provided reference workers predate the backend option.
    reference_fields = "lapw0" in native_steps or "lapw0_worker" in solver or "lcore_worker" in solver
    field = solver.get("field_backend", "wien2k" if reference_fields else "edmft")
    if "lapw0" in native_steps:
        field = "wien2k"
    if field not in {"edmft", "wien2k"}:
        raise ValueError("solver.field_backend must be edmft or wien2k")
    if field == "edmft" and "lapw0_worker" in solver:
        raise ValueError("solver.lapw0_worker requires field_backend=wien2k")
    complex_bands = entries(Path("lapw1.def").read_text())[5].endswith(".in1c")
    bands, reason = _band_inputs(case, complex_bands, None)
    if reason:
        raise ValueError(f"cannot identify the parent scalar bands: {reason}")
    if spinor and bands != "dftKS":
        raise ValueError("analytic spinor response requires scalar bands from dftKS")
    if bands != "dftKS" and field == "edmft" and "lapw1" not in native_steps and "lapw1_worker" not in solver:
        raise ValueError("lapw1.def uses WIEN2k bands. Run x_dmft.py lapw1 for internal bands "
                         "or select --w2k for the patched reference calculation.")
    band = "lapw1c" if complex_bands else "lapw1"
    paths = {"lapw1_worker": Path(root) / (band if bands == "dftKS" else band + "_response"),
             "library": Path(root) / "liblapw_response.so"}
    if spinor:
        paths["lapwso_worker"] = Path(root) / "lapwso"
    solver = dict(solver, field_backend=field, scalar_band_solver=bands)
    if not direct_soc:
        if field == "wien2k":
            paths.update(lapw0_worker=Path(root) / "lapw0_response", lcore_worker=Path(root) / "lcore_response")
        else:
            paths["lcore_worker"] = wi / "lcore"
            scf0 = Path(case + ".scf0")
            text = scf0.read_text() if scf0.is_file() else ""
            grid = re.search(r"^:DFTPOT: FFT (\d+) (\d+) (\d+)$", text, re.M)
            if not grid:
                raise ValueError(f"{scf0} has no dftPot FFT grid. Run x_dmft.py lapw0 and lapw1 "
                                 "for internal fields or select --w2k for the reference calculation.")
            solver["field_fft"] = list(map(int, grid.groups()))
    for key, default in paths.items():
        path = Path(solver.get(key, default)).expanduser().resolve()
        if not path.is_file() or (key != "library" and not os.access(path, os.X_OK)):
            raise ValueError(f"missing analytic response worker: {path}")
        solver[key] = str(path)
    return solver


def needs_ensemble(mode, magnetic):
    """Use the same number constraint for collinear FORT and STRFT."""
    return mode in {"STR", "STRF", "STRT", "STRFT", "PRES"} or (magnetic and mode == "FORT")


def preflight(case, req, root, mpi):
    """Reject unsupported physics before starting an expensive response."""
    import numpy as np
    config = req["config"]
    solver = config.get("solver", {})
    if not isinstance(solver, dict) or set(solver) - SOLVER_KEYS:
        raise ValueError(
            "unsupported solver settings; see dmft2_response_integration.txt"
        )
    backend = solver.get("backend", "analytic")
    if "stress_ensemble" in solver and (
        backend != "analytic" or solver["stress_ensemble"] not in ("fixed-n", "fixed-mu")
    ):
        raise ValueError("solver.stress_ensemble requires the analytic backend and 'fixed-n' or 'fixed-mu'")
    soc_forward = backend == "native_soc_forward"
    if soc_forward:
        if req["mode"] != "FORT" or not Path(case + ".inso").is_file() or not Path("lapwso.def").is_file():
            raise ValueError("native_soc_forward requires FORT, case.inso and lapwso.def")
        supported = {"backend", "force_atoms", "force_steps_Bohr", "tolerance", "max_iterations",
                     "wien_root", "native_mpi", "physical_policy"}
        if set(solver) - supported:
            raise ValueError("unsupported native SOC solver setting: "+str(sorted(set(solver)-supported)))
    if backend not in {"native", "analytic", "native_soc_forward"}:
        raise ValueError("response backend must be native, analytic or native_soc_forward")
    if solver.get("charge_integration", "native") not in {"native", "legacy_spline"}:
        raise ValueError("charge_integration must be native or legacy_spline")
    defs = req["files"]
    so_input = Path(case + ".inso")
    soc_analytic = (backend == "analytic" and req["mode"] in {"FOR", "FORT", "PRES", "STR", "STRF", "STRT", "STRFT"}
                    and so_input.is_file() and so_input.stat().st_size > 0)
    pressure = req["mode"] == "PRES"
    if pressure and not soc_analytic:
        raise ValueError("PRES requires an analytic second-variational SOC calculation")
    spinor = soc_forward or soc_analytic
    if spinor and not Path("lapwso.def").is_file():
        raise ValueError("spinor response needs the LAPWSO definition used for the central spinors")
    if soc_analytic and not pressure and solver.get("force_source", "analytic") != "analytic":
        raise ValueError("select native_soc_forward explicitly for displaced spinor diagnostics")
    for suffix in ([] if spinor else [".inso"]) + [".clmup", ".clmdn", ".incup", ".incdn"]:
        p = Path(case + suffix)
        if p.is_file() and p.stat().st_size:
            if suffix == ".inso":
                raise ValueError(f"SOC is unsupported for {req['mode']} with backend {backend}")
            raise ValueError(f"response requires an unpolarized KS/core potential; found {p.name}")
    control = [
        line.split("#", 1)[0].split()
        for line in Path(defs[2]).read_text().splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ][0]
    if len(control) < 3 or control[0] != "c" or int(control[2]) not in (0, 1):
        raise ValueError(
            "response requires charge mode c and recomputeEF=0 or 1"
        )
    if req["mode"] == "FOR" and not soc_analytic:
        raise ValueError("a direct SOC force requires the analytic spinor backend")
    if req["mode"] not in {"FOR", "STR", "STRF", "STRT", "STRFT", "FORT", "PRES"}:
        raise ValueError(
            "response requires STR, STRF, STRT, STRFT, FORT or PRES in the actual IN2 input"
        )
    force_requested = req["mode"] in {"FOR", "FORT", "STRFT"}
    if force_requested and backend != "analytic" and not soc_forward:
        raise ValueError("screened atomic forces require the analytic charge-adjoint backend")
    force_source = solver.get("force_source", "analytic")
    if force_source not in {"analytic", "displaced"}:
        raise ValueError("solver.force_source must be analytic or displaced")
    force_atoms = solver.get("force_atoms")
    if force_atoms is not None and (
        not isinstance(force_atoms, list) or not force_atoms
        or any(type(atom) is not int or atom < 1 for atom in force_atoms)
    ):
        raise ValueError("solver.force_atoms must be a nonempty list of 1-based atom indices")
    force_steps = solver.get("force_steps_Bohr", [0.01, 0.005])
    if force_requested and (
        not isinstance(force_steps, list) or len(force_steps) not in (1, 2)
        or any(type(h) not in (int, float) or not np.isfinite(h) or h <= 0 for h in force_steps)
        or len(set(force_steps)) != len(force_steps)
    ):
        raise ValueError("solver.force_steps_Bohr needs one or two distinct positive steps")
    if soc_forward and len(force_steps) != 2:
        raise ValueError("native_soc_forward needs two step sizes for extrapolation")
    if not Path("lapw1.def").is_file():
        raise ValueError("response requires a prepared lapw1.def")
    from wstruct import Struct

    s = Struct()
    s.ReadStruct(case + ".struct")
    from lapw_lattice import NativeLattice
    from lapw_response_policy import detect_policy
    NativeLattice.from_structure(s)
    policy = detect_policy(".", case, control=defs[2], override=solver.get("physical_policy"), native_soc=spinor)
    if backend == "analytic" and needs_ensemble(req["mode"], policy.magnetic):
        # Holding EF.dat in a Mott gap selects the reference. A neutral
        # crystal conserves N under strain or displacement, even if it needed
        # no Fermi search. Apply this choice only to the linearized response.
        # Preserve a user's explicitly supplied legacy two-purpose override.
        legacy = solver.get("physical_policy") or {}
        default_ensemble = "fixed-mu" if legacy.get("fixed_number") is False else "fixed-n"
        solver = dict(solver, stress_ensemble=solver.get("stress_ensemble", default_ensemble))
    if policy.magnetic and spinor:
        raise NotImplementedError("two-spin eDMFT response requires a shared scalar KS potential")
    if policy.magnetic and force_requested and force_source != "analytic":
        raise NotImplementedError("magnetic forces require the analytic source, including both spin branches")
    all_forces_fixed = False
    if force_requested:
        from force_response_modes import internal_modes, check_force_frame
        modes = internal_modes(s, force_atoms)
        all_forces_fixed = not modes
        check_force_frame(s, force_atoms or range(1, s.nat + 1))
        if (req["mode"] == "STRFT" and not all_forces_fixed and force_source == "displaced"
                and (solver["stress_ensemble"] == "fixed-n") != policy.fixed_number):
            # The diagnostic finite-displacement endpoints replay the central
            # Fermi search. Their source would belong to a different ensemble
            # from the shared adjoint. Analytic atomic sources use that adjoint's
            # number constraint throughout, including an off-neutral reference.
            raise ValueError("displaced STRFT force sources require matching central and derivative "
                             "ensembles; use analytic force sources for separate ensembles")
    needs_spinor_response = req["mode"] in {"PRES", "STR", "STRF", "STRT", "STRFT"} or (req["mode"] == "FORT" and not all_forces_fixed)
    if soc_analytic and needs_spinor_response:
        if req["mode"] == "STRFT" and not all_forces_fixed and force_source == "displaced":
            raise ValueError("combined SOC stress and forces require solver.force_source=analytic")
        reason = soc_operator_scope(case, defs)
        if reason:
            raise ValueError(f"unsupported spinor {req['mode']} input: {reason}")
    if soc_forward:
        if len(force_steps) != 2 or not 0 < solver.get("tolerance", 1e-3) < 1:
            raise ValueError("SOC forward response requires two steps and a relative tolerance between zero and one")
        if type(solver.get("max_iterations", 50)) is not int or solver.get("max_iterations",50)<1:
            raise ValueError("SOC forward response requires positive integer max_iterations")
    if spinor:
        if Path(defs[9]).name.removesuffix("_x") != case+".vectorso" or Path(defs[10]).name.removesuffix("_x") != case+".vectorsodn":
            raise ValueError("SOC forward response needs both spinor components")
        scalar_control = entries(Path("lapw1.def").read_text())[5]
        scalar_worker = "lapw1c" if scalar_control.endswith(".in1c") else "lapw1"
        for name in [scalar_worker, "lapwso", "dmft2"]:
            if not os.access(Path(root)/name,os.X_OK):
                raise ValueError("missing native SOC worker: "+name)
    if backend == "native" and (policy.magnetic or not policy.fixed_number or s.lattyp.strip() != "P" or not np.allclose([s.alpha,s.beta,s.gamma],90)):
        raise ValueError("legacy native backend requires nonmagnetic fixed-N primitive orthogonal inputs")
    if policy.magnetic:
        if Path(defs[7]).name != case+".indmfl":
            raise ValueError("launch the primary dmft2 definition; response handles both spins")
        companion = Path("dmft2dn.def")
        if not companion.is_file():
            raise ValueError("magnetic response requires prepared dmft2dn.def")
        down = entries(companion.read_text())
        for unit in [5,9,18,20,30,9919]:
            if unit in defs and (unit not in down or Path(defs[unit]).resolve()!=Path(down[unit]).resolve()):
                raise ValueError("spin branches must share native KS inputs at unit "+str(unit))
        dh = Path(down[7]).read_text().splitlines()[0].split()
        if len(dh)<4 or int(dh[2])!=1 or abs(int(dh[3]))!=5:
            raise ValueError("second spin requires normalized projector 5 and fixed bands")
        joint_search = policy.fixed_number and (policy.ferro or req["mode"] in SCREENED_FORCES)
        for name in ["combineud"] + (["fermif"] if joint_search else []):
            helper = Path(root)/name
            if not helper.is_file() or not os.access(helper,os.X_OK):
                raise ValueError("missing magnetic helper: "+str(helper))
    header = Path(defs[7]).read_text().splitlines()[0].split()
    if len(header) < 4 or int(header[2]) != 1 or abs(int(header[3])) != 5:
        raise ValueError(
            "response requires normalized projector 5 and fixed band indices"
        )
    wi = (
        Path(solver.get("wien_root", os.environ.get("WIENROOT", "")))
        .expanduser()
        .resolve()
    )
    # The ordinary dmft2 writes the response data when preparation sets EDMFT_RESPONSE_EXPORT.
    exe = Path(solver.get("dmft2", Path(root) / "dmft2")).expanduser().resolve()
    # Inherit the ordinary dmft2 MPI prefix automatically. Python's mpi4py
    # and the Fortran workers may link different MPI implementations, so the
    # shared resolver verifies/adapts the Python launcher without changing
    # the ordinary dmft2 command. Explicit JSON argv lists still override it.
    from response_mpi import resolve_launches
    launch, native_launch = resolve_launches(mpi, solver, analytic=backend == "analytic")
    direct_soc = req["mode"] == "FOR" and soc_analytic
    executables = [exe] if direct_soc else [wi / "x", exe]
    if backend != "analytic":
        executables.extend([wi / "lapw1", wi / "lapw1c"])
    for p in executables:
        if not p.is_file() or not os.access(p, os.X_OK):
            raise ValueError(f"missing executable: {p}")
    for name in [case + ".clmsum", "EF.dat", "projectorw.dat"]:
        if not Path(name).is_file():
            raise ValueError(f"missing response input: {name}")
    if backend == "analytic":
        cache_mb = solver.get("cache_mb", 256.0)
        if (
            not isinstance(cache_mb, (float, int))
            or not np.isfinite(cache_mb)
            or cache_mb < 0
        ):
            raise ValueError("solver.cache_mb must be a nonnegative per-rank budget")
        for key in ("frequency_rtol", "soc_frequency_rtol"):
            mode_tol = solver.get(key)
            if mode_tol is not None and (type(mode_tol) not in (float, int)
                                         or not 0 <= mode_tol < 1):
                raise ValueError(f"solver.{key} must be in [0,1)")
        point_mb = solver.get("kpoint_cache_mb")
        if point_mb is not None and (type(point_mb) not in (float, int)
                                     or not np.isfinite(point_mb) or point_mb < 0):
            raise ValueError("solver.kpoint_cache_mb must be a nonnegative per-rank budget")
        if type(solver.get("disk_matching", False)) is not bool:
            raise ValueError("solver.disk_matching must be true or false")
        basis_cache_mb = solver.get("basis_cache_mb", 128.0)
        if (
            not isinstance(basis_cache_mb, (float, int))
            or not np.isfinite(basis_cache_mb)
            or basis_cache_mb < 0
        ):
            raise ValueError(
                "solver.basis_cache_mb must be a nonnegative per-rank budget"
            )
        legacy = set(solver) & {"strain", "probe_step", "tolerance", "max_iterations"}
        if legacy:
            raise ValueError(
                "native-reference solver controls do not apply to analytic stress: "
                + ", ".join(sorted(legacy))
                + "; remove them or select backend=native"
            )
        if req["mode"] not in {"FOR", "FORT", "PRES"} and (
            not Path(case + ".in0").is_file() or input_mode(case + ".in0") != "STR"
        ):
            raise ValueError("analytic stress publication requires STR in case.in0")
        if solver.get("charge_integration", "native") != "native":
            raise ValueError("analytic backend requires native charge integration")
        from lapw_total_stress import invariant_strains

        if not pressure:
            invariant_strains(s)
        solver = analytic_workers(case, req, root, wi, solver, spinor, direct_soc)
        if force_requested:
            solver["force_source"] = force_source
    return solver | {
        "backend": backend,
        "physical_policy": policy.record(),
        "all_forces_fixed": all_forces_fixed,
        "spinor": spinor,
        "wien_root": str(wi),
        "dmft2": str(exe),
        "mpi": launch,
        "native_mpi": native_launch,
        "charge_integration": solver.get("charge_integration", "native"),
    }


def compute_response(case, req, root, mpi, run_id, output, *, captured_soc=None):
    """Snapshot the final physical inputs, solve once, and publish a sidecar.

    No cached correction is applied to another charge iterate. The status
    file names this exact snapshot. Solver children invoke executables
    directly, avoiding recursive x_dmft/run_dmft response execution.
    """
    solver = preflight(case, req, root, mpi)
    fixed_input = req["mode"] in FIXED_INPUT_STRESS and solver["backend"] == "analytic"
    from stress_response_summary import progress, summary_path
    journal = summary_path(case).resolve()
    if req["mode"] in SCREENED_FORCES and solver["physical_policy"]["magnetic"]:
        progress(journal, "Collinear forces: both DMFT spin branches share one charge response")
    if solver.get("backend") == "analytic":
        progress(journal, f"Response inputs: {solver['field_backend']} fields, "
                          f"{solver['scalar_band_solver']} bands, dmft2 valence")
        for label, key in [("Python", "mpi"), ("native", "native_mpi")]:
            command = solver.get(key, [])
            print("RESPONSE ..... " + label + " MPI: " +
                  (shlex.join(command) if command else "serial"),
                  file=output, flush=True)
            progress(journal, label + " MPI: " + (shlex.join(command) if command else "serial"))
    from response_cleanup import prepare_workspace
    work = prepare_workspace(case, Path.cwd(), req["config"], run_id)
    progress(journal, "Saving isolated central inputs in " + str(work))
    snapshot = work / "reference"
    snapshot.mkdir()
    fingerprints = {}
    direct_soc = req["mode"] == "FOR"
    soc_forward = solver["backend"] == "native_soc_forward"
    spinor = solver.get("spinor", soc_forward)
    suffixes = SNAPSHOT_SUFFIXES | ({".inso", ".in0abp", ".scfso"} if spinor else set())
    # The native mixer reads the canonical charge-input path. On a
    # case-insensitive volume its directory entry can have a capital M.
    # Stage it under the requested name, independently of atomic controls.
    mixer_input = case + ".inm"
    if Path(mixer_input).is_file():
        shutil.copy2(mixer_input, snapshot / mixer_input)
        fingerprints[mixer_input] = sha256(snapshot / mixer_input)
    for p in sorted(Path(".").iterdir()):
        if p.is_file() and (
            (p.name.startswith(case + ".") and p.suffix in suffixes)
            or p.name in {"EF.dat", "projectorw.dat", "Eorb_imp.dat", "params.dat"}
            or (spinor and p.name == "SOlapm.dat")
            or re.fullmatch(r"sig\.inp\d*(?:dn)?", p.name)
        ):
            shutil.copy2(p, snapshot / p.name)
            fingerprints[p.name] = sha256(snapshot / p.name)
    # Actual DEF input names must match the case-local snapshot expected by
    # the backend. Nonstandard aliases should be explicit rather than silently
    # replaced by similarly named files from another calculation.
    for unit, suffix in [
        (2, ".indmf2"),
        (5, ".in2c" if req["files"][5].endswith("c") else ".in2"),
        (7, ".indmfl"),
        (20, ".struct"),
    ]:
        if Path(req["files"][unit]).resolve() != Path(case + suffix).resolve():
            raise ValueError(f"unsupported response DEF alias at unit {unit}")
    for name, source in [
        ("dmft2.def", Path(req["definition"])),
        ("lapw1.def", Path("lapw1.def")),
    ] + ([("lapwso.def", Path("lapwso.def"))] if spinor else []) + ([("dmft2dn.def", Path("dmft2dn.def"))] if solver["physical_policy"]["magnetic"] else []):
        (snapshot / name).write_text(local_definition(source.read_text()))
        fingerprints[name] = sha256(snapshot / name)
    if spinor and (req["mode"] in {"STR", "STRF", "STRT", "STRFT"} or not solver["all_forces_fixed"]):
        from lapw_soc_rank import parent_ranks
        from wstruct import Struct
        struct = Struct()
        struct.ReadStruct(case + ".struct")
        scalar = entries(Path("lapw1.def").read_text())[10]
        manifest = parent_ranks(scalar, req["files"][9], req["files"][10], struct.nat)
        atomic_json(snapshot / "spinor_ranks.json", manifest)
        fingerprints["spinor_ranks.json"] = sha256(snapshot / "spinor_ranks.json")
    # Preserve identities of split and unsplit vector/energy inputs without
    # copying those large files. The response builds its own central vectors.
    for unit in [9, 30]:
        name = req["files"].get(unit)
        if name:
            for p in sorted(Path(name).parent.glob(Path(name).name + "*")):
                if p.is_file():
                    fingerprints["parent/" + str(p)] = sha256(p)
    identities = {
        str(Path(root) / "dmft2"): sha256(Path(root) / "dmft2"),
        solver["dmft2"]: sha256(solver["dmft2"]),
    }
    for name in (["lapw0", "lapw1", "lapw1c", "lcore"] if solver["backend"] != "analytic" else []):
        p = Path(solver["wien_root"]) / name
        if p.is_file():
            identities[str(p)] = sha256(p)
    if solver.get("backend", "native") == "analytic":
        for key in ("lapw0_worker", "lapw1_worker", "lcore_worker", "lapwso_worker", "library"):
            if key in solver:
                identities[solver[key]] = sha256(Path(solver[key]))
    if spinor:
        for name in ("lapwso","lapw1c" if req["files"][3].endswith("c") else "lapw1"):
            executable = Path(root)/name
            identities[str(executable)] = sha256(executable)
    scripts = {}
    for module in [
        "response_parallel",
        "response_mpi",
        "lapw_response_policy",
        "dmft2_spin",
        "lapw_magnetic_response",
        "lapw_lattice",
        "frozen_sigma_tangent",
        "frozen_sigma_response",
        "lapw_valence_state",
        "lapw_screened_state",
        "lapw_geometry_response",
        "lapw_atomic_geometry",
        "dftRho.lapw_strain_charge",
        "lapw_strain_functional",
        "lapw_response_kpool",
        "lapw_response_prepare",
        "lapw_total_stress_driver",
        "lapw_total_stress",
        "lapw_klein_functional",
        "dftPot.dft_potential", "dftPot.dftpot_geometry",
        "dftPot.lapw_density_functional",
        "lapw_energy_response",
        "lapw_radial_energy_policy",
        "dftPot.lapw_native_potential_export",
        "dftCore.dft_core_states",
        "dftCore.lapw_core_io",
        "dftCore.lapw_core_response",
        "dftCore.lapw_core_energy",
        "dftRho.lapw_dft_vector",
        "lapw_field_io",
        "stress_response_publish",
        "stress_response_summary",
        "dmft2_step",
        "wien_frozen_sigma_response",
        "frozen_sigma_screening",
        "wien_response_density",
        "lapw_charge_response",
        "dftPot.lapw_hartree_periodic",
        "dftPot.lapw_hartree_radial",
        "dftRho.lapw_density_response",
        "stress_response_adjoint",
        "force_response_modes",
        "lapw_atomic_force",
        "lapw_response_scratch",
        "lapw_augmentation_response",
        "dftRho.lapw_compact_response",
        "lapw_complement_response",
        "lapw_energy_readout",
        "lapw_nonspherical_response",
        "lapw_physical_potential",
        "lapw_potential_response",
        "lapw_spherical_response",
        "dftPot.lapw_strain_field",
        "dftPot.lapw_strain_potential",
        "force_screened_diagnostic",
        "lapw_soc_force_reference",
        "lapw_soc_subspace", "lapw_soc_projector", "lapw_soc_response",
        "lapw_frequency_modes", "lapw_soc_valence", "lapw_soc_electronic", "lapw_soc_screened", "lapw_soc_rank",
    ]:
        spec = importlib.util.find_spec(module)
        if spec is not None and spec.origin:
            scripts[spec.origin] = sha256(spec.origin)
    identity = {
        "mode": req["mode"],
        "inputs": fingerprints,
        "executables": identities,
        "scripts": scripts,
        "python": sys.version,
        "solver": solver,
    }
    ref = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    atomic_json(work / "reference.json", {"reference_id": ref, **identity})
    if soc_forward:
        from lapw_soc_force_reference import run_reference
        progress(journal,"Solving the native spinor charge response for each requested atomic displacement")
        force = run_reference(snapshot,case,root,solver["wien_root"],work/"soc_forward",
            atoms=solver.get("force_atoms"),steps=solver.get("force_steps_Bohr",[0.01,0.005]),
            tolerance=solver.get("tolerance",1e-3),max_iterations=solver.get("max_iterations",50),
            mpi=solver["native_mpi"],progress=lambda line: progress(journal,line))
        force_path = work/"total_force"/"report.json"
        force_path.parent.mkdir()
        atomic_json(force_path,force)
        digest=sha256(force_path)
        parent={k:v for k,v in fingerprints.items() if not k.startswith("parent/") and not k.endswith(".def")}
        return dict(backend=solver["backend"],reference_id=ref,workspace=str(work),
                    converged=True,stress_ready=False,force_ready=True,force_applied=False,
                    report=str(force_path),report_sha256=digest,force_report=str(force_path),
                    force_report_sha256=digest,parent_fingerprints=parent,
                    scope="screened frozen-Sigma spinor forces from the native forward charge response")
    if solver.get("backend", "native") == "analytic":
        # A new ordinary FOR is possible on every electronic/ionic step.
        # Use the parent measurement's temporary area for its large k files.
        # Retain the small immutable reference, timings and force reports.
        central_dir = Path(captured_soc).resolve() / "central" if captured_soc else work / "central"
        cfg = {
            "case": case,
            "electronic_model": "dmft",
            "field_backend": solver["field_backend"],
            "scalar_band_solver": solver["scalar_band_solver"],
            "physical_policy": solver["physical_policy"],
            "fermif": str(Path(root)/"fermif"),
            "reference": str(snapshot),
            "workspace": str(central_dir),
            "wien_root": solver["wien_root"],
            "dmft2": solver["dmft2"],
            "native_mpi": solver.get("native_mpi", []),
            # Each Python/mpi4py k-pool rank starts a serial LAPW1 worker.
            # Its launcher must match mpi4py, including on mixed-MPI systems.
            "lapw1_mpi": solver.get("mpi", []),
            "lapw1_definition": str(snapshot / "lapw1.def"),
            "dmft2_definition": str(snapshot / "dmft2.def"),
            **{k: solver[k] for k in ("lapw0_worker", "lapw1_worker", "lcore_worker") if k in solver},
        }
        if "field_fft" in solver:
            cfg["field_fft"] = solver["field_fft"]
        if solver["physical_policy"]["magnetic"]:
            cfg["dmft2dn_definition"] = str(snapshot/"dmft2dn.def")
            if req["mode"] in SCREENED_FORCES:
                cfg["joint_spin_search"] = True
        if needs_ensemble(req["mode"], solver["physical_policy"]["magnetic"]):
            cfg["stress_ensemble"] = solver["stress_ensemble"]
            central_mu = "number search" if solver["physical_policy"]["fixed_number"] else "supplied EF.dat"
            derivative = "force" if req["mode"] == "FORT" else "strain"
            progress(journal, f"Central chemical potential: {central_mu}; {derivative} derivative: "
                              + cfg["stress_ensemble"])
        if spinor:
            if captured_soc is not None:
                cfg["captured_soc"] = str(Path(captured_soc).resolve())
            cfg.update(lapwso_worker=solver["lapwso_worker"], lapwso_definition=str(snapshot / "lapwso.def"),
                       preserve_soc_normalization=direct_soc)
        atomic_json(work / "prepare.json", cfg)
        commands = [
            [
                sys.executable,
                str(Path(__file__).with_name("lapw_response_prepare.py")),
                str(work / "prepare.json"),
            ],
            [
                sys.executable,
                str(Path(__file__).with_name("lapw_total_stress_driver.py")),
                "--snapshot",
                str(central_dir),
                "--case",
                case,
                "--potential-core",
                str(central_dir / "potential_core.npz"),
                "--library",
                solver["library"],
                "--output",
                str(work / "total_stress"),
                "--progress-file",
                str(journal),
            ],
        ]
        commands[1] += ["--cache-mb", str(solver.get("cache_mb", 256.0))]
        commands[1] += ["--basis-cache-mb", str(solver.get("basis_cache_mb", 128.0))]
        if solver.get("disk_matching", False):
            commands[1].append("--disk-matching")
        if req["mode"] == "FORT":
            commands[1].append("--adjoint-only")
        force_ready = req["mode"] in {"FOR", "FORT", "STRFT"}
        fixed_by_symmetry = force_ready and solver.get("all_forces_fixed", False)
        analytic_forces = force_ready and not fixed_by_symmetry and solver["force_source"] == "analytic"
        if analytic_forces:
            commands[1].append("--atomic-forces")
            if solver.get("force_atoms"):
                commands[1] += ["--force-atoms", *map(str, solver["force_atoms"])]
        if spinor:
            commands[1] = [sys.executable, str(Path(__file__).with_name("lapw_soc_screened.py")),
                           "--snapshot", str(central_dir), "--case", case,
                           "--library", solver["library"], "--output", str(work / "total_stress"),
                           "--progress-file", str(journal),
                           "--cache-mb", str(solver.get("cache_mb", 256.0))]
            if solver.get("kpoint_cache_mb") is not None:
                commands[1] += ["--kpoint-cache-mb", str(solver["kpoint_cache_mb"])]
            if req["mode"] == "PRES":
                commands[1].append("--pressure")
            elif req["mode"] in {"STR", "STRF", "STRT", "STRFT"}:
                commands[1].append("--stress")
                if analytic_forces:
                    commands[1].append("--atomic-forces")
            if force_ready and solver.get("force_atoms"):
                commands[1] += ["--force-atoms", *map(str, solver["force_atoms"])]
            if direct_soc:
                commands[1].append("--soc-operator-only")
        if fixed_input:
            commands[1].append("--fixed-input-stress")
        mode_tol = solver.get("frequency_rtol")
        if spinor and solver.get("soc_frequency_rtol") is not None:
            mode_tol = solver["soc_frequency_rtol"]
        if mode_tol is not None:
            commands[1] += ["--frequency-rtol", str(mode_tol)]
        if solver.get("mpi"):
            if spinor:
                # Abort peers when one rank discovers an incompatible local
                # record before the others reach the next collective.
                commands[1][1:1] = ["-m", "mpi4py"]
            commands[1] = solver["mpi"] + commands[1] + ["--mpi"]
        if fixed_by_symmetry and req["mode"] in {"FORT", "FOR"}:
            # No invariant first derivative exists for any selected atom.
            # Preserve the same fingerprinted publication path as ordinary forces.
            commands = []
            path = work / "total_stress/report.json"
            path.parent.mkdir()
            atomic_json(path, {"symmetry_fixed": True, "converged": True})
            progress(journal, "All selected forces vanish by site symmetry. No adjoint is needed.")
        for i, command in enumerate(commands):
            if i == 0:
                message = ("Preparing the central scalar matrices and SOC radial integrals" if direct_soc
                           else "Preparing central LAPW0/LAPW1/DMFT2/LCORE exports")
            elif direct_soc:
                message = "Computing the explicit frozen-radial SOC force"
            elif fixed_input:
                message = "Evaluating the ordinary stress at fixed input charge"
            elif req["mode"] == "FORT":
                message = "Starting shared atomic-force adjoint"
            else:
                message = "Starting analytic screened response and stress sources"
            progress(journal, message)
            print(
                "RESPONSE ..... running:", shlex.join(command), file=output, flush=True
            )
            log = work / ("prepare.log" if i == 0 else "response.log")
            with log.open("w") as stream:
                # Each response rank owns k points. Avoid oversubscribed BLAS
                # inside thousands of small angular/band products. Production
                # dmft2 retains the caller's MPI/OpenMP launch unchanged.
                child_env = os.environ | {
                    "OMP_NUM_THREADS": "1",
                    "OPENBLAS_NUM_THREADS": "1",
                    "VECLIB_MAXIMUM_THREADS": "1",
                    "MKL_NUM_THREADS": "1",
                }
                result = subprocess.run(
                    command,
                    stdout=stream,
                    stderr=subprocess.STDOUT,
                    env=child_env,
                )
            if result.returncode:
                raise RuntimeError(f"analytic response failed; see {log}")
            progress(journal, ("Central preparation" if i == 0 else "Analytic response") + " finished")
        path = work / "total_stress/report.json"
        report = json.loads(path.read_text())
        if captured_soc is not None and commands:
            # Mixer needs the site rotations after the temporary matrices are gone.
            report["structure"] = str(snapshot / (case + ".struct"))
            atomic_json(path, report)
            shutil.copy2(central_dir / "preparation.json", work / "preparation.json")
        if (
            report.get("converged") is not True
            or (fixed_input and (report.get("stress_approximation") != "fixed-input"
                                 or report.get("stress_ready") is not True))
            or (commands and not direct_soc and not fixed_input
                and report.get("adjoint", {}).get("converged") is not True)
            or (req["mode"] not in {"FOR", "FORT", "PRES"} and report.get("full_tensor_within_symmetry") is not True)
            or (req["mode"] == "PRES" and (
                report.get("observable") != "screened hydrostatic SOC pressure"
                or not isinstance(report.get("compression_pressure_GPa"), (float, int))
                or not math.isfinite(report["compression_pressure_GPa"])))
            or report.get("diagnostic_only", False)
        ):
            raise RuntimeError(
                f"analytic response did not supply a complete physical result for {req['mode']}"
            )
        force_path = None
        if force_ready:
            if fixed_by_symmetry:
                from wstruct import Struct
                s = Struct(inAngs=False)
                structure = snapshot / (case + ".struct")
                s.ReadStruct(str(structure))
                result = dict(case=case, structure=str(structure), components=[],
                              selected_atoms=solver.get("force_atoms") or list(range(1, s.nat+1)),
                              force_mRy_Bohr=[[0., 0., 0.] for _ in range(s.nat)],
                              source_method="site_symmetry", scope="all selected sites fixed by symmetry")
                if direct_soc:
                    result["application"] = "add_soc_operator"
            elif analytic_forces:
                result = report if spinor and req["mode"] != "STRFT" else report["atomic_forces"]
                if solver["physical_policy"]["magnetic"] and (
                    report.get("central", {}).get("dmft_spin_channels") != 2
                    or result.get("dmft_spin_channels") != 2
                ):
                    raise RuntimeError("screened force report does not include both DMFT spin channels")
            else:
                from force_response_modes import run_force_modes
                progress(journal, "Preparing symmetry-preserving atomic force sources with the shared adjoint")
                result = run_force_modes(
                    work, work / "force_sources",
                    steps=solver.get("force_steps_Bohr", [0.01, 0.005]),
                    atoms=solver.get("force_atoms"),
                    use_mpi=True,
                    progress=lambda message: progress(journal, message),
                )
            force_path = work / "total_force" / "report.json"
            force_path.parent.mkdir()
            atomic_json(force_path, result)
            if not fixed_by_symmetry and not analytic_forces:
                # The optional displacement diagnostic also uses this adjoint,
                # but its forces were assembled after the main report was written.
                report["derived_force_sha256"] = sha256(force_path)
                atomic_json(path, report)
            progress(journal, ("Explicit SOC force additions: " if direct_soc else "Screened atomic forces: ") + json.dumps(result["force_mRy_Bohr"]))
        # Only physical parent inputs are checked at SCF assembly. The isolated
        # preparation creates its own DEF files and updates its own EF.dat.
        parent = {
            k: v
            for k, v in fingerprints.items()
            if not k.startswith("parent/") and k not in {"spinor_ranks.json", "lapw1.def", "lapwso.def", "dmft2.def", "dmft2dn.def"}
        }
        return {
            "backend": "analytic",
            "field_backend": solver["field_backend"],
            "reference_id": ref,
            "workspace": str(work),
            "report": str(path),
            "report_sha256": sha256(path),
            "parent_fingerprints": parent,
            "converged": True,
            "stress_ready": req["mode"] not in {"FOR", "FORT", "PRES"},
            "pressure_ready": req["mode"] == "PRES",
            "force_ready": force_ready,
            "force_report": None if force_path is None else str(force_path),
            "force_report_sha256": None if force_path is None else sha256(force_path),
            "stress_applied": False,
            **({"stress_approximation": "fixed-input"} if fixed_input else {}),
            "scope": ("fixed-input analytic stress; pending SCF assembly" if fixed_input
                      else "hydrostatic SOC pressure in the response report" if req["mode"] == "PRES"
                      else "requested symmetry-preserving frozen-Sigma response; pending SCF assembly"),
        }
    cfg = solver | {
        "case": case,
        "reference": str(snapshot),
        "workspace": str(work / "screening"),
        "lapw1_definition": str(snapshot / "lapw1.def"),
        "dmft2_definition": str(snapshot / "dmft2.def"),
    }
    atomic_json(work / "config.json", cfg)
    command = [
        sys.executable,
        str(Path(__file__).with_name("wien_frozen_sigma_response.py")),
        str(work / "config.json"),
    ]
    print("RESPONSE ..... running:", shlex.join(command), file=output, flush=True)
    with (work / "response.log").open("w") as log:
        result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
    report_path = work / "screening/report.json"
    report = json.loads(report_path.read_text()) if report_path.exists() else {}
    if result.returncode or report.get("converged") is not True:
        raise RuntimeError(
            f'response failed or did not converge; see {work / "response.log"}'
        )
    outputs = {"density": work / "screening/response.density"}
    for side in ["plus", "minus"]:
        for suffix in ["struct", "vsp", "vns"]:
            outputs[side + "_" + suffix] = (
                work / f"screening/potential_{side}" / (case + "." + suffix)
            )
    for p in outputs.values():
        if not p.is_file() or not p.stat().st_size:
            raise RuntimeError(f"missing response output: {p}")
    return {
        "reference_id": ref,
        "workspace": str(work),
        "report": str(report_path),
        "outputs": {k: str(v) for k, v in outputs.items()},
        "output_sha256": {k: sha256(v) for k, v in outputs.items()},
        "converged": True,
        "stress_applied": False,
        "force_applied": False,
        "scope": "screened_density_and_potential; no stress tensor modification",
    }


def execute(
    case,
    root,
    mpi="",
    definition="dmft2.def",
    *,
    phase="standalone",
    final_force=False,
    config_path=None,
    disabled=False,
    w2k_steps=(),
    output=None,
):
    """Run the native measurement and any enabled force or stress terms.

    The final run_dmft measurement calls phase='final' exactly once, after
    termination is known. This avoids evaluating response on every inner
    charge or impurity iteration, including when finish changes on the fly.
    """
    if phase not in {"standalone", "defer", "final"}:
        raise ValueError("invalid response phase")
    output = output or sys.stdout
    scheduled = final_force if phase == "final" else False
    req = request(case, definition, config_path, disabled, final_force=scheduled)
    req["w2k_steps"] = w2k_steps
    is_charge = charge_mode(req["files"][2]) == "c"
    # FOR includes the explicit SOC operator on its actual charge pass.
    # The screened charge adjoint remains final-only. A private TOT -> FOR
    # measurement for phonons follows exactly the same operator selection.
    solver_control = req["config"].get("solver", {})
    option = solver_control.get("soc_operator_force")
    if "soc_operator_force" in solver_control and type(option) is not bool:
        raise ValueError("solver.soc_operator_force must be true or false")
    native_force = req["mode"] == "FOR"
    direct_soc = False
    if (is_charge and native_force and option is not False and not disabled
            and req["config"].get("enabled", True)
            and Path(req["files"].get(9, "")).name.removesuffix("_x") == case + ".vectorso"
            and solver_control.get("backend", "analytic") == "analytic"):
        reason = soc_operator_scope(case, req["files"])
        if reason is None:
            direct_soc = True
        elif option is True:
            raise ValueError("explicit SOC FOR requested: " + reason)
        else:
            print("FOR ..... native SOC force only: " + reason, file=output, flush=True)
    if direct_soc:
        req = dict(req, mode="FOR", enabled=True)
    enabled = req["enabled"] and is_charge
    due = enabled and (direct_soc or phase != "defer")
    run_id = time.strftime("%Y%m%dT%H%M%S") + "-" + uuid.uuid4().hex[:12]
    status_path = Path(case + ".stress_response.status.json")
    status = {
        "schema": 1,
        "run_id": run_id,
        "phase": phase,
        "requested_mode": req["mode"],
        "config": req["config_path"],
        "keep_temporary_files": req["config"].get("keep_temporary_files", False),
        "stress_applied": False,
        "status": "running_dmft2",
    }
    # Even disabled/deferred calls invalidate a previous published result.
    tracking = req["enabled"] or status_path.exists() or req["mode"] in ALIASES
    lock = None
    locked = False
    capture = None
    from stress_response_summary import begin, finish, progress, summary_path
    journal = summary_path(case)
    try:
        if tracking:
            lock = open("." + case + ".dmft2-response.lock", "a+")
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            locked = True
            if req["mode"] in FIXED_INPUT_STRESS and solver_control.get("backend", "analytic") == "analytic":
                status["stress_approximation"] = "fixed-input"
            begin(case, status)
        if due:
            settings = preflight(case, req, root, mpi)
            if direct_soc and not settings["all_forces_fixed"]:
                capture = tempfile.TemporaryDirectory(dir=Path.cwd(), prefix=".dmft2-soc-force-")
        if tracking:
            atomic_json(status_path, status)
            progress(journal, "Running ordinary dmft2" +
                     ("; response follows this step" if due else "; response not due on this step"))
        magnetic = due and Path(case+".indmfldn").is_file() and Path(case+".indmfldn").stat().st_size > 0
        if magnetic:
            from lapw_response_policy import detect_policy
            from dmft2_spin import run_channels, run_fermif, average_charge
            policy = detect_policy(".",case,control=req["files"][2],
                                   override=req["config"].get("solver",{}).get("physical_policy"))
            run_channels([definition,"dmft2dn.def"],policy,
                lambda label,df: run_core(root,mpi,df,output),
                lambda bands: run_fermif(Path(root)/"fermif",bands,output),
                final_force=scheduled, joint_search=req["mode"] in SCREENED_FORCES)
            average_charge(case,root,output)
            status["physical_policy"] = policy.record()
        else:
            # The native reader needs the base mode. The response below uses
            # the full requested mode, while the live IN2 stays intact.
            with execution_definition(definition, final_force=scheduled if is_charge else False) as native:
                if capture is None:
                    run_core(root, mpi, native, output)
                else:
                    run_core(root, mpi, native, output, extra_env={
                        "EDMFT_RESPONSE_EXPORT": str(Path(capture.name)/"response"),
                        "EDMFT_SOC_OPERATOR_READOUT": "1"})
        if due:
            status["status"] = "running_response"
            atomic_json(status_path, status)
            capture_args = {"captured_soc": capture.name} if capture is not None else {}
            status.update(compute_response(case, req, root, mpi, run_id, output, **capture_args))
            status["status"] = "complete"
        else:
            status["status"] = (
                "deferred_until_final"
                if enabled
                else "disabled" if is_charge else "skipped_noncharge"
            )
        if tracking:
            atomic_json(status_path, status)
            finish(case, status)
        return status
    except BaseException as exc:
        # Failure must stop the caller before lcore/mixer; do not leave an old
        # successful sidecar looking like a correction to this failed step.
        if tracking and locked:
            status.update(status="failed", error=str(exc))
            atomic_json(status_path, status)
            finish(case, status)
        raise
    finally:
        if capture is not None:
            capture.cleanup()
        if lock is not None:
            lock.close()
