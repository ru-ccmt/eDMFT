"""Prepare a portable potential/core archive from one native central export.

The isolated LAPW0/LCORE response workers write xc_geometry_*.bin,
xc_native.bin and core_native.bin. These stream formats are native-endian
4-byte integers/8-byte reals, and must come from the same central calculation.
No material names, temporary paths, or external Python scripts are required.
"""

from pathlib import Path
import re
from dftPot.lapw_xc_response import PBE_PARAMETERS
from lapw_lattice import NativeLattice, native_structure
import numpy as np
from wstruct import Struct
from wien_response_density import Density
from lapw_field_io import read_finite_array
from dftCore.lapw_core_io import read_core_states
from lapw_charge_response import native_mixer_inversion
from lapw_potential_core_state import save_potential_core_state


def _pseudocharge_ncon(lines):
    """Read the pseudocharge parameter using the record selected by LAPW0 inputpars."""
    if len(lines) < 2:
        raise ValueError("case.in0 is missing the second (R2V/NR2V) record")
    # LAPW0 reads an 80-column record. It scans for IFFT until a comment
    # or the numeric unit (LUSE2) ends its option scan. Without IFFT this
    # second record is also the one on which LAPW0 looks for NCON.
    record = lines[1][:80]
    option = re.search(r" IFFT|[(!#]|[ -][0-9]", record)
    if option and option.start() < 75 and option.group() == " IFFT":
        if len(lines) < 3:
            raise ValueError("case.in0 specifies IFFT but has no FFT parameter record")
        record = lines[2][:80]

    # NCON starts at 9. inputpars reads the integer after the keyword
    # and clamps explicit values to [3, 19]. A '#' ends the NCON scan.
    record = record.partition("#")[0]
    i = record.find("NCON")
    if 0 <= i < 75:
        value = re.match(r"\s*([+-]?\d+)(?=[\s,/]|$)", record[i + 4:i + 14])
        if value:
            return min(19, max(3, int(value[1])))
    return 9


def prepare_native_potential_core(directory, case, output, *, prepare=True):
    """Validate complete native records before writing the numeric/JSON archive."""
    folder = Path(directory)
    s = Struct()
    s.ReadStruct(str(folder / (case + ".struct")))
    s = native_structure(s)
    density = Density(folder / (case + ".clmsum"), folder / (case + ".struct"))
    in0 = (folder / (case + ".in0")).read_text().splitlines()
    token = in0[0].split()[1].upper()
    functional = {"XC_LDA": "LDA", "XC_PBE": "PBE", "XC_PBESOL": "PBESOL"}.get(token)
    if functional is None:
        raise NotImplementedError("explicit XC_LDA, XC_PBE or XC_PBESOL required")
    ncon = _pseudocharge_ncon(in0)
    with (folder / "xc_native.bin").open("rb") as f:
        nat, nstar, *shape = read_finite_array(f, "i4", 5)
        volume = read_finite_array(f, "f8", 1)[0]
        if nat != s.nat or min(shape) < 1 or nstar < 1:
            raise ValueError("native XC header differs")
        if not np.isclose(volume, NativeLattice.from_structure(s).volume, rtol=1e-10):
            raise ValueError("native XC volume differs")
        reps = read_finite_array(f, "i4", 3 * nstar).reshape(nstar, 3)
        if not np.array_equal(reps, list(density.pw)):
            raise ValueError("native Fourier labels differ")
        for a in range(s.nat):
            nr, nl = read_finite_array(f, "i4", 2)
            lm = read_finite_array(f, "i4", 2 * nl).reshape(nl, 2)
            if nr != s.jrj[a] or not np.array_equal(
                lm, [k[1:] for k in density.rad if k[0] == a]
            ):
                raise ValueError("native XC radial layout differs")
            read_finite_array(f, "f8", nr * nl)
        read_finite_array(f, "c16", int(np.prod(shape)))
        if f.read():
            raise ValueError("trailing native XC records")
    angular = []
    for a in range(s.nat):
        with (folder / f"xc_geometry_{a+1:04d}.bin").open("rb") as f:
            nr, nl, ng = read_finite_array(f, "i4", 3)
            if nr != s.jrj[a] or nl < 1 or ng < 1:
                raise ValueError("invalid angular export header")
            lm = read_finite_array(f, "i4", 2 * nl).reshape(nl, 2)
            r = read_finite_array(f, "f8", nr)
            if not np.array_equal(lm, [k[1:] for k in density.rad if k[0] == a]):
                raise ValueError("angular harmonic order differs")
            if not np.allclose(
                r, np.geomspace(s.r0[a], s.rmt[a], s.jrj[a]), rtol=1e-11, atol=1e-14
            ):
                raise ValueError("angular radial grid differs")
            entry = dict(
                angular=read_finite_array(f, "f8", nl * ng).reshape(ng, nl),
                weights=read_finite_array(f, "f8", ng),
            )
            if functional in PBE_PARAMETERS:
                entry.update(
                    sine=read_finite_array(f, "f8", ng),
                    cosine=read_finite_array(f, "f8", ng),
                    angular_derivatives=read_finite_array(f, "f8", 5 * ng * nl).reshape(5, ng, nl),
                )
            if f.read():
                raise ValueError("trailing angular export records")
            angular.append(entry)
    return save_geometry_core(folder,case,output,s,density,shape,functional,angular,ncon,prepare)


def save_geometry_core(folder, case, output, s, density, shape, functional, angular, ncon,
                       prepare, *, independent=False):
    """Attach the core matching data to either generated or exported XC geometry."""
    cores = read_core_states(folder, case, s, density, independent=independent)
    files = {
        name: folder / (case + "." + name)
        for name in ["struct", "clmsum", "in0", "vsp", "inc"]
    }
    save_potential_core_state(
        output,
        density=density,
        structure=s,
        fft_shape=np.array(shape),
        inversion=native_mixer_inversion(s),
        functional=functional,
        angular_data=angular,
        core_data=cores,
        source_files=files,
        prepare=prepare,
        ncon=ncon,
    )
