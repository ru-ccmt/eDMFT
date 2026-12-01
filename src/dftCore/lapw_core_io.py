"""Core occupations, spherical potentials and radial matching records for LCORE."""

import math
import re

import numpy as np

from dftCore.dft_core_states import atomic_core_states
from lapw_field_io import read_finite_array
from wien_response_density import FLOAT


def _read_core_export(path, s, orbitals, vsp):
    """Recover the matching branch from the optional WIEN2k reference worker."""
    cores = []
    with path.open("rb") as f:
        for a, (shift, occ) in enumerate(orbitals):
            states = []
            for n, k, occupation in occ:
                nn, l, kk, npnt, end, match, nuc = read_finite_array(f, "i4", 7)
                energy, z, c, gamma = read_finite_array(f, "f8", 4)
                if (
                    nn != n
                    or kk != k
                    or nuc != 0
                    or z != s.Znuc[a]
                    or (c < 1e10) != (s.mode.strip() == "RELA")
                ):
                    raise ValueError("core state/INC policy mismatch")
                if not (1 < match <= end <= npnt) or npnt < s.jrj[a]:
                    raise ValueError("invalid core match grid")
                read_finite_array(f, "f8", 4 * npnt)
                states.append(
                    dict(
                        energy_Ha=float(energy),
                        kappa=int(kk),
                        occupation=occupation,
                        match=int(match - 1),
                        end=int(end - 1),
                    )
                )
            cores.append(dict(vsp=vsp[a], shift_Ry=shift, states=states))
        if f.read():
            raise ValueError("trailing core records: remove stale append-only export")
    return cores


def read_core_states(folder, case, s, density, *, independent=False):
    """Build per-site core records from the spherical potential or the native export."""
    lines = (folder / (case + ".inc")).read_text().splitlines()
    i = 0
    orbitals = []
    for a in range(s.nat):
        words = lines[i].replace(",", " ").split()
        count = int(words[0])
        shift = float(words[1].replace("D", "E").replace("d","e")) if len(words)>1 else 0.0
        i += 1
        occ = []
        for j in range(count):
            words = lines[i].replace(",", " ").split()
            i += 1
            occ.append((int(words[0]), int(words[1]), float(words[2])))
        orbitals.append((shift, occ))
    text = (folder / (case + ".vsp")).read_text()
    vsp = []
    for atom in re.finditer(r"ATOMNUMBER\s*=\s*(\d+)", text):
        a = int(atom[1]) - 1
        end = text.find("ATOMNUMBER", atom.end())
        end = len(text) if end < 0 else end
        channel = re.search(r"VLM\(R\) FOR L\s*0\s+M=\s*0", text[atom.end() : end])
        if channel is None or a != len(vsp):
            raise ValueError("missing spherical potential atom")
        values = [
            float(x.group().replace("D", "E"))
            for x in FLOAT.finditer(text[atom.end() + channel.end() : end])
        ][: s.jrj[a]]
        if len(values) != s.jrj[a]:
            raise ValueError("incomplete spherical potential")
        vsp.append(np.array(values))
    if len(vsp) != s.nat:
        raise ValueError("missing spherical potentials")
    if independent:
        cores = []
        for a, (shift, occ) in enumerate(orbitals):
            radius = np.exp(density.grids[a])
            states = atomic_core_states(radius, vsp[a], shift, occ, s.Znuc[a],
                                        s.mode.strip() == "RELA")
            cores.append(dict(vsp=vsp[a], shift_Ry=shift, states=states))
    else:
        cores = _read_core_export(folder / "core_native.bin", s, orbitals, vsp)
    return cores


def read_core_energy(folder, case, structure):
    """Read the occupation- and multiplicity-weighted core energy (Ry) from SCFC."""
    # SCFC prints every (n,kappa) in INC order, once per inequivalent site.
    # INC gives its actual occupation, including the 2j+1 degeneracy.
    lines = iter((folder / (case + ".inc")).read_text().splitlines())
    records = {}
    for line in (folder / (case + ".scfc")).read_text().splitlines():
        match = re.fullmatch(
            r":(\d+[A-Z]+)\s*(\d{3}):\s*\S+\s+([-+\d.Ee]+)\s+Ry\s*", line
        )
        if match:
            records.setdefault(int(match[2]), []).append((match[1], float(match[3])))
    terms = []
    for site, mult in enumerate(structure.mult, 1):
        count = int(next(lines).split()[0])
        states = records.get(site, [])
        if len(states) != count:
            raise ValueError(f"SCFC and INC core-state counts differ at atom {site}")
        for label, energy in states:
            n, kappa, occ = re.split(r"[ ,]+", next(lines).strip())[:3]
            n, kappa = int(n), int(kappa)
            ell = kappa if kappa > 0 else -kappa - 1
            letter = "SPDFGHI"[ell]
            if label != str(n) + letter * (2 if kappa > 0 else 1):
                raise ValueError(f"SCFC and INC order differs at atom {site}, {label}")
            terms.append(mult * float(occ) * energy)
    return math.fsum(terms)
