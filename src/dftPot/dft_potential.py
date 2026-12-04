#!/usr/bin/env python3
"""Form the scalar LAPW Coulomb and XC potential from a case density or a potential/core archive.

The archive supplies geometry and the LAPW angular quadrature. --charge can
replace its density with a fresh CLMSUM at the same geometry. Output contains
r times the spherical potential, nonspherical harmonics and masked Fourier
coefficients in internal (pre-VNS conjugation) order, all in Ry.
"""

import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from dftPot.dftpot_parallel import all_rows, slab, interstitial_points
from dftPot.lapw_hartree_periodic import PeriodicHartreeResponse
from lapw_lattice import NativeLattice
from lapw_potential_core_state import _potential_inputs
from dftPot.lapw_xc_response import MuffinTinXCGrid, InterstitialXCGrid, PBE_PARAMETERS
from response_parallel import ResponseParallel
from wien_response_density import Density


class Potential:
    """Keep geometry and radial operators reusable at fixed nuclear positions."""

    def __init__(self, inputs, parallel):
        self.parallel = parallel
        self.metadata, self.density, self.structure, angular = inputs
        m = self.metadata
        s = self.structure
        self.lattice = NativeLattice.from_structure(s)
        self.hartree = None

        def prepare_hartree():
            self.hartree = PeriodicHartreeResponse(
                self.density,
                s,
                m["fft_shape"],
                ncon=m["ncon"],
                inversion=m["inversion"],
            )

        parallel.root_call(prepare_hartree)
        self.directions = [a.get("directions") for a in angular]
        self.atoms = []
        for a in range(s.nat):
            keys = [k for k in self.density.rad if k[0] == a]
            lm = [(l, mm) for _, l, mm in keys]
            grid = MuffinTinXCGrid(
                np.exp(self.density.grids[a]),
                [l for l, mm in lm],
                np.column_stack([self.density.rad[k] for k in keys]),
                functional=m["functional"],
                harmonics=lm,
                cubic=s.iatnr[a] > 0,
                **{k: v for k, v in angular[a].items() if k != "directions"},
            )
            self.atoms.append((keys, grid))

    @classmethod
    def from_archive(cls, path, parallel):
        with np.load(path, allow_pickle=False) as archive:
            m = json.loads(str(archive["metadata"]))
            arrays = {k: archive[k] for k in archive.files if k != "metadata"}
        d, s = _potential_inputs(m, arrays)
        keys = ["angular", "weights"]
        if m["functional"] in PBE_PARAMETERS:
            keys += ["sine", "cosine", "angular_derivatives"]
        angular = [{k: arrays[f"{k}_{a}"] for k in keys} for a in range(s.nat)]
        return cls((m, d, s, angular), parallel)

    def read_charge(self, path, struct):
        from lapw_lattice import native_structure
        from wstruct import Struct

        supplied = Struct()
        supplied.ReadStruct(str(struct))
        supplied = native_structure(supplied)
        s = self.structure
        for key in (
            "lattyp",
            "mult",
            "jrj",
            "iatnr",
            "rotloc",
            "timat",
            "tau",
            "r0",
            "rmt",
            "a",
            "b",
            "c",
            "alpha",
            "beta",
            "gamma",
            "pos",
            "Znuc",
        ):
            if not np.array_equal(getattr(supplied, key), getattr(s, key)):
                raise ValueError(f"charge and potential geometry differ in {key}")
        d = Density(path, struct)
        if list(d.rad) != list(self.density.rad) or list(d.pw) != list(self.density.pw):
            raise ValueError(
                "charge harmonic or Fourier layout differs from the geometry"
            )
        return d

    def coulomb(self, d, *, save_stars=False):
        """Electron and nuclear multipoles share the same periodic Poisson solve."""
        h, s = self.hartree, self.structure
        radial, stars = h._split(d.vector())
        moments = np.array([w @ c for w, c in zip(h.moments, radial)])
        nuclei = np.array(
            [
                s.Znuc[a] / np.sqrt(4 * np.pi) if (l, m) == (0, 0) else 0
                for a, l, m in h.keys
            ]
        )
        p = h.diagonal * stars + h.A @ (h.S @ (nuclei - moments) + h.D @ stars)
        if save_stars:
            self.coulomb_stars = p
        boundary = (h.B @ p).real
        mt = []
        for (a, l, m), op, c, b in zip(h.keys, h.radial, radial, boundary):
            value = op.action(c, b)
            if (l, m) == (0, 0):
                value -= 2 * s.Znuc[a] * (1 - h.integrations[a].r / s.rmt[a])
            mt.append(value)
        return np.concatenate(mt + [h.reanalysis.action(p).view(float)])

    def evaluate(self, d, *, energy=False, stress=False):
        par = self.parallel
        t = perf_counter()
        if stress and (not energy or any(v is None for v in self.directions)):
            raise ValueError("density stress requires case geometry, angular directions and SCF energy")
        coulomb = par.root_call(lambda: self.coulomb(d, save_stars=stress))
        if stress:
            from dftPot.dftpot_stress import (sphere_virial, crystal_sphere_sum,
                                              interstitial_coulomb)
            sphere_terms = np.zeros((self.structure.nat, 3, 3))
            coulomb_field = d.from_vector(coulomb)
        t1 = perf_counter()
        quantity = "both" if energy else "potential"
        mt = {}
        mt_energy = {}
        for a, (keys, grid) in enumerate(self.atoms):
            rows = slab(grid.nr, par.rank, par.size)
            rho = np.column_stack([d.rad[k] for k in keys])
            fields = grid.fields(rho, rows)
            if stress:
                v = np.column_stack([coulomb_field.rad[k] for k in keys])
                sphere_terms[a] = sphere_virial(grid, self.directions[a], fields, v,
                                                self.structure.Znuc[a], rows)
            points = grid._point(fields, rows, quantity)
            del fields
            values = points[..., 0] if energy else points
            coeff = all_rows(par, grid.coefficients(values, rows), grid.nr)
            mt.update(zip(keys, coeff.T))
            if energy:
                coeff = all_rows(par, grid.coefficients(points[..., 1], rows), grid.nr)
                mt_energy.update(zip(keys, coeff.T))
        if stress:
            sphere_terms = par.sum(sphere_terms)
        t2 = perf_counter()
        # FFT and small multipole solve run once. The expensive nine-gradient
        # stencil and XC evaluation are distributed over three-dimensional tiles.
        # Only the owned tile and its periodic halo leave the FFT rank.
        m = self.metadata
        ir = None

        def prepare_fft():
            nonlocal ir
            ir = InterstitialXCGrid(
                self.hartree.reanalysis,
                np.array(list(d.pw.values())),
                self.lattice.cell,
                functional=m["functional"],
                lattice_type=self.structure.lattyp,
                rho_min=m["rho_min"],
            )
            return getattr(ir, "fit", None), ir.offsets

        fit, offsets = par.root_call(prepare_fft)
        need_metric = stress and m["functional"] in PBE_PARAMETERS
        result = interstitial_points(
            par,
            ir.density if par.root else None,
            m["fft_shape"],
            offsets,
            fit,
            m["functional"],
            "both_metric" if need_metric else quantity,
            mask=ir.reanalysis.mask_real if need_metric and par.root else None,
        )
        points, xc_metric = result if need_metric else (result, None)
        ir_coeff = par.root_call(
            lambda: ir.reanalysis.action(
                ir.select(ir.average(points[..., 0] if energy else points))
            )
        )
        xc = np.concatenate([mt[k] for k in d.rad] + [ir_coeff.view(float)])
        if energy:
            # The vacuum potential is averaged, while the energy per electron
            # is integrated pointwise on the same mask.
            ir_energy = par.root_call(
                lambda: ir.reanalysis.action(ir.select(points[..., 1]))
            )
            exc = np.concatenate(
                [mt_energy[k] for k in d.rad] + [ir_energy.view(float)]
            )

            def density_energy():
                from dftPot.lapw_density_functional import regular_coulomb_terms
                from lapw_functional_cancellation import SpatialPotentialPairing

                pair = SpatialPotentialPairing(self.hartree, self.structure.mult)
                reg, boundary, constant = regular_coulomb_terms(
                    self.hartree, self.structure, coulomb
                )
                n = pair.density_vector(d)
                if stress:
                    tensor = crystal_sphere_sum(self.structure, sphere_terms)
                    tensor += interstitial_coulomb(self.hartree, self.coulomb_stars,
                                                    np.array(list(d.pw.values())))
                    tensor += np.eye(3) * pair.value(n, exc - xc)
                    tensor /= self.lattice.volume
                    if xc_metric is not None:
                        tensor -= xc_metric
                    if not np.isfinite(tensor).all():
                        raise ValueError("nonfinite density stress")
                    self.stress = (tensor + tensor.T) / 2
                return pair.value(n, exc - xc - reg / 2) + boundary @ reg + constant

            self.energy_ry = float(par.root_call(density_energy))
        end = perf_counter()
        return (
            coulomb,
            xc,
            dict(
                coulomb=t1 - t,
                muffin_tin_xc=t2 - t1,
                interstitial_xc=end - t2,
                total=end - t,
            ),
        )


def write_wien_fields(folder, case, field):
    """File VNS stores the conjugate of the internal masked Fourier coefficient."""
    from lapw_field_io import write_field

    folder.mkdir(exist_ok=True, parents=True)
    for suffix in ("vsp", "vns"):
        write_field(folder / (case + "." + suffix), field, suffix)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "--potential-core", type=Path, help="use archived native quadrature"
    )
    source.add_argument(
        "--case", help="compute from ordinary case.struct, clmsum and in0"
    )
    parser.add_argument("--directory", type=Path, default=Path("."))
    parser.add_argument(
        "--fft",
        type=int,
        nargs=3,
        help="override the global grid generated from the charge stars and case.in0",
    )
    parser.add_argument(
        "--wien-output", type=Path, help="write case.vsp and case.vns to this directory"
    )
    parser.add_argument("--output", type=Path, help="save Coulomb, XC and total arrays")
    parser.add_argument(
        "--charge", type=Path, help="new CLMSUM for the archive geometry"
    )
    parser.add_argument("--struct", type=Path, help="structure belonging to --charge")
    parser.add_argument("--mpi", action="store_true")
    parser.add_argument(
        "--scf", type=Path, help="write SCF0 energy and the density stress when case.in0 requests STR"
    )
    parser.add_argument("--forces", action="store_true", help="include the electrostatic force at each nucleus in SCF0")
    args = parser.parse_args()
    if args.forces and not args.scf:
        parser.error("--forces requires --scf")
    if not (args.output or args.wien_output or args.scf):
        parser.error("specify --output or --wien-output")
    if bool(args.charge) != bool(args.struct):
        parser.error("--charge and --struct must be supplied together")
    par = ResponseParallel.world() if args.mpi else ResponseParallel()
    stress = False
    if args.case:
        from dftPot.dftpot_geometry import case_geometry

        if args.scf:
            header = (args.directory / (args.case + ".in0")).read_text().splitlines()[0]
            stress = header.split()[0].upper() == "STR"
        pot = Potential(case_geometry(args.directory, args.case, args.fft, stress=stress), par)
    else:
        if args.fft or args.wien_output:
            parser.error("--fft and --wien-output require --case")
        pot = Potential.from_archive(args.potential_core, par)
    d = pot.read_charge(args.charge, args.struct) if args.charge else pot.density
    coulomb, xc, times = pot.evaluate(d, energy=bool(args.scf), stress=stress)
    if par.root:
        if not np.all(np.isfinite(coulomb + xc)):
            raise ValueError("nonfinite total Kohn-Sham potential")
        if args.scf:
            import re

            if not np.isfinite(pot.energy_ry):
                raise ValueError("nonfinite DFT density functional")
            last = 0
            if args.scf.is_file():
                match = re.search(r"^:ITE(\d{3}):", args.scf.read_text(), re.M)
                if match:
                    last = int(match[1])
            iteration = last % 999 + 1
            rows = ""
            # Native LAPW0 also reports the dipole field for a TOT header.
            # A scheduled DMFT force measurement can use a private IN2.
            if args.forces or any(abs(l) == 1 for _, l, _ in d.rad):
                from lapw_force_io import force_rows

                # Near a nucleus V_coul contains its electric field in the
                # regular l=1 part: V_1m(r) ~ r*sqrt(4*pi/3)*grad(V)_j.
                # WIEN real dipoles (1,1), (-1,1), (1,0) point along x,y,z.
                field = d.from_vector(coulomb)
                force = np.zeros((pot.structure.nat, 3))
                for a in range(pot.structure.nat):
                    scale = pot.structure.Znuc[a] * np.sqrt(3/(4*np.pi)) / pot.structure.r0[a]
                    for j, (l, m) in enumerate([(1, 1), (-1, 1), (1, 0)]):
                        if (a, l, m) in field.rad:
                            force[a, j] = scale * field.rad[a, l, m][0]
                rows = force_rows("FHF", force)
            if stress:
                rows += ":STRESS (Ry/Bohr^3)\n"
                for i, row in enumerate(pot.stress, 1):
                    rows += f":STR_DENS{i:03d}:  " + "".join(f"{v:20.12f}" for v in row) + "\n"
            args.scf.write_text(
                f":ITE{iteration:03d}:{iteration:3d}. ITERATION\n"
                f":DFTPOT: FFT {' '.join(map(str, pot.metadata['fft_shape']))}\n"
                f":IFFT  : FFT-parameters: {' '.join(map(str, pot.metadata['fft_shape']))}\n"
                f":NATO : {pot.structure.nat:4d} INDEPENDENT ATOMS\n"
                f":VOL  : UNIT CELL VOLUME = {pot.lattice.volume:16.8f}\n"
                f":DEN  : DENSITY INTEGRAL  =   {pot.energy_ry:20.10f}   (Ry)\n" + rows
            )
        if args.output:
            with args.output.open("wb") as stream:
                np.savez(
                    stream,
                    total=coulomb + xc,
                    coulomb=coulomb,
                    xc=xc,
                    density_keys=np.array(list(d.rad)),
                    pw_representatives=np.array(list(d.pw)),
                    jrj=pot.structure.jrj,
                )
        if args.wien_output:
            write_wien_fields(args.wien_output, args.case, d.from_vector(coulomb + xc))
        print(json.dumps(dict(ranks=par.size, seconds=times)))


if __name__ == "__main__":
    main()
