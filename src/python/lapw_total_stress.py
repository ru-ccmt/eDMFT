"""Complete native frozen-Sigma stress in the full crystal-invariant tensor space.

All functional terms are combined before contraction. One screened adjoint
serves every independent strain. This module consumes prepared central data;
it neither changes the calculation nor appends a partial correction to mixer.

The six Cartesian symmetric components are reduced only by the native charge
symmetry. Triclinic cells retain all six; monoclinic cells retain their allowed
shear. Non-invariant perturbations would need expanded density/star layouts,
but their first derivatives vanish for a scalar with the imposed symmetry.
The report explicitly identifies projection onto that imposed symmetry when
the supplied self-energy is not invariant. RMT and local frames remain fixed.
SOC and spin-dependent KS potentials are outside this implementation.
"""
from __future__ import annotations


from dataclasses import dataclass
import time
import warnings
import numpy as np
from scipy.linalg import null_space
from lapw_array_utils import checked
from dftPot.lapw_strain_field import diagonal_strain_potential
from dftRho.lapw_strain_charge import (
    hydrostatic_charge_source,
    PreparedChargeSourceContraction,
    native_spatial_geometry_source,
)
from lapw_geometry_response import native_band_geometry_source
from lapw_klein_functional import PreparedKleinFunctional
from lapw_energy_response import SearchedEnergyResponse, DFTReferenceEnergyResponse
from stress_response_adjoint import RY_BOHR3_TO_GPA


def invariant_strains(structure):
    """Deterministic complete basis of crystal-invariant symmetric strains.

    Project all six Cartesian directions with the point-group Reynolds map.
    Keep hydrostatic strain first, then independent diagonal and shear images.
    Never infer missing stress components from a hydrostatic measurement.
    Fixed-point sources remain in the native symmetry-adapted coordinates:
    every returned e obeys R e R^T=e. For P1/-1 this is all six components.
    """
    s = structure
    from lapw_lattice import NativeLattice
    rotations = list(NativeLattice.from_structure(s).cartesian_rotations(s.timat))
    if not rotations or any(
        not np.allclose(r.T @ r, np.eye(3), atol=1e-10, rtol=0) for r in rotations
    ):
        raise ValueError("invalid Cartesian point symmetry")
    basis = [np.diag(np.eye(3)[i]) for i in range(3)]
    for i, j in [(1, 2), (0, 2), (0, 1)]:
        e = np.zeros((3, 3))
        e[i, j] = e[j, i] = 1 / np.sqrt(2)
        basis.append(e)
    constraints = np.vstack(
        [np.column_stack([(r @ e @ r.T - e).ravel() for e in basis]) for r in rotations]
    )
    # Identity/inversion in an oblique cell acquires roundoff from A R A^-1.
    # Remove that absolute noise before a relative-rank SVD.
    constraints[abs(constraints) < 1e-12] = 0
    invariant = null_space(constraints, rcond=1e-10)
    if invariant.shape[1] == 0:
        raise ValueError("point symmetry has no invariant hydrostatic direction")
    directions = [np.eye(3)]
    for i in [2, 1, 0, 3, 4, 5]:
        e = basis[i]
        candidate = sum(r @ e @ r.T for r in rotations) / len(rotations)
        columns = np.column_stack([v.ravel() for v in directions])
        residual = (
            candidate.ravel()
            - columns @ np.linalg.lstsq(columns, candidate.ravel(), rcond=None)[0]
        )
        if np.linalg.norm(residual) > 1e-9:
            directions.append(candidate)
    if len(directions) != invariant.shape[1]:
        raise ValueError("incomplete invariant symmetric strain basis")
    return np.array(directions)


def diagonal_invariant_strains(structure):
    """Compatibility check for callers explicitly requesting a diagonal tensor."""
    directions = invariant_strains(structure)
    if any(np.linalg.norm(e - np.diag(np.diag(e))) > 1e-9 for e in directions):
        raise NotImplementedError("symmetry allows shear; use invariant_strains")
    return directions


def stress_from_contractions(strains, derivatives, volume):
    """Reconstruct sigma from D_nu=Omega Tr(sigma e_nu), in Ry/Bohr^3.

    This is called only with a complete invariant basis from the function
    above. A hydrostatic derivative alone determines a tensor only in cubic
    symmetry. Pressure in the thermodynamic compression convention is -tr/3.
    """
    e = np.asarray(strains)
    d = checked(derivatives, (len(e),), "functional derivatives", real=True)
    if not np.isfinite(volume) or volume <= 0:
        raise ValueError("positive finite volume required")
    gram = np.einsum("aij,bij->ab", e, e)
    if np.linalg.matrix_rank(gram) != len(e):
        raise ValueError("dependent strain directions")
    return np.einsum("a,aij->ij", np.linalg.solve(gram, d / volume), e)


@dataclass
class PreparedStrainSource:
    strain: np.ndarray
    source: np.ndarray
    geometry: np.ndarray
    potential: np.ndarray
    report: dict
    induced: float | None = None


class PreparedTotalStress:
    """One complete functional, radial-search completion and screened adjoint.

    The material density transport is an explicit coordinate choice:
    tau_nu=(tr(e_nu)/3) tau_hydro. It need not affinely deform the physical
    density for anisotropic strain: the solved q supplies the remaining
    response. The identical convention enters charge sources and the scalar,
    so the final derivative is coordinate independent at the fixed point.

    Central states must be freshly exported using the same IN1/search policy
    as the finite-difference reference. The fixed-point residual is distinct
    from native reconstruction checks: it measures the remaining charge-map
    error in unweighted native density coordinates, not electrons or WIEN DIS.
    A finite residual above the reporting threshold warns and remains recorded;
    it does not prevent computing a useful stress during charge convergence.
    """

    def __init__(
        self,
        state,
        directory,
        case,
        *,
        complex_vectors,
        library,
        fixed_point_tolerance=1e-3,
        progress=None,
        diagnostic=False,
        fixed_input_only=False,
        warning=None,
    ):
        branches = getattr(state.valence, "branches", [state.valence])
        omitted = any(getattr(v.model, "diagnostic_only", False) for v in branches)
        if omitted and not diagnostic:
            raise NotImplementedError("window-omission diagnostic cannot publish total stress")
        self.diagnostic_only = bool(diagnostic or omitted)
        self.window_gap_treatment = [
            dict(spin_channel=getattr(v, "spin_channel", ""), **v.model.window_gap_report())
            for v in branches if hasattr(v.model, "window_gap_report")
        ]
        residual = float(state.metadata["central_fixed_point_residual_norm"])
        if not np.isfinite(fixed_point_tolerance) or fixed_point_tolerance <= 0:
            raise ValueError("positive finite fixed-point warning threshold required")
        if not np.isfinite(residual) or residual < 0:
            raise ValueError("central charge-map residual must be finite and nonnegative")
        # This is an unweighted Euclidean norm of stored radial samples and
        # plane-wave density coefficients. Its scale depends on the mesh and
        # representation; it is neither WIEN's DIS nor a particle-number error.
        # Do not use it as a universal abort criterion. Keep both its value and
        # threshold in the report so an unconverged center cannot be mistaken
        # for an exact stationary point merely because the adjoint converged.
        message = None
        if residual > fixed_point_tolerance:
            message = (f"Central charge-map residual {residual:.8g} exceeds the warning "
                       f"threshold {fixed_point_tolerance:g} in native density coordinates "
                       "(not WIEN :DIS:). Continuing stress evaluation; "
                       "the central charge is not converged to this threshold.")
        self.charge_fixed_point = dict(
            residual_norm=residual, warning_threshold=float(fixed_point_tolerance),
            within_threshold=residual <= fixed_point_tolerance,
            metric="unweighted Euclidean norm of native density entries", warning=message,
        )
        if message and getattr(getattr(state, "parallel", None), "root", True):
            if warning is not None:
                warning(message)
            else:
                warnings.warn(message, RuntimeWarning, stacklevel=2)
        self.strains = invariant_strains(state.potential_core.structure)
        # Structural symmetry alone does not prove that a noisy frozen Sigma
        # respects it. Its Hermitian real/imaginary parts must each be invariant
        # under the actual orbital/cix map. Otherwise only the tensor projected
        # onto the imposed charge symmetry is determined by these sources.
        errors = []
        for branch in branches:
            meta = branch.model.meta
            for sigma in [meta.sigma_inf] + [
                meta.sigma[..., n] for n in range(len(meta.omega))
            ]:
                dagger = sigma.swapaxes(0, 1).conj()
                for part in [(sigma + dagger) / 2, (sigma - dagger) / (2j)]:
                    errors.append(
                        float(
                            np.linalg.norm(meta.sym(part) - part)
                            / max(np.linalg.norm(part), 1e-30)
                        )
                    )
        self.sigma_symmetry_error = max(errors, default=0.0)
        self.state, self.directory, self.case = state, directory, case
        self.functional = PreparedKleinFunctional(state, fixed_input_only=fixed_input_only)
        response_type = (DFTReferenceEnergyResponse
                         if getattr(state.valence.model, "electronic_model", "dmft") == "dft"
                         else SearchedEnergyResponse)
        response_options = {}
        if fixed_input_only:
            response_type = SearchedEnergyResponse
            response_options["fixed_input_only"] = True
        self.energy = response_type(
            state,
            self.functional,
            directory,
            case,
            complex_vectors=complex_vectors,
            library=library,
            progress=progress,
            **response_options,
        )

    def fixed_input_stress(self, progress):
        """Differentiate at fixed material density, local Sigma and literal IN1 EF.

        The potential, core and searched radial energies respond to the
        explicit strain. The same normalized-window covector contracts both
        the band geometry and the basis response to the potential in STRT.
        No induced-charge source or adjoint is needed for this partial.
        """
        state = self.state
        partial = np.empty(len(self.strains))
        searched = np.empty_like(partial)
        pieces = {}
        for i, strain in enumerate(self.strains):
            progress(f"Evaluating fixed-input strain derivative {i+1}/{len(self.strains)}")
            # Stream one full band/complement direction at a time, so a
            # six-component low-symmetry stress has the same working storage
            # as a hydrostatic stress.
            geometry, _ = native_band_geometry_source(state.valence, self.directory, self.case, strain)
            v, fields = diagonal_strain_potential(state.potential_core, strain)
            density = self.functional.density.explicit(strain, potential_parts=fields)[0]
            frozen, terms = self.functional.explicit(geometry[:, None], v[:, None], strain[None],
                                                     density_explicit=[density])
            searched[i] = self.energy.explicit_addition(v[:, None])[0]
            partial[i] = frozen[0] + searched[i]
            for term, values in terms.items():
                pieces.setdefault(term, []).append(values[0])
            del geometry, fields
        tensor = stress_from_contractions(self.strains, partial, state.potential_core.hartree.volume)
        gpa = tensor * RY_BOHR3_TO_GPA
        dft = getattr(state.valence.model, "electronic_model", "dmft") == "dft"
        functional = "Mermin DFT" if dft else "Frozen-Sigma Klein"
        return dict(
            observable=f"{functional} stress at fixed material input density and fixed IN1 reference EF",
            stress_approximation="fixed-input",
            charge_transport="MT radial and interstitial Fourier density transported by (V/V0)^(1/3)",
            derivatives_Ry=partial.tolist(), explicit_Ry=partial.tolist(),
            strains=self.strains.tolist(), stress_Ry_Bohr3=tensor.tolist(), stress_GPa=gpa.tolist(),
            mean_tensile_stress_GPa=float(np.trace(gpa)/3),
            compression_pressure_GPa=float(-np.trace(gpa)/3),
            fixed_energy_explicit_parts=pieces, searched_energy_Ry=searched.tolist(), search_details=self.energy.details,
            stress_ready=not self.diagnostic_only, stress_applied=False, full_tensor_within_symmetry=True,
            diagnostic_only=self.diagnostic_only, central=state.metadata, charge_fixed_point=self.charge_fixed_point,
            window_gap_treatment=self.window_gap_treatment,
            sigma_symmetry_relative_error=self.sigma_symmetry_error,
            tensor_is_symmetry_projection=self.sigma_symmetry_error > 1e-10,
        )

    def prepare_source(self, strain, *, readout=None):
        """Build one explicit source, including radial-search geometry input."""
        e = checked(strain, (3, 3), "strain direction", real=True)
        potential, _ = diagonal_strain_potential(self.state.potential_core, e)
        if readout is not None:
            if readout.state is not self.state:
                raise ValueError("source contraction belongs to a different state")
            band, report = native_band_geometry_source(
                self.state.valence, self.directory, self.case, e
            )
            geometry = native_spatial_geometry_source(
                self.state.valence, self.directory, self.case, e
            )
            induced = readout.contraction(band, geometry, potential, e)
            induced += readout.adjoint @ (self.energy.P @ (self.energy.A @ potential))
            if isinstance(self.energy, DFTReferenceEnergyResponse):
                induced += readout.reference_adjoint * self.energy.source_mu(band, potential)
            report.update(
                source_contracted_by_adjoint=True,
                radial_energy_policy="differentiated native searches",
            )
            return PreparedStrainSource(
                e, np.empty(0), band, potential, report, float(induced)
            )
        source, parts, report = hydrostatic_charge_source(
            self.state, self.directory, self.case, strain=e, potential_source=potential
        )
        if isinstance(self.energy, DFTReferenceEnergyResponse):
            source = self.energy.complete_source(source, potential, parts["band_geometry"])
        else:
            source = self.energy.complete_source(source, potential)
        report.update(
            radial_energy_policy="differentiated native searches",
            scalar_transport_rate=float(np.trace(e) / 3),
        )
        return PreparedStrainSource(
            e, source, parts["band_geometry"], potential, report
        )

    def contract(
        self,
        sources,
        *,
        solved_adjoint=None,
        initial=None,
        rtol=2e-12,
        atol=1e-11,
        restart=30,
        max_cycles=8,
    ):
        """Compute the complete tensor with one adjoint and true-residual check."""
        if len(sources) != len(self.strains) or not np.allclose(
            [x.strain for x in sources], self.strains, atol=1e-12, rtol=0
        ):
            raise ValueError("complete ordered invariant sources required")
        start = time.perf_counter()
        geometry = np.column_stack([x.geometry for x in sources])
        potential = np.column_stack([x.potential for x in sources])
        charge = np.column_stack([x.source for x in sources])
        explicit, pieces = self.functional.explicit(geometry, potential, self.strains)
        explicit += self.energy.explicit_addition(potential)
        contracted = [x.induced is not None for x in sources]
        if any(contracted) and (not all(contracted) or solved_adjoint is None):
            raise ValueError("contracted sources require their common solved adjoint")
        if solved_adjoint is None:
            values, lam, solver = self.energy.screened.contractions(
                self.energy.charge_gradient,
                charge,
                explicit=explicit,
                initial=initial,
                rtol=rtol,
                atol=atol,
                restart=restart,
                max_cycles=max_cycles,
            )
        else:
            lam, solver = solved_adjoint
            if not solver.get("converged"):
                raise ValueError("unconverged source adjoint")
            values = explicit + (
                np.array([x.induced for x in sources])
                if all(contracted)
                else lam @ charge
            )
        sigma = stress_from_contractions(
            self.strains, values, self.state.potential_core.hartree.volume
        )
        dft = getattr(self.state.valence.model, 'electronic_model', 'dmft') == 'dft'
        report = dict(
            observable=("complete native Mermin DFT tangent" if dft
                        else "complete native frozen-Sigma Klein tangent"),
            fixed_input_stress_Ry_Bohr3=stress_from_contractions(
                self.strains, explicit, self.state.potential_core.hartree.volume
            ).tolist(),
            stress_Ry_Bohr3=sigma.tolist(),
            stress_GPa=(sigma * RY_BOHR3_TO_GPA).tolist(),
            mean_tensile_stress_GPa=float(np.trace(sigma) * RY_BOHR3_TO_GPA / 3),
            compression_pressure_GPa=float(-np.trace(sigma) * RY_BOHR3_TO_GPA / 3),
            derivatives_Ry=values.tolist(),
            strains=self.strains.tolist(),
            explicit_Ry=explicit.tolist(),
            induced_Ry=(values - explicit).tolist(),
            sources_contracted_by_adjoint=all(contracted),
            fixed_energy_explicit_parts=pieces,
            adjoint=solver,
            central=self.state.metadata,
            search_details=self.energy.details,
            reference_fermi_response=getattr(self.energy, "reference_report", None),
            contraction_seconds=time.perf_counter() - start,
            stress_applied=False,
            full_tensor_within_symmetry=True,
            diagnostic_only=self.diagnostic_only,
            stress_ready=not self.diagnostic_only,
            window_gap_treatment=self.window_gap_treatment,
            charge_fixed_point=self.charge_fixed_point,
            sigma_symmetry_relative_error=self.sigma_symmetry_error,
            tensor_is_symmetry_projection=self.sigma_symmetry_error > 1e-10,
            unrestricted_tensor_validated=False,
            scope="complete symmetric tensor within imposed native charge symmetry; shared unpolarized KS potential",
        )
        return sigma, lam, report
