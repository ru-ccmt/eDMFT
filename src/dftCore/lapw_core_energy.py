"""Occupation-weighted bound-core energy and its derivative in Ry."""

import numpy as np

from lapw_array_utils import checked


class CoreEigenvalueFunctional:
    """Occupation-weighted native core sum in Ry, with its potential covector.

    LCORE matches F(E,V)=0, so dE=-F_V dV/F_E. MatchedCoreState supplies
    exactly that discrete derivative, including the origin and outer boundary.
    Its energies/potentials are Hartree, whereas the periodic input is rV in
    Ry. For atom a, with extension operator T_a and fixed occupations f_ai,

      E_c = sum_ai m_a f_ai (2 E_ai + shift_a),
      g_c[a] = 2 m_a T_a^T sum_i f_ai grad_V E_ai.

    The factor 2 converts Hartree to Ry; it is NOT a spin factor. Occupations
    already include the nonmagnetic degeneracy. The fixed inc shift has zero
    derivative. Multiplicity is included here, not inside atom core density.
    Native MIXER scfana.f uses precisely these occupations/multiplicities.

    T includes the extrapolated/clamped potential outside RMT. Omitting it
    loses a genuine derivative even though CLMCOR is written only inside RMT.
    interior_gradient/exterior_gradient split this effect diagnostically.
    This readout does not replace the explicit geometric core stress (E3).
    """

    def __init__(self, core, multiplicities, shifts_ry):
        nat = len(core.layout.integrations)
        mult = checked(multiplicities, (nat,), "multiplicities", real=True)
        shifts = checked(shifts_ry, (nat,), "fixed core shifts", real=True)
        if np.any(mult < 1) or np.any(mult != np.floor(mult)):
            raise ValueError("positive integer atom multiplicities required")
        self.value_ry = 0.0
        self.potential_gradient = np.zeros(core.layout.size)
        self.interior_gradient = np.zeros_like(self.potential_gradient)
        self.core_number = 0.0
        for a, atom in core.atoms.items():
            bar = np.zeros(len(atom.extension.r))
            for state in atom.states:
                self.value_ry += mult[a] * state.occ * (2 * state.e + shifts[a])
                self.core_number += mult[a] * state.occ
                bar += 2 * mult[a] * state.occ * state.energy_gradient
            sl = core.slices[a]
            self.potential_gradient[sl] = atom.extension.pullback(bar)
            interior = bar.copy()
            interior[atom.n :] = 0
            self.interior_gradient[sl] = atom.extension.pullback(interior)
        self.exterior_gradient = self.potential_gradient - self.interior_gradient
        for g in [
            self.potential_gradient,
            self.interior_gradient,
            self.exterior_gradient,
        ]:
            g.setflags(write=False)

    @classmethod
    def from_state(cls, state):
        return cls(
            state.core,
            state.structure.mult,
            [atom["shift_Ry"] for atom in state.metadata["core"]],
        )

    def action(self, potential):
        return float(
            self.potential_gradient
            @ checked(
                potential,
                self.potential_gradient.shape,
                "potential response",
                real=True,
            )
        )
