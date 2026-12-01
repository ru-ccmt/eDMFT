"""Read a complete force-only or combined Mermin DFT response from its solver report."""

import numpy as np


def screened_force_block(report, nat):
    """Return one Cartesian force on every inequivalent atom, in mRy/Bohr."""
    if (report.get("converged") is not True or report.get("diagnostic_only", False)
            or report.get("adjoint", {}).get("converged") is not True):
        raise ValueError("screened DFT forces require a converged physical adjoint")
    block = report.get("atomic_forces", {})
    atoms = sorted(block.get("selected_atoms", []))
    forces = np.asarray(block.get("force_mRy_Bohr"), float)
    if atoms != list(range(1, nat+1)) or forces.shape != (nat, 3) or not np.isfinite(forces).all():
        raise ValueError("incomplete screened DFT forces in the atomic response report")
    rows = "".join(f":DFT_FCART{i:03d}: " + " ".join(f"{v:15.9f}" for v in vector)
                   + " total screened Cartesian force (mRy/Bohr)\n"
                   for i, vector in enumerate(forces, 1))
    return forces, rows
