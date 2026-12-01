"""Ordinary LAPW force records shared by dftPot and dftRho."""

import numpy as np


def force_rows(tag, force_ry_bohr):
    """Write the magnitude and local Cartesian components in mRy per Bohr."""
    values = 1000 * np.asarray(force_ry_bohr, dtype=float)
    if tag not in ("FHF", "FVA", "FSU") or values.ndim != 2 or values.shape[1] != 3:
        raise ValueError("invalid LAPW force record")
    if not np.all(np.isfinite(values)):
        raise ValueError("nonfinite local Cartesian force")
    return "".join(
        f":{tag}{i:03d}: {i:3d}.ATOM"
        + "".join(f"{v:20.12f}" for v in (np.linalg.norm(f), *f))
        + "\n"
        for i, f in enumerate(values, 1)
    )
