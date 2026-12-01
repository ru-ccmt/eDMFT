"""Read native binary exports and write scalar LAPW fields for LAPW1 and MIXER."""

from pathlib import Path
import os
from tempfile import NamedTemporaryFile
import numpy as np


def read_finite_array(f, dtype, count):
    """Read exactly count finite values from a native binary field export."""
    values = np.fromfile(f, dtype, count)
    if len(values) != count or not np.all(np.isfinite(values)):
        raise ValueError(f"truncated or nonfinite native export: {f.name}")
    return values


def write_field(path, field, kind):
    headers = {
        "vsp": ("TOTAL SPHERICAL POTENTIAL IN MT SPHERES", "NORM:  V*R", "VLM"),
        "vns": (
            "TOTAL NONSPHERICAL POTENTIAL OF MT-SPHERES",
            "NORM OF VLM(R) = VLM(R)",
            "VLM",
        ),
        "clmval": (
            "VALENCE CHARGE DENSITY   IN  MT SPHERES",
            "NORM OF CLM(R) =",
            "CLM",
        ),
    }
    title, norm, symbol = headers[kind]
    path = Path(path)
    with NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as f:
        temporary = Path(f.name)
        try:
            f.write(f"    {title}\n    {norm}\n\n")
            for a in range(len(field.mult)):
                keys = [
                    k
                    for k in field.rad
                    if k[0] == a
                    and (kind == "clmval" or (k[1:] == (0, 0)) == (kind == "vsp"))
                ]
                atom_label = "  " if kind == "clmval" else " ="
                f.write(
                    f"   ATOMNUMBER{atom_label}{a + 1:3d}\n   NUMBER OF LM{len(keys):3d}\n\n\n"
                )
                for k in keys:
                    _, l, m = k
                    values = field.rad[k]
                    if kind == "clmval" and (l, m) == (0, 0):
                        values = values / np.sqrt(4 * np.pi)
                    f.write(f"   {symbol}(R) FOR L{l:3d}   M={m:2d}\n\n")
                    for i in range(0, len(values), 4):
                        f.write(
                            "   "
                            + "".join(f"{v:19.12E}" for v in values[i : i + 4])
                            + "\n"
                        )
                    f.write("\n\n")
                # Native sequential readers skip four more records per atom.
                f.write("\n" * 4)
            if kind != "vsp":
                title = (
                    "VALENCE CHARGE DENSITY" if kind == "clmval" else "TOTAL POTENTIAL"
                )
                f.write(
                    f"    {title} IN INTERSTITIAL\n\n{len(field.pw):19d} NUMBER OF PW\n"
                )
                for g, z in field.pw.items():
                    if kind == "vns":
                        z = z.conjugate()
                    f.write(
                        "   "
                        + "".join(f"{i:5d}" for i in g)
                        + f"{z.real:19.12E}{z.imag:19.12E}\n"
                    )
            f.close()
            os.replace(temporary, path)
        finally:
            temporary.unlink(missing_ok=True)
