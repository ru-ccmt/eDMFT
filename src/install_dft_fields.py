#!/usr/bin/env python3
"""Install the LAPW potential, valence density and core packages into the eDMFT bin directory.

Keep the files under their package names. Older drivers and user scripts may
still import a flat module name or launch a worker from the top-level bin.
A small forwarding module preserves both uses without loading the same module
under two names (which would duplicate classes, caches and module state).
"""

import argparse
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory


PACKAGES = ("dftPot", "dftRho", "dftCore")
WORKERS = {"dftPot.dft_potential", "dftRho.dft_density"}


def _forwarder(module):
    lines = [
        "#!/usr/bin/env python3",
        f'"""Compatibility entry point for {module}."""',
        "import sys",
        "from importlib import import_module",
        "",
        f'_module = import_module("{module}")',
    ]
    if module in WORKERS:
        lines.extend(['if __name__ == "__main__":', "    sys.exit(_module.main())"])
    lines.append("sys.modules[__name__] = _module")
    return "\n".join(lines) + "\n"


def install(source, destination):
    """Replace only the package modules and their top-level compatibility names."""
    source = Path(source)
    destination = Path(destination)
    destination.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".dft-fields-", dir=destination) as tmp:
        stage = Path(tmp)
        aliases = stage / "aliases"
        aliases.mkdir()
        for name in PACKAGES:
            files = sorted((source / name).glob("*.py"))
            if not files:
                raise FileNotFoundError(f"missing source modules in {source / name}")
            package = stage / name
            package.mkdir()
            (package / "__init__.py").write_text(f'"""eDMFT {name} algorithms."""\n')
            if name == "dftPot":
                shutil.copy2(source / name / "lebedev_rules.npz", package)
            for src in files:
                shutil.copy2(src, package / src.name)
                if src.name == "__init__.py":
                    continue
                alias = aliases / src.name
                if alias.exists():
                    raise ValueError(f"two field packages claim the flat name {alias.name}")
                qualified = f"{name}.{src.stem}"
                alias.write_text(_forwarder(qualified))
                alias.chmod(0o755 if qualified in WORKERS else 0o644)

        # Replace the previously installed solver at its old qualified name.
        # Both spellings then refer to a single implementation on fresh installs and upgrades.
        (stage / "dftRho" / "dft_core_states.py").write_text(_forwarder("dftCore.dft_core_states"))

        for name in PACKAGES:
            dest = destination / name
            package = stage / name
            if dest.is_symlink():
                # A development install may link the entire package to its
                # checkout. Never copy through that link into someone’s source.
                saved_link = dest.replace(stage / (name + ".old-link"))
                try:
                    package.replace(dest)
                except OSError:
                    saved_link.replace(dest)
                    raise
            elif dest.exists():
                # An old install pointed each package file back to the flat
                # copy. Rename over individual links without following them.
                for f in package.iterdir():
                    f.replace(dest / f.name)
            else:
                package.replace(dest)
        for alias in aliases.iterdir():
            alias.replace(destination / alias.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="eDMFT executable directory")
    args = parser.parse_args()
    install(Path(__file__).resolve().parent, args.destination)
