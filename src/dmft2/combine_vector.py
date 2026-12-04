"""Combine WIEN vector files in the supplied k-point order."""
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

import rdVec
import utils
from wstruct import Struct


def combine(filenames, destination, nat):
    output = Path(destination)
    with TemporaryDirectory(dir=output.parent) as temp:
        candidate = Path(temp) / output.name
        header = None
        try:
            for filename in filenames:
                radial = rdVec.fvopen(8, filename, nat, full_header=True)
                try:
                    if header is None:
                        rdVec.fwopen(9, candidate, nat, radial)
                        header = radial
                    elif any(not np.array_equal(a, b) for a, b in zip(header, radial)):
                        raise ValueError(f"{filename}: radial energies differ from the first vector file")
                    while True:
                        k, name, weight, ios, n0, nb = rdVec.fvread1(8)
                        if ios:
                            break
                        print("k=", k, n0)
                        rdVec.fvwrite1(9, k, name, weight, n0, nb)
                        rdVec.fvwrite2(9, rdVec.fvread2(8, n0))
                        for _ in range(nb):
                            number, energy, vector = rdVec.fvread_band(8, n0)
                            write = rdVec.fvwrite3c if np.iscomplexobj(vector) else rdVec.fvwrite3
                            write(9, number, energy, vector)
                finally:
                    rdVec.fvclose(8)
        finally:
            rdVec.fwclose(9)
        if header is not None:
            os.replace(candidate, output)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        case = utils.W2kEnvironment().case
        structure = Struct(case)
        structure.ReadStruct(case + ".struct")
        combine(sys.argv[1:], case + ".vector_out", structure.nat)
    else:
        print("Please give the name of vector file[s]")
