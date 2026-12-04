"""Inspect the linearization energies and k points in WIEN vector files."""
import sys

import rdVec
import utils
from wstruct import Struct


def main(filenames):
    if not filenames:
        print("Please give the name of vector file[s]")
        return
    case = utils.W2kEnvironment().case
    structure = Struct(case)
    structure.ReadStruct(case + ".struct")
    for filename in filenames:
        energies = rdVec.fvopen(8, filename, structure.nat)
        try:
            print("linearization energy=", energies)
            while True:
                k, _, _, ios, n0, nb = rdVec.fvread1(8)
                if ios:
                    break
                print("k=", k)
                rdVec.fvread2(8, n0)
                for _ in range(nb):
                    rdVec.fvread_band(8, n0)
        finally:
            rdVec.fvclose(8)


if __name__ == "__main__":
    main(sys.argv[1:])
