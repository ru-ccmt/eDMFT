#! /usr/bin/env python
# -*- coding: utf-8 -*-

###
#
# @file setup.py
#
#  DMFT is a software package provided by Rutgers Univiversity,
#  the State  University of New Jersey
#
# @version 1.0.0
# @author Kristjan Haule and Viktor Oudovenko
# @date 2016-02-15
#
###

__author__ = "Kristjan Haule and Viktor Oudovenko"
__version__ = "2.0.0"
__email__ = "haule@rutgers.edu"
__date__ = "March 9, 2024"

import sys
import os
import subprocess
import urllib.request, urllib.parse, urllib.error

from install_script.dmft_install import Dmft_install
from install_script.blas         import Blas
from install_script.lapack       import Lapack
from install_script.fftw         import Fftw
from install_script.gsl          import Gsl
from install_script.pybind11     import Pybind11

import configure

VERSION_MAJOR = 2
VERSION_MINOR = 0
VERSION_MICRO = 0


def main(argv):

  ### History of executed commands will be stored in  log.config
  logdir = 'log'
  if(not os.path.isdir(logdir)):
      print("Creating directory", logdir)
      os.mkdir(logdir)
      # os.chdir(logdir)

  cmd = ""
  for arg in argv:
      cmd += arg+" "
  cmd += "\n"
  fp = open("log/log.config",'a')
  fp.write(cmd)
  fp.close()

  if not (3, 9) <= sys.version_info < (4,):
    sys.exit(f"eDMFT requires Python 3.9 or later in the 3.x series. Found {sys.version}.")

  # These packages are required by the existing build. Report the interpreter
  # so dependencies get installed into the same environment as the wrappers.
  from importlib import import_module
  from shlex import quote
  for dependency in ("numpy", "scipy", "pybind11"):
    try:
      module = import_module(dependency)
    except ImportError as exc:
      sys.exit(f"Setup requires {dependency} for {sys.executable}: {exc}\n"
               f"Install it in this environment (for example, "
               f"{quote(sys.executable)} -m pip install {dependency}) and repeat setup.")
    print(f"Detected {dependency} version {module.__version__}")

  import shutil
  import numpy
  import pybind11
  if int(numpy.__version__.split(".")[0]) >= 2 and pybind11.version_info < (2, 12):
    sys.exit(f"NumPy 2 builds require pybind11 >= 2.12 in {sys.executable}")
  if int(numpy.__version__.split(".")[0]) >= 2 or sys.version_info >= (3, 12):
    missing = []
    try:
      version = subprocess.check_output(["meson", "--version"], text=True,
                                        stderr=subprocess.STDOUT).strip()
      meson_ok = numpy.lib.NumpyVersion(version) >= "1.1.0"
    except (OSError, subprocess.CalledProcessError, ValueError):
      meson_ok = False
    if not meson_ok:
      missing.append("meson>=1.1")
    if not shutil.which("ninja"):
      missing.append("ninja")
    if missing:
      packages = " ".join(quote(package) for package in missing)
      sys.exit(f"This F2PY build needs {', '.join(missing)} on PATH. "
               f"Load the corresponding site tools or run:\n"
               f"  {quote(sys.executable)} -m pip install {packages}\n"
               f"Then make sure the tools are on PATH and rerun setup.")

  config = configure.Config((VERSION_MAJOR, VERSION_MINOR, VERSION_MICRO))
  dmft_install = Dmft_install(argv, config)

  #  if dmft_install.downblas :
  Blas(config, dmft_install)

  #  if dmft_install.downlapack :
  Lapack(config, dmft_install)

  #  if dmft_install.downfftw :
  Fftw(config, dmft_install)

  #  if dmft_install.downgsl :
  Gsl(config, dmft_install)
  #
  Pybind11(config, dmft_install)
  
  dmft_install.resume()
  
  return 0


if "__main__" == __name__:
  ret = main(sys.argv)
  sys.exit(ret)
