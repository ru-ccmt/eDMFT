# Keep build products for different Python/NumPy environments separate.
PYTHON ?= python3
PY_INFO := $(shell "$(PYTHON)" -c "import numpy,sys,sysconfig; print(numpy.__version__,sysconfig.get_config_var('EXT_SUFFIX'),int(int(numpy.__version__.split('.')[0]) >= 2 or sys.version_info >= (3,12)))")
ifeq ($(words $(PY_INFO)),3)
PY_SUFFIX := $(word 2,$(PY_INFO))
PY_BUILD := build/numpy-$(word 1,$(PY_INFO))$(PY_SUFFIX)
else
$(error Cannot determine the NumPy version and Python extension suffix with $(PYTHON))
endif
F2PY_BACKEND := $(if $(filter 1,$(word 3,$(PY_INFO))),--backend meson)
# Older site configurations store the compiler selection in CMP after f2py.
F2PY_FLAGS ?= $(if $(filter f2py% %/f2py,$(firstword $(CMP))),$(wordlist 2,$(words $(CMP)),$(CMP)))
F2PY_OPTIONS = $(if $(F2PY_BACKEND),$(F2PY_BACKEND),$(F2PY_FLAGS))
PYBIND_INCLUDES = $(or $(shell "$(PYTHON)" -m pybind11 --includes),$(error Install pybind11 for $(PYTHON) to build C++ extensions))

$(PY_BUILD):
	mkdir -p "$@"
