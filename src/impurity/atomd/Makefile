include ../../Makefile.in
.DEFAULT_GOAL := all
include ../../python_extension.mk

GAUNT = $(PY_BUILD)/gaunt$(PY_SUFFIX)
DPYBIND = $(PY_BUILD)/dpybind$(PY_SUFFIX)

all: $(GAUNT) $(DPYBIND)

$(GAUNT): gaunt.f90 Makefile ../../Makefile.in ../../python_extension.mk | $(PY_BUILD)
	cd "$(PY_BUILD)" && FC="$(F90)" CC="$(CC)" "$(PYTHON)" -m numpy.f2py -c $(F2PY_OPTIONS) -m gaunt "$(abspath $<)"

$(DPYBIND): dpybind.cc Makefile ../../Makefile.in ../../python_extension.mk | $(PY_BUILD)
	$(C++) $(PYBIND_INCLUDES) $(PYBND) -I../../includes -O2 $< -o "$@"

install: all
	mkdir -p "$(DESTDIR)"
	install -m 755 "$(GAUNT)" "$(DPYBIND)" "$(DESTDIR)/"

clean:
	rm -rf build *.so *.dSYM
