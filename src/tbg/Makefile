include ../Makefile.in
.DEFAULT_GOAL := all
include ../python_extension.mk

TBG = $(PY_BUILD)/tbg_scc$(PY_SUFFIX)
all: $(TBG)

# Meson accepts native linker flags through the environment. The distutils
# backend also supports site-specific F2PY options such as --link-lapack_opt.
$(TBG): tbg_scc.f90 Makefile ../Makefile.in ../python_extension.mk | $(PY_BUILD)
	cd "$(PY_BUILD)" && FC="$(F90)" CC="$(CC)" FFLAGS="-O3 $(OPENMP)" LDFLAGS="$(OPENMP) $(LALIB)" "$(PYTHON)" -m numpy.f2py -c $(F2PY_OPTIONS) -m tbg_scc "$(abspath $<)" $(if $(F2PY_BACKEND),,$(F2PY_LAPACK))

install: all
	mkdir -p "$(DESTDIR)"
	install -m 755 "$(TBG)" "$(DESTDIR)/"

clean:
	rm -rf build tbg_scc*.so
