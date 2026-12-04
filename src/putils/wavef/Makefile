include ../../Makefile.in

PYTHON ?= python3
# Existing Makefile.in files set CMP to f2py followed by distutils compiler flags.
F2PY_FLAGS ?= $(if $(filter f2py% %/f2py,$(firstword $(CMP))),$(wordlist 2,$(words $(CMP)),$(CMP)))
LEGACY_FLAGS = $(F2PY_FLAGS) $(F2PL)
BUILD = FC="$(F90)" CC="$(CC)" "$(PYTHON)" build_projector.py

.PHONY: all install clean
all:
	$(BUILD) --install . -- $(LEGACY_FLAGS)

install:
	$(BUILD) --install "$(DESTDIR)" -- $(LEGACY_FLAGS)

clean:
	rm -rf build *.so *.o *.a *.mod *.dSYM
