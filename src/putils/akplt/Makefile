include ../../Makefile.in
.DEFAULT_GOAL := all
include ../../python_extension.mk

CAKW = $(PY_BUILD)/cakw$(PY_SUFFIX)
all: $(CAKW)

$(CAKW): cakw.cc Makefile ../../Makefile.in ../../python_extension.mk | $(PY_BUILD)
	$(C++) $(PYBIND_INCLUDES) $(PYBND) $(OPENMP) -O3 $< -o "$@"

install: all
	mkdir -p "$(DESTDIR)"
	install -m 755 "$(CAKW)" "$(DESTDIR)/"

clean:
	rm -rf build cakw*.so
