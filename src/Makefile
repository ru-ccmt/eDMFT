include Makefile.in

PYTHON ?= python3

SRC = impurity/ctqmc impurity/bctqmc impurity/atom_ctqmc impurity/atomg broad impurity/NCA impurity/OCA impurity/atomd impurity/fort impurity/maxent_source impurity/ancont impurity/skrams optics magnetSusc/dmft_bubble magnetSusc/dmftgk downfold putils/MMoment putils/local_axes putils/wavef exactDC dmft1 dmft2 dftKS dftso putils/akplt tbg

all:
	for dir in ${SRC} - ; do \
		if [ "$$dir" = "-" ] ; then break ; fi ; \
		(cd $$dir && ${MAKE} all) || exit $$? ; done

clean:
	for dir in ${SRC} - ; do \
		if [ "$$dir" = "-" ] ; then break ; fi ; \
		(cd $$dir && ${MAKE} clean ; ) ; done
	rm -f *.pyc


.PHONY: install-dft-fields install-projector
install-projector:
	$(MAKE) -C putils/wavef install PYTHON="$(PYTHON)" DESTDIR="$(abspath $(DESTDIR))"

install-dft-fields:
	"$(PYTHON)" install_dft_fields.py "${DESTDIR}"

install : install-dft-fields install-projector
	$(MAKE) -C exactDC all
	if [ ! -d ${DESTDIR} ] ; then mkdir -p ${DESTDIR} ; fi
	cp dmft1/dmft ${DESTDIR}/
	cp dmft1/*.so ${DESTDIR}/
	cp impurity/fort/*.so ${DESTDIR}/
	cp impurity/NCA/nca ${DESTDIR}/
	if [ ${wildcard impurity/OCA/oca} ] ; then cp impurity/OCA/oca ${DESTDIR}/; fi
	cp impurity/atomg/atom ${DESTDIR}/
	cp broad/broad ${DESTDIR}/
	$(MAKE) -C impurity/atomd install PYTHON="$(PYTHON)" DESTDIR="$(abspath $(DESTDIR))"
	cp impurity/atomd/atom_d.py ${DESTDIR}/
	cp impurity/atom_ctqmc/atomh ${DESTDIR}/
	cp impurity/atom_ctqmc/atomh.py ${DESTDIR}/
	cp impurity/ctqmc/ctqmc ${DESTDIR}/
	cp impurity/ctqmc/ctqmcf ${DESTDIR}/
	cp impurity/bctqmc/bctqmc ${DESTDIR}/
	cp impurity/*.py ${DESTDIR}/
	cp impurity/link/link.py ${DESTDIR}/
	cp dmft2/dmft2 dmft2/atpar/liblapw_response.so ${DESTDIR}/
	cp dmft2/fermif ${DESTDIR}/
	cp dmft2/combineud ${DESTDIR}/
	cp python/*.py python/run_lapw ${DESTDIR}/
	ln -sf run_dft.py ${DESTDIR}/run_dft
	cp optics/dmftopt ${DESTDIR}/
	cp downfold/*.py ${DESTDIR}/
	cp downfold/*.so ${DESTDIR}/
	cp impurity/maxent_source/maxent_routines.*so ${DESTDIR}/
	cp impurity/maxent_source/maxentropy.py ${DESTDIR}/
	cp impurity/maxent_source/maxent_run.py ${DESTDIR}/
	cp impurity/skrams/skrams ${DESTDIR}/
	cp magnetSusc/dmft_bubble/dmft_real_bubble ${DESTDIR}/
	cp magnetSusc/dmftgk/dmftgk ${DESTDIR}/
	cp magnetSusc/python/*.py ${DESTDIR}/
	cp putils/findDiagonal/*.py ${DESTDIR}/
	cp putils/MMoment/*.so ${DESTDIR}/
	cp putils/MMoment/local2global.py ${DESTDIR}/
	cp putils/MMoment/MagneticMoment.py ${DESTDIR}/
	cp putils/MMoment/Wigner.py ${DESTDIR}/
	cp putils/MMoment/transformations.py ${DESTDIR}/
	cp putils/local_axes/w2k_nn.*so ${DESTDIR}
	cp putils/wavef/wavef.py ${DESTDIR}
	cp putils/wavef/readCore.py ${DESTDIR}
	$(MAKE) -C putils/akplt install PYTHON="$(PYTHON)" DESTDIR="$(abspath $(DESTDIR))"
	cp cif2indmf/*.py ${DESTDIR}
	cp dftKS/lapw1 ${DESTDIR}
	cp dftKS/lapw1c ${DESTDIR}
	cp dftso/lapwso ${DESTDIR}
	cp exactDC/*.py ${DESTDIR}
	mkdir -p "${DESTDIR}/yw_excor" "${DESTDIR}/gpoint" "${DESTDIR}/rdVec"
	cp exactDC/gpoint/__init__.py "${DESTDIR}/gpoint/"
	cp dmft2/rdVec/__init__.py "${DESTDIR}/rdVec/"
	cp exactDC/yw_excor/__init__.py "${DESTDIR}/yw_excor/"
	@set -e; tmp=$$(mktemp "${DESTDIR}/yw_excor/.libyw_excor.XXXXXX"); \
	trap 'rm -f "$$tmp"' EXIT; \
	install -m 755 exactDC/yw_excor/libyw_excor.so "$$tmp"; \
	mv -f "$$tmp" "${DESTDIR}/yw_excor/libyw_excor.so"
	cp phonon/*.py ${DESTDIR}
	cp tbg/*.py ${DESTDIR}
	$(MAKE) -C tbg install PYTHON="$(PYTHON)" DESTDIR="$(abspath $(DESTDIR))"
	"$(PYTHON)" check_dft_python.py "$(DESTDIR)"
	cp check_python_bindings.py "$(DESTDIR)/"
	"$(PYTHON)" "$(DESTDIR)/check_python_bindings.py" "$(DESTDIR)"
