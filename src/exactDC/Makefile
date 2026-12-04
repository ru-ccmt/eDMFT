include ../Makefile.in

all: yw_excor/libyw_excor.so

yw_excor/libyw_excor.so: yw_excor.f90 yw_c_api.f90
	$(F90) -O2 -fPIC -shared $^ -o $@.tmp
	mv $@.tmp $@

clean:
	rm -f yw_excor/libyw_excor.so yw_excor/libyw_excor.so.tmp exact_dc_c_api.mod
