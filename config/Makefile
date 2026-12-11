.SUFFIXES: .f .F .F90 .f90 .o .mod
.SHELL: /bin/sh

# PATH options
srcdir = src
objdir = libyelmo/include
bindir = libyelmo/bin
libdir = libs
testdir = tests

# Command-line options at make call
debug  ?= 0
openmp ?= 1
petsc  ?= 0 
pic    ?= 0

## COMPILER CONFIGURATION ##
# Loaded from a config/<host> fragment by `python config.py config/<host>`,
# or assembled by `configme` in the modern path. The fragment defines the
# compiler (FC, FFLAGS, FFLAGS_OPENMP, DFLAGS_*), netCDF wiring (INC_NC,
# LIB_NC), and any host-specific overrides (e.g. LFLAGS_EXTRA).

<COMPILER_CONFIGURATION>

## SHARED DEPENDENCY WIRING ##
# Pulled in after the compiler/machine fragment so it can reference FFLAGS,
# FFLAGS_OPENMP, LIB_NC, and LFLAGS_EXTRA set there. Defines the FESMUTILS,
# LIS, FASTHYDRO, FFTW, and (optional) PETSc paths, the openmp= / petsc= / pic=
# build switches, and the final LFLAGS.

include config/common.mk

# Determine whether to use normal flags or debugging flags
DFLAGS = $(DFLAGS_NODEBUG)
ifeq ($(debug), 1)
	DFLAGS = $(DFLAGS_DEBUG)
endif

# Debugging flags with profiling output enabled
ifeq ($(debug), 2)
	DFLAGS = $(DFLAGS_PROFILE)
endif

###############################################
##							
## List of yelmo rules and source files
##
###############################################

include config/Makefile_yelmo.mk

###############################################
##
## Compilation of complete programs
##
###############################################

check-hash:
	./check_githash > git_yelmo.txt

# FastHydrology's static archive provides fast_hydrology.mod, which yelmo's
# sources `use` (transitively via yelmo_defs, which declares a hydro_class
# member of yelmo_class), so this must build before yelmo-static.
fasthydro-static:
	$(MAKE) -C $(FASTHYDROROOT) fasthydro-static openmp=$(openmp) pic=$(pic)

# elsa/tracer static archives provide the .mod files yelmo `use`s (transitively
# via yelmo_defs, which declares elsa_class/tracer_class members of ytrc_class),
# so they must build before yelmo-static.
elsa-static:
	$(MAKE) -C $(ELSAROOT) elsa-static openmp=$(openmp) pic=$(pic)

tracer-static:
	$(MAKE) -C $(TRACERROOT) tracer-static openmp=$(openmp) pic=$(pic)

# Static library compilation. The archive is a file target, so its mtime only
# changes when an object does (hosts such as yelmox depend on it to rebuild
# after a type change).
yelmo-static: fasthydro-static elsa-static tracer-static $(objdir)/libyelmo.a
	./check_githash > git_yelmo.txt
	@echo " "
	@echo "    $(objdir)/libyelmo.a is ready."
	@echo " "

$(objdir)/libyelmo.a: $(yelmo_libs) $(yelmo_physics) $(yelmo_base) $(yelmo_tests)
	ar rc $@ $(yelmo_libs) $(yelmo_physics) $(yelmo_base) $(yelmo_tests)
	ranlib $@

# Shared libraries link libyelmo.a and the static deps, so every object must be
# position-independent (required on Linux): build with pic=1, with fesm-utils
# also built pic=1.
ifneq ($(filter yelmo-c yelmo-shared,$(MAKECMDGOALS)),)
ifneq ($(pic), 1)
$(error yelmo-c/yelmo-shared need pic=1 (all objects and static deps built with -fPIC): make clean, then make $(filter yelmo-c yelmo-shared,$(MAKECMDGOALS)) pic=1)
endif
endif

yelmo-c: yelmo-static
	$(FC) -shared $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) $(srcdir)/yelmo_c_api.f90 -o $(objdir)/libyelmo_c_api.so \
	-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
	@echo " "
	@echo "    $(objdir)/libyelmo_c_api.so is ready."
	@echo " "

# Test programs that use yelmo-static
initmip : yelmo-static
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/yelmo_initmip.x tests/yelmo_initmip.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    yelmo_initmip.x is ready."
		@echo " "

benchmarks : yelmo-static
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/yelmo_benchmarks.x tests/yelmo_benchmarks.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    yelmo_benchmarks.x is ready."
		@echo " "

calving : yelmo-static
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/yelmo_calving.x tests/yelmo_calving.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    yelmo_calving.x is ready."
		@echo " "

bench : yelmo-static
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/yelmo_bench.x tests/yelmo_bench.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    yelmo_bench.x is ready."
		@echo " "

symmetry : yelmo-static
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/test_symmetry.x tests/test_symmetry.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    test_symmetry.x is ready."
		@echo " "

mismip : yelmo-static
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/yelmo_mismip.x tests/yelmo_mismip.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    yelmo_mismip.x is ready."
		@echo " "

ismiphom : yelmo-static
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/yelmo_ismiphom.x tests/yelmo_ismiphom.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    yelmo_ismiphom.x is ready."
		@echo " "

icetemp : yelmo-static
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/test_icetemp.x tests/test_icetemp.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    test_icetemp.x is ready."
		@echo " "

enthalpy : yelmo-static
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/test_enthalpy.x tests/test_enthalpy.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    test_enthalpy.x is ready."
		@echo " "

variables : tests/test_variables.f90
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) -o $(bindir)/test_variables.x tests/test_variables.f90 \
			$(LFLAGS)
		@echo " "
		@echo "    test_variables.x is ready."
		@echo " "

solver_krylov : yelmo-static tests/test_solver_krylov.f90
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/test_solver_krylov.x tests/test_solver_krylov.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    test_solver_krylov.x is ready."
		@echo " "

ssa_energy : yelmo-static tests/test_ssa_energy.f90
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/test_ssa_energy.x tests/test_ssa_energy.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    test_ssa_energy.x is ready."
		@echo " "

front_strain : yelmo-static tests/test_front_strain.f90
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/test_front_strain.x tests/test_front_strain.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    test_front_strain.x is ready."
		@echo " "

f_grnd : yelmo-static tests/test_f_grnd.f90
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/test_f_grnd.x tests/test_f_grnd.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    test_f_grnd.x is ready."
		@echo " "

till_regions : yelmo-static tests/test_till_regions.f90
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/test_till_regions.x tests/test_till_regions.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    test_till_regions.x is ready."
		@echo " "

till_scale_reg : yelmo-static tests/test_till_scale_reg.f90
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/test_till_scale_reg.x tests/test_till_scale_reg.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    test_till_scale_reg.x is ready."
		@echo " "

lsf_front : yelmo-static tests/test_lsf_front.f90
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/test_lsf_front.x tests/test_lsf_front.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    test_lsf_front.x is ready."
		@echo " "

ssa_energy_sym : yelmo-static tests/test_ssa_energy_sym.f90
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/test_ssa_energy_sym.x tests/test_ssa_energy_sym.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    test_ssa_energy_sym.x is ready."
		@echo " "

ssa_energy_lr_sym : yelmo-static tests/test_ssa_energy_lr_sym.f90
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/test_ssa_energy_lr_sym.x tests/test_ssa_energy_lr_sym.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    test_ssa_energy_lr_sym.x is ready."
		@echo " "

trough : yelmo-static
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/yelmo_trough.x tests/yelmo_trough.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    yelmo_trough.x is ready."
		@echo " "

mask_ice : yelmo-static
		$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_LIS) -o $(bindir)/yelmo_mask_ice.x tests/yelmo_mask_ice.f90 \
			-L${CURDIR}/libyelmo/include -lyelmo $(LFLAGS)
		@echo " "
		@echo "    yelmo_mask_ice.x is ready."
		@echo " "

check_sim :
		$(FC) $(DFLAGS) $(INC_FESMUTILS) $(FFLAGS) -o ./check_sim.x check_sim.f90 \
			$(LFLAGS)
		@echo " "
		@echo "    check_sim.x is ready."
		@echo " "

.PHONY : usage
usage:
	@echo ""
	@echo "    * USAGE * "
	@echo ""
	@echo " Drivers (libyelmo/bin/, runme alias in brackets):"
	@echo " make initmip     : yelmo_initmip.x     [initmip]    realistic domains (initMIP, spin-up with optimisation)"
	@echo " make benchmarks  : yelmo_benchmarks.x  [benchmarks] EISMINT, HALFAR, BUELER"
	@echo " make mismip      : yelmo_mismip.x      [mismip]     MISMIP3D"
	@echo " make trough      : yelmo_trough.x      [trough]     TROUGH-F17, MISMIP+, SLAB-S06"
	@echo " make calving     : yelmo_calving.x     [calving]    CalvingMIP"
	@echo " make bench       : yelmo_bench.x       [bench]      benchmark protocol (fixtures from tests/bench)"
	@echo " make ismiphom    : yelmo_ismiphom.x    [ismiphom]   ISMIP-HOM"
	@echo " make mask_ice    : yelmo_mask_ice.x    [mask_ice]   MASK_ICE test"
	@echo ""
	@echo " Tests:"
	@echo " make symmetry          : test_symmetry.x (args: <file.nc> [varname] [axis]) symmetry check of an output file"
	@echo " make icetemp           : test_icetemp.x"
	@echo " make enthalpy          : test_enthalpy.x"
	@echo " make variables         : test_variables.x"
	@echo " make ssa_energy        : test_ssa_energy.x"
	@echo " make ssa_energy_sym    : test_ssa_energy_sym.x"
	@echo " make ssa_energy_lr_sym : test_ssa_energy_lr_sym.x"
	@echo " make front_strain      : test_front_strain.x"
	@echo " make lsf_front         : test_lsf_front.x"
	@echo " make f_grnd            : test_f_grnd.x"
	@echo " make till_regions      : test_till_regions.x"
	@echo " make till_scale_reg    : test_till_scale_reg.x"
	@echo " make check_sim         : check_sim.x"
	@echo ""
	@echo " Libraries: yelmo-static, yelmo-shared, yelmo-c"
	@echo " make clean       : removes executables and object files"
	@echo ""

clean:
	rm -f $(bindir)/*.x
	rm -f  *.x gmon.out $(objdir)/*.o $(objdir)/*.mod $(objdir)/*.a $(objdir)/*.so
	rm -rf *.x.dSYM
	rm -f ./git_yelmo.txt
	$(MAKE) -C $(FASTHYDROROOT) clean
	$(MAKE) -C $(ELSAROOT) clean
	$(MAKE) -C $(TRACERROOT) clean


# Experimental
yelmo-shared: $(yelmo_libs) $(yelmo_physics) $(yelmo_base) $(yelmo_tests)
	$(FC) -shared -o $(objdir)/libyelmo.so $(yelmo_libs) $(yelmo_physics) $(yelmo_base) $(yelmo_tests) \
		$(LFLAGS) $(INC_LIS) 
	./check_githash > git_yelmo.txt
	@echo " "
	@echo "    $(objdir)/libyelmo.so is ready."
	@echo " "
