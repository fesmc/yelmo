# Shared build configuration for yelmo (dependency wiring).
#
# Loaded *after* the compiler and machine fragments (configme assembles them in
# the order: compiler -> machine -> netCDF -> common). This file references
# variables those provide: FFLAGS / FFLAGS_OPENMP (compiler) and LIB_NC
# (machine or auto-detected netCDF).

# Dependency paths (serial build by default).
FESMUTILSROOT = fesm-utils
FESMUTILSLIBDIR = ${FESMUTILSROOT}/include-serial
INC_FESMUTILS = -I${FESMUTILSLIBDIR}
LIB_FESMUTILS = -L${FESMUTILSLIBDIR} -lfesmutils

# LIS: optional linear solver library (make lis=1, defines USE_LIS for
# yelmo.lin_solver = "lis"). The default solvers are fesm-utils' fesm_linsolve.
LISROOT = fesm-utils/lis/lis-serial
INC_LIS = -I${LISROOT}/include
LIB_LIS = -L${LISROOT}/lib/ -llis

# FastHydrology: subglacial hydrology library. Built in-tree as a sibling
# checkout (yelmo/FastHydrology), exposing module/lib under include/. The
# directory casing matches the upstream repo and what `configme install`
# creates as the link target.
FASTHYDROROOT = FastHydrology
INC_FASTHYDRO = -I${FASTHYDROROOT}/include
LIB_FASTHYDRO = -L${FASTHYDROROOT}/include -lfasthydro

# elsa: englacial layer-tracing model, a passive-tracer backend for %trc. Built
# in-tree as a sibling checkout (yelmo/elsa), exposing module/lib under
# libelsa/include/. Directory casing matches the upstream repo and the link
# target `configme install` creates.
ELSAROOT = elsa
INC_ELSA = -I${ELSAROOT}/libelsa/include
LIB_ELSA = -L${ELSAROOT}/libelsa/include -lelsa

# tracer: Lagrangian particle-tracing model, a passive-tracer backend for %trc.
# Built in-tree as a sibling checkout (yelmo/tracer), exposing module/lib under
# libtracer/include/.
TRACERROOT = tracer
INC_TRACER = -I${TRACERROOT}/libtracer/include
LIB_TRACER = -L${TRACERROOT}/libtracer/include -ltracer

# FFTW: required transitively by FastHydrology. Built by fesm-utils into a
# sibling tree; swapped to the OpenMP variant in the openmp block below.
FFTWROOT = fesm-utils/fftw/fftw-serial
INC_FFTW = -I${FFTWROOT}/include
LIB_FFTW = -L${FFTWROOT}/lib -lfftw3 -lm

# PETSc is an optional linear solver (enabled with `make petsc=1`). It is not
# managed by configme: PETSCROOT / PETSC_DIR are site-specific — set PETSC_DIR
# in the environment, or override PETSCROOT here for your machine.
PETSCROOT = /opt/local/lib/petsc
INC_PETSC = -I $(PETSC_DIR)/include
LIB_PETSC = -L${PETSC_DIR}/lib -lpetsc

# OpenMP build (make openmp=1): swap the serial dependency builds for their
# OpenMP variants and append the compiler's OpenMP flag (FFLAGS_OPENMP, set in
# the compiler fragment).
ifeq ($(openmp), 1)
    FESMUTILSLIBDIR = ${FESMUTILSROOT}/include-omp

    LISROOT = fesm-utils/lis/lis-omp
    INC_LIS = -I${LISROOT}/include
    LIB_LIS = -L${LISROOT}/lib/ -llis

    FFTWROOT = fesm-utils/fftw/fftw-omp
    INC_FFTW = -I${FFTWROOT}/include
    LIB_FFTW = -L${FFTWROOT}/lib -lfftw3_omp -lfftw3 -lm

    FFLAGS += $(FFLAGS_OPENMP)
endif

# Position-independent code (make pic=1): needed to link objects into a shared
# library on Linux, e.g. yelmo-c for the C API. Passed on to the in-tree deps;
# fesm-utils (incl. LIS/FFTW) must be built with pic=1 too.
ifeq ($(pic), 1)
    FFLAGS += -fPIC
endif

# Optional linear solver libraries: LIS (lis=1) and PETSc (petsc=1).
INC_LINEAR =
LIB_LINEAR =
ifeq ($(lis), 1)
    INC_LINEAR += $(INC_LIS)
    LIB_LINEAR += $(LIB_LIS)
    FFLAGS     += -DUSE_LIS
endif
ifeq ($(petsc), 1)
    INC_LINEAR += $(INC_PETSC)
    LIB_LINEAR += $(LIB_PETSC)
endif

# Extra link flags. -Wl,-zmuldefs works around duplicate symbols in the static
# deps (the default on Linux). A machine fragment can disable it by setting
# `LFLAGS_EXTRA =` (macOS ld rejects -zmuldefs, so the macbook fragment does).
LFLAGS_EXTRA ?= -Wl,-zmuldefs

# Static archives in dependency order: FastHydrology uses fesm-utils, so it
# comes before it (GNU ld resolves symbols left to right).
LFLAGS = $(LIB_NC) $(LIB_ELSA) $(LIB_TRACER) $(LIB_FASTHYDRO) $(LIB_FESMUTILS) $(LIB_FFTW) $(LIB_LINEAR) $(LFLAGS_EXTRA)
