# Texture2Par command-line build for GNU Fortran (gfortran) using GNU make.
#
# The source lists and module dependencies mirror ../build_ifx/makefile; keep
# them in sync when files are added there.
#
# On Windows, build from an MSYS2 UCRT64 shell (or put C:\msys64\ucrt64\bin and
# C:\msys64\usr\bin on PATH), from this directory:
#
#   make            # release build -> ../bin/Texture2Par_gfortran.exe
#   make CFG=debug  # -O0 -g -fcheck=all, FP traps -> ../bin/Texture2Par_gfortran_debug.exe
#   make rebuild    # clean + build for the current CFG
#
# The executable is linked statically, so it runs without the MSYS2 DLLs.

FC = gfortran
AR = ar
WINDRES = windres
CFG ?= release

ifeq ($(OS),Windows_NT)
  EXEEXT := .exe
else
  EXEEXT :=
endif

# FPE=0 turns off floating-point exception traps in the debug build.
FPE ?= 1
ifeq ($(FPE),1)
  FPEFLAGS := -ffpe-trap=invalid,zero,overflow -finit-real=snan
else
  FPEFLAGS :=
endif

ifeq ($(CFG),debug)
  BUILDDIR := build/debug
  OPTFLAGS := -O0 -g -fcheck=all,no-array-temps -fbacktrace $(FPEFLAGS) -Wall -Wno-unused-dummy-argument -Wno-unused-variable -Wno-conversion
  LIB_OPTFLAGS := -O0 -g -fbacktrace
  PROGNAME := Texture2Par_gfortran_debug
else
  BUILDDIR := build/release
  OPTFLAGS := -O2 -fbacktrace
  LIB_OPTFLAGS := -O2
  PROGNAME := Texture2Par_gfortran
endif

OBJDIR := $(BUILDDIR)/obj
KRIGOBJDIR := $(BUILDDIR)/obj/libkriging
MODDIR := $(BUILDDIR)/mod
FLIBMODDIR := $(MODDIR)/flibs
KRIGMODDIR := $(MODDIR)/libkriging
MFUSGMODDIR := $(MODDIR)/mfUSGLib
T2PMODDIR := $(MODDIR)/Texture2Par
LIBDIR := $(BUILDDIR)/lib
BINDIR := ../bin
PROGRAM := $(BINDIR)/$(PROGNAME)$(EXEEXT)
FLIB_LIB := $(LIBDIR)/libflibs.a
MFUSG_LIB := $(LIBDIR)/libmfUSGLib.a
KRIG_LIB := $(LIBDIR)/libkriging.a
FLIB_DEP = $(objflibs)

LIBS := $(FLIB_LIB) $(MFUSG_LIB) $(KRIG_LIB)

FLIBDIR := ../src/Libraries/flibs/src/strings
MFUSGDIR := ../src/Libraries/mfUSGLib
MFUSG2018DIR := ../src/Libraries/mfUSGLib/Jan_23_2018
KRIGDIR := ../src/Libraries/libkriging
SRCDIR := ../src
ROOTDIR := ..

VPATH := $(FLIBDIR) $(MFUSGDIR) $(MFUSG2018DIR) $(SRCDIR) $(ROOTDIR)

# /real-size:64 in ifx promotes default REAL but leaves DOUBLE PRECISION at 8 bytes.
REAL8 := -fdefault-real-8 -fdefault-double-8
COMMON := -ffree-line-length-none

FLIB_FFLAGS := -cpp $(COMMON) -J$(FLIBMODDIR) -I$(FLIBMODDIR) -I$(FLIBDIR) $(LIB_OPTFLAGS)
MFUSG_FFLAGS := $(COMMON) -J$(MFUSGMODDIR) -I$(MFUSGMODDIR) $(LIB_OPTFLAGS)
KRIG_FFLAGS := -cpp $(COMMON) -J$(KRIGMODDIR) -I$(KRIGMODDIR) -I$(KRIGDIR) $(LIB_OPTFLAGS) $(REAL8) -fopenmp -DKRIGEKIT_HCACHE_SLOTS=256
T2P_FFLAGS := -cpp $(COMMON) -J$(T2PMODDIR) -I$(T2PMODDIR) -I$(FLIBMODDIR) -I$(MFUSGMODDIR) -I$(KRIGMODDIR) -I$(FLIBDIR) $(OPTFLAGS) $(REAL8)
LDFLAGS := -static -fopenmp

flibs := \
    m_vstring.f90 \
    m_vstringlist.F90

mfusg := \
    sparse.f \
    mf_fpath.f90 \
    pmmodule_usg.f90 \
    xmdlib_2.f \
    gmodules.f \
    gwf2fhb7u1.f \
    gwf2ghb7u1.f \
    pcgu7.f \
    gwf2mnw17.f \
    gwf2hfb7u1.f \
    gwf2sub7u1.f \
    gwf2str7u1.f \
    ppcgu1.f \
    gwf2wel7u1.f \
    gwf2chd7u1.f \
    gwf2QRT8u.f \
    gwf2mnw27.f \
    gwf2dpf1u1.f \
    xmd.f \
    gwf2drt8u.f \
    glo2p3du1.f \
    lak_gag_sfr_modules.f \
    gwf2riv7u1.f \
    disu2gncn1.f \
    gwf2drn7u1.f \
    glo2sgbu1.f \
    tvmu1.f \
    glo2btnu1.f \
    gwf2ets8u1.f \
    gwf2rch8u1.f \
    tvmu2.f \
    gwt2dptu1.f \
    gwf2evt8u1.f \
    density.f \
    gwt2bndsu1.f \
    utl7u1.f \
    cln2basu1.f \
    gwf2basu1.f \
    glo2sms-u1.f \
    gwf2sfr7u1.f \
    cln2props1.f \
    parutl7.f \
    gwf2gag7u1.f \
    disu2gncb1.f \
    gwf2bcf-lpf-u1.f \
    gwf2lak7u1.f \
    mf_t2p.f90 \
    glo2basu1.f

# Native Fortran libkriging core.  C API wrappers are intentionally excluded.
libkriging := \
    common.f90 \
    kriging_err.f90 \
    progress_bar.F90 \
    gaussian_quadrature.f90 \
    solver.f90 \
    lapack.f \
    utils.F90 \
    rotation.f90 \
    vgmfunc.f90 \
    nscore.f90 \
    kdtree2_maxidx.f90 \
    variogram.f90 \
    variogram_st.f90 \
    kriging_base.F90 \
    kriging.F90 \
    kriging_indicator.F90 \
    kriging_st.F90

t2p2 := \
    Tools.f90 \
    InterpolationTypes.f90 \
    ColMap.f90 \
    version.f90 \
    fpath.f90 \
    Lists.f90 \
    Str_Module.f90 \
    time.f90 \
    cellblocks.f90 \
    FileIO.f90 \
    global.f90 \
    ErrorHandler.f90 \
    Options.f90 \
    variogram.f90 \
    VariogramChecks.f90 \
    LibKrigingAdapter.f90 \
    weights.f90 \
    data_transformer.f90 \
    GridKDTree.f90 \
    Grid.f90 \
    Categories.f90 \
    DataSets.f90 \
    Interpolators.f90 \
    KrigingBase.f90 \
    write_fmodel.f90 \
    PilotPoints.f90 \
    InterpolationPackers.f90 \
    LibKrigingInterpolator.f90 \
    FlowModel.f90 \
    subsidence_funcs.f90 \
    T2P.f90 \
    Read_Main_Input.f90 \
    t2p_log.f90 \
    Read_Datasets.f90 \
    Texture2Par.f90


objflibs := $(addprefix $(OBJDIR)/,$(addsuffix .o,$(basename $(flibs))))
objmfusg := $(addprefix $(OBJDIR)/,$(addsuffix .o,$(basename $(mfusg))))
objkriging := $(addprefix $(KRIGOBJDIR)/,$(addsuffix .o,$(basename $(libkriging))))
objt2p := $(addprefix $(OBJDIR)/,$(addsuffix .o,$(basename $(t2p2))))
$(objflibs): FFLAGS := $(FLIB_FFLAGS)
$(objmfusg): FFLAGS := $(MFUSG_FFLAGS)
$(objt2p): FFLAGS := $(T2P_FFLAGS)

ifeq ($(OS),Windows_NT)
  resources := $(OBJDIR)/T2P.res.o
else
  resources :=
endif

.PHONY: all release debug dirs clean rebuild

all: dirs $(PROGRAM)

release:
	$(MAKE) -f makefile CFG=release all

debug:
	$(MAKE) -f makefile CFG=debug all

rebuild:
	$(MAKE) -f makefile CFG=$(CFG) clean
	$(MAKE) -f makefile CFG=$(CFG) all

dirs:
	@mkdir -p $(OBJDIR) $(KRIGOBJDIR) $(FLIBMODDIR) $(KRIGMODDIR) $(MFUSGMODDIR) $(T2PMODDIR) $(LIBDIR) $(BINDIR)

$(PROGRAM): $(objt2p) $(LIBS) $(resources) | dirs
	$(FC) $(LDFLAGS) -o $@ $(objt2p) $(resources) -Wl,--start-group $(LIBS) -Wl,--end-group

$(FLIB_LIB): $(objflibs) | dirs
	rm -f $@ && $(AR) rcs $@ $^

$(MFUSG_LIB): $(objmfusg) | dirs
	rm -f $@ && $(AR) rcs $@ $^

$(KRIG_LIB): $(objkriging) | dirs
	rm -f $@ && $(AR) rcs $@ $^

$(OBJDIR)/T2P.res.o: $(SRCDIR)/T2P.rc $(SRCDIR)/resource.h $(SRCDIR)/T2P.ico | dirs
	$(WINDRES) -I$(SRCDIR) -O coff -o $@ $<

$(OBJDIR)/m_vstring.o: m_vstring.f90 | dirs
	$(FC) $(FLIB_FFLAGS) -c -o $@ $<

$(OBJDIR)/m_vstringlist.o: m_vstringlist.F90 $(OBJDIR)/m_vstring.o | dirs
	$(FC) $(FLIB_FFLAGS) -c -o $@ $<

$(KRIGOBJDIR)/%.o: $(KRIGDIR)/%.f90 makefile | dirs
	$(FC) $(KRIG_FFLAGS) -c -o $@ $<

$(KRIGOBJDIR)/%.o: $(KRIGDIR)/%.F90 makefile | dirs
	$(FC) $(KRIG_FFLAGS) -c -o $@ $<

$(KRIGOBJDIR)/%.o: $(KRIGDIR)/%.f makefile | dirs
	$(FC) $(KRIG_FFLAGS) -c -o $@ $<

$(OBJDIR)/%.o: %.f90 | dirs
	$(FC) $(FFLAGS) -c -o $@ $<

$(OBJDIR)/%.o: %.F90 | dirs
	$(FC) $(FFLAGS) -c -o $@ $<

$(OBJDIR)/%.o: %.f | dirs
	$(FC) $(FFLAGS) -c -o $@ $<

clean:
	rm -rf $(BUILDDIR) $(PROGRAM)

# Module-level prerequisites. The object list above is intentionally ordered
# for clean builds; these dependencies cover normal incremental GNU make builds.
$(OBJDIR)/xmd.o: $(OBJDIR)/xmdlib_2.o $(OBJDIR)/gmodules.o
$(OBJDIR)/ppcgu1.o: $(OBJDIR)/pmmodule_usg.o
$(OBJDIR)/glo2p3du1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/gwf2QRT8u.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/gwf2str7u1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/gwf2drt8u.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/gwf2dpf1u1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/gwf2wel7u1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/tvmu2.o: $(OBJDIR)/gmodules.o $(OBJDIR)/lak_gag_sfr_modules.o $(OBJDIR)/gwf2dpf1u1.o
$(OBJDIR)/gwf2hfb7u1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/glo2sgbu1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/disu2gncn1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/tvmu1.o: $(OBJDIR)/gmodules.o $(OBJDIR)/lak_gag_sfr_modules.o $(OBJDIR)/gwf2dpf1u1.o
$(OBJDIR)/gwf2ghb7u1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/gwf2chd7u1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/gwf2fhb7u1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/gwf2sub7u1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/gwf2riv7u1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/gwf2drn7u1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/glo2btnu1.o: $(OBJDIR)/gmodules.o $(OBJDIR)/gwf2dpf1u1.o
$(OBJDIR)/gwf2rch8u1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/gwf2ets8u1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/gwt2dptu1.o: $(OBJDIR)/gmodules.o $(OBJDIR)/gwf2dpf1u1.o
$(OBJDIR)/gwf2evt8u1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/gwt2bndsu1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/gwf2basu1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/glo2sms-u1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/gwf2lak7u1.o: $(OBJDIR)/gmodules.o $(OBJDIR)/lak_gag_sfr_modules.o
$(OBJDIR)/gwf2gag7u1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/gwf2bcf-lpf-u1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/glo2basu1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/gwf2sfr7u1.o: $(OBJDIR)/gmodules.o $(OBJDIR)/lak_gag_sfr_modules.o
$(OBJDIR)/parutl7.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/utl7u1.o: $(OBJDIR)/gmodules.o
$(OBJDIR)/mf_t2p.o: $(OBJDIR)/mf_fpath.o $(OBJDIR)/gmodules.o

# libkriging module prerequisites.  These also make parallel builds safe.
$(KRIGOBJDIR)/utils.o: $(KRIGOBJDIR)/common.o $(KRIGOBJDIR)/kriging_err.o
$(KRIGOBJDIR)/rotation.o: $(KRIGOBJDIR)/common.o
$(KRIGOBJDIR)/vgmfunc.o: $(KRIGOBJDIR)/common.o $(KRIGOBJDIR)/utils.o $(KRIGOBJDIR)/kriging_err.o
$(KRIGOBJDIR)/nscore.o: $(KRIGOBJDIR)/kriging_err.o
$(KRIGOBJDIR)/kdtree2_maxidx.o: $(KRIGOBJDIR)/kriging_err.o
$(KRIGOBJDIR)/variogram.o: $(KRIGOBJDIR)/common.o $(KRIGOBJDIR)/kriging_err.o $(KRIGOBJDIR)/vgmfunc.o $(KRIGOBJDIR)/rotation.o
$(KRIGOBJDIR)/variogram_st.o: $(KRIGOBJDIR)/kriging_err.o $(KRIGOBJDIR)/variogram.o $(KRIGOBJDIR)/vgmfunc.o
$(KRIGOBJDIR)/kriging_base.o: $(KRIGOBJDIR)/common.o $(KRIGOBJDIR)/kriging_err.o $(KRIGOBJDIR)/progress_bar.o $(KRIGOBJDIR)/utils.o $(KRIGOBJDIR)/gaussian_quadrature.o $(KRIGOBJDIR)/kdtree2_maxidx.o $(KRIGOBJDIR)/nscore.o $(KRIGOBJDIR)/solver.o
$(KRIGOBJDIR)/kriging.o: $(KRIGOBJDIR)/common.o $(KRIGOBJDIR)/kriging_err.o $(KRIGOBJDIR)/utils.o $(KRIGOBJDIR)/progress_bar.o $(KRIGOBJDIR)/rotation.o $(KRIGOBJDIR)/variogram.o $(KRIGOBJDIR)/kdtree2_maxidx.o $(KRIGOBJDIR)/kriging_base.o $(KRIGDIR)/cov_dispatch.fh
$(KRIGOBJDIR)/kriging_indicator.o: $(KRIGOBJDIR)/kriging.o $(KRIGOBJDIR)/kriging_base.o $(KRIGOBJDIR)/utils.o $(KRIGOBJDIR)/kriging_err.o
$(KRIGOBJDIR)/kriging_st.o: $(KRIGOBJDIR)/common.o $(KRIGOBJDIR)/kriging_err.o $(KRIGOBJDIR)/utils.o $(KRIGOBJDIR)/rotation.o $(KRIGOBJDIR)/variogram_st.o $(KRIGOBJDIR)/vgmfunc.o $(KRIGOBJDIR)/kdtree2_maxidx.o $(KRIGOBJDIR)/kriging_base.o $(KRIGDIR)/cov_dispatch.fh

$(OBJDIR)/FileIO.o: $(OBJDIR)/Str_Module.o $(FLIB_DEP) $(OBJDIR)/Lists.o
$(OBJDIR)/global.o: $(OBJDIR)/FileIO.o
$(OBJDIR)/ErrorHandler.o: $(OBJDIR)/global.o $(FLIB_DEP)
$(OBJDIR)/variogram.o: $(OBJDIR)/global.o $(OBJDIR)/FileIO.o $(FLIB_DEP) $(OBJDIR)/ErrorHandler.o
$(OBJDIR)/VariogramChecks.o: $(OBJDIR)/variogram.o $(OBJDIR)/ErrorHandler.o $(FLIB_DEP) $(KRIG_LIB)
$(OBJDIR)/data_transformer.o: $(FLIB_DEP) $(OBJDIR)/ErrorHandler.o
$(OBJDIR)/Sparse_Symmetric.o: $(OBJDIR)/ErrorHandler.o
$(OBJDIR)/Categories.o: $(FLIB_DEP) $(OBJDIR)/FileIO.o $(OBJDIR)/ErrorHandler.o
$(OBJDIR)/GridKDTree.o: $(KRIGOBJDIR)/kdtree2_maxidx.o
$(OBJDIR)/Grid.o: $(OBJDIR)/cellblocks.o $(OBJDIR)/ErrorHandler.o $(OBJDIR)/GridKDTree.o
$(OBJDIR)/DataSets.o: $(OBJDIR)/global.o $(OBJDIR)/Grid.o $(OBJDIR)/Categories.o
$(OBJDIR)/weights.o: $(OBJDIR)/FileIO.o $(OBJDIR)/ErrorHandler.o
$(OBJDIR)/PilotPoints.o: $(OBJDIR)/DataSets.o $(OBJDIR)/global.o $(OBJDIR)/Grid.o $(FLIB_DEP) $(OBJDIR)/FileIO.o $(OBJDIR)/ErrorHandler.o
$(OBJDIR)/InterpolationPackers.o: $(OBJDIR)/InterpolationTypes.o $(OBJDIR)/DataSets.o $(OBJDIR)/Grid.o $(OBJDIR)/PilotPoints.o $(OBJDIR)/Categories.o $(OBJDIR)/global.o $(OBJDIR)/ErrorHandler.o
$(OBJDIR)/LibKrigingAdapter.o: $(OBJDIR)/InterpolationTypes.o $(OBJDIR)/variogram.o $(OBJDIR)/ErrorHandler.o $(KRIG_LIB)
$(OBJDIR)/Options.o: $(OBJDIR)/global.o $(OBJDIR)/FileIO.o $(FLIB_DEP) $(OBJDIR)/ErrorHandler.o $(OBJDIR)/Tools.o
$(OBJDIR)/write_fmodel.o: $(OBJDIR)/ErrorHandler.o $(OBJDIR)/FileIO.o $(OBJDIR)/DataSets.o $(MFUSG_LIB)
$(OBJDIR)/Interpolators.o: $(OBJDIR)/global.o $(OBJDIR)/weights.o $(OBJDIR)/Grid.o $(OBJDIR)/DataSets.o $(OBJDIR)/ErrorHandler.o $(OBJDIR)/Options.o $(OBJDIR)/InterpolationTypes.o $(OBJDIR)/variogram.o $(OBJDIR)/Categories.o
$(OBJDIR)/KrigingBase.o: $(OBJDIR)/global.o $(OBJDIR)/Interpolators.o $(OBJDIR)/variogram.o $(OBJDIR)/VariogramChecks.o $(OBJDIR)/Options.o $(OBJDIR)/ErrorHandler.o $(OBJDIR)/FileIO.o $(FLIB_DEP)
$(OBJDIR)/LibKrigingInterpolator.o: $(OBJDIR)/KrigingBase.o $(OBJDIR)/DataSets.o $(OBJDIR)/Grid.o $(OBJDIR)/Options.o $(OBJDIR)/InterpolationTypes.o $(OBJDIR)/InterpolationPackers.o $(OBJDIR)/LibKrigingAdapter.o $(OBJDIR)/ErrorHandler.o $(OBJDIR)/global.o
$(OBJDIR)/FlowModel.o: $(OBJDIR)/FileIO.o $(OBJDIR)/Grid.o $(OBJDIR)/ErrorHandler.o $(OBJDIR)/Categories.o $(OBJDIR)/Options.o $(OBJDIR)/cellblocks.o $(OBJDIR)/global.o $(OBJDIR)/DataSets.o $(OBJDIR)/fpath.o $(OBJDIR)/Interpolators.o $(OBJDIR)/write_fmodel.o $(MFUSG_LIB)
$(OBJDIR)/subsidence_funcs.o: $(OBJDIR)/global.o $(OBJDIR)/DataSets.o $(OBJDIR)/Interpolators.o $(OBJDIR)/variogram.o $(OBJDIR)/Options.o $(OBJDIR)/ErrorHandler.o $(OBJDIR)/Grid.o
$(OBJDIR)/T2P.o: $(OBJDIR)/global.o $(FLIB_DEP) $(OBJDIR)/ErrorHandler.o $(OBJDIR)/Options.o $(OBJDIR)/DataSets.o $(OBJDIR)/FlowModel.o $(OBJDIR)/PilotPoints.o $(OBJDIR)/Interpolators.o $(OBJDIR)/KrigingBase.o $(OBJDIR)/LibKrigingInterpolator.o $(OBJDIR)/Categories.o $(OBJDIR)/variogram.o $(OBJDIR)/VariogramChecks.o $(OBJDIR)/Grid.o $(OBJDIR)/subsidence_funcs.o $(OBJDIR)/ColMap.o
$(OBJDIR)/t2p_log.o: $(OBJDIR)/FileIO.o $(OBJDIR)/version.o $(OBJDIR)/time.o $(OBJDIR)/T2P.o $(OBJDIR)/ColMap.o $(OBJDIR)/ErrorHandler.o $(FLIB_DEP)
$(OBJDIR)/Read_Datasets.o: $(OBJDIR)/global.o $(OBJDIR)/T2P.o $(OBJDIR)/Str_Module.o $(FLIB_DEP) $(OBJDIR)/FileIO.o $(OBJDIR)/ErrorHandler.o $(OBJDIR)/Grid.o $(OBJDIR)/data_transformer.o $(OBJDIR)/subsidence_funcs.o $(OBJDIR)/t2p_log.o $(OBJDIR)/ColMap.o
$(OBJDIR)/Read_Main_Input.o: $(OBJDIR)/T2P.o $(FLIB_DEP) $(OBJDIR)/FileIO.o $(OBJDIR)/ErrorHandler.o $(OBJDIR)/FlowModel.o $(OBJDIR)/ColMap.o $(OBJDIR)/variogram.o $(OBJDIR)/KrigingBase.o $(OBJDIR)/Tools.o $(OBJDIR)/PilotPoints.o $(OBJDIR)/global.o $(OBJDIR)/subsidence_funcs.o
$(OBJDIR)/Texture2Par.o: $(OBJDIR)/global.o $(OBJDIR)/version.o $(OBJDIR)/T2P.o $(OBJDIR)/FileIO.o $(OBJDIR)/Read_Main_Input.o $(OBJDIR)/t2p_log.o $(OBJDIR)/ErrorHandler.o $(OBJDIR)/Read_Datasets.o
