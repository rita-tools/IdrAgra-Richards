# =========================
# Fortran + PyInstaller Makefile
# =========================

.DEFAULT_GOAL := help
.DELETE_ON_ERROR:
.NOTPARALLEL:
.PHONY: help standalone dll package cleanall debug _buildinfo

FC = gfortran
CC = gcc
RM := rm -f
RMDIR := rm -rf

SRCDIR = src/Fortran
OBJDIR = obj
RELDIR = .

# =========================
# Build metadata
# =========================

# Obtain IdrAgra version and current date
ifeq ($(strip $(filter-out help debug,$(MAKECMDGOALS))),) # Help-only invocations should not attempt running shell commands
  GIT_VERSION := unknown
  BUILD_DATE  := unknown
else
  GIT_VERSION := $(shell git describe --tags --always --dirty 2>/dev/null || echo unknown)
  BUILD_DATE  := $(shell date +"%Y-%m-%d")
endif

# Generated Python metadata
PY_BUILDINFO := src/python/build_info.py

# =========================
# Compiler and linker flags
# =========================

ifneq ($(filter debug,$(MAKECMDGOALS)),)
  # Debug build
  FFLAGS = -ggdb -O0 -fimplicit-none -Wall -Wline-truncation -Wcharacter-truncation \
           -Waliasing -Wimplicit-interface -Wunused-parameter \
           -fcheck=all,no-array-temps -std=f2018 -pedantic -fbacktrace -ffree-form \
           -Wsurprising -finit-real=snan -ffpe-trap=invalid,zero,overflow \
           -finit-integer=-999999 -fno-aggressive-loop-optimizations -fprotect-parens -fno-inline \
           -Wextra -Wno-compare-reals -Wmaybe-uninitialized -Wuninitialized -g -gdwarf-4
else
  # Release build
  FFLAGS = -O3 -Wall
endif

# Enable OpenMP and preprocessing in every build.
FFLAGS += -fopenmp -cpp -DIDRAGRA_VERSION=\"$(GIT_VERSION)\" -DIDRAGRA_BUILD_DATE=\"$(BUILD_DATE)\"

# =========================
# Sources and artefacts
# =========================

# Fortran files listed in dependency order
CORE_FILES = mod_logger mod_technical mod_utility mod_spacetime mod_settings mod_cell mod_water_network \
             mod_databases mod_soil mod_weather mod_expression_parser mod_decision_tables mod_crop \
             mod_output mod_runoff mod_et mod_richards mod_irrigation mod_pond \
             mod_solve_balance mod_loop mod_initialization
# Additional files only needed when building the dll or packaged exe
DLL_FILES = $(CORE_FILES) mod_interop

CORE_OBJS = $(patsubst %, $(OBJDIR)/%.o, $(CORE_FILES))
DLL_OBJS = $(patsubst %, $(OBJDIR)/%.o, $(DLL_FILES))

DLL = $(RELDIR)/idragra.dll
DLL_IMPLIB = $(OBJDIR)/libidragra.dll.a
STANDALONE_EXE = $(RELDIR)/IdrAgra_v3_standalone.exe
STANDALONE_SRC = $(SRCDIR)/standalone_main.f90
STANDALONE_OBJ = $(OBJDIR)/standalone_main.o
DIRECTORY_LISTING_OBJ = $(OBJDIR)/directory_listing.o

# =========================
# Packaging configuration
# =========================
PYI := pixi run python -m PyInstaller
PYM6_RES = $(shell pixi run python -c "import pymf6, pathlib; print((pathlib.Path(pymf6.__file__).resolve().parent / 'resources'))")
PYI_NAME := IdrAgra_v3_coupled
PYI_ENTRY := src/python/parent.py
PYI_DIST := .
PYI_WORK := build/pyi
PYI_SPEC := build/pyi
PYI_PATHS := $(CURDIR)/src/python
PYI_DLLABS := $(CURDIR)/idragra.dll
PYI_WINPTHREADABS = $(firstword $(shell where.exe libwinpthread-1.dll))

# =========================
# Public targets
# =========================
HELP_INDENT := $(subst x, ,xx)

help:
	$(info IdrAgra build options:)
	$(info $(HELP_INDENT)make standalone       Build the standalone Fortran executable)
	$(info $(HELP_INDENT)make dll              Build the Fortran DLL)
	$(info $(HELP_INDENT)make package          Build the DLL and packaged Python runner - Pixi required)
	$(info $(HELP_INDENT)make cleanall         Remove all generated build artefacts)
	$(info Add "debug" to a build command for debug flags, e.g. "make dll debug")
	@:

standalone: _buildinfo $(STANDALONE_EXE)
dll: _buildinfo $(DLL)

package: _buildinfo $(DLL)
	@echo "PYM6_RES = $(PYM6_RES)"
	$(PYI) -y --onefile --console $(PYI_ENTRY) \
		-n $(PYI_NAME) \
		--distpath $(PYI_DIST) --workpath $(PYI_WORK) --specpath $(PYI_SPEC) \
		--paths "$(PYI_PATHS)" \
		--add-binary="$(PYI_DLLABS):." \
		--add-binary="$(PYI_WINPTHREADABS):." \
		--add-data="$(PYM6_RES):pymf6/resources" \
		--hidden-import=idragra \
		--hidden-import=modflow \
		--hidden-import=cffi

cleanall:
	$(RM) $(OBJDIR)/*.mod $(OBJDIR)/*.o
	$(RM) ./mod_*.mod ./mod_*.o
	$(RM) $(DLL) $(DLL_IMPLIB) $(STANDALONE_EXE)
	$(RMDIR) build/pyi
	$(RM) ./$(PYI_NAME).exe $(PY_BUILDINFO)
	$(RM) ./idragra_v3.exe ./IdrAgraRunner.exe

debug: $(if $(filter-out debug,$(MAKECMDGOALS)),,help)
	@:

# =========================
# Internal build rules
# =========================
_buildinfo:
	@mkdir -p $(dir $(PY_BUILDINFO))
	@printf "__version__ = '%s'\n__build_date__ = '%s'\n" "$(GIT_VERSION)" "$(BUILD_DATE)" > $(PY_BUILDINFO)
	@echo "Wrote $(PY_BUILDINFO) (version=$(GIT_VERSION), build=$(BUILD_DATE))"

$(OBJDIR) $(RELDIR):
	mkdir -p $@

$(OBJDIR)/%.o: $(SRCDIR)/%.f90 | $(OBJDIR)
	$(FC) -c -o $@ -J$(OBJDIR) $(FFLAGS) $<

$(DIRECTORY_LISTING_OBJ): src/C/directory_listing.c | $(OBJDIR)
	$(CC) -c -o $@ $<

$(STANDALONE_EXE): $(CORE_OBJS) $(STANDALONE_SRC) $(DIRECTORY_LISTING_OBJ) | $(OBJDIR)
	$(FC) -c -o $(STANDALONE_OBJ) -J$(OBJDIR) $(FFLAGS) $(STANDALONE_SRC)
	$(FC) -o $@ $(CORE_OBJS) $(STANDALONE_OBJ) $(DIRECTORY_LISTING_OBJ) $(FFLAGS) \
	      -static-libgfortran -static-libquadmath -static-libgcc

$(DLL): $(DLL_OBJS) $(DIRECTORY_LISTING_OBJ) | $(OBJDIR)
	$(FC) -shared -o $@ $(DLL_OBJS) $(DIRECTORY_LISTING_OBJ) -Wl,--out-implib,$(DLL_IMPLIB) $(FFLAGS) \
	      -static-libgfortran -static-libquadmath -static-libgcc
