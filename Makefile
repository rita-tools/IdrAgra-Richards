# =========================
# Fortran + PyInstaller Makefile
# =========================

.PHONY: default all exe dll dist debug standalone \
        cleanall cleanobj cleandll cleanmain cleanlib \
        bundle bundle-dir cleanbundle \
        everything rebuild buildinfo

APPNAME = idragra_v3_py

# Layout
SRCDIR = src/Fortran
OBJDIR = obj
RELDIR = .

FC = gfortran
CC = gcc
RM := rm -f
RMDIR := rm -rf

# =========================
# Build metadata (single source of truth)
# =========================
GIT_VERSION := $(shell git describe --tags --always --dirty 2>/dev/null || echo unknown)
BUILD_DATE  := $(shell date +"%Y-%m-%d")

# Python build-info module (generated)
PY_BUILDINFO := src/python/build_info.py

# =========================
# Compile / Link flags
# =========================
ifdef debug
  # Debug build
  FFLAGS = -ggdb -O0 -fimplicit-none -Wall -Wline-truncation -Wcharacter-truncation \
           -Waliasing -Wimplicit-interface -Wunused-parameter \
           -fcheck=all,no-array-temps -std=f2018 -pedantic -fbacktrace -ffree-form \
           -Wsurprising -finit-real=snan -ffpe-trap=invalid,zero,overflow \
           -finit-integer=-999999 -fno-aggressive-loop-optimizations -fprotect-parens -fno-inline \
           -Wextra -Wno-compare-reals -Wmaybe-uninitialized -Wuninitialized -g -gdwarf-4
else
  # Release build
  FFLAGS = -O3 -Wall -fopenmp
endif

# Enable preprocessing everywhere (needed for version/date macros)
FFLAGS += -cpp -DIDRAGRA_VERSION=\"$(GIT_VERSION)\" -DIDRAGRA_BUILD_DATE=\"$(BUILD_DATE)\"

# Objects (edit lists as needed)
FILES = mod_logger mod_technical mod_utility mod_spacetime mod_settings mod_cell mod_water_network \
        mod_soil mod_databases mod_weather mod_expression_parser mod_decision_tables mod_crop \
        mod_runoff mod_et mod_richards mod_irrigation mod_pond mod_initialization \
        mod_output mod_solve_balance mod_loop

LIB_FILES = mod_logger mod_technical mod_utility mod_spacetime mod_settings mod_cell mod_water_network \
            mod_databases mod_soil mod_weather mod_expression_parser mod_decision_tables mod_crop \
            mod_output mod_runoff mod_et mod_richards mod_irrigation mod_pond \
            mod_solve_balance mod_loop mod_initialization mod_interop

STANDALONE_FILES = mod_logger mod_technical mod_utility mod_spacetime mod_settings mod_cell mod_water_network \
                   mod_databases mod_soil mod_weather mod_expression_parser mod_decision_tables mod_crop \
                   mod_runoff mod_et mod_richards mod_irrigation mod_pond mod_output \
                   mod_solve_balance mod_loop mod_initialization

APP_OBJS = $(patsubst %, $(OBJDIR)/%.o, $(FILES))
LIB_OBJS = $(patsubst %, $(OBJDIR)/%.o, $(LIB_FILES))
STANDALONE_OBJS = $(patsubst %, $(OBJDIR)/%.o, $(STANDALONE_FILES))

# Final artefacts
APP_EXE = $(RELDIR)/$(APPNAME).exe
DLL     = $(RELDIR)/idragra.dll
IMPLIB  = $(OBJDIR)/libidragra.dll.a
STANDALONE_EXE = $(RELDIR)/idragra_v3.exe
STANDALONE_SRC = $(SRCDIR)/standalone_main.f90
STANDALONE_OBJ = $(OBJDIR)/standalone_main.o
DIRECTORY_LISTING_OBJ = $(OBJDIR)/directory_listing.o

# Ensure dirs exist
$(OBJDIR) $(RELDIR):
	mkdir -p $@

# =========================
# Build-info generator (Python)
# =========================
buildinfo:
	@mkdir -p $(dir $(PY_BUILDINFO))
	@printf "__version__ = '%s'\n__build_date__ = '%s'\n" "$(GIT_VERSION)" "$(BUILD_DATE)" > $(PY_BUILDINFO)
	@echo "Wrote $(PY_BUILDINFO) (version=$(GIT_VERSION), build=$(BUILD_DATE))"

# =========================
# Default / high level
# =========================
default: all
all: $(DLL)  ## build the DLL by default (EXE optional)

exe: buildinfo $(APP_EXE)
standalone: buildinfo $(STANDALONE_EXE)
dll: buildinfo $(DLL)

# One-shot Fortran: clean + exe + dll (no bundling)
dist: cleanall exe standalone dll

# =========================
# Compile rules
# =========================

# Special mod_technical (if you actually generate/munge it; else remove this rule)
$(OBJDIR)/mod_technical.o: $(SRCDIR)/mod_technical.f90 | $(OBJDIR)
	$(FC) -c -o $@ -J$(OBJDIR) $(FFLAGS) $<

# Generic compile
$(OBJDIR)/%.o: $(SRCDIR)/%.f90 | $(OBJDIR)
	$(FC) -c -o $@ -J$(OBJDIR) $(FFLAGS) $<

$(DIRECTORY_LISTING_OBJ): src/C/directory_listing.c | $(OBJDIR)
	$(CC) -c -o $@ $<

# =========================
# Link rules (Fortran)
# =========================

# Optional EXE from your Fortran main (lands in RELDIR)
$(APP_EXE): $(APP_OBJS) $(DIRECTORY_LISTING_OBJ) | $(OBJDIR)
	$(FC) -c -o $(OBJDIR)/main.o -J$(OBJDIR) $(FFLAGS) $(SRCDIR)/main.f90
	$(FC) -o $@ $(APP_OBJS) $(OBJDIR)/main.o $(DIRECTORY_LISTING_OBJ) $(FFLAGS) \
	      -static-libgfortran -static-libquadmath -static-libgcc

$(STANDALONE_EXE): $(STANDALONE_OBJS) $(STANDALONE_SRC) $(DIRECTORY_LISTING_OBJ) | $(OBJDIR)
	$(FC) -c -o $(STANDALONE_OBJ) -J$(OBJDIR) $(FFLAGS) $(STANDALONE_SRC)
	$(FC) -o $@ $(STANDALONE_OBJS) $(STANDALONE_OBJ) $(DIRECTORY_LISTING_OBJ) $(FFLAGS) \
	      -static-libgfortran -static-libquadmath -static-libgcc

# DLL (lands in RELDIR)
$(DLL): $(LIB_OBJS) $(DIRECTORY_LISTING_OBJ) | $(OBJDIR)
	$(FC) -shared -o $@ $(LIB_OBJS) $(DIRECTORY_LISTING_OBJ) -Wl,--out-implib,$(IMPLIB) $(FFLAGS) \
	      -static-libgfortran -static-libquadmath -static-libgcc

# =========================
# Cleaning
# =========================
cleanobj:
	$(RM) $(OBJDIR)/*.mod $(OBJDIR)/*.o
	$(RM) ./mod_*.mod ./mod_*.o ./main.o

cleandll:
	$(RM) $(DLL) $(IMPLIB)

cleanmain:
	$(RM) $(OBJDIR)/main.o $(APP_EXE) $(STANDALONE_OBJ) $(STANDALONE_EXE)

cleanlib: cleandll  ## kept for compatibility

cleanall: cleanobj cleandll cleanmain cleanbundle
	$(RM) ./idragra.dll ./$(APPNAME).exe ./idragra_v3.exe ./IdrAgraRunner.exe
	$(RM) $(PY_BUILDINFO)

# =========================
# PyInstaller bundling
# =========================

# Use pixi's Python / env for bundling
PYI        := pixi run python -m PyInstaller
PYM6_RES   := $(shell pixi run python -c "import pymf6, pathlib; print((pathlib.Path(pymf6.__file__).resolve().parent / 'resources'))")
PYI_NAME   := IdrAgraRunner
PYI_ENTRY  := src/python/parent.py
PYI_DIST   := .
PYI_WORK   := build/pyi
PYI_SPEC   := build/pyi
PYI_PATHS  := $(CURDIR)/src/python
PYI_DLLABS := $(CURDIR)/idragra.dll
MINGW_BIN  := C:/msys64/mingw64/bin
PYI_WINPTHREADABS := $(MINGW_BIN)/libwinpthread-1.dll

# One-file EXE next to your DLL, bundling the DLL and worker.py as data.
bundle: buildinfo $(DLL)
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

bundle-dir: buildinfo $(DLL)
	$(PYI) -y --onedir --console $(PYI_ENTRY) \
		-n $(PYI_NAME) \
		--distpath $(PYI_DIST) --workpath $(PYI_WORK) --specpath $(PYI_SPEC) \
		--paths "$(PYI_PATHS)" \
		--add-binary="$(PYI_DLLABS):." \
		--add-binary="$(PYI_WINPTHREADABS):."

# Clean PyInstaller artifacts + generated onefile exe
cleanbundle:
	$(RMDIR) build/pyi
	$(RM)  $(PYI_DIST)/$(PYI_NAME).exe

# =========================
# Everything (chain)
# =========================
# Build DLL + onefile EXE using existing caches
everything: dll bundle
