# =========================
# Fortran + PyInstaller Makefile
# =========================

.PHONY: default all exe dll dist debug \
        cleanall cleanobj cleandll cleanmain cleanlib \
        bundle bundle-dir cleanbundle \
        everything rebuild

APPNAME = idragra_v3

# Layout
SRCDIR = src/Fortran
OBJDIR = obj
RELDIR = .

FC = gfortran
RM := rm -f
RMDIR := rm -rf

# =========================
# Compile / Link flags
# =========================
ifdef debug
  # Debug build
  FFLAGS = -ggdb -O0 -fimplicit-none -Wall -Wline-truncation -Wcharacter-truncation \
           -Waliasing -Wimplicit-interface -Wunused-parameter -fwhole-file \
           -fcheck=all,no-array-temps -std=f2018 -pedantic -fbacktrace -ffree-form \
           -Wsurprising -finit-real=snan -ffpe-trap=invalid,zero,overflow \
           -finit-integer=-999999, -fno-aggressive-loop-optimizations -fprotect-parens \
           -Wextra -Wno-compare-reals -Wmaybe-uninitialized -Wuninitialized -g -gdwarf-4
          # -fno-inline -fno-omit-frame-pointer -fno-ipa-cp-clone -fno-lto # <-- suggested for making debugger smoother (appearently not needed! onlt gdwarf-4 is needed)
else
  # Release build
  FFLAGS = -O2 -Wall
endif

# Objects (edit lists as needed)
FILES = mod_logger mod_technical mod_utility mod_spacetime mod_cell mod_settings \
        mod_databases mod_soil mod_weather mod_decision_tables mod_crop \
        mod_runoff mod_et mod_percolation mod_irrigation mod_initialization \
        mod_output mod_solve_balance mod_sim_loop

LIB_FILES = mod_logger mod_technical mod_utility mod_cell mod_spacetime mod_settings \
            mod_databases mod_soil mod_weather mod_decision_tables mod_crop \
            mod_output mod_runoff mod_et mod_percolation mod_irrigation \
            mod_solve_balance mod_interop_init mod_interop_loop mod_interop_end

APP_OBJS = $(patsubst %, $(OBJDIR)/%.o, $(FILES))
LIB_OBJS = $(patsubst %, $(OBJDIR)/%.o, $(LIB_FILES))

# Final artefacts
APP_EXE = $(RELDIR)/$(APPNAME).exe
DLL     = $(RELDIR)/idragra.dll
IMPLIB  = $(OBJDIR)/libidragra.dll.a

# Ensure dirs exist
$(OBJDIR) $(RELDIR):
	mkdir -p $@

# =========================
# Default / high level
# =========================
default: all
all: $(DLL)  ## build the DLL by default (EXE optional)

exe: $(APP_EXE)
dll: $(DLL)

# One-shot Fortran: clean + exe + dll (no bundling)
dist: cleanall exe dll

# =========================
# Compile rules
# =========================

# Special mod_technical (if you actually generate/munge it; else remove this rule)
$(OBJDIR)/mod_technical.o: $(SRCDIR)/mod_technical.f90 | $(OBJDIR)
	$(FC) -c -o $@ -J$(OBJDIR) $(FFLAGS) $<

# Generic compile (no shell if — specific rule above takes mod_technical)
$(OBJDIR)/%.o: $(SRCDIR)/%.f90 | $(OBJDIR)
	$(FC) -c -o $@ -J$(OBJDIR) $(FFLAGS) $<

# =========================
# Link rules (Fortran)
# =========================

# Optional EXE from your Fortran main (lands in RELDIR)
$(APP_EXE): $(APP_OBJS) | $(OBJDIR)
	$(FC) -c -o $(OBJDIR)/main.o -J$(OBJDIR) $(FFLAGS) -cpp $(SRCDIR)/main.f90
	$(FC) -o $@ $(APP_OBJS) $(OBJDIR)/main.o $(FFLAGS) \
	      -static-libgfortran -static-libquadmath -static-libgcc

# DLL (lands in RELDIR)
$(DLL): $(LIB_OBJS) | $(OBJDIR)
	$(FC) -shared -o $@ $(LIB_OBJS) -Wl,--out-implib,$(IMPLIB) $(FFLAGS) \
	      -static-libgfortran -static-libquadmath -static-libgcc

# =========================
# Cleaning
# =========================
cleanobj:
	$(RM) $(OBJDIR)/*.mod $(OBJDIR)/*.o

cleandll:
	$(RM) $(DLL) $(IMPLIB)

cleanmain:
	$(RM) $(OBJDIR)/main.o $(APP_EXE)

cleanlib: cleandll  ## kept for compatibility

cleanall: cleanobj cleandll cleanmain cleanbundle
	$(RM) ./idragra.dll ./$(APPNAME).exe ./IdrAgraRunner.exe

# =========================
# PyInstaller bundling
# =========================

# Use pixi's Python / env for bundling
PYI        := pixi run python -m PyInstaller
PYM6_RES   := $(shell pixi run python -c "import pymf6, pathlib; print((pathlib.Path(pymf6.__file__).resolve().parent / 'resources'))")
PYI_NAME   := IdrAgraRunner
PYI_ENTRY  := src/python/idragra_app/parent.py
PYI_DIST   := .
PYI_WORK   := build/pyi
PYI_SPEC   := build/pyi
PYI_PATHS  := $(CURDIR)/src/python
PYI_DLLABS := $(CURDIR)/idragra.dll
PYI_WORKER := $(CURDIR)/src/python/idragra_app/worker.py

# One-file EXE next to your DLL, bundling the DLL and worker.py as data.
bundle: $(DLL)
	@echo "PYM6_RES = $(PYM6_RES)"
	$(PYI) -y --onefile --console $(PYI_ENTRY) \
		-n $(PYI_NAME) \
		--distpath $(PYI_DIST) --workpath $(PYI_WORK) --specpath $(PYI_SPEC) \
		--paths "$(PYI_PATHS)" \
		--add-binary="$(PYI_DLLABS):." \
		--add-data="$(PYM6_RES):pymf6/resources" \
		--hidden-import=idragra_app.roles.idragra \
		--hidden-import=idragra_app.roles.modflow \
		--hidden-import=cffi

bundle-dir: $(DLL)
	$(PYI) -y --onedir --console $(PYI_ENTRY) \
		-n $(PYI_NAME) \
		--distpath $(PYI_DIST) --workpath $(PYI_WORK) --specpath $(PYI_SPEC) \
		--paths "$(PYI_PATHS)" --hidden-import=idragra_app.worker

# Clean PyInstaller artifacts + generated onefile exe
cleanbundle:
	$(RMDIR) build/pyi
	$(RM)  $(PYI_DIST)/$(PYI_NAME).exe

# =========================
# Everything (chain)
# =========================
# Build DLL + onefile EXE using existing caches
everything: dll bundle