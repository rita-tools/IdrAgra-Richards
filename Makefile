# Used to compile the fortran code into an exe or dll

.PHONY: default all exe dll dist debug cleanall cleanmain cleanlib

APPNAME = idragra_v3
SRCDIR  = src/Fortran
OBJDIR  = obj
RELDIR  = release

FC = gfortran

# Flags (keep your debug/opt logic)
ifdef debug # these flags are used when "debug = 1" is specified, e.g. "make debug=1", "make dll debug=1"
  FFLAGS = -ggdb -O0 -fimplicit-none -Wall -Wline-truncation -Wcharacter-truncation -Waliasing -Wimplicit-interface -Wunused-parameter -fwhole-file -fcheck=all,no-array-temps -std=f2018 -pedantic -fbacktrace -ffree-form -Wsurprising -finit-real=snan -ffpe-trap=invalid,zero,overflow -finit-integer=-999999, -fno-aggressive-loop-optimizations -fprotect-parens -Wextra -Wno-compare-reals -Wmaybe-uninitialized -Wuninitialized
else
  FFLAGS = -O2 -Wall
endif

# Objects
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

APP_EXE = $(RELDIR)/bin/$(APPNAME).exe
DLL     = $(RELDIR)/idragra.dll
IMPLIB  = $(OBJDIR)/libidragra.dll.a

# Ensure dirs exist
$(OBJDIR) $(RELDIR) $(RELDIR)/bin $(RELDIR)/lib:
	mkdir -p $@

# Default & high-level targets
default: all
all: $(APP_EXE)                      # <-- NO recipe here

exe: $(APP_EXE)                      # convenience alias
dll: $(DLL)

# One-shot "clean+build both"
dist: cleanall exe dll

# ---- Compile rules ----

# Special mod_technical (if you have version munging; otherwise remove)
$(OBJDIR)/mod_technical.o: $(SRCDIR)/mod_technical.f90 | $(OBJDIR)
	$(FC) -c -o $@ -J$(OBJDIR) $(FFLAGS) $<

# Generic compile
$(OBJDIR)/%.o: $(SRCDIR)/%.f90 | $(OBJDIR)
	@if [ "$*" != "mod_technical" ]; then \
	  $(FC) -c -o $@ -J$(OBJDIR) $(FFLAGS) $<; \
	else \
	  true; \
	fi

# ---- Link rules ----

# EXE (main compiled separately)
$(APP_EXE): $(APP_OBJS) | $(RELDIR) $(RELDIR)/bin
	$(FC) -c -o $(OBJDIR)/main.o -J$(OBJDIR) $(FFLAGS) -cpp $(SRCDIR)/main.f90
	$(FC) -o $@ $(APP_OBJS) $(OBJDIR)/main.o $(FFLAGS)

# DLL (MinGW)
$(DLL): $(LIB_OBJS) | $(RELDIR) $(RELDIR)/lib
	$(FC) -shared -o $@ $(LIB_OBJS) -Wl,--out-implib,$(IMPLIB) $(FFLAGS)
# or bundle runtimes:
#	$(FC) -shared -o $@ $(LIB_OBJS) -Wl,--out-implib,$(IMPLIB) -static-libgfortran -static-libgcc $(FFLAGS)

# ---- Cleaning ----
cleanall:
	rm -f $(OBJDIR)/*.mod $(OBJDIR)/*.o $(OBJDIR)/*.dll.a \
	      $(RELDIR)/bin/*.exe $(RELDIR)/lib/*.dll

cleanmain:
	rm -f $(OBJDIR)/main.o

cleanlib:
	rm -f $(RELDIR)/lib/*.dll $(OBJDIR)/*.dll.a