.PHONY: default all

default:
	$(MAKE) cleanall
	$(MAKE) $(APPNAME) debug=$(debug)

all: $(APPNAME)

APPNAME = idragra_v3
EXT = .f90
SRCDIR = src
OBJDIR = obj
RELDIR = release

GIT_VERSION := $(shell git describe --abbrev=4 --dirty --always --tags)

# Fortran compiler and flags
FC = gfortran

ifdef debug
	FFLAGS = -ggdb -O0 -fimplicit-none -Wall -Wline-truncation -Wcharacter-truncation -Waliasing -Wimplicit-interface -Wunused-parameter -fwhole-file -fcheck=all,no-array-temps -std=f2018 -pedantic -fbacktrace -ffree-form -Wsurprising -finit-real=snan -ffpe-trap=invalid,zero,overflow -finit-integer=-999999, -fno-aggressive-loop-optimizations -fprotect-parens -Wextra -Wno-compare-reals -Wmaybe-uninitialized -Wuninitialized
else
	FFLAGS = -g -O0 -Wall
endif

# List of file names, without extension, separated by space
FILES = mod_logger mod_technical mod_utility mod_spacetime mod_cell mod_settings mod_databases mod_soil mod_weather mod_decision_tables mod_crop mod_runoff mod_et mod_percolation mod_irrigation mod_initialization mod_output mod_solve_balance mod_sim_loop

#### User, don't touch the following line ####

# Builds the app
# Force removing main.o in order to update program metadata. main is compiled using -cpp to allow compile date/time printing.
$(APPNAME): $(patsubst %, $(OBJDIR)/%.o, $(FILES))
	$(FC) -c -o $(OBJDIR)/main.o -J$(OBJDIR) $(FFLAGS) -cpp -DVERSION=\"$(GIT_VERSION)\" $(SRCDIR)/main.f90
	$(FC) -g -o $(RELDIR)/$(APPNAME).exe $^ $(OBJDIR)/main.o $(FFLAGS)

# The following sets a function that creates makefile rules
# Additionally:
# -o: set path to output
# -J: set path for *.mod

# Special rule for mod_technical.f90 (used to obtain program version from git)
$(OBJDIR)/mod_technical_version.f90: $(SRCDIR)/mod_technical.f90
	sed 's/VERSION = "unknown"/VERSION = "$(GIT_VERSION)"/' $< > $@

$(OBJDIR)/mod_technical.o: $(OBJDIR)/mod_technical_version.f90
	$(FC) -c -o $(OBJDIR)/mod_technical.o -J$(OBJDIR) $(FFLAGS) $(OBJDIR)/mod_technical_version.f90

# Generic rule for all other files
define make-o-rule
$(OBJDIR)/$1.o: $(SRCDIR)/$1.f90
	$(FC) -c -o $(OBJDIR)/$1.o -J$(OBJDIR) $(FFLAGS) $(SRCDIR)/$1.f90
endef

$(foreach element,$(filter-out mod_technical,$(FILES)),\
  $(eval $(call make-o-rule,$(element))))

release:
	$(MAKE) cleanall
	$(MAKE) all

debug:
	$(MAKE) cleanall
	$(MAKE) all debug=1
##### Set the obj folder empty ####
# Cleans complete project
# Call as: make cleanall
.PHONY: cleanall
cleanall:
	rm -f $(OBJDIR)/*.mod $(OBJDIR)/*.o $(RELDIR)/*.exe $(OBJDIR)/mod_technical_version.f90

.PHONY: cleanmain
cleanmain:
	rm -f $(OBJDIR)/main.o