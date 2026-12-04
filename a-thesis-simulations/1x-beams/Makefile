# Anchor shared inputs here so cases at any directory depth can include this Makefile.
BEAMS_DIR := $(abspath $(dir $(lastword $(MAKEFILE_LIST))))

# Use the same compiler, MPI, and CUDA dependencies as the installed Gkeyll.
PREFIX ?= ${HOME}/gkylsoft
include $(PREFIX)/gkeyll/share/Makefile

# Keep the equilibrium available when running the executable in a checkpoint directory.
BEAM_PSI_FILE ?= $(abspath $(BEAMS_DIR)/../../generate_efit/lorentzian_R32.geqdsk_psi.gkyl)
INCLUDES += -DGK_POA_BEAM_PSI_FILE='"$(BEAM_PSI_FILE)"'
G0_LIB = -lg0gyrokinetic

sim: Makefile $(BEAMS_DIR)/Makefile $(BEAMS_DIR)/sim.c $(BEAMS_DIR)/../common-header/sim.h $(BEAMS_DIR)/../common-header/poa_restart.h
