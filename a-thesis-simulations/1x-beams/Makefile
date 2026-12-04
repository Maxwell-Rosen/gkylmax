# Use the same compiler, MPI, and CUDA dependencies as the installed Gkeyll.
PREFIX ?= ${HOME}/gkylsoft
include $(PREFIX)/gkeyll/share/Makefile

# Keep the equilibrium available when running the executable in a checkpoint directory.
BEAM_PSI_FILE ?= $(abspath ../../generate_efit/lorentzian_R32.geqdsk_psi.gkyl)
INCLUDES += -DGK_POA_BEAM_PSI_FILE='"$(BEAM_PSI_FILE)"'
G0_LIB = -lg0gyrokinetic

sim: ../common-header/sim.h ../common-header/poa_restart.h
