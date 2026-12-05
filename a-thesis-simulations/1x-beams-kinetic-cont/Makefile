# Use the same compiler, Gkeyll installation, and link flags as the parent run.
GKYL_RUN_ROOT ?= $(HOME)/scratch/gkylmax
PARENT_MAKEFILE := $(GKYL_RUN_ROOT)/a-thesis-simulations/1x-beams-kinetic/Makefile
include $(PARENT_MAKEFILE)

# The local phase driver restores the checkpoint filter state.
sim: sim.h $(PARENT_MAKEFILE) Makefile
-include sim.d
