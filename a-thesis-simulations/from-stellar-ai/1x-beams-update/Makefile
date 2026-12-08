# All cases build their local sim.c using the installed Gkeyll toolchain.
BEAMS_DIR := $(abspath $(dir $(lastword $(MAKEFILE_LIST))))
POA_ROOT := $(abspath $(BEAMS_DIR)/..)
PSI_DIR ?= $(POA_ROOT)/../generate_efit
PREFIX ?= $(HOME)/third-gkeyll/gkylsoft
include $(PREFIX)/gkeyll/share/Makefile

G0_LIB = -lg0gyrokinetic
INCLUDES += -DGK_POA_ROOT='"$(POA_ROOT)"' -DGK_POA_EFIT_DIR='"$(abspath $(PSI_DIR))"'
ifdef BEAM_PSI_FILE
INCLUDES += -DGK_POA_OVERRIDE_PSI_FILE='"$(abspath $(BEAM_PSI_FILE))"'
endif

# Also track nested case includes and headers with the non-CUDA compiler.
ifeq ($(USING_NVCC),)
CFLAGS += -MMD -MP
endif
# Keep the selected paths with the executable for analysis and rebuild if any change.
CASE_PATHS := $(POA_ROOT)|$(abspath $(PSI_DIR))|$(abspath $(BEAM_PSI_FILE))
ifneq ($(file <sim.paths),$(CASE_PATHS))
.PHONY: paths-changed
sim.paths: paths-changed
endif
sim.paths:
	@printf '%s\n' '$(CASE_PATHS)' > $@.tmp && mv $@.tmp $@
sim: Makefile $(BEAMS_DIR)/Makefile sim.paths
-include sim.d
