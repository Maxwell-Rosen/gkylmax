# Match the tools and libraries used for the kinetic control.
RUNS ?= $(HOME)/scratch/gkylmax/a-thesis-simulations
GKEYLL_SRC ?= $(HOME)/gkeyll
CONTROL := $(RUNS)/1x-beams-kinetic-cont
include $(RUNS)/1x-beams-kinetic/Makefile

# The held-field step uses the private species and RK operators from this build.
# Keep the continuation driver first in the search path for sim.h.
INCLUDES := -I$(CONTROL) -I$(GKEYLL_SRC)/gyrokinetic/apps -I$(GKEYLL_SRC)/core/apps -I$(GKEYLL_SRC)/core/minus/STC/include $(INCLUDES)
CFLAGS += -fno-finite-math-only
sim: telescope_driver.h telescope_step.h $(CONTROL)/sim.h Makefile
# Private struct offsets must match the installed solver. Compare the tested
# library build ID as well as the source revision before a production launch.
.PHONY: check-abi
check-abi:
	@test "$$(git -C "$(GKEYLL_SRC)" rev-parse HEAD)" = 3e32cda94b0df00d6ca993091b20b5839c72e826 || { echo "Gkeyll private headers changed; revalidate the adapter." >&2; exit 1; }
	@readelf -n "$(G0_LIB_DIR)/libg0pkpm.so" 2>/dev/null | grep -Fq 'Build ID: 7321ff9d673f022870f20d50d1da24d7c7649877' || { echo "Gkeyll library changed; revalidate the adapter." >&2; exit 1; }
sim: | check-abi
-include sim.d
