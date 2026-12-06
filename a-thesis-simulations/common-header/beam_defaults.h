#ifndef GK_THESIS_BEAM_DEFAULTS_H
#define GK_THESIS_BEAM_DEFAULTS_H

#ifndef GK_POA_ROOT
#define GK_POA_ROOT ".."
#endif
#ifndef GK_POA_EFIT_DIR
#define GK_POA_EFIT_DIR GK_POA_ROOT "/../generate_efit"
#endif

#ifdef GK_POA_OVERRIDE_PSI_FILE
#undef GK_POA_BEAM_PSI_FILE
#define GK_POA_BEAM_PSI_FILE GK_POA_OVERRIDE_PSI_FILE
#endif
#ifndef GK_POA_BEAM_PSI_FILE
#define GK_POA_BEAM_PSI_FILE GK_POA_EFIT_DIR "/lorentzian_R32.geqdsk_psi.gkyl"
#endif

// Beam source.
#ifndef GK_POA_BEAM_SOURCE_AMPLITUDE
#define GK_POA_BEAM_SOURCE_AMPLITUDE 200.0
#endif
#ifndef GK_POA_BEAM_TEMPERATURE_EV
#define GK_POA_BEAM_TEMPERATURE_EV 200
#endif
#ifndef GK_POA_BEAM_ENERGY_EV
#define GK_POA_BEAM_ENERGY_EV 25000
#endif

#ifndef GK_POA_BEAM_ORBIT_ENERGY_NODES
#define GK_POA_BEAM_ORBIT_ENERGY_NODES 16
#endif

// Configuration and velocity grid sizes.
#ifndef GK_POA_BEAM_NZ
#define GK_POA_BEAM_NZ 400
#endif
#ifndef GK_POA_BEAM_NVPAR
#define GK_POA_BEAM_NVPAR 64
#endif
#ifndef GK_POA_BEAM_NMU
#define GK_POA_BEAM_NMU 32
#endif
#ifndef GK_POA_BEAM_NVPAR_ELC
#define GK_POA_BEAM_NVPAR_ELC 8
#endif
#ifndef GK_POA_BEAM_NMU_ELC
#define GK_POA_BEAM_NMU_ELC 8
#endif

// Analytic mirror field (set these together with the equilibrium file).
#ifndef GK_POA_BEAM_MCB
#define GK_POA_BEAM_MCB 6.51292
#endif
#ifndef GK_POA_BEAM_GAMMA
#define GK_POA_BEAM_GAMMA 0.124904
#endif

// OAP/FDP schedule (durations in seconds, frame counts per phase).
#ifndef GK_POA_BEAM_NUM_CYCLES
#define GK_POA_BEAM_NUM_CYCLES 5
#endif
#ifndef GK_POA_BEAM_ALPHA_OAP
#define GK_POA_BEAM_ALPHA_OAP 1e-3
#endif
#ifndef GK_POA_BEAM_ALPHA_FDP
#define GK_POA_BEAM_ALPHA_FDP 1.0
#endif
#ifndef GK_POA_BEAM_TAU_OAP
#define GK_POA_BEAM_TAU_OAP 0.1
#endif
#ifndef GK_POA_BEAM_TAU_FDP
#define GK_POA_BEAM_TAU_FDP 15e-6
#endif
#ifndef GK_POA_BEAM_TAU_FDP_EXTRA
#define GK_POA_BEAM_TAU_FDP_EXTRA (5*15e-6)
#endif
#ifndef GK_POA_BEAM_NUM_FRAMES_OAP
#define GK_POA_BEAM_NUM_FRAMES_OAP 5
#endif
#ifndef GK_POA_BEAM_NUM_FRAMES_FDP
#define GK_POA_BEAM_NUM_FRAMES_FDP 5
#endif
#ifndef GK_POA_BEAM_NUM_FRAMES_FDP_EXTRA
#define GK_POA_BEAM_NUM_FRAMES_FDP_EXTRA (5*5)
#endif

// Phase-specific CFL factors for the fixed-factor-times-omega-max multiplier.
#ifndef GK_POA_BEAM_CFL_FACTOR_OAP
#define GK_POA_BEAM_CFL_FACTOR_OAP 0.1
#endif
#ifndef GK_POA_BEAM_CFL_FACTOR_FDP
#define GK_POA_BEAM_CFL_FACTOR_FDP 0.1
#endif

// Optional phase and species physics.
#ifndef GK_POA_BEAM_DILATE_OAP
#define GK_POA_BEAM_DILATE_OAP 1
#endif
#ifndef GK_POA_BEAM_DILATE_FDP
#define GK_POA_BEAM_DILATE_FDP 1
#endif
#ifndef GK_POA_BEAM_ZERO_POTENTIAL
#define GK_POA_BEAM_ZERO_POTENTIAL 0
#endif
#ifndef GK_POA_BEAM_CROSS_COLLISIONS
#define GK_POA_BEAM_CROSS_COLLISIONS 1
#endif
#ifndef GK_POA_BEAM_POSITIVITY
#define GK_POA_BEAM_POSITIVITY GKYL_GK_POSITIVITY_NONE
#endif
#ifndef GK_POA_BEAM_ENERGY_DRAG
#define GK_POA_BEAM_ENERGY_DRAG 0
#endif

#endif
