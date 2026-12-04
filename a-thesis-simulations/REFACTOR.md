# Migrating the thesis POA inputs

The shared input is `1x-beams/sim.c`. The baseline builds it directly. The first derived input, `1x-beams-10x-beam/sim.c`, contains its complete case definition in two lines.

```c
#define GK_POA_BEAM_SOURCE_AMPLITUDE 2000.0
#include "../1x-beams/sim.c"
```

Its Makefile contains `include ../1x-beams/Makefile`. Build with `make -C 1x-beams-10x-beam` from this directory. The compiler builds the local `sim.c` into a local `sim`, and Make tracks the shared C file and headers. For deeper cases, adjust both includes relative to the case directory. The shared Makefile locates the default equilibrium relative to the baseline directory.

The 10x input changes the peak beam amplitude from 200 to 2000, keeping the source floor at `1e-20`. The historical 10x input had precisely this amplitude difference from its contemporary baseline. A new 10x run inherits the **current** baseline's phase driver and total-derivative multiplier. Use a fresh run directory when comparing with historical results.

## Available case settings

Define only the settings a case changes, before the include. Each name below has the prefix `GK_POA_BEAM_`. Defaults live at the top of the shared C input.

| Setting suffix | Baseline default | Meaning |
| --- | --- | --- |
| `SOURCE_AMPLITUDE` | 200.0 | Absolute beam amplitude (gamma0), before applying the floor |
| `TEMPERATURE_EV`, `ENERGY_EV` | 200, 25000 | Beam temperature and energy in eV |
| `NZ`, `NVPAR`, `NMU` | 400, 64, 32 | Spatial and ion velocity grid counts |
| `NVPAR_ELC`, `NMU_ELC` | 8, 8 | Electron velocity grid counts |
| `MCB`, `GAMMA` | 6.51292, 0.124904 | Analytic Lorentzian mirror coefficients |
| `PSI_FILE` | R32 equilibrium | Use the Makefile variable `BEAM_PSI_FILE` for the absolute equilibrium path passed to the compiler |
| `NUM_CYCLES` | 5 | Number of OAP/FDP pairs preceding the final FDP |
| `ALPHA_OAP`, `ALPHA_FDP` | 0.001, 1.0 | Factor on the ion collisionless operator in each phase |
| `CFL_FACTOR_OAP`, `CFL_FACTOR_FDP` | 0.1, 0.1 | Independent factors for the OAP and FDP time-dilation components |
| `TAU_OAP`, `TAU_FDP`, `TAU_FDP_EXTRA` | 0.1, 15e-6, 75e-6 | Independent phase durations in seconds |
| `NUM_FRAMES_OAP`, `NUM_FRAMES_FDP`, `NUM_FRAMES_FDP_EXTRA` | 5, 5, 25 | Output intervals for each phase |

For an R scan, set `BEAM_PSI_FILE := $(abspath relative/path/to/file)` in the case Makefile before its include. Keep the equilibrium, analytic mirror coefficients, beam energy and calibrated amplitude together. For example, the checked-in R-3 scan has `gamma0 = 138.476417021`, which becomes `#define GK_POA_BEAM_SOURCE_AMPLITUDE 138.476417021` in its future wrapper. Use parentheses around arithmetic overrides and floating-point division for fractions.

## Migrating the remaining beam cases

1. Inventory the tracked inputs with `git ls-files '1x-beams*/**/sim.c' '1x-beams*/sim.c'` from this directory. Compare each case to its contemporary baseline in Git, then compare that baseline to the current one. Record the case-specific physics, schedule, initialization, grid, diagnostics, filenames and expected final frame. The legacy baseline at commit `7084cf2` is a reference for the 10x migration. Maxwellian, tandem and 2x inputs have different physics and need their own comparison before sharing a driver.
2. Start with scalar cases such as the alpha scan, resolution scan and extra cycles. Replace each copied source and Makefile with the small inputs above, specifying all verified differences. For example, `1x-beams-ecycles` has ten OAP/FDP pairs. For half-length cycles check the independent final FDP duration. Preserve runtime grid overrides and the case's job and checkpoint naming.
3. For structural differences, extend the shared C implementation with the smallest named option or function that implements the verified physics. Keep the default path equivalent to the baseline. Continuations need file-based initialization and a final-FDP schedule with zero pairs. Annealing inserts stages with their own alphas and durations. Orbit averaging, positivity/drag and no-time-dilation studies change operators by phase. The zero-potential case couples a static field to electron density scaling. Removing electron-ion collisions changes the species setup, and kinetic electrons have their own sources, mappings and field model. Check these as groups before replacing their inputs.
4. Migrate a scan's generator and its readers alongside its cases. Alpha and R `copy-run.sh` scripts, resolution `copy_core_resolution_scan*.sh` scripts and the R source optimizers parse or edit literal assignments. Have them write local overrides, with includes relative to the final generated directory. Compare the regenerated cases to the checked-in values. Check resolution fallbacks and physics signatures in the convergence and publication scripts. Any cached input fingerprint used for a migrated case must cover the wrapper, shared implementation and any case-specific equilibrium selected by Make. Update phase-assembly checks against reviewed physics when migrating a whole comparison.
5. Build the baseline and the case, then run a short comparison on the same grid in separate, empty output directories with the same solver revision. Check the effective grid and schedule, source moments, field, multipliers and diagnostics. For 10x, the frame-zero ion distribution and field should agree, and the beam source should scale by ten where both cases are above the floor. For cases expected to preserve numerical behavior compare against their previous input on a matched scheme. Exercise restart boundaries as described below before replacing long production runs.

## Phase definitions

- Define one `gk_poa_phase_params` value for each distinct set of phase physics. Copy it into the schedule as many times as needed. For the extra FDP in the beams run, copy the regular FDP and change its duration and frame count. Keeping it a separate entry makes the solver determine a fresh fdot multiplier there.
- Configure each evolving species in the phase's `ion` or `elc` entry. For the beams OAP, the ion fdot chain contains the loss-cone mask and the fixed-factor-times-omega-max dilation with factor 0.1. The FDP uses just the latter. The runner freezes each component at its first CFL evaluation. The phase's `alpha` still scales the collisionless term (0.001 in the OAP, 1 in the FDP).
- Check each study's former settings before porting kinetic electrons, positivity, orbit averaging, or parameter scans. Preserve its species-specific options and diagnostics. Remove collisionless time-rate multipliers from the new runs. Moving a multiplier to the total derivative changes how collisions and sources advance. Compare results from matched schemes when checking a refactor.
- The plotting code in `figures/publication_scans.py` reads named scalar parameters from the input. Preserve those declarations or update the parser and its tests together. Its extra-cycles/FDP-length comparison checks the phase assembly and physics. Review that comparison when its cases have all migrated.

## Beams restart landmarks

The reference input has five OAP/FDP pairs and one extra FDP, with 75 output intervals over 0.50015 s. Frame 45 ends the fifth OAP. Frame 50 ends its FDP and starts the extra FDP. Frame 75 completes the schedule.

Check a new input by comparing uninterrupted and restarted runs on the same grid. Include a frame inside the OAP, a frame inside an FDP, and frame 50 (or the analogous consecutive-FDP boundary). Compare the ion distribution, damping fbar, and fdot multiplier at matching output times. The two adjacent FDPs share their filtered distribution. An FDP following an undamped OAP initializes its filter from the current distribution.

Keep the phase-start checkpoint as well as the frame supplied to `-r`. Gkeyll writes the combined fdot multiplier as a diagnostic and computes its static components on the first CFL evaluation. For a mid-phase restart, the driver repeats that evaluation from the phase-start state, then loads the requested checkpoint, including its saved fbar. The extra setup step appears in the solver statistics. A legacy run whose boundary file was overwritten by a later step cannot supply that original state.

Gkeyll's current name for the beams field model is `GKYL_GK_FIELD_BOLTZMANN_AMBIPOLAR`. It uses averaged ambipolar sheath values. Use the same solver revision for numerical comparisons.

Build with the module versions in `1x-beams/jobscript-gkyl-perlmutter` and a Gkeyll installation with static fdot components and low-pass-filter restart support. The beams Makefile reads the external-input Makefile from `$(PREFIX)/gkeyll/share`, with `PREFIX` defaulting to `$HOME/gkylsoft`. It embeds the repository's R32 equilibrium path so the executable can run from a separate checkpoint directory.

With those modules loaded, build both examples from the repository root with `make -C a-thesis-simulations/1x-beams` and `make -C a-thesis-simulations/1x-beams-10x-beam`. The checked-in `1x-beams/test.py` is empty. Verify restarts by running the uninterrupted and restarted comparisons above.

The beams field evolves in all phases. Before migrating an input that freezes its field after time zero, check its first post-restart sheath update against an uninterrupted run. The native restart reader applies boundary conditions using frame zero before the driver reloads the held potential.
