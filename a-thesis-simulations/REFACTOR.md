# Building and running the thesis POA inputs

The shared input is `1x-beams/sim.c`. The baseline builds it directly. The 10x beam input, `1x-beams-10x-beam/sim.c`, contains its complete case definition in two lines.

```c
#define GK_POA_BEAM_SOURCE_AMPLITUDE 2000.0
#include "../1x-beams/sim.c"
```

Its Makefile contains `include ../1x-beams/Makefile`. Build with `make -C 1x-beams-10x-beam` from this directory. The compiler builds the local `sim.c` into a local `sim`, and Make tracks the shared C file and headers. For deeper cases, adjust both includes relative to the case directory. The shared Makefile locates the default equilibrium relative to the baseline directory.

The 10x input changes the peak beam amplitude from 200 to 2000, keeping the source floor at `1e-20`. The historical 10x input had precisely this amplitude difference from its contemporary baseline. A new 10x run inherits the **current** baseline's phase driver and total-derivative multiplier. Use a fresh run directory when comparing with historical results.

## Available case settings

Define only the settings a case changes, before the include. Each name below has the prefix `GK_POA_BEAM_`. Defaults live in `common-header/beam_defaults.h`.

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

## Case families

| Entry point | Case-specific settings |
| --- | --- |
| `1x-beams/sim.c` | Boltzmann electrons and a beam source. Descendant wrappers select grid, schedule, phase operators, positivity, field evolution and donor checkpoint. |
| `1x-maxw/sim.c` | Maxwellian source projection, amplitude and temperature. Its continuation and mirror scan inherit these settings. |
| `1x-beams-kinetic/sim.c` | Kinetic electrons initialized from the baseline ion distribution, density and field at frame 75, with the frame-zero ion source. The first phase is an FDP. |
| `1x-tandem/sim.c` | Tandem field geometry and R15 equilibrium. |
| `2x-boltz/sim.c`, `2x-kinetic/sim.c` | Radial grid and boundary conditions. The kinetic case lifts the 1x kinetic frame-zero distributions and sources using the donor Jacobians. |

Small variations belong in the nearest parent wrapper, before its include. Use `GK_POA_BEAM_ION_IC_FILE` for a continuation's ion checkpoint. A continuation starts a new clock. Its donor run must already have written the specified frame. The kinetic donor prefix and frame are configured with `GK_POA_KINETIC_DONOR` and, for the 1x case, `GK_POA_KINETIC_DONOR_FRAME`.

## Build and submit

From this directory, select the cluster and case. Both launch files use the module versions in `common-header/cluster-env.sh`. The shared Makefile uses the installed Gkeyll external-input rules under `$PREFIX/gkeyll/share`. The default prefix is `$HOME/gkylsoft`.

```bash
machine=perlmutter  # or stellar-ai
source common-header/cluster-env.sh "$machine"
cd 1x-beams-10x-beam
make sim
sbatch "jobscript-gkyl-$machine"
```

Submit from the case directory so Slurm finds its executable and outputs. To run a built executable and job script from a separate checkpoint directory, export `GK_POA_ROOT` with the absolute path to this thesis directory. Each job restarts at the highest numbered ion checkpoint present. Use a clean run when changing physics, calibration, grid, or solver scheme. The scripts retain each case's GPU allocation and select the axial MPI cut in both 1x and 2x.

Make records the compiled repository and equilibrium paths in `sim.paths` next to the executable. Set `PSI_DIR` to the directory containing the equilibria to override the sibling `generate_efit` directory. When comparing results, keep the input, shared sources, equilibrium and solver revision together.

## Generate scans and calibrate sources

Run these examples from this directory. The copy scripts accept `--help` and `--dry-run`. Their default mode prepares case inputs. Use `--build` to compile or `--submit` to submit on the specified machine.

```bash
bash 1x-beams-alpha-scan/copy-run.sh --prepare 0.3e-3
bash 1x-beams-resolution-scan/copy_core_resolution_scan_perlmutter.sh --build vpar/48
bash 1x-beams-R-scan/copy-run.sh --optimize --machine perlmutter 3 5
bash 1x-maxw-R-scan/copy-run.sh --submit --machine stellar-ai 10
```

From the repository root, run `./1x-beams/run-interactive-until-complete.sh --nodes 4` to use four Perlmutter nodes and the case's default final frame. For any case with a Perlmutter job script, use `./common-header/run-interactive-until-complete.sh --nodes 4 RUN_DIR FINAL_FRAME`. The runner defaults to two nodes and requests four GPUs and four MPI ranks per node on every allocation. Add `--foreground` before the run directory to run in the current shell.

For resolution scans, `--interactive --machine perlmutter --nodes 4` runs each prepared case through the shared checkpoint-aware interactive runner.

The mirror scans cover R = 3, 5, 10, 15, 22 and 50. The local macro selects the equilibrium and analytic field coefficients in `common-header/mirror_ratio.h`. R50 also selects its finer axial grid and CFL factors. Run calibration in a compute allocation. The optimizer measures the full-grid frame-zero source particle rate and Hamiltonian injection against the R32 beam, adjusts amplitude plus beam energy or Maxwellian temperature, and saves the measured coefficients in the local wrapper. Each trial has private build and output files. The current full-grid R32 reference is 4.1614148168203934e20 for particle injection and 1775271.4887740775 for Hamiltonian injection. Across the twelve scan cases and the R32 Maxwellian, the largest relative errors were 4.61e-8 and 6.90e-8 respectively. The convergence history is saved in `source_optimization_history.csv`. The mirror `--submit` mode calibrates and builds before submission.

For dependent allocations in a prepared mirror case, run `bash submit-restarts.sh perlmutter 3` (or `stellar-ai`). The script submits three jobs and starts each subsequent job after its predecessor ends.

## Phase definitions

- Define one `gk_poa_phase_params` value for each distinct set of phase physics. Copy it into the schedule as many times as needed. For the extra FDP in the beams run, copy the regular FDP and change its duration and frame count. Keeping it a separate entry makes the solver determine a fresh fdot multiplier there.
- Configure each evolving species in the phase's `ion` or `elc` entry. For the beams OAP, the ion fdot chain contains the loss-cone mask and the fixed-factor-times-omega-max dilation with factor 0.1. The FDP uses just the latter. The runner freezes each component at its first CFL evaluation. The phase's `alpha` still scales the collisionless term (0.001 in the OAP, 1 in the FDP).
- Historical inputs with a collisionless time-rate multiplier now apply time dilation to the total derivative. This changes how collisions and sources advance. Compare runs on a matched scheme.
- Publication and convergence readers resolve the macros and nested family includes. Selective snapshot refreshes check the input dependencies and equilibrium used for each retained case.

## Beams restart landmarks

The reference input has five OAP/FDP pairs and one extra FDP, with 75 output intervals over 0.50015 s. Frame 45 ends the fifth OAP. Frame 50 ends its FDP and starts the extra FDP. Frame 75 completes the schedule.

Check a new input by comparing uninterrupted and restarted runs on the same grid. Include a frame inside the OAP, a frame inside an FDP, and frame 50 (or the analogous consecutive-FDP boundary). Compare the ion distribution, damping fbar, and fdot multiplier at matching output times. The two adjacent FDPs share their filtered distribution. An FDP following an undamped OAP initializes its filter from the current distribution.

Keep the phase-start checkpoint as well as the frame supplied to `-r`. Gkeyll writes the combined fdot multiplier as a diagnostic and computes its static components on the first CFL evaluation. For a mid-phase restart, the driver repeats that evaluation from the phase-start state, then loads the requested checkpoint, including its saved fbar. The extra setup step appears in the solver statistics. A legacy run whose boundary file was overwritten by a later step cannot supply that original state.

Gkeyll's current name for the beams field model is `GKYL_GK_FIELD_BOLTZMANN_AMBIPOLAR`. It uses averaged ambipolar sheath values. Use the same solver revision for numerical comparisons.

For a static-field case, the restart driver reloads the held potential from the beginning of the static phase block. Include the first post-restart sheath update in comparisons with uninterrupted runs.
