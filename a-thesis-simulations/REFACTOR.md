# Migrating the thesis POA inputs

The first migrated input is `1x-beams/sim.c`. It uses `common-header/sim.h` in this directory. Sibling studies still build against the repository-level header. Migrate one study at a time so its resolution, source, field model, and phase parameters can be checked independently.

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

With those modules loaded, run `make -C a-thesis-simulations/1x-beams` from the repository root. Run `python3 a-thesis-simulations/1x-beams/test.py` for the short serial restart comparison. It checks both interiors and boundaries, verifies phase-static multipliers, and tests that changing the incoming fbar changes the final FDP result.

The beams field evolves in all phases. Before migrating an input that freezes its field after time zero, check its first post-restart sheath update against an uninterrupted run. The native restart reader applies boundary conditions using frame zero before the driver reloads the held potential.
