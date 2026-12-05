# Kinetic mirror telescopic pilot

Start at frame 200 of `../1x-beams-kinetic` on the same 400 × 64 × 32 grid as the coupled continuation. The pilot targets equilibrium in the passing electron distribution. At the seed the electron wall loss is 7.27 times its source. Entering the previous 150 µs FDP, the trapped core had accumulated about 37 midplane collision times, while passing cells had been frozen during five OAPs.

## One additional cycle

Repeat the first three rows four times, then run the coupled audit. The clock in the files increases by each block duration. It counts numerical operator exposure. The species advance different amounts during the split portion.

| Block | Duration per block | Ion update | Electron update | Field |
|---|---:|---|---|---|
| Electron burst | 0.25 µs | Frozen | Full dynamics, global multiplier 1 | Held over 5 ns intervals, then solved with both charge densities |
| Trapped relaxation | 25 ms | Original OAP | Original OAP, global multiplier 0.0012 | Original coupled kinetic field |
| Ion burst | 3.75 µs | Full dynamics, global multiplier 1 | Frozen | Held over 75 ns intervals, then solved with both charge densities |
| Coupled audit | 15 µs once | Original FDP | Original FDP, global multiplier 1/60 | Original coupled kinetic field |

A reference 100 ms OAP advances the low-velocity trapped electrons through 120 µs, roughly eight electron collision times at the endpoint frequency. It advances ions through roughly two ion collision times. The four 25 ms blocks preserve those exposures. Four electron bursts give the passing electrons up to 1 µs of evolution before the audit, compared with 0.25 µs during one coupled 15 µs FDP. The local Courant masks can reduce these exposures in individual cells. The four ion bursts total the usual 15 µs. At the parent reference electron thermal speed of 1.29 × 10⁷ m/s a 0.25 µs burst spans about one midplane-to-wall transit. The measured loss and the rebuilt confining potential determine whether this is enough.

The one-species RK stages include the active source, sheath losses, damping, self-collisions, and collisions with the frozen partner. The stage skips the dormant species' kinetic update and uses its fixed collision moments. Only a held-field stage omits the polarization-wave timestep limit. It still enforces the active species' material CFL and the minimum across ranks. The audit restores the parent FDP, including the wave bound and low-pass filter. Asynchronous cross-collision updates describe a steady-state iteration. They do not furnish a time-resolved conservative history of interspecies momentum and energy exchange.

At every scheduled refresh the driver compares the held potential with the solution from both distributions. A maximum physical cell-end correction exceeding 0.1 Te0/e (94 V) rejects the candidate burst. The driver reloads the last synchronized checkpoint and replays the interval with a self-consistent field at every RK stage. This species retains its live-field wave limit in subsequent bursts. The 94 V limit is a pilot rejection threshold. Accuracy still requires a hold-length comparison and the coupled audit. The field solver, both species, and both end plates participate in the measurements at accepted split endpoints.

## Run on Stellar AI

From this directory use `make sim`, `./jobscript-gkyl-stellar-ai --check`, and `sbatch jobscript-gkyl-stellar-ai`. Resubmit the same script after a wall-time limit. The driver reads the original seed directly. Synchronized frames 201–212 cover the split update. Frames 213–222 sample the audit at 1.5 µs intervals. The atomically replaced file `telescope.latest` holds the last completed frame and the persistent live-field mask (electron bit 1, ion bit 2). The schedule is available from `./sim --schedule`. Use the Gkeyll revision and library build identified in the Makefile because the adapter calls the native private RK and collision operators.

To halve just the time between field solves, use a separate output directory with the same parent checkpoint and operator exposures.

```bash
deck=$PWD
mkdir -p ../1x-beams-kinetic-telescopic-half
cd ../1x-beams-kinetic-telescopic-half
sbatch --export=ALL,GKYL_TELESCOPE_HOLD_DIVISOR=2 "$deck/jobscript-gkyl-stellar-ai"
```

## Measure efficiency

Run `$HOME/.conda/envs/pgkyl/bin/python3 ../1x-beams-kinetic-telescopic/balance.py` from either pilot directory. It reports the last 3 µs of the seed FDP, the sixth-cycle coupled control FDP (frame 220 when available), and the pilot audit (frame 222). It uses both wall fluxes and the separate species sources. Examine the full audit for a rebound and compare the midplane-to-throat potential drop, loss rates, and kinetic energies between the two hold lengths. Use synchronized wall rates for the split endpoints. Time derivatives of the dormant distribution at those frames do not give its physical residual.

Full-grid CPU steps from frame 200 accepted 14.155 ps for held-field electrons and 526.628 ps for held-field ions. With the species split and the field updated at each RK stage, the corresponding limits were 0.3777 ps and 22.202 ps. In all four tests the dormant distribution and its filter retained every stored coefficient. The joint field solve reproduced the live-step potential.

The accepted coupled step near the seed is 22.20 ps. The frame-200 material limits suggest about 71,000 electron-only steps and 28,500 ion-only steps for the four passing-particle bursts, compared with about 676,000 two-species steps for a 15 µs coupled FDP. Both schedules also pay for about 193,000 two-species OAP steps. The pilot adds a 15 µs coupled audit, approximately another 676,000 coupled steps. Record each completed frame's wall time, rejected work, and fallback mask, plus Slurm elapsed time across allocations. Count the audit and retries when comparing total GPU-hours to a given wall-current or particle-balance residual. The pilot includes 15 µs more ion FDP exposure than the existing sixth-cycle control endpoint because it appends the audit. For a matched audit, append the same coupled window to the control. If all four electron bursts use live fallback, the projected electron work rises to 2.65 million single-species updates. Scale to additional cycles only if the reduction in residual survives the coupled audit and hold-length check.
