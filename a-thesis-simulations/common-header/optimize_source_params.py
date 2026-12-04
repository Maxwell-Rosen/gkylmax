#!/usr/bin/env python3
"""Match the frame-zero integrated source particle and Hamiltonian injection to the R32 beam."""
import argparse
import csv
import math
import os
import re
import struct
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MOMENTS = "zzim-ion_source_integrated_HamiltonianMoments.gkyl"
# Full 400 x 64 x 32 R32 beam reference with the current field and source.
REFERENCE = (4.1614148168203934e20, 1775271.4887740775)
PREFIX = "GK_POA_BEAM_"


def read_moments(path):
    # A fresh -s0 run writes one float64 Gkeyll v1 dynvector block at t=0.
    with path.open("rb") as f:
        if f.read(5) != b"gkyl0":
            raise ValueError(f"Invalid Gkeyll file: {path}")
        version, kind, metadata_size = struct.unpack("<3Q", f.read(24))
        if (version, kind) != (1, 2):
            raise ValueError(f"Expected a Gkeyll v1 dynamic vector: {path}")
        f.seek(metadata_size, 1)
        element_type, bytes_per_sample, samples = struct.unpack("<3Q", f.read(24))
        if (element_type, bytes_per_sample, samples) != (2, 24, 1):
            raise ValueError(f"Expected one frame-zero Hamiltonian triplet: {path}")
        t, particles, _, energy = struct.unpack("<4d", f.read(32))
        if t != 0 or f.read(1) or not all(positive(x) for x in (particles, energy)):
            raise ValueError(f"Invalid frame-zero source moments: {path}")
    return particles, energy


def positive(x):
    return math.isfinite(x) and x > 0


def pattern(name):
    return re.compile(rf"^(#define[ \t]+{PREFIX}{name}[ \t]+)([0-9.eE+-]+)[ \t]*$", re.M)


def source_value(source, name):
    matches = pattern(name).findall(source)
    if len(matches) != 1 or not positive(float(matches[0][1])):
        raise ValueError(f"Expected one positive numeric #define {PREFIX}{name} in the local sim.c")
    return float(matches[0][1])


def with_values(source, keys, values):
    for key, value in zip(keys, values):
        source = pattern(key).sub(lambda m: m[1] + format(value, ".17g"), source)
    return source


def measure(case, source, gpu, ranks):
    # Siblings have the same relative includes as the case. Each trial has its
    # own executable and diagnostics, even if the production case has checkpoints.
    with tempfile.TemporaryDirectory(prefix=".source-trial-", dir=case.parent) as directory:
        trial = Path(directory)
        (trial / "sim.c").write_text(source)
        (trial / "Makefile").write_bytes((case / "Makefile").read_bytes())
        subprocess.run(["make", "-s", "sim"], cwd=trial, check=True)
        args = ["./sim", "-s0"]
        if gpu:
            args.append("-g")
        if ranks > 1:
            launch = ["srun", "--exclusive", "--exact", "-n", str(ranks), "-c", "1"]
            if gpu:
                launch.append("--gpus-per-task=1")
            args = launch + args + ["-M", "-c", str(ranks)]
        with tempfile.TemporaryFile(mode="w+") as log:
            run = subprocess.run(args, cwd=trial, stdout=log, stderr=subprocess.STDOUT)
            if run.returncode:
                log.seek(0)
                raise RuntimeError(f"Simulation exited {run.returncode}:\n{log.read()}")
        return read_moments(trial / MOMENTS)


def optimize(args):
    sim = args.case.resolve() / "sim.c"
    original = source = sim.read_text()
    # A scan core inherits the R32 family's reference coefficients. Materialize
    # local overrides only when the core itself is explicitly calibrated.
    if sim.parent.name == "core":
        maxw = "../1x-maxw/sim.c" in source
        defaults = (ROOT / ("1x-maxw/sim.c" if maxw else "common-header/beam_defaults.h")).read_text()
        for name in ("SOURCE_AMPLITUDE", "TEMPERATURE_EV" if maxw else "ENERGY_EV"):
            if not pattern(name).search(source):
                source = "#define {}{} {:.17g}\n".format(PREFIX, name, source_value(defaults, name)) + source
    keys = ("SOURCE_AMPLITUDE", "ENERGY_EV" if pattern("ENERGY_EV").search(source)
            else "TEMPERATURE_EV")
    amp, temp = (source_value(source, key) for key in keys)
    previous = None
    history = []
    for iteration in range(1, args.max_iters + 1):
        candidate = with_values(source, keys, (amp, temp))
        m0, energy = measure(sim.parent, candidate, args.gpu, args.ranks)
        history.append((iteration, amp, temp, m0, energy))
        print(f"{sim.parent.name} {iteration}: M0={m0:.12g} H={energy:.12g}", flush=True)
        if max(abs(m0/args.m0_target-1), abs(energy/args.m2_target-1)) <= args.tol_rel:
            if sim.read_text() != original:
                raise RuntimeError(f"{sim} changed during calibration")
            history_path = sim.parent / "source_optimization_history.csv"
            with tempfile.TemporaryDirectory(dir=sim.parent) as directory:
                staged_sim = Path(directory) / sim.name
                staged_history = Path(directory) / history_path.name
                staged_sim.write_text(candidate)
                with staged_history.open("w", newline="") as f:
                    writer = csv.writer(f, lineterminator="\n")
                    writer.writerow(("iter", "amp", "temp_eV", "m0", "m2"))
                    writer.writerows(history)
                replace_file(staged_history, history_path)
                replace_file(staged_sim, sim)
            return

        # H/M0 isolates the temperature (or beam-energy) response. Estimate its
        # log slope with the last two samples. Account for the measured change
        # in particle injection per unit amplitude at the next temperature.
        log_temp = math.log(temp)
        log_ratio = math.log(energy/m0)
        log_yield = math.log(m0/amp)
        ratio_slope, yield_slope = 1., 0.
        if previous and abs(log_temp-previous[0]) > 1e-12:
            dt = log_temp-previous[0]
            ratio_slope = (log_ratio-previous[1])/dt
            yield_slope = (log_yield-previous[2])/dt
            if abs(ratio_slope) < 1e-6:
                ratio_slope = 1.
        previous = log_temp, log_ratio, log_yield
        dlog = (math.log(args.m2_target/args.m0_target)-log_ratio)/ratio_slope
        dlog = max(-0.4, min(0.4, dlog))
        temp *= math.exp(dlog)
        amp *= args.m0_target/m0 * math.exp(-yield_slope*dlog)
    raise RuntimeError(f"Source calibration failed the requested tolerance in {args.max_iters} iterations")


def replace_file(temporary, destination):
    temporary.chmod(destination.stat().st_mode & 0o777 if destination.exists() else 0o664)
    os.replace(temporary, destination)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, default=Path.cwd())
    parser.add_argument("--ranks", type=int, default=1,
                        help="parallel z cuts within the Slurm allocation (must divide Nz)")
    parser.add_argument("--gpu", action="store_true", help="measure on the allocated GPU")
    parser.add_argument("--m0-target", type=float, default=REFERENCE[0])
    parser.add_argument("--m2-target", type=float, default=REFERENCE[1],
                        help="integrated Hamiltonian target, component 2")
    parser.add_argument("--tol-rel", type=float, default=1e-6)
    parser.add_argument("--max-iters", type=int, default=20)
    args = parser.parse_args()
    if not all(positive(x) for x in (args.m0_target, args.m2_target, args.tol_rel)) or min(args.max_iters, args.ranks) < 1:
        parser.error("targets, tolerance, ranks and max-iters must be positive")
    optimize(args)


if __name__ == "__main__":
    main()
