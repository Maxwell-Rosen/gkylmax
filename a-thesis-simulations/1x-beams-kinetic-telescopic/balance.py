"""Compare the last 3 us of matched 15-us coupled FDP windows."""
import sys
from pathlib import Path

import numpy as np

# Use the same Gkeyll append/restart handling as the thesis figures.
studies = Path.home() / "Documents/phd-thesis/Chapter Gkeyll POA simulations/figures/studies"
sys.path.insert(0, str(studies))
from diagnostics import series, sample


def compare_window(folder, end):
    start = end - 3e-6
    losses = {}
    for species in ("ion", "elc"):
        def load(key, components):
            t, values, _ = series(folder / f"zzim-{species}_{key}.gkyl", components)
            return t, values[:, 0]

        source = load("source_integrated_moms", 4 if species == "elc" else 3)
        lo = load("bflux_xlower_integrated_HamiltonianMoments", 3)
        hi = load("bflux_xupper_integrated_HamiltonianMoments", 3)
        residual = load("fdot_abs_integrated_moms", 3)
        inventory = load("integrated_moms", 3)
        grids = [pair[0] for pair in (source, lo, hi, residual, inventory)]
        times = np.unique(np.concatenate(([start, end], *(g[(g > start) & (g < end)] for g in grids))))
        inj = sample(source, times)
        wall = sample(lo, times) + sample(hi, times)
        if np.any(inj <= 0):
            raise ValueError(f"Non-positive source in {folder}")
        mean = lambda a: np.trapezoid(a, times) / (end-start)
        losses[species] = (mean(wall), mean(inj))
        n = sample(inventory, [start, end])
        print(f"  {species}  wall/source={mean(wall/inj):.5g}  "
              f"sum|dN_j/dt|/source={mean(sample(residual, times)/inj):.5g}  "
              f"inventory change={100*(n[1]/n[0]-1):+.5g}%")
    ion, electron = losses["ion"], losses["elc"]
    print(f"  net wall current / (e S_i)={(ion[0]-electron[0])/ion[1]:+.5g}")


if __name__ == "__main__":
    # Run in the pilot or its half-hold sibling. Absolute times count operator exposure.
    pilot = Path.cwd()
    parent = pilot.parent / "1x-beams-kinetic"
    control = pilot.parent / "1x-beams-kinetic-cont"
    for label, folder, frame in (
        ("Seed, last 3 us of the five-cycle extended FDP", parent, 200),
        ("Sixth coupled cycle, last 3 us of its FDP", control, 220),
        ("Telescopic pilot, last 3 us of its coupled audit", pilot, 222),
    ):
        marker = folder / "telescope.latest"
        if folder == pilot and (not marker.is_file() or int(marker.read_text().split()[0]) < frame):
            print(f"{label}: pending frame {frame}")
            continue
        field = folder / f"zzim-field_{frame}.gkyl"
        if not field.is_file():
            print(f"{label}: pending frame {frame}")
            continue
        import postgkyl as pg
        end = float(pg.GData(str(field)).ctx["time"])
        print(f"{label} (t={end:.9f} s)")
        compare_window(folder, end)
