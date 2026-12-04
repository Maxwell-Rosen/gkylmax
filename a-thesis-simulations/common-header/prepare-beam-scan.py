"""Prepare macro-only alpha and resolution cases and optionally build or submit them."""
import argparse
from decimal import Decimal
from pathlib import Path
import re
import subprocess
import sys
import tempfile


SHARED = Path(__file__).resolve().parent
LAUNCH_FILES = ("Makefile", "jobscript-gkyl-perlmutter", "jobscript-gkyl-stellar-ai")
RESOLUTION_MACROS = {"z": "NZ", "vpar": "NVPAR", "mu": "NMU"}


def case_settings(scan, value, alpha_names):
    if scan == "alpha":
        if not re.fullmatch(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?", value):
            raise ValueError(f"Invalid alpha: {value}")
        alpha = Decimal(value)
        if alpha <= 0:
            raise ValueError(f"Alpha must be positive: {value}")
        if alpha_names.setdefault(alpha, value) != value:
            raise ValueError(f"Use the existing spelling {alpha_names[alpha]} for {value}")
        # A decimal point keeps integer spellings such as 08 valid in C.
        literal = value + ".0" if value.isdigit() else value
        return Path("alpha-scan", "alpha-" + value), "ALPHA_OAP", literal, "poa-a-" + value

    match = re.fullmatch(r"(z|vpar|mu)/([1-9][0-9]*)", value)
    if not match:
        raise ValueError(f"Expected z/CELLS, vpar/CELLS or mu/CELLS: {value}")
    axis, cells = match.groups()
    return Path(axis + "-scan", cells), RESOLUTION_MACROS[axis], cells, f"poa-{axis}-{cells}"


def main():
    # The local copy-run script supplies the scan type, directory and machine.
    scan, directory, default_machine, default_values = sys.argv[1:5]
    root = Path(directory).resolve()
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    for name in ("prepare", "build", "submit"):
        mode.add_argument("--" + name, dest="mode", action="store_const", const=name)
    if scan == "resolution":
        mode.add_argument("--interactive", dest="mode", action="store_const", const="interactive",
                          help="run prepared cases with the Perlmutter interactive allocation runner")
        parser.add_argument("--nodes", type=int, help="Perlmutter nodes per interactive case (default 2)")
    parser.set_defaults(mode="prepare")
    parser.add_argument("--dry-run", action="store_true", help="print actions without changing files")
    parser.add_argument("--machine", choices=("perlmutter", "stellar-ai"), default=default_machine)
    parser.add_argument("values", nargs="*", help="Defaults: " + default_values)
    args = parser.parse_args(sys.argv[5:])
    if args.mode == "interactive" and args.machine != "perlmutter":
        parser.error("--interactive uses Perlmutter's salloc runner; select --machine perlmutter")
    nodes = getattr(args, "nodes", None)
    if nodes is not None and (args.mode != "interactive" or nodes < 1):
        parser.error("--nodes requires --interactive and a positive node count")
    core = root / "core"
    alpha_names = {}
    if scan == "alpha":
        for path in (root / "alpha-scan").glob("alpha-*"):
            try:
                spelling = path.name[len("alpha-"):]
                alpha_names[Decimal(spelling)] = spelling
            except ArithmeticError:
                continue

    pending = []
    for value in dict.fromkeys(args.values or default_values.split()):
        rel, macro, number, job = case_settings(scan, value, alpha_names)
        case = root / rel
        source = f'#define GK_POA_BEAM_{macro} {number}\n#include "../../core/sim.c"\n'
        if case.exists():
            for name in ("sim.c", *LAUNCH_FILES):
                if not (case / name).is_file():
                    raise ValueError(f"Missing {case / name}")
            pattern = rf"^#define\s+GK_POA_BEAM_{macro}\s+(\S+)\s*$"
            definitions = re.findall(pattern, (case / "sim.c").read_text(), flags=re.MULTILINE)
            if len(definitions) != 1 or Decimal(definitions[0]) != Decimal(number):
                raise ValueError(f"{case / 'sim.c'} must define GK_POA_BEAM_{macro} as {number}")
        pending.append((case, source, job))

    builds = []
    for case, source, job in pending:
        if case.exists():
            print(f"KEEP {case.relative_to(root)}")
        else:
            print(f"CREATE {case.relative_to(root)}")
            if not args.dry_run:
                case.parent.mkdir(parents=True, exist_ok=True)
                with tempfile.TemporaryDirectory(prefix=".prepare-", dir=case.parent) as temporary:
                    staging = Path(temporary) / case.name
                    staging.mkdir()
                    (staging / "sim.c").write_text(source)
                    subprocess.run([sys.executable, SHARED / "prepare-launch.py", core, staging, job,
                                    "--destination", case], check=True)
                    staging.rename(case)
        if args.mode != "prepare":
            # All of these scan cores have five pairs and 25 final FDP intervals.
            if all(p.is_file() and p.stat().st_size for p in
                   (case / "zzim-ion_75.gkyl", case / "zzim-field_75.gkyl")):
                print(f"SKIP {case.name} (complete)")
                continue
            print(f"BUILD {case.relative_to(root)} ({args.machine})")
            if args.mode == "submit":
                print(f"SUBMIT {case.relative_to(root)} ({args.machine})")
            if args.mode == "interactive":
                print(f"START interactive allocation runner for {case.relative_to(root)} ({nodes or 2} nodes)")
            builds.append(case)
    if builds and not args.dry_run:
        subprocess.run(["bash", "-lc", BUILD_CASES, "beam-scan", SHARED / "cluster-env.sh",
                        args.machine, args.mode, *builds], check=True)
        if args.mode == "interactive":
            for case in builds:
                subprocess.run([SHARED / "run-interactive-until-complete.sh", "--nodes",
                                str(nodes or 2), case, "75"], check=True)


BUILD_CASES = """
set -e
source "$1" "$2"
machine=$2
mode=$3
shift 3
for case_dir do
  (
    cd "$case_dir"
    make sim
    if [[ $mode == submit ]]; then
      sbatch "jobscript-gkyl-$machine"
    fi
  )
done
"""

if __name__ == "__main__":
    try:
        main()
    except (ValueError, ArithmeticError) as error:
        sys.exit(str(error))
