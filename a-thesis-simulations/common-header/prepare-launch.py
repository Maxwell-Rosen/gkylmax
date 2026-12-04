"""Install a scan core's launch settings in a newly prepared case directory."""
import argparse
import os
import re
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('core', type=Path)
parser.add_argument('case', type=Path)
parser.add_argument('job_name')
parser.add_argument('--destination', type=Path, help='final directory when staging a case')
args = parser.parse_args()

shared = Path(__file__).resolve().parents[1] / '1x-beams' / 'Makefile'
include = os.path.relpath(shared, args.destination or args.case)
(args.case / 'Makefile').write_text(f'include {include}\n')
for machine in ('perlmutter', 'stellar-ai'):
    filename = f'jobscript-gkyl-{machine}'
    job, count = re.subn(r'^#SBATCH -J .*$', f'#SBATCH -J {args.job_name}',
                         (args.core / filename).read_text(), flags=re.M)
    if count != 1:
        raise ValueError(f'Expected one job name in {args.core / filename}')
    (args.case / filename).write_text(job)
    (args.case / filename).chmod(0o775)
