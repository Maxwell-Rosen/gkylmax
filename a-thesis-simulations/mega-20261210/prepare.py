"""Snapshot eligible, independent, two-node originals before submitting the pair."""
import csv
import re
import subprocess
from pathlib import Path

root = Path.cwd().parent
with (root / 'perlmutter-submissions-20261209.tsv').open() as f:
    original = list(csv.DictReader(f, delimiter='\t'))
queue = subprocess.check_output(['squeue', '--me', '-h', '-o', '%i|%T|%E|%D|%Z'], universal_newlines=True)
live = {fields[0]: fields[1:] for fields in (line.split('|') for line in queue.splitlines())}
parents = set(re.findall(r'\d{7,}', ' '.join(v[1] for v in live.values())))
donors = {str(Path(row['input_from_case']).parent) for row in original if row['input_from_case']}
rows = []
for row in original:
    case, old = row['case'], row['job_id']
    path = root / case
    if (row['submission'] != 'Submitted' or row['part'] != '1/1' or row['tasks'] != '8'
            or row['slurm_dependency'] or row['input_from_case'] or case in donors or old in parents
            or live.get(old) != ['PENDING', '(null)', '2', str(path)]
            or sum(v[3] == str(path) for v in live.values()) != 1
            or any(path.glob('zzim-ion_[0-9]*.gkyl'))):
        continue
    if not (path / 'jobscript-gkyl-perlmutter').read_text().rstrip().endswith('exec bash "$root/common-header/run-job.sh" perlmutter -c'):
        raise ValueError(case)
    subprocess.run(['make', '-s', 'sim'], cwd=path, check=True)
    rows.append((int(row['wall_limit_minutes']), old, case))
with open('cases.tsv', 'x') as f:
    writer = csv.writer(f, delimiter='\t', lineterminator='\n')
    writer.writerow(['original_limit_minutes', 'job_id', 'case'])
    writer.writerows(sorted(rows))
print(f'Prepared {len(rows)} cases')
