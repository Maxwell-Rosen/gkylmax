"""Run each fresh case at most once across both allocations."""
import csv
import os
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def output(*args):
    return subprocess.check_output(args, universal_newlines=True).strip()


base = Path.cwd()
job = os.environ['SLURM_JOB_ID']
nodes = output('scontrol', 'show', 'hostnames', os.environ['SLURM_JOB_NODELIST']).splitlines()
if len(set(nodes)) != 12 or len(nodes) != 12:
    raise RuntimeError(f'Expected twelve distinct nodes, got {nodes}')
end = int(os.environ.get('SLURM_JOB_END_TIME') or (time.time() + 86400))
with open('cases.tsv') as manifest:
    cases = list(csv.DictReader(manifest, delimiter='\t'))


def worker(pair):
    hosts = ','.join(pair)
    consecutive_launch_failures = 0
    for case in cases:
        if end - time.time() < 600:
            break
        old = case['job_id']
        claim = base / 'claims' / old
        try:
            claim.mkdir()
        except FileExistsError:
            continue
        directory = base.parent / case['case']
        status = claim / 'status'
        info = f'{job} {hosts} {directory}'
        status.write_text(f'claimed {info}\n')
        # Only take an original that still has our afterany protection.
        record = output('squeue', '-h', '-j', old, '-o', '%T|%E|%Z')
        fields = record.split('|')
        if (len(fields) != 3 or fields[0] != 'PENDING' or fields[2] != str(directory)
                or 'afterany:' not in fields[1] or job not in fields[1] or any(directory.glob('zzim-ion_[0-9]*.gkyl'))):
            status.write_text(f'skipped {info} {record}\n')
            continue
        subprocess.run(['scontrol', 'hold', old], check=True)
        held = output('scontrol', 'show', 'job', '-o', old).split()
        if 'Priority=0' not in held or 'JobState=PENDING' not in held:
            raise RuntimeError(f'Could not verify hold on {old}')
        status.write_text(f'started {info}\n')
        print(f'Start {old} {info}', flush=True)
        command = ['bash', str(base / 'launch-pair.sh'), hosts, './sim', '-g', '-M', '-c', '8']
        with (directory / f'mega-{job}-{old}.out').open('x') as log:
            result = subprocess.run(command, cwd=directory, stdout=log, stderr=subprocess.STDOUT)
        status.write_text(f'exit={result.returncode} {info}\n')
        print(f'Exit {result.returncode} {old} {info}', flush=True)
        if result.returncode and not any(directory.glob('zzim-ion_[0-9]*.gkyl')):
            # Restore this original's fallback while the parent dependency still protects it.
            subprocess.run(['scontrol', 'release', old], check=True)
            consecutive_launch_failures += 1
            if consecutive_launch_failures >= 2:
                raise RuntimeError(f'Two launches failed before first frame on {hosts}')
        else:
            consecutive_launch_failures = 0


with ThreadPoolExecutor(max_workers=6) as pool:
    list(pool.map(worker, zip(nodes[::2], nodes[1::2])))
