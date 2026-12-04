"""Resolve local simulation inputs for analysis without needing a Gkeyll installation."""
import hashlib
import json
import re
import subprocess
from pathlib import Path

_INCLUDE = re.compile(r'^\s*#\s*include\s+(?:<[^>]+>|"([^"]+)")\s*$', re.M)


def _expand(path, dependencies, stack=()):
    """Inline repository code. Leave solver headers opaque to the input parser."""
    path = path.resolve()
    if path in stack:
        raise ValueError(f'Cyclic include in {path}')
    source = path.read_text()
    dependencies.add(path)

    def include(match):
        if match[1] is None:  # System or Gkeyll API header.
            return ''
        header = path.parent / match[1]
        if header.name in ('sim.h', 'poa_restart.h', 'sim-fdp-continuation.h'):
            if header.exists():
                # Track the phase runner without mixing its declarations into the case.
                _expand(header, dependencies, (*stack, path))
            return f'/* {header.name} */'
        return _expand(header, dependencies, (*stack, path))

    return _INCLUDE.sub(include, source)


def _resolve(path):
    dependencies = set()
    source = _expand(path, dependencies)
    # A misspelled wrapper setting would otherwise silently select a default.
    definitions = re.compile(r'^\s*#define[ \t]+(GK_POA_BEAM_\w+)', re.M)
    uncommented = re.sub(r'//[^\n]*|/\*.*?\*/', '', source, flags=re.S)
    declared = set(definitions.findall(uncommented))
    used = set(re.findall(r'\bGK_POA_BEAM_\w+\b', definitions.sub('', uncommented)))
    if declared - used:
        raise ValueError(f'{path}: unknown beam overrides {sorted(declared - used)}')
    root = next((p for p in path.resolve().parents if (p / 'common-header').is_dir()),
                path.resolve().parent)
    psi_dir, override = root.parent / "generate_efit", ""
    paths_file = path.parent / 'sim.paths'
    if paths_file.is_file():
        root, psi_dir, override = paths_file.read_text().rstrip('\n').split('|')
    flags = [f'-DGK_POA_ROOT={json.dumps(str(root))}',
             f'-DGK_POA_EFIT_DIR={json.dumps(str(psi_dir))}']
    if override:
        flags.append(f'-DGK_POA_OVERRIDE_PSI_FILE={json.dumps(override)}')
    processed = subprocess.run(['cpp', '-P', '-undef', '-nostdinc', *flags, '-'],
                               input=source, text=True, capture_output=True)
    if processed.returncode:
        raise ValueError(f'{path}: {processed.stderr.strip()}')
    # C concatenates adjacent string literals (repository root plus relative path).
    return re.sub(r'"\s+"', '', processed.stdout), dependencies


def input_source(path):
    return _resolve(path)[0]


def input_digest(path):
    source, dependencies = _resolve(path)
    equilibrium = re.search(r'\.filename_psi\s*=\s*"([^"]+)"', source)
    if equilibrium:
        file = Path(equilibrium[1])
        if not file.is_absolute():
            file = path.parent / file
        if file.exists():
            dependencies.add(file.resolve())
    digest = hashlib.sha256(source.encode())
    for file in sorted(dependencies):
        digest.update(hashlib.sha256(file.read_bytes()).digest())
    return digest.hexdigest()

