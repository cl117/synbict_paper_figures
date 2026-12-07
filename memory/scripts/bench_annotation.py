"""Per-plasmid annotation cost: wall time and peak RSS, one process per run.

SYNBICT 1 (master)  FlashText, exact only
SYNBICT 2           bwa / minimap2 / blastn, exact and similar

Both versions are given the same library. SYNBICT 2's index and part store are
built once up front (-bi) and are not charged to the per-plasmid numbers; the
one-time build is measured by bench_loading.py.

usage: python bench_annotation.py OUT.json LIB.xml TARGET.fasta [TARGET.fasta ...]
"""
import json
import os
import resource
import subprocess
import sys
import time

def _root(var, what):
    """A checkout path that env.sh is expected to have exported."""
    try:
        return os.environ[var]
    except KeyError:
        sys.exit(f'{var} is not set ({what}). Run `source env.sh` first; '
                 'see figure2_memory/README.md.')


V1 = _root('V1_ROOT', 'SYNBICT 1: a checkout of the master branch')
V2 = _root('V2_ROOT', 'SYNBICT 2: a checkout of the part-store branch')
NS = 'http://examples.org'
WORK = os.environ.get('WORK', os.path.abspath('annwork'))

out_path, lib, targets = sys.argv[1], os.path.abspath(sys.argv[2]), [os.path.abspath(t) for t in sys.argv[3:]]
os.makedirs(WORK, exist_ok=True)


def run(cmd, root, cwd):
    """Run one annotation process; return wall seconds and peak RSS in MB."""
    env = dict(os.environ, PYTHONPATH=root)
    before = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    t0 = time.perf_counter()
    r = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=cwd)
    secs = time.perf_counter() - t0
    after = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    if r.returncode != 0:
        return {'error': (r.stderr.strip().splitlines() or ['failed'])[-1][:200]}
    # ru_maxrss of CHILDREN is the max over all children so far, so it only
    # moves when this child exceeded every earlier one. Run the cheap configs
    # first and read the delta; fall back to /usr/bin/time when it did not move.
    return {'seconds': secs, 'peak_mb': max(after - before, 0) / 1024}


def timed(cmd, root, cwd):
    """Peak RSS via /usr/bin/time -v: exact, per process, no interference."""
    env = dict(os.environ, PYTHONPATH=root)
    t0 = time.perf_counter()
    r = subprocess.run(['/usr/bin/time', '-f', '%M', *cmd],
                       capture_output=True, text=True, env=env, cwd=cwd)
    secs = time.perf_counter() - t0
    if r.returncode != 0:
        return {'error': (r.stderr.strip().splitlines() or ['failed'])[-1][:200]}
    return {'seconds': secs, 'peak_mb': int(r.stderr.strip().splitlines()[-1]) / 1024}


PY = sys.executable

# SYNBICT 2: build the index + store once, in its own directory.
v2dir = os.path.join(WORK, 'v2')
os.makedirs(v2dir, exist_ok=True)
print('building SYNBICT 2 index + store ...', flush=True)
b = timed([PY, '-m', 'sequences_to_features', '-n', NS, '-f', lib, '-bi'], V2, v2dir)
print('  -bi:', b, flush=True)

CONFIGS = [
    ('SYNBICT 1', 'FlashText', 'exact', V1,
     lambda t, o: [PY, '-m', 'sequences_to_features', '-n', NS, '-f', lib,
                   '-t', t, '-o', o, '-m', '1000', '-np', '-ni']),
]
# The DNA aligners take exact/similar through -exact; Prokka is a protein
# search and takes it through -prokka_mode, so its pair is spelled differently.
TOOLS = [('Minimap2', '-minimap2', lambda m: ['-exact'] if m == 'exact' else []),
         ('BWA', '-bwa', lambda m: ['-exact'] if m == 'exact' else []),
         ('BLASTN', '-blastn', lambda m: ['-exact'] if m == 'exact' else []),
         ('Prokka', '-prokka', lambda m: ['-prokka_mode', m])]
for tool, flag, mode_args in TOOLS:
    for mode in ('exact', 'similar'):
        CONFIGS.append(('SYNBICT 2', tool, mode, V2,
                        (lambda f, e: lambda t, o: [
                            PY, '-m', 'sequences_to_features', '-n', NS,
                            '-ps', 'test.parts.sqlite', '-t', t, '-o', o,
                            f, '-m', '1000', '-M', '40', '-np', '-ni', *e])(flag, mode_args(mode))))

results = []
for ti, target in enumerate(targets):
    name = os.path.basename(target).rsplit('.', 1)[0]
    for version, tool, mode, root, build in CONFIGS:
        cwd = v2dir if version == 'SYNBICT 2' else WORK
        out = os.path.join(cwd, f'{name}_{tool}_{mode}.xml')
        res = timed(build(target, out), root, cwd)
        res.update(version=version, tool=tool, mode=mode, target=name)
        results.append(res)
        status = res.get('error', f"{res.get('seconds', 0):7.2f} s {res.get('peak_mb', 0):8.1f} MB")
        print(f'  {name:12s} {version} {tool:9s} {mode:8s} {status}', flush=True)
    with open(out_path, 'w') as f:
        json.dump({'library': lib, 'bi': b, 'runs': results}, f, indent=2)
print('wrote', out_path)
