"""Loading only: what each version pays to make a library usable.

SYNBICT 1 (master)  load_sbol -> FeatureLibrary -> FeatureAnnotater
                    (FeatureAnnotater.__init__ builds the FlashText trie)
SYNBICT 2 build     PartStore.build  -- the one-time -bi step
SYNBICT 2 open      PartStore(path) + StoreFeatureLibrary  -- every run

Each stage runs in its own process; wall time and peak RSS are reported with
that stage's import cost already subtracted, so the numbers are the data, not
the interpreter.

usage: python bench_loading.py OUT.json LIB.xml [LIB.xml ...]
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
MIN_FEATURE_LENGTH = 40

STAGE = os.environ.get('STAGE')
peak_mb = lambda: resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


def emit(t, base):
    print(json.dumps({'seconds': t, 'peak_mb': peak_mb() - base}))


if STAGE:
    lib = sys.argv[1:]
    # Cap the address space so a stage that would exhaust RAM fails with a
    # MemoryError in its own process instead of pushing the machine into swap
    # and taking the OOM killer's choice of victim.
    if os.environ.get('MAXMEM_GB'):
        cap = int(float(os.environ['MAXMEM_GB']) * 1024 ** 3)
        resource.setrlimit(resource.RLIMIT_AS, (cap, cap))

    if STAGE == 'v1':
        sys.path.insert(0, V1)
        from sequences_to_features.sequences_to_features import (
            load_sbol, FeatureLibrary, FeatureAnnotater)
        base = peak_mb()
        t0 = time.perf_counter()
        docs = [load_sbol(f) for f in lib]
        flib = FeatureLibrary(docs)
        ann = FeatureAnnotater(flib, MIN_FEATURE_LENGTH)     # builds the trie
        emit(time.perf_counter() - t0, base)
        assert ann is not None

    elif STAGE == 'v2_build':
        sys.path.insert(0, V2)
        from sequences_to_features.PartStore import PartStore
        out = os.environ['STORE']
        base = peak_mb()
        t0 = time.perf_counter()
        PartStore.build(lib, out, fasta_path=out + '.fasta',
                        protein_fasta_path=out + '.protein.fasta')
        emit(time.perf_counter() - t0, base)

    elif STAGE == 'v2_open':
        sys.path.insert(0, V2)
        from sequences_to_features.PartStore import PartStore, StoreFeatureLibrary
        path = os.environ['STORE']
        base = peak_mb()
        t0 = time.perf_counter()
        store = PartStore(path)
        flib = StoreFeatureLibrary(store)
        n = flib.max_feature_length()
        emit(time.perf_counter() - t0, base)
        assert n >= 0
    sys.exit()

# ---------------------------------------------------------------- driver
out_path, libs = sys.argv[1], sys.argv[2:]
# Which stages to run, and how long to let one take. SYNBICT 1's loading is
# superlinear in library size, so at the top of the range it is the stage that
# needs a ceiling; the two store stages are flat and always cheap.
STAGES = os.environ.get('STAGES', 'v1,v2_build,v2_open').split(',')
TIMEOUT = float(os.environ.get('TIMEOUT', 3600))
results = []
for lib in libs:
    n_parts = int(os.path.basename(lib).split('_')[1].split('.')[0])
    xml_mb = os.path.getsize(lib) / 1e6
    row = {'parts': n_parts, 'xml_mb': xml_mb, 'library': lib}
    store = lib + '.sqlite'
    for stage in STAGES:
        env = dict(os.environ, STAGE=stage, STORE=store)
        t0 = time.perf_counter()
        try:
            r = subprocess.run([sys.executable, __file__, lib], capture_output=True,
                               text=True, env=env, timeout=TIMEOUT)
        except subprocess.TimeoutExpired:
            row[stage] = {'error': [f'did not finish within {TIMEOUT:.0f} s'],
                          'wall': time.perf_counter() - t0}
            print(f'  {n_parts:>7} {stage:9s} TIMEOUT after {TIMEOUT:.0f} s', flush=True)
            continue
        if r.returncode != 0:
            row[stage] = {'error': r.stderr.strip().splitlines()[-1:] or ['failed'],
                          'wall': time.perf_counter() - t0}
            print(f'  {n_parts:>7} {stage:9s} FAILED: {row[stage]["error"]}', flush=True)
            continue
        row[stage] = json.loads(r.stdout.strip().splitlines()[-1])
        print(f'  {n_parts:>7} parts  {stage:9s} {row[stage]["seconds"]:8.2f} s '
              f'{row[stage]["peak_mb"]:9.1f} MB', flush=True)
    results.append(row)
    with open(out_path, 'w') as f:
        json.dump(results, f, indent=2)
print('wrote', out_path)
