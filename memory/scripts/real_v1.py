"""SYNBICT 1 loading on the real jet library, split into its three stages."""
import glob, os, resource, sys, time
sys.path.insert(0, os.environ['V1_ROOT'])
from sequences_to_features.sequences_to_features import (
    load_sbol, FeatureLibrary, FeatureAnnotater)

libs = sorted(glob.glob(os.path.join(os.environ['JET_LIBS'], '*.xml')))
mb = lambda: resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
base = mb()
print(f'{len(libs)} files, {sum(os.path.getsize(f) for f in libs)/1e6:.1f} MB XML', flush=True)

t0 = time.perf_counter(); docs = [load_sbol(f) for f in libs]
t1 = time.perf_counter(); print(f'load_sbol         {t1-t0:8.1f} s  {mb()-base:8.1f} MB', flush=True)
fl = FeatureLibrary(docs)
t2 = time.perf_counter(); print(f'FeatureLibrary    {t2-t1:8.1f} s  {mb()-base:8.1f} MB', flush=True)
FeatureAnnotater(fl, 40)
t3 = time.perf_counter(); print(f'FeatureAnnotater  {t3-t2:8.1f} s  {mb()-base:8.1f} MB', flush=True)

ncd = sum(len(d.componentDefinitions) for d in docs)
nseq = sum(len(d.sequences) for d in docs)
bases = sum(len(f.nucleotides) for f in fl.features)
print(f'\nTOTAL             {t3-t0:8.1f} s  {mb()-base:8.1f} MB', flush=True)
print(f'CD={ncd}  Sequence={nseq}  features={len(fl.features)}  bases={bases}', flush=True)
