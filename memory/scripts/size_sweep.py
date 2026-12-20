"""On-disk size of each representation, per library size.

For every library in libs/lib_N.xml (same generator as the loading sweep):
  sbol_xml_mb   the SBOL library file
  sqlite_mb     PartStore.build output (SYNBICT 2's part store)
  bwa_mb        bwa index files (.amb .ann .bwt .pac .sa)
  minimap2_mb   minimap2 .mmi
  blast_mb      makeblastdb files (.nhr .nin .nsq)

usage: python size_sweep.py WORKDIR V2_ROOT JET_LIBS_DIR N [N ...]
"""
import glob
import json
import os
import subprocess
import sys

workdir, v2_root, jet_dir = sys.argv[1], sys.argv[2], sys.argv[3]
sizes = [int(x) for x in sys.argv[4:]]
sys.path.insert(0, v2_root)
from sequences_to_features.PartStore import PartStore  # noqa: E402
from sequences_to_features.FeatureExtractor import FeatureExtractor  # noqa: E402

os.makedirs(workdir, exist_ok=True)
scripts = os.path.join(os.path.dirname(os.path.abspath(__file__)))
mk = '/home/sophia/git_repo/synbict_paper_figures/memory/scripts/make_library.py'
cidar = sorted(glob.glob(os.path.join(jet_dir, '*CIDAR*.xml')))
results = []


def size_of(pattern):
    files = glob.glob(pattern)
    return sum(os.path.getsize(f) for f in files) / 1e6


for n in sizes:
    lib = os.path.join(workdir, f'lib_{n}.xml')
    if not os.path.exists(lib):
        subprocess.run([sys.executable, mk, str(n), lib] + cidar, check=True,
                       stdout=subprocess.DEVNULL)
    d = os.path.join(workdir, f'n{n}')
    os.makedirs(d, exist_ok=True)
    prefix = os.path.join(d, 'test')
    sqlite = prefix + '.parts.sqlite'
    if os.path.exists(sqlite):
        os.remove(sqlite)
    PartStore.build([lib], sqlite, prefix + '.fasta', prefix + '_protein.fasta')
    for f in set(glob.glob(prefix + '.[bnm]*')):
        os.remove(f)
    for tool in ('bwa', 'blast', 'minimap2'):
        FeatureExtractor.build_index(prefix + '.fasta', prefix, tool)
    row = {
        'parts': n,
        'sbol_xml_mb': os.path.getsize(lib) / 1e6,
        'sqlite_mb': os.path.getsize(sqlite) / 1e6,
        'bwa_mb': sum(size_of(prefix + ext) for ext in ('.amb', '.ann', '.bwt', '.pac', '.sa')),
        'blast_mb': size_of(prefix + '.n[hisp]*'),
        'minimap2_mb': size_of(prefix + '.mmi'),
    }
    results.append(row)
    print(json.dumps(row), flush=True)

out = os.path.join(workdir, 'sizes.json')
with open(out, 'w') as f:
    json.dump(results, f, indent=2)
print('wrote', out)
