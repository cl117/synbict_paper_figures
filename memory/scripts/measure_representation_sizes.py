"""Where the memory actually goes: XML on disk vs pySBOL2 in RAM vs SQLite store.

usage: python measure.py LIB.xml [LIB2.xml ...]
Each stage runs in its own process so peak RSS is attributable.
"""
import os
import resource
import subprocess
import sys
import tempfile

STAGE = os.environ.get('STAGE')
LIBS = sys.argv[1:]


def peak_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


if STAGE == 'baseline':
    print(f'{peak_mb():.1f}')

elif STAGE == 'baseline_sbol2':
    # Importing sbol2 costs ~30 MB before any data is read. Subtract it, or
    # small libraries look far worse than they are.
    import sbol2  # noqa: F401
    print(f'{peak_mb():.1f}')

elif STAGE == 'pysbol2':
    import sbol2
    docs = []
    for lib in LIBS:
        d = sbol2.Document()
        d.read(lib)
        docs.append(d)
    n = sum(len(d.componentDefinitions) for d in docs)
    print(f'{peak_mb():.1f} {n}')

elif STAGE == 'flashtext':
    # What SYNBICT 1 adds on top: a trie over every part sequence.
    import sbol2
    from flashtext import KeywordProcessor
    kp = KeywordProcessor()
    nbases = 0
    for lib in LIBS:
        d = sbol2.Document()
        d.read(lib)
        for s in d.sequences:
            e = (s.elements or '').upper()
            if e:
                kp.add_keyword(e, s.identity)
                nbases += len(e)
    print(f'{peak_mb():.1f} {nbases}')

elif STAGE == 'store':
    sys.path.insert(0, os.environ.get('SYNBICT_ROOT', os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    from sequences_to_features.PartStore import PartStore
    out = tempfile.mkdtemp()
    path = os.path.join(out, 'parts.sqlite')
    PartStore.build(LIBS, path, fasta_path=os.path.join(out, 'p.fasta'),
                    protein_fasta_path=os.path.join(out, 'pp.fasta'))
    print(f'{peak_mb():.1f} {os.path.getsize(path) / 1e6:.2f} {out}')

else:
    xml_mb = sum(os.path.getsize(l) for l in LIBS) / 1e6
    env = dict(os.environ)
    py = sys.executable

    def run(stage):
        env['STAGE'] = stage
        r = subprocess.run([py, __file__] + LIBS, capture_output=True, text=True, env=env)
        if r.returncode:
            return None
        return r.stdout.split()

    base = float(run('baseline')[0])
    base_sbol2 = float(run('baseline_sbol2')[0])
    ps = run('pysbol2')
    ft = run('flashtext')
    st = run('store')

    print(f'library XML on disk        {xml_mb:8.2f} MB   ({ps[1]} ComponentDefinitions)')
    print(f'bare interpreter           {base:8.2f} MB')
    print(f'  + import sbol2           {base_sbol2:8.2f} MB   '
          f'(fixed {base_sbol2 - base:.0f} MB, charged to neither version)')
    print()
    print('SYNBICT 1 -- held in RAM for the whole process (data only, import subtracted)')
    print(f'  pySBOL2 objects          {float(ps[0]) - base_sbol2:8.2f} MB   '
          f'= {(float(ps[0]) - base_sbol2) / xml_mb:5.1f}x the XML, '
          f'{(float(ps[0]) - base_sbol2) * 1024 / int(ps[1]):.0f} kB per ComponentDefinition')
    if ft:
        print(f'  + FlashText trie         {float(ft[0]) - float(ps[0]):8.2f} MB   '
              f'= {(float(ft[0]) - float(ps[0])) * 1e6 / int(ft[1]):.0f} bytes per library base')
    else:
        print('  + FlashText trie            n/a      (flashtext not installed)')
    print()
    print(f'SYNBICT 2 -- what it writes to disk once')
    print(f'  SQLite store file        {float(st[1]):8.2f} MB   '
          f'= {float(st[1]) / xml_mb:5.2f}x the XML')
    print(f'  peak RSS while building  {float(st[0]) - base_sbol2:8.2f} MB   '
          f'(the build imports sbol2 too, for orphan sequences)')
    print(f'  (store at {st[2]})')
