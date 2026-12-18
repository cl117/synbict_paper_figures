"""Peak RSS of one SYNBICT run, attributed to the phase that caused it.

Answers "which step is the peak?" for one target against one library, for:

  flashtext           SYNBICT 1 (master): whole library in pySBOL2 + FlashText trie
  flashtext_store     SYNBICT 2: FlashText trie built from the library FASTA, parts
                      read from the part store (-flashtext)
  bwa_exact           SYNBICT 2: BWA over the part store
  blast_exact         SYNBICT 2: BLASTN
  minimap2_exact      SYNBICT 2: Minimap2
  prokka_blast_exact  SYNBICT 2: BLASTN, then Prokka protein hits merged in

Each config runs in its own process -- peak RSS is a high-water mark, so two
configs in one process would report the larger one twice.

Sampling follows subprocess_peak.py in this repo: a background thread reads the
parent's RSS plus that of every descendant that has already exec'd. A
descendant still running this Python interpreter is a fork that has not exec'd
yet, and its RSS is a copy of the parent's -- counting it inflated a ~75 MB
blastn to 140-215 MB. Here the sampler also tags each sample with the phase
that was running, so the peak can be attributed rather than just reported.

Phases, in order:

  flashtext            load_target, load_library, build_trie, annotate
  flashtext_store      load_target, open_store, build_trie, align, annotate
  the four others      load_target, open_store, align, annotate
                       (prokka_blast_exact aligns twice: align, align_prokka)

The part store and the aligner indexes are built by `prep`, not measured here:
-bi is paid once per library, while everything this script measures is paid by
every run.

usage:
  python mem_profile_peak.py prep   --libdir DIR --workdir DIR [--v2-root DIR]
  python mem_profile_peak.py CONFIG --target F --workdir DIR
                                    [--libdir DIR] [--v1-root DIR] [--v2-root DIR]
                                    [--json OUT.json]
"""
import argparse
import glob
import json
import os
import sys
import threading
import time

import psutil

_PYTHON = os.path.realpath(sys.executable)
MIN_FEATURE_LENGTH = 40
MIN_TARGET_LENGTH = 40


def patch_packaging():
    """Restore packaging.version.NegativeInfinity, dropped in packaging 22.

    pySBOL2's OwnedObject.find_persistent_identity seeds its "newest version so
    far" with that sentinel, so on packaging >= 22 every lookup that falls back
    to a persistent-identity search dies with AttributeError. SYNBICT reaches
    that fallback whenever it copies a library part into a target document
    under a URI the document does not already hold verbatim, and whenever it
    makes a _v1 variant -- so the CLI crashes outright on an SBOL target, in
    exact and similar mode alike.

    SYNBICT already pins packaging < 22 in pyproject.toml and environment.yml,
    with the reason in a comment -- so hitting this means the environment has
    drifted off its own pin, not that SYNBICT is wrong. The shim exists so a
    measurement is not blocked by that; it is a no-op on a conforming
    environment, and it is not a substitute for fixing one.
    """
    import packaging.version as pv
    if hasattr(pv, 'NegativeInfinity'):
        return False

    class _NegativeInfinity:
        # Version.__gt__ returns NotImplemented against an unknown type, so
        # Python falls back to this object's reflected __lt__.
        def __lt__(self, other): return True
        def __le__(self, other): return True
        def __gt__(self, other): return False
        def __ge__(self, other): return False
        def __eq__(self, other): return isinstance(other, _NegativeInfinity)
        def __repr__(self): return '-Infinity'

    pv.NegativeInfinity = _NegativeInfinity()
    return True


# ---------------------------------------------------------------- sampling
def _is_forked_python(proc):
    """A descendant still running this interpreter has not exec'd its tool yet."""
    try:
        return os.path.realpath(proc.exe()) == _PYTHON
    except (psutil.Error, OSError):
        return True  # gone or unreadable: do not count it


class PhasePeak:
    """Sample RSS continuously; attribute each sample to the running phase."""

    def __init__(self, interval=0.01):
        self.interval = interval
        self.me = psutil.Process()
        self.phase = 'startup'
        self.order = []
        self.peaks = {}          # phase -> {'parent','child','combined'}
        self.seconds = {}        # phase -> wall seconds
        self.global_peak = 0.0
        self._stop = threading.Event()
        self._thread = threading.Thread(target=self._run, daemon=True)

    def _sample(self):
        try:
            parent = self.me.memory_info().rss
        except psutil.Error:
            return
        child = 0
        for proc in self.me.children(recursive=True):
            if _is_forked_python(proc):
                continue
            try:
                child += proc.memory_info().rss
            except psutil.Error:
                pass
        p = self.peaks.setdefault(self.phase,
                                  {'parent': 0.0, 'child': 0.0, 'combined': 0.0})
        p['parent'] = max(p['parent'], parent / 2 ** 20)
        p['child'] = max(p['child'], child / 2 ** 20)
        p['combined'] = max(p['combined'], (parent + child) / 2 ** 20)
        self.global_peak = max(self.global_peak, p['combined'])

    def _run(self):
        while not self._stop.is_set():
            self._sample()
            self._stop.wait(self.interval)

    def start(self):
        self._thread.start()
        return self

    def stop(self):
        self._stop.set()
        self._thread.join()
        self._sample()

    class _Phase:
        def __init__(self, outer, name):
            self.outer, self.name = outer, name

        def __enter__(self):
            self.outer._sample()           # close out the previous phase
            self.outer.phase = self.name
            self.outer.order.append(self.name)
            self.t0 = time.perf_counter()
            self.outer._sample()
            return self

        def __exit__(self, *exc):
            self.outer._sample()
            self.outer.seconds[self.name] = time.perf_counter() - self.t0
            self.outer.phase = f'after_{self.name}'
            return False

    def phase_ctx(self, name):
        return PhasePeak._Phase(self, name)


# ---------------------------------------------------------------- configs
def run_flashtext(peak, args):
    """SYNBICT 1: master. The library lives in pySBOL2, matching is FlashText."""
    sys.path.insert(0, args.v1_root)
    set_homespace(args)
    from sequences_to_features.sequences_to_features import (
        load_sbol, load_target_file, FeatureLibrary, FeatureAnnotater)

    with peak.phase_ctx('load_target'):
        doc = load_target_file(args.target)   # .xml or FASTA/GenBank
        # Before the aligner, as the CLI does: a FASTA comes back from the
        # converter as a bare Sequence with no ComponentDefinition, and it is
        # FeatureLibrary that adds definitions for orphan sequences.
        target_library = FeatureLibrary([doc], False)

    with peak.phase_ctx('load_library'):
        feature_docs = [load_sbol(f) for f in library_paths(args.libdir)]
        feature_library = FeatureLibrary(feature_docs)

    with peak.phase_ctx('build_trie'):
        annotater = FeatureAnnotater(feature_library, MIN_FEATURE_LENGTH)

    with peak.phase_ctx('annotate'):
        output_library = FeatureLibrary([], False)
        annotater.annotate(target_library, MIN_TARGET_LENGTH, in_place=True,
                           output_library=output_library, complete_matches=False,
                           strip_prefixes=[])
    return {'features': len(feature_library.features)}


def run_v2(peak, args):
    """SYNBICT 2: part store on disk, one aligner, exact mode."""
    sys.path.insert(0, args.v2_root)
    set_homespace(args)
    from sequences_to_features.PartStore import PartStore, StoreFeatureLibrary
    from sequences_to_features.FeatureLibrary import FeatureLibrary
    from sequences_to_features.FeatureAnnotatorBase import FeatureAnnotatorSimple
    from sequences_to_features.Annotator import SAMFeatureMapper, TableFeatureMapper
    from sequences_to_features.sequences_to_features import load_target_file

    prefix = os.path.join(args.workdir, 'test')
    store_path = prefix + '.parts.sqlite'

    with peak.phase_ctx('load_target'):
        doc = load_target_file(args.target)   # .xml or FASTA/GenBank
        # Before the aligner, as the CLI does: a FASTA comes back from the
        # converter as a bare Sequence with no ComponentDefinition, and it is
        # FeatureLibrary that adds definitions for orphan sequences.
        target_library = FeatureLibrary([doc], False)

    with peak.phase_ctx('open_store'):
        feature_library = StoreFeatureLibrary(PartStore(store_path))

    sam = os.path.join(args.workdir, 'aligned.sam')
    txt = os.path.join(args.workdir, 'aligned.txt')

    if args.config == 'flashtext_store':
        # FlashText has no index file: the trie is built in every run, from the
        # FASTA the three aligners index, so it is charged to the run.
        from sequences_to_features.FlashTextMatcher import FlashTextMatcher
        from sequences_to_features.sbol_utils import sbol_sequence
        with peak.phase_ctx('build_trie'):
            matcher = FlashTextMatcher(prefix + '.fasta', MIN_FEATURE_LENGTH)

    with peak.phase_ctx('align'):
        if args.config == 'flashtext_store':
            inline, rc = matcher.extract_matches(sbol_sequence(doc))
        elif args.config == 'bwa_exact':
            from sequences_to_features.BwaAligner import BwaAligner
            BwaAligner(prefix).align(doc, sam, True, query_seq=None)
            mapper = SAMFeatureMapper(sam)
            inline, rc = mapper.extract_matches(
                exact_match=True, min_feature_length=MIN_FEATURE_LENGTH,
                is_bowtie2=False)
        elif args.config == 'minimap2_exact':
            from sequences_to_features.Minimap2Aligner import Minimap2Aligner
            Minimap2Aligner(prefix).align(doc, sam, True, query_seq=None)
            mapper = SAMFeatureMapper(sam)
            inline, rc = mapper.extract_matches(
                exact_match=True, min_feature_length=MIN_FEATURE_LENGTH,
                is_bowtie2=False)
        else:                                   # blast_exact, prokka_blast_exact
            from sequences_to_features.BlastAligner import BlastAligner
            BlastAligner(prefix).align(doc, txt, True, query_seq=None)
            mapper = TableFeatureMapper(txt)
            inline, rc = mapper.extract_matches(
                exact_match=True, min_feature_length=MIN_FEATURE_LENGTH)

    if args.config == 'prokka_blast_exact':
        with peak.phase_ctx('align_prokka'):
            inline, rc = add_prokka_matches(args, doc, feature_library, inline, rc)

    with peak.phase_ctx('annotate'):
        output_library = FeatureLibrary([], False)
        simple = FeatureAnnotatorSimple(feature_library, inline, rc)
        simple.annotate(inline, rc, target_library, MIN_TARGET_LENGTH,
                        in_place=True, output_library=output_library,
                        output_matches=False)
    return {'matches': len(inline) + len(rc)}


def add_prokka_matches(args, doc, feature_library, inline, rc):
    """Prokka's protein hits, merged into the BLASTN matches (as curate does)."""
    from sequences_to_features.ProkkaAligner import ProkkaAligner
    from sequences_to_features.ProkkaParser import ProkkaParser
    from sequences_to_features.Annotator import ProkkaTableFeatureMapper

    prefix = os.path.join(args.workdir, 'test')
    protein_db = prefix + '_protein.fasta'
    if not os.path.exists(protein_db):
        raise FileNotFoundError(f'{protein_db} not found; run prep first')

    prokka_dir = os.path.join(args.workdir, 'PROKKA_SYNBICT')
    ProkkaAligner(doc, output_dir=prokka_dir, database_path=protein_db).align()

    hits = sorted(glob.glob(os.path.join(
        prokka_dir, 'PROKKA_SYNBICT.proteins.tmp.*.blast')))
    if not hits:
        return inline, rc

    table = ProkkaParser(os.path.join(prokka_dir, 'PROKKA_SYNBICT.gff'),
                         hits[-1]).parse_gff_and_blast()
    cds_id_map = feature_library.cds_id_map
    table['ids_sequence'] = [cds_id_map.get(cd) for cd in table['protein_id']]

    mapper = ProkkaTableFeatureMapper()
    p_inline, p_rc = mapper.extract_matches(table, mode='exact')
    return mapper.extend_list(inline, p_inline), mapper.extend_list(rc, p_rc)


def set_homespace(args):
    """What the CLI's -n does. Without it a FASTA target comes back from the
    converter with no sequence attached to its ComponentDefinition, and the
    aligner dies on doc.componentDefinitions[0].sequences[0]."""
    import sbol2
    sbol2.setHomespace(args.namespace)
    sbol2.Config.setOption('sbol_typed_uris', False)
    sbol2.Config.setOption('sbol_compliant_uris', True)


def library_paths(libdir):
    return sorted(os.path.join(libdir, f) for f in os.listdir(libdir)
                  if f.endswith(('.xml', '.sbol')))


# ---------------------------------------------------------------- prep
def prep(args):
    """Build the part store, the library FASTAs and the three aligner indexes."""
    sys.path.insert(0, args.v2_root)
    from sequences_to_features.PartStore import PartStore
    from sequences_to_features.FeatureExtractor import FeatureExtractor

    os.makedirs(args.workdir, exist_ok=True)
    prefix = os.path.join(args.workdir, 'test')
    t0 = time.perf_counter()
    PartStore.build(library_paths(args.libdir), prefix + '.parts.sqlite',
                    prefix + '.fasta', prefix + '_protein.fasta')
    for tool in ('bwa', 'blast', 'minimap2'):
        FeatureExtractor.build_index(prefix + '.fasta', prefix, tool)
    print(f'prep: store + 3 indexes in {time.perf_counter() - t0:.1f} s -> {prefix}*')


# ---------------------------------------------------------------- main
CONFIGS = ('flashtext', 'flashtext_store', 'bwa_exact', 'blast_exact', 'minimap2_exact',
           'prokka_blast_exact')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('config', choices=('prep',) + CONFIGS)
    ap.add_argument('--target')
    ap.add_argument('--libdir', default=os.environ.get('JET_LIBS', ''))
    ap.add_argument('--workdir', required=True)
    ap.add_argument('--v1-root', default=os.environ.get('V1_ROOT', ''),
                help='a checkout of master (FlashText)')
    ap.add_argument('--v2-root', default=os.environ.get('V2_ROOT', ''))
    ap.add_argument('--namespace', default='http://examples.org')
    ap.add_argument('--json')
    args = ap.parse_args()

    if args.config == 'prep':
        return prep(args)
    if not args.target:
        ap.error('--target is required')

    if patch_packaging():
        print('note: shimmed packaging.version.NegativeInfinity '
              '(pySBOL2 needs it; packaging >= 22 removed it)', file=sys.stderr)

    peak = PhasePeak().start()
    try:
        extra = (run_flashtext if args.config == 'flashtext' else run_v2)(peak, args)
    finally:
        peak.stop()

    rows = []
    print(f'\n=== {args.config} ===')
    print(f'{"phase":16s} {"seconds":>9} {"peak MB":>9} {"of which tool":>14}')
    for name in peak.order:
        p = peak.peaks[name]
        rows.append({'phase': name, 'seconds': peak.seconds.get(name),
                     'peak_mb': p['combined'], 'tool_mb': p['child']})
        print(f'{name:16s} {peak.seconds.get(name, 0):9.2f} {p["combined"]:9.1f} '
              f'{p["child"]:14.1f}')
    top = max(rows, key=lambda r: r['peak_mb'])
    print(f'\npeak phase: {top["phase"]}  ({top["peak_mb"]:.1f} MB)')

    if args.json:
        with open(args.json, 'w') as f:
            json.dump({'config': args.config, 'target': args.target,
                       'libdir': args.libdir, 'global_peak_mb': peak.global_peak,
                       'peak_phase': top['phase'], 'phases': rows, **extra}, f, indent=2)


if __name__ == '__main__':
    main()
