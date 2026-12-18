"""10-plasmid trial: FlashText in SYNBICT 2 against the three aligners, timed
the way test_synbict_all_tools_new_parameter.py times the aligners."""
import os, sys, json, time, statistics
sys.path.insert(0, os.path.expanduser('~/git_repo/SYNBICT'))
FIG = os.path.expanduser('~/git_repo/synbict_paper_figures')
from sequences_to_features import load_sbol, FeatureLibrary
from sequences_to_features.sequences_to_features import build_indexes
from sequences_to_features.Annotator import TableFeatureMapper, SAMFeatureMapper
from sequences_to_features.FeatureAnnotatorBase import FeatureAnnotatorSimple
from sequences_to_features.FlashTextMatcher import FlashTextMatcher
from sequences_to_features.sbol_utils import sbol_sequence
from sequences_to_features.sequences_to_features import load_target_file
import subprocess, tempfile
SEED = 11
def qf(doc):
    with tempfile.NamedTemporaryFile(mode='w+', suffix='.fasta', delete=False) as f:
        f.write(f'>query_sequence\n{sbol_sequence(doc)}\n'); return f.name
def run(cmd, out):
    with open(out, 'w') as o, open(out + '.log', 'w') as e:
        subprocess.run(cmd, stdout=o, stderr=e, check=True)
P = 'test_part_store'
blast = lambda d, o: run(['blastn','-task','blastn','-word_size',str(SEED),'-query',qf(d),'-db',P,'-out',o,'-outfmt','6 std qlen slen nident'], o)
bwa = lambda d, o: run(['bwa','mem','-a','-T','0','-k',str(SEED),'-D','0','-W','10',P,qf(d)], o)
mm2 = lambda d, o: run(['minimap2','-ax','map-ont','-N','200','-p','0.01','-k',str(SEED),'-w','3',P+'.fasta',qf(d)], o)

def finish(lib, doc, inline, rc):
    simple = FeatureAnnotatorSimple(lib, inline, rc)
    simple.annotate(inline, rc, FeatureLibrary([doc], False), 40, in_place=True,
                    output_library=FeatureLibrary([], False), output_matches=False, exact_match=False)
def aligner(fn, out, mapper):
    def go(lib, doc):
        fn(doc, out)
        inline, rc = mapper(out).extract_matches(exact_match=True, min_feature_length=40)
        finish(lib, doc, inline, rc)
    return go
TRIE = {}
def ft_prebuilt(lib, doc):
    inline, rc = TRIE['m'].extract_matches(sbol_sequence(doc)); finish(lib, doc, inline, rc)
def ft_rebuild(lib, doc):
    m = FlashTextMatcher(P + '.fasta', 40)
    inline, rc = m.extract_matches(sbol_sequence(doc)); finish(lib, doc, inline, rc)

lib_paths = sorted(os.path.join(os.path.expanduser('~/git_repo/SYNBICT/example/jet_libs'), f) for f in os.listdir(os.path.expanduser('~/git_repo/SYNBICT/example/jet_libs')))
t = time.perf_counter(); lib = FeatureLibrary([load_sbol(p) for p in lib_paths]); print('load library %.1f s' % (time.perf_counter() - t))
build_indexes(lib_paths, P, P + '.parts.sqlite')
t = time.perf_counter(); TRIE['m'] = FlashTextMatcher(P + '.fasta', 40); print('build trie once %.2f s' % (time.perf_counter() - t))
COMBOS = [('flashtext_v2_prebuilt', ft_prebuilt), ('flashtext_v2_rebuild', ft_rebuild),
          ('blast_exact', aligner(blast, 'a.txt', TableFeatureMapper)),
          ('bwa_exact', aligner(bwa, 'a_bwa.sam', SAMFeatureMapper)),
          ('minimap2_exact', aligner(mm2, 'a_mm2.sam', SAMFeatureMapper))]
files = sys.argv[1:]
res = {}
for f in files:
    res[f] = {}
    for name, fn in COMBOS:
        doc = load_sbol(f) if f.endswith('.xml') else load_target_file(f)
        FeatureLibrary([doc], False)
        n0 = sum(len(cd.sequenceAnnotations) for cd in doc.componentDefinitions)
        t = time.perf_counter(); fn(lib, doc); ms = (time.perf_counter() - t) * 1000
        n1 = sum(len(cd.sequenceAnnotations) for cd in doc.componentDefinitions)
        res[f][name] = {'ms': ms, 'n': n1 - n0, 'len': len(sbol_sequence(doc))}
json.dump(res, open('v2.json', 'w'), indent=1)
