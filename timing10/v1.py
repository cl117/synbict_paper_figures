"""Same 10 plasmids through SYNBICT 1, timed as test_synbict_all_files.py did
(trie build + annotate inside the timer), and with the trie build split out."""
import os, sys, json, time
sys.path.insert(0, os.path.expanduser('~/git_repo/synbict-v1'))
FIG = os.path.expanduser('~/git_repo/synbict_paper_figures')
from sequences_to_features import load_sbol, FeatureLibrary, FeatureAnnotater
from sequences_to_features.sequences_to_features import load_target_file
lib_paths = sorted(os.path.join(os.path.expanduser('~/git_repo/SYNBICT/example/jet_libs'), f) for f in os.listdir(os.path.expanduser('~/git_repo/SYNBICT/example/jet_libs')))
lib = FeatureLibrary([load_sbol(p) for p in lib_paths])
files = sys.argv[1:]
res = {}
for f in files:
    doc = load_sbol(f) if f.endswith('.xml') else load_target_file(f)
    FeatureLibrary([doc], False); tid = doc.componentDefinitions[0].identity
    n0 = len(doc.getComponentDefinition(tid).sequenceAnnotations)
    t0 = time.perf_counter()
    target_library = FeatureLibrary([doc], False); output_library = FeatureLibrary([], False)
    a = FeatureAnnotater(lib, min_feature_length=40)
    t1 = time.perf_counter()
    a.annotate(target_library, min_target_length=40, in_place=True, output_library=output_library, complete_matches=False, strip_prefixes=[])
    t2 = time.perf_counter()
    n1 = len(doc.getComponentDefinition(tid).sequenceAnnotations)
    res[f] = {'ms': (t2 - t0) * 1000, 'trie_ms': (t1 - t0) * 1000, 'annotate_ms': (t2 - t1) * 1000, 'n': n1 - n0}
json.dump(res, open('v1.json', 'w'), indent=1)
