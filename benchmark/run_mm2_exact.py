"""Re-run minimap2 with the CURRENT Minimap2Aligner class, exact_match=True, min length 9.
Output format matches combined_minlen9_seed9.json (new_elements per plasmid)."""
import os, sys, json, time
SYNBICT = "/home/sophia/git_repo/SYNBICT"
EXP = "/home/sophia/git_repo/SYNBICT_experiment_and_analysis"
SBOL_DIR = os.path.join(EXP, "../AddGene2SBOL/AddGene2SBOL/addfull_sampled_100")
LIB_DIR = os.path.join(SYNBICT, "example/jet_libs")
INDEX_PREFIX = os.path.join(EXP, "test")       # test.fasta = the 4,889-part library
MINLEN = 9
INLINE = "http://sbols.org/v2#inline"
MAX = int(os.environ.get("MAX_FILES", "0"))
OUT = os.environ.get("OUT_JSON", "mm2_current_exact.json")
sys.path.insert(0, SYNBICT)
from sequences_to_features import load_sbol, FeatureLibrary
from sequences_to_features.Annotator import SAMFeatureMapper
from sequences_to_features.FeatureAnnotatorBase import FeatureAnnotatorSimple
from sequences_to_features.Minimap2Aligner import Minimap2Aligner

def get_sa_info(doc):
    r = {}
    for cd in doc.componentDefinitions:
        for sa in cd.sequenceAnnotations:
            if not sa.locations:
                continue
            loc = sa.locations[0]
            st = '+' if (loc.orientation is None or loc.orientation == INLINE) else '-'
            r[sa.displayId] = {"start": loc.start, "end": loc.end, "strand": st}
    return r

feature_library = FeatureLibrary([load_sbol(os.path.join(LIB_DIR, f)) for f in os.listdir(LIB_DIR)])
files = sorted(os.listdir(SBOL_DIR))
if MAX:
    files = files[:MAX]
data = {}
t0 = time.time()
for i, fname in enumerate(files):
    doc = load_sbol(os.path.join(SBOL_DIR, fname))
    before = get_sa_info(doc)
    length = next((len(s.elements) for s in doc.sequences), 0)
    aln = os.path.join(os.path.dirname(os.path.abspath(OUT)), "aln_mm2_exact.sam")
    t = time.perf_counter()
    Minimap2Aligner(INDEX_PREFIX).align(doc, aln, exact_match=True)
    inline_m, rc_m = SAMFeatureMapper(aln).extract_matches(exact_match=True, min_feature_length=MINLEN)
    simple = FeatureAnnotatorSimple(feature_library, inline_m, rc_m)
    simple.annotate(inline_m, rc_m, FeatureLibrary([doc], False), 40,
                    in_place=True, output_library=FeatureLibrary([], False),
                    output_matches=False, exact_match=False)
    ms = (time.perf_counter() - t) * 1000
    after = get_sa_info(doc)
    ne = {}
    for k in after.keys() - before.keys():
        info = after[k]
        ne[k.replace('_anno', '')] = {"start": info["start"], "end": info["end"], "strand": info["strand"]}
    data[fname] = {"mm2_current_exact": {"length": length, "time": round(ms, 2),
                                          "new_elements": ne, "number": len(ne)}}
    if (i + 1) % 50 == 0:
        print(f"  {i+1}/{len(files)}  {time.time()-t0:.0f}s", flush=True)
with open(OUT, "w") as f:
    json.dump(data, f, indent=2)
print("Done", OUT, len(data), "plasmids", f"{time.time()-t0:.0f}s")
