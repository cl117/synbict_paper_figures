"""Re-run BLASTN / BWA / minimap2 (exact and similar) on the 1,166-plasmid
Addgene sample with the current SYNBICT `part-store` branch.

Differences from test_synbict_all_tools.py:
  * indexes are built with sequences_to_features.build_indexes(), which streams
    the feature libraries once into the on-disk part store and writes the DNA
    FASTA the aligners index (instead of FeatureExtractor.write_fasta +
    build_index per tool);
  * the benchmark parameters are stated explicitly:
      min_feature_length = 40, pid_threshold = 95 (no NMS), linear targets
    (the same values the existing benchmark uses);
  * relative paths instead of /home/sophia/...;
  * output goes to combined_all_tools_results_part_store.json, so the existing
    combined_all_tools_results.json is left untouched.

Environment variables (optional):
  LIMIT=N   only annotate the first N plasmids (smoke test); 0 = all
"""
import os
import sys
import json
import time

from rdflib import URIRef

from sequences_to_features import load_sbol, FeatureLibrary
from sequences_to_features.sequences_to_features import build_indexes
from sequences_to_features.Annotator import TableFeatureMapper, SAMFeatureMapper
from sequences_to_features.FeatureAnnotatorBase import FeatureAnnotatorSimple
from sequences_to_features.BlastAligner import BlastAligner
from sequences_to_features.BwaAligner import BwaAligner
from sequences_to_features.Minimap2Aligner import Minimap2Aligner
from sequences_to_features.sbol_utils import sbol_sequence
import subprocess
import tempfile

# Seed size used by the aligners. The part-store SYNBICT branch uses 9
# (BlastAligner -word_size 9, BwaAligner -k 9, Minimap2Aligner -k 9); the
# original combined_all_tools_results.json run used 11, so this script
# overrides the three aligners to 11 and leaves the SYNBICT library untouched.
SEED_SIZE = int(os.environ.get("SEED_SIZE", "11"))  # override with env SEED_SIZE


def _query_fasta(query_sbol, query_seq=None):
    seq = query_seq if query_seq is not None else sbol_sequence(query_sbol)
    with tempfile.NamedTemporaryFile(mode="w+", suffix=".fasta", delete=False) as f:
        f.write(f">query_sequence\n{seq}\n")
        return f.name


class SeedBlastAligner(BlastAligner):
    """BlastAligner with word_size = SEED_SIZE (library default is 9)."""

    def align(self, query_sbol, output_sam_path, exact_match=False, query_seq=None):
        fasta_path = _query_fasta(query_sbol, query_seq)
        cmd = ["blastn", "-task", "blastn", "-word_size", str(SEED_SIZE),
               "-query", fasta_path, "-db", self.index_prefix,
               "-out", output_sam_path, "-outfmt", "6 std qlen slen nident"]
        with open(output_sam_path, "w") as out, open(output_sam_path + ".log", "w") as err:
            subprocess.run(cmd, stdout=out, stderr=err, check=True)


class SeedBwaAligner(BwaAligner):
    """BwaAligner with -k = SEED_SIZE (library default is 9)."""

    def align(self, query_sbol, output_sam_path, exact_match=False, query_seq=None):
        fasta_path = _query_fasta(query_sbol, query_seq)
        cmd = ["bwa", "mem", "-a", "-T", "0", "-k", str(SEED_SIZE), "-D", "0", "-W", "10",
               self.index_prefix, fasta_path]
        with open(output_sam_path, "w") as out, open(output_sam_path + ".log", "w") as err:
            subprocess.run(cmd, stdout=out, stderr=err, check=True)


class SeedMinimap2Aligner(Minimap2Aligner):
    """Minimap2Aligner with -k = SEED_SIZE (library default is 9)."""

    def align(self, query_sbol, output_sam_path, exact_match=False, query_seq=None):
        fasta_path = _query_fasta(query_sbol, query_seq)
        cmd = ["minimap2", "-ax", "map-ont", "-N", "200", "-p", "0.01",
               "-k", str(SEED_SIZE), "-w", "3", f"{self.index_prefix}.fasta", fasta_path]
        with open(output_sam_path, "w") as out, open(output_sam_path + ".log", "w") as err:
            subprocess.run(cmd, stdout=out, stderr=err, check=True)


# blastn / bwa / minimap2 / samtools live in the conda env on this machine.
os.environ["PATH"] = os.path.expanduser("~/miniconda3/bin") + ":" + os.environ["PATH"]

print("Python:", sys.executable)

# ── Benchmark parameters ─────────────────────────────────────────────────────
MIN_FEATURE_LENGTH = 40     # minimum feature length for matches and annotation
MIN_TARGET_LENGTH = 40      # passed as min_target_length to simple.annotate
PID_THRESHOLD = 95.0        # similar-mode identity threshold (exact mode ignores it)
NMS = False                 # NMS is for circuit reconstruction, not the benchmark
CIRCULAR = False            # benchmark targets are linear
INDEX_PREFIX = "test_part_store"
PART_STORE_PATH = "test_part_store.parts.sqlite"
LIMIT = int(os.environ.get("LIMIT", "0"))
OUT_FILE = os.environ.get("OUT_FILE", f"combined_all_tools_results_part_store_k{SEED_SIZE}.json")

DCTERMS_TITLE = URIRef("http://purl.org/dc/terms/title")

SBOL_DIR = "data/addfull_sampled_100"
LIB_DIR = "data/jet_libs"
INLINE = "http://sbols.org/v2#inline"


def get_library_paths():
    return sorted(os.path.join(LIB_DIR, f) for f in os.listdir(LIB_DIR))


def get_feature_library():
    paths = get_library_paths()
    feature_docs = [load_sbol(p) for p in paths]
    return FeatureLibrary(feature_docs), paths


def create_indexes(library_paths):
    # Part store + FASTA + BWA / BLAST / minimap2 indexes, in one pass.
    build_indexes(library_paths, INDEX_PREFIX, PART_STORE_PATH)
    return (SeedBlastAligner(INDEX_PREFIX),
            SeedBwaAligner(INDEX_PREFIX),
            SeedMinimap2Aligner(INDEX_PREFIX))


def annotate(feature_library, doc, matches_fn, output_path, exact_match, mapper_cls):
    """Shared annotation step: align, map to features, annotate the target doc."""
    matches_fn(doc, output_path, exact_match)
    mapper = mapper_cls(output_path)
    inline_matches, rc_matches = mapper.extract_matches(
        exact_match=exact_match, min_feature_length=MIN_FEATURE_LENGTH
    )
    simple = FeatureAnnotatorSimple(feature_library, inline_matches, rc_matches)
    target_library = FeatureLibrary([doc], False)
    output_library = FeatureLibrary([], False)
    simple.annotate(
        inline_matches, rc_matches, target_library, MIN_TARGET_LENGTH,
        in_place=True, output_library=output_library,
        output_matches=False, exact_match=False
    )


def annotate_blast(feature_library, doc, blast, exact_match=True):
    annotate(feature_library, doc, blast.align, "aligned.txt", exact_match, TableFeatureMapper)


def annotate_bwa(feature_library, doc, bwa, exact_match=True):
    annotate(feature_library, doc, bwa.align, "aligned_bwa.sam", exact_match, SAMFeatureMapper)


def annotate_minimap2(feature_library, doc, minimap2, exact_match=True):
    annotate(feature_library, doc, minimap2.align, "aligned_minimap2.sam", exact_match, SAMFeatureMapper)


def get_sa_info(doc):
    result = {}
    for cd in doc.componentDefinitions:
        for sa in cd.sequenceAnnotations:
            if not sa.locations:
                continue
            loc = sa.locations[0]
            strand = "+" if (loc.orientation is None or loc.orientation == INLINE) else "-"
            result[sa.displayId] = {"start": loc.start, "end": loc.end, "strand": strand}
    return result


def run_combo(annotate_fn, feature_library, doc_path):
    doc = load_sbol(doc_path)
    sa_before = get_sa_info(doc)
    length = len(next(iter(doc.sequences)).elements)

    start = time.perf_counter()
    annotate_fn(feature_library, doc)
    elapsed_ms = (time.perf_counter() - start) * 1000

    sa_after = get_sa_info(doc)
    new_elements = {}
    for k in sa_after.keys() - sa_before.keys():
        info = sa_after[k]
        new_elements[k.replace("_anno", "")] = {
            "start": info["start"], "end": info["end"], "strand": info["strand"]
        }

    return {
        "length": length,
        "time": round(elapsed_ms, 2),
        "new_elements": new_elements,
        "number": len(new_elements),
    }


# ── Main ─────────────────────────────────────────────────────────────────────
feature_library, library_paths = get_feature_library()
blast, bwa, minimap2 = create_indexes(library_paths)

COMBOS = [
    ("blast_exact", lambda fl, doc: annotate_blast(fl, doc, blast, exact_match=True)),
    ("blast_similar", lambda fl, doc: annotate_blast(fl, doc, blast, exact_match=False)),
    ("bwa_exact", lambda fl, doc: annotate_bwa(fl, doc, bwa, exact_match=True)),
    ("bwa_similar", lambda fl, doc: annotate_bwa(fl, doc, bwa, exact_match=False)),
    ("minimap2_exact", lambda fl, doc: annotate_minimap2(fl, doc, minimap2, exact_match=True)),
    ("minimap2_similar", lambda fl, doc: annotate_minimap2(fl, doc, minimap2, exact_match=False)),
]

sbol_files = sorted(os.listdir(SBOL_DIR))
if LIMIT:
    sbol_files = sbol_files[:LIMIT]

with open(OUT_FILE, "w") as f:
    f.write("{\n")
    for ind, file in enumerate(sbol_files):
        print(f"\n=== [{ind + 1}/{len(sbol_files)}] {file} ===")
        doc_path = os.path.join(SBOL_DIR, file)
        file_results = {}
        for label, annotate_fn in COMBOS:
            print(f"  Running combo: {label}")
            try:
                file_results[label] = run_combo(annotate_fn, feature_library, doc_path)
            except Exception as e:  # keep going; record the failure for this combo
                file_results[label] = {"error": str(e)}
        json_str = json.dumps(file_results, indent=2)
        comma = "," if ind < len(sbol_files) - 1 else ""
        f.write(f'  "{os.path.basename(file)}": {json_str}{comma}\n')
        f.flush()
        os.fsync(f.fileno())
    f.write("}\n")

print(f"\nDone. Results saved to {OUT_FILE}")
