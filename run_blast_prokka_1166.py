"""BLASTN (similar mode, seed 11) + Prokka (all) on the 1,166 plasmids of Figure 2.

Output: one CSV row per plasmid in the addgene_summary.csv format, method = blast_similar_prokka_all.

The annotation step follows test_synbict_all_tools_new_parameter.py (seed-11 BLASTN, same
index, min feature 40, min target 40, linear, no NMS) and adds the Prokka step from
test_synbict_all_files_blast_prokka.py (ProkkaAligner -> ProkkaParser -> ProkkaTableFeatureMapper
mode 'all'). The library CLI (sequences_to_features.main) is not used: on the part-store branch
it fails on these inputs before writing output.

Env overrides: LIMIT (first N plasmids, for smoke tests), SEED_SIZE (default 11),
OUT_CSV, WORK_DIR (scratch for per-plasmid Prokka output).
"""
import csv
import os
import shutil
import sys
import tempfile
import time
import glob

EXP_DIR = os.path.dirname(os.path.abspath(__file__))
SYNBICT_DIR = os.environ.get("SYNBICT_DIR", os.path.join(EXP_DIR, "..", "SYNBICT"))
SBOL_DIR = os.path.join(EXP_DIR, "data", "addfull_sampled_100")
LIB_DIR = os.path.join(EXP_DIR, "data", "jet_libs")
INDEX_PREFIX = os.path.join(EXP_DIR, "test_part_store")  # index built by the k11 run
PROKKA_BIN = os.path.join(SYNBICT_DIR, "prokka-1.14.6", "bin", "prokka")  # bundled 1.14.6
CONDA_BIN = os.path.expanduser("~/miniconda3/envs/synbict_conda/bin")

SEED_SIZE = int(os.environ.get("SEED_SIZE", "11"))
LIMIT = int(os.environ.get("LIMIT", "0"))
OUT_CSV = os.environ.get("OUT_CSV", os.path.join(EXP_DIR, "addgene_blast_prokka_all_1166.csv"))
WORK_DIR = os.environ.get("WORK_DIR") or tempfile.mkdtemp(prefix="blast_prokka_1166_")
METHOD = "blast_similar_prokka_all"
MIN_FEATURE_LENGTH = 40
MIN_TARGET_LENGTH = 40
FIELDS = ["display_id", "method", "length", "time_ms", "num_annotations", "coverage", "annotated_elements"]

# blastn, perl (XML::Simple), barrnap, aragorn from synbict_conda, first on PATH.
os.environ["PATH"] = CONDA_BIN + ":" + os.environ["PATH"]
sys.path.insert(0, SYNBICT_DIR)
sys.path.insert(0, EXP_DIR)

# sbol2 (old) calls packaging.version.NegativeInfinity, which packaging >= 22 removed.
# This sentinel sorts below every version, as the old constant did; only that lookup uses it.
import packaging.version as _pv


class _NegativeInfinity:
    def __lt__(self, other):
        return True

    def __gt__(self, other):
        return False

    def __eq__(self, other):
        return isinstance(other, _NegativeInfinity)

    def __repr__(self):
        return "-inf"


if not hasattr(_pv, "NegativeInfinity"):
    _pv.NegativeInfinity = _NegativeInfinity()

from rdflib import URIRef  # noqa: E402
from sequences_to_features import load_sbol, FeatureLibrary  # noqa: E402
from sequences_to_features.Annotator import TableFeatureMapper, ProkkaTableFeatureMapper  # noqa: E402
from sequences_to_features.FeatureAnnotatorBase import FeatureAnnotatorSimple  # noqa: E402
from sequences_to_features.FeatureExtractor import FeatureExtractor  # noqa: E402
from sequences_to_features.BlastAligner import BlastAligner  # noqa: E402
from sequences_to_features.ProkkaAligner import ProkkaAligner  # noqa: E402
from sequences_to_features.ProkkaParser import ProkkaParser  # noqa: E402
from all_tools_json_to_csv import merge_coverage, element_names  # noqa: E402

# Module object (the package attribute of the same name is the class). Without this the
# lookup gives ./prokka-1.14.6 relative to cwd.
sys.modules["sequences_to_features.ProkkaAligner"].PROKKA_BIN = PROKKA_BIN


class SeedBlastAligner(BlastAligner):
    """BlastAligner with word_size = SEED_SIZE (library default is 9)."""

    def align(self, query_sbol, output_sam_path, exact_match=False, query_seq=None):
        import subprocess
        import tempfile as _tf
        from sequences_to_features.sbol_utils import sbol_sequence
        seq = query_seq if query_seq is not None else sbol_sequence(query_sbol)
        with _tf.NamedTemporaryFile(mode="w+", suffix=".fasta", delete=False) as f:
            f.write(f">query_sequence\n{seq}\n")
            fasta_path = f.name
        cmd = ["blastn", "-task", "blastn", "-word_size", str(SEED_SIZE),
               "-query", fasta_path, "-db", self.index_prefix,
               "-out", output_sam_path, "-outfmt", "6 std qlen slen nident"]
        with open(output_sam_path, "w") as out, open(output_sam_path + ".log", "w") as err:
            subprocess.run(cmd, stdout=out, stderr=err, check=True)
        os.remove(fasta_path)


def get_sa_info(doc):
    result = {}
    for cd in doc.componentDefinitions:
        if len(cd.sequenceAnnotations) == 0:
            continue
        for sa in cd.sequenceAnnotations:
            if not sa.locations:
                continue
            result[sa.displayId] = {"start": sa.locations[0].start, "end": sa.locations[0].end}
    return result


def sequence_length(doc):
    for seq in doc.sequences:
        return len(seq.elements)
    return 0


def get_feature_library():
    paths = sorted(os.path.join(LIB_DIR, f) for f in os.listdir(LIB_DIR))
    feature_docs = [load_sbol(p) for p in paths]
    return FeatureLibrary(feature_docs), feature_docs


def annotate_one(feature_library, doc, blast, fe, prokka_dir):
    """BLASTN similar + Prokka all, then annotate doc in place (mirrors test_annotate)."""
    align_path = prokka_dir + "_aligned.txt"  # outside prokka_dir: ProkkaAligner rmtree()s that dir
    blast.align(doc, align_path, False)
    mapper = TableFeatureMapper(align_path)
    inline_matches, rc_matches = mapper.extract_matches(exact_match=False, min_feature_length=MIN_FEATURE_LENGTH)

    prokka = ProkkaAligner(doc, output_dir=prokka_dir, database_path=fe.protein_db_path)
    prokka.align()
    matches = sorted(glob.glob(os.path.join(prokka_dir, "PROKKA_SYNBICT.proteins.tmp.*.blast")))
    if matches:
        gff_path = os.path.join(prokka_dir, "PROKKA_SYNBICT.gff")
        final_df = ProkkaParser(gff_path, matches[-1]).parse_gff_and_blast()
        final_df["ids_sequence"] = [fe.cds_id_map.get(cd) for cd in final_df["protein_id"]]
        prokka_mapper = ProkkaTableFeatureMapper()
        p_inline, p_rc = prokka_mapper.extract_matches(final_df, mode="all")
        inline_matches = prokka_mapper.extend_list(inline_matches, p_inline)
        rc_matches = prokka_mapper.extend_list(rc_matches, p_rc)

    simple = FeatureAnnotatorSimple(feature_library, inline_matches, rc_matches)
    target_library = FeatureLibrary([doc], False)
    simple.annotate(inline_matches, rc_matches, target_library, MIN_TARGET_LENGTH,
                    in_place=True, output_library=FeatureLibrary([], False),
                    output_matches=False, exact_match=False)


def main():
    os.makedirs(WORK_DIR, exist_ok=True)
    files = sorted(os.listdir(SBOL_DIR))
    if LIMIT:
        files = files[:LIMIT]

    done = set()
    write_header = not os.path.exists(OUT_CSV)
    if not write_header:
        with open(OUT_CSV, newline="") as f:
            done = {row["display_id"] for row in csv.DictReader(f)}

    feature_library, feature_docs = get_feature_library()
    fe = FeatureExtractor(feature_docs)
    fe.protein_db_path = os.path.join(WORK_DIR, "database_protein.fasta")
    fe.write_protein_fasta(fe.protein_db_path)
    blast = SeedBlastAligner(INDEX_PREFIX)
    prokka_dir = os.path.join(WORK_DIR, "PROKKA_SYNBICT")

    print(f"plasmids: {len(files)}  already done: {len(done)}  WORK_DIR: {WORK_DIR}", flush=True)
    errors = 0
    with open(OUT_CSV, "a", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS)
        if write_header:
            writer.writeheader()
        for i, fname in enumerate(files, 1):
            display_id = os.path.splitext(fname)[0]
            if display_id in done:
                continue
            try:
                doc = load_sbol(os.path.join(SBOL_DIR, fname))
                length = sequence_length(doc)
                sa_before = get_sa_info(doc)
                start = time.perf_counter()
                annotate_one(feature_library, doc, blast, fe, prokka_dir)
                elapsed_ms = (time.perf_counter() - start) * 1000
                sa_after = get_sa_info(doc)
                new_elements = {k.replace("_anno", ""): sa_after[k]
                                for k in sa_after.keys() - sa_before.keys()}
            except Exception as exc:
                errors += 1
                print(f"[{i}/{len(files)}] ERROR {display_id}: {type(exc).__name__}: {exc}", flush=True)
                continue
            writer.writerow({
                "display_id": display_id,
                "method": METHOD,
                "length": length,
                "time_ms": round(elapsed_ms, 2),
                "num_annotations": len(new_elements),
                "coverage": round(merge_coverage(new_elements, length), 4),
                "annotated_elements": element_names(new_elements),
            })
            f.flush()
            os.fsync(f.fileno())
            if i % 50 == 0 or i == len(files):
                print(f"[{i}/{len(files)}] done, errors so far {errors}", flush=True)
    print(f"finished: {OUT_CSV}  errors: {errors}", flush=True)


if __name__ == "__main__":
    main()
