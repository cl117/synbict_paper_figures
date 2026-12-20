"""Regenerate all annotation-benchmark tables from the saved result files.

Reproducible: reads the combined_*.json result files + gt_9_13bp.csv + test.fasta
and prints
  Table 2      -- min_length 40, long parts, ground truth = BLASTN word_size 11
  Table hybrid -- min_length 9,  all lengths, GT = BLASTN(>=14bp) + exhaustive(9-13bp)
  Timing summary (median ms/plasmid)

Key detail: feature display_ids such as `BO_28012` end in `_<digits>` that is
part of the NAME, not an annotation instance suffix. libname() strips the
trailing `_<n>` only when the result is still a known library id, so lengths and
keys are correct (see the earlier BO_28012 -> BO bug).

Run:  python3 analysis_tables.py            (statistics.py name clash: run elsewhere
      or `python3 -I analysis_tables.py`)
"""
import json, csv, re, os

HERE = os.path.dirname(os.path.abspath(__file__))


def _p(name):
    return os.path.join(HERE, name)


# ---- feature lengths + robust library-name resolution ----------------------
def load_reflen():
    reflen, cur = {}, None
    for line in open(_p("test.fasta")):
        if line.startswith(">"):
            cur = line[1:].split()[0].rstrip("/").split("/")[-2]
            reflen[cur] = 0
        else:
            reflen[cur] += len(line.strip())
    return reflen


REFLEN = load_reflen()


def libname(f):
    if f in REFLEN:
        return f
    b = re.sub(r"_\d+$", "", f)
    return b if b in REFLEN else f


def flen(f):
    return REFLEN.get(libname(f), 0)


def median(v):
    v = sorted(v)
    n = len(v)
    return 0 if n == 0 else (v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2)


# ---- match-set + timing helpers --------------------------------------------
def keys(data, method):
    """Full-name occurrence keys (plasmid, feature) for a combined_all_tools json."""
    return set((fn, f) for fn, m in data.items()
               for f in (m.get(method, {}).get("new_elements") or {}))


def keys_flashtext(data):
    return set((fn, f) for fn, m in data.items() for f in (m.get("new_elements") or {}))


def libkeys(data, method):
    """(plasmid, libname) loci keys."""
    return set((fn, libname(f)) for fn, m in data.items()
               for f in (m.get(method, {}).get("new_elements") or {}))


def libkeys_flashtext(data):
    return set((fn, libname(f)) for fn, m in data.items() for f in (m.get("new_elements") or {}))


def med_time(data, method):
    return median([m[method]["time"] for m in data.values() if "time" in m.get(method, {})])


def med_time_flashtext(data):
    return median([m["time"] for m in data.values() if "time" in m])


# ===========================================================================
def table2():
    """min_length 40, long parts, GT = BLASTN word_size 11 (2958)."""
    default = json.load(open(_p("combined_all_tools_results.bwa_default_backup.json")))
    tuned = json.load(open(_p("combined_all_tools_results.tuned_backup.json")))
    aggr = json.load(open(_p("combined_all_tools_results.json")))
    mega = json.load(open(_p("combined_all_tools_results.megablast_backup.json")))
    ft = json.load(open(_p("combined_exact_similar_combo_results_4_26.json")))
    d9 = json.load(open(_p("combined_minlen9_seed9.json")))  # holds mm2_current_exact

    GT = keys(default, "blast_exact")  # BLASTN w11
    print("=" * 66)
    print(f"TABLE 2 -- min_length 40, GT = BLASTN word_size 11 = {len(GT)} parts")
    print("=" * 66)
    print(f"{'Method':<14}{'Setting':<11}{'Total':>7}{'FN':>6}{'time(s)':>9}")

    def row(name, setting, k, t):
        print(f"{name:<14}{setting:<11}{len(k):>7}{len(GT - k):>6}{t/1000:>9.3f}")

    row("BLASTN", "w28", keys(mega, "blast_exact"), med_time(mega, "blast_exact"))
    row("BLASTN(GT)", "w11", GT, med_time(default, "blast_exact"))
    row("FlashText", "exact", keys_flashtext(ft), med_time_flashtext(ft))
    row("BWA", "default", keys(default, "bwa_exact"), med_time(default, "bwa_exact"))
    row("BWA", "tuned", keys(tuned, "bwa_exact"), med_time(tuned, "bwa_exact"))
    # BWA: current SYNBICT code, after the SAMFeatureMapper CIGAR fix (re-run 2026-12-19)
    row("BWA", "aggressive", keys(d9, "bwa_current_exact"), med_time(d9, "bwa_current_exact"))
    row("Minimap2", "default", keys(default, "minimap2_exact"), med_time(default, "minimap2_exact"))
    row("Minimap2", "tuned", keys(tuned, "minimap2_exact"), med_time(tuned, "minimap2_exact"))
    # Minimap2: current SYNBICT code (exact_match=True), re-run 2026-12-18
    row("Minimap2", "current", keys(d9, "mm2_current_exact"), med_time(d9, "mm2_current_exact"))
    print()


def table_hybrid():
    """min_length 9, all lengths. GT = BLASTN(>=14bp) + exhaustive(9-13bp).
    FN split into >=40 / 14-39 (full-name occurrences vs BLASTN) and 9-13
    (loci vs the exhaustive gt_9_13bp.csv)."""
    d9 = json.load(open(_p("combined_minlen9_seed9.json")))
    ft9 = json.load(open(_p("combined_flashtext_minlen9.json")))

    GTlong = keys(d9, "blast_exact")                    # full-name occurrences, >=14bp
    gl40 = {k for k in GTlong if flen(k[1]) >= 40}
    gl14 = {k for k in GTlong if 14 <= flen(k[1]) < 40}
    GTshort = set((r["plasmid"] + ".xml", libname(r["feature"]))
                  for r in csv.DictReader(open(_p("gt_9_13bp.csv"))))

    total = len(gl40) + len(gl14) + len(GTshort)
    print("=" * 78)
    print(f"HYBRID-GT TABLE -- min_length 9. GT = BLASTN(>=14) + exhaustive(9-13) = {total}")
    print(f"   (>=40: {len(gl40)}, 14-39: {len(gl14)}, 9-13 loci: {len(GTshort)})")
    print("=" * 78)
    print(f"{'Method':<12}{'Setting':<11}{'FN>=40':>7}{'FN14-39':>8}{'FN9-13':>7}{'FNtot':>7}{'time(s)':>9}")

    def short_found(allkeys):
        return set((p, libname(f)) for p, f in allkeys if 9 <= flen(f) < 14)

    def row(name, setting, longk, allk, t):
        f40, f14 = len(gl40 - longk), len(gl14 - longk)
        f9 = len(GTshort - short_found(allk))
        print(f"{name:<12}{setting:<11}{f40:>7}{f14:>8}{f9:>7}{f40+f14+f9:>7}{t/1000:>9.3f}")

    # hybrid GT row (FN 0); time = blast + ~1.1 ms short matcher
    bt = med_time(d9, "blast_exact")
    print(f"{'Hybrid(GT)':<12}{'BLASTN+ex':<11}{0:>7}{0:>8}{0:>7}{0:>7}{(bt+1.1)/1000:>9.3f}")
    row("FlashText", "exact", keys_flashtext(ft9), keys_flashtext(ft9), med_time_flashtext(ft9))
    row("BLASTN", "alone", GTlong, GTlong, bt)
    for c, nm, st in [("bwa_default", "BWA", "default"), ("bwa_tuned", "BWA", "tuned"),
                      ("bwa_current_exact", "BWA", "aggressive"),
                      ("mm2_current_exact", "Minimap2", "current")]:
        row(nm, st, keys(d9, c), keys(d9, c), med_time(d9, c))
    print()


if __name__ == "__main__":
    table2()
    table_hybrid()
