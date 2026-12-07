"""Convert a combined all-tools JSON (BLASTN / BWA / minimap2) to the CSV used by the figures.

Usage: python3 all_tools_json_to_csv.py <input.json> <output.csv>

Same row logic as the all-tools part of export_all_tools_csv.py.
"""
import csv
import json
import sys

ALL_TOOLS_METHODS = [
    "blast_exact",
    "blast_similar",
    "bwa_exact",
    "bwa_similar",
    "minimap2_exact",
    "minimap2_similar",
]

FIELDS = [
    "display_id",
    "method",
    "length",
    "time_ms",
    "num_annotations",
    "coverage",
    "annotated_elements",
]


def merge_coverage(elements: dict, length: int) -> float:
    if not length or not elements:
        return 0.0
    intervals = sorted(
        (v["start"], v["end"]) for v in elements.values() if v["end"] > v["start"]
    )
    if not intervals:
        return 0.0
    merged = 0
    cur_s, cur_e = intervals[0]
    for s, e in intervals[1:]:
        if s <= cur_e:
            cur_e = max(cur_e, e)
        else:
            merged += cur_e - cur_s
            cur_s, cur_e = s, e
    merged += cur_e - cur_s
    return min(merged / length, 1.0)


def element_names(elements: dict) -> str:
    return ";".join(elements.keys()) if elements else ""


def main(in_json: str, out_csv: str) -> None:
    with open(in_json) as f:
        data = json.load(f)

    rows = []
    for plasmid_name, methods in data.items():
        display_id = plasmid_name.replace(".xml", "")
        for method in ALL_TOOLS_METHODS:
            if method not in methods:
                continue
            entry = methods[method]
            if "time" not in entry:
                continue
            length = entry.get("length", 0)
            elements = entry.get("new_elements", {})
            rows.append({
                "display_id":         display_id,
                "method":             method,
                "length":             length,
                "time_ms":            entry["time"],
                "num_annotations":    entry.get("number", 0),
                "coverage":           round(merge_coverage(elements, length), 4),
                "annotated_elements": element_names(elements),
            })

    with open(out_csv, "w", newline="") as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    print(f"Saved: {out_csv}  ({len(rows)} rows)")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: python3 all_tools_json_to_csv.py <input.json> <output.csv>")
    main(sys.argv[1], sys.argv[2])
