"""
Keep one row per Feature ID in a tiny-count feature_counts.csv.

tiny-count writes one row per Feature ID + Classifier, so the same ID can appear 2-3 times
(e.g. ALG 26G and CSR 22G for one gene, or 5_miRNA and 2_iso-miR for one miRNA).
RNA-integrate needs unique IDs: its repeated_values_solver renames repeats to ID_2, which
collides with tinyRNA's own multi-copy miRNA IDs (MIMAT0032840_2) and stops the run, and
it would pair whichever row comes first.

Rule: 5_miRNA > 2_iso-miR > 8_pre-miRNA > CSR 22G > WAGO 22G > ALG 26G > ERGO 26G > piRNA

Usage: python3 dedup_tinyrna_counts.py <feature_counts.csv> <output.csv>
"""
import csv
import sys
from collections import Counter

PRIORITY = [
    "5_miRNA", "2_iso-miR", "8_pre-miRNA",
    "5_CSR Class 22G", "6_WAGO Class 22G",
    "1_ALG Class 26G", "3_ERGO Class 26G",
    "4_piRNA",
]

in_path, out_path = sys.argv[1:3]

with open(in_path, newline="") as fh:
    reader = csv.reader(fh)
    header = next(reader)
    rows = list(reader)

id_col, class_col = header.index("Feature ID"), header.index("Classifier")
unknown = {r[class_col] for r in rows} - set(PRIORITY)
if unknown:
    sys.exit(f"Classifier(s) not in PRIORITY, add them first: {sorted(unknown)}")

best = {}
for r in rows:
    fid = r[id_col]
    if fid not in best or PRIORITY.index(r[class_col]) < PRIORITY.index(best[fid][class_col]):
        best[fid] = r

# Keep the original file order
kept = [r for r in rows if best[r[id_col]] is r]

with open(out_path, "w", newline="") as fh:
    writer = csv.writer(fh)
    writer.writerow(header)
    writer.writerows(kept)

print(f"rows in: {len(rows)}  rows out: {len(kept)}  dropped: {len(rows) - len(kept)}")
print("kept classifiers:", dict(Counter(r[class_col] for r in kept)))
