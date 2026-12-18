"""
Summarize match-quality metrics from 01_parse_sgRNA_UMI_from_fastq.py's output CSVs.

Reports, per file and aggregated across all files:
  1. Reads tossed at the ANCHOR stage: the flanking scaffold/backbone/tracrRNA
     sequence never matched the regex at all, so no distance was ever computed.
     Stored as HammingDist == -1.
  2. Among reads that DID pass the anchor: the frequency distribution of the
     best edit distance found against the guide library, split into
       - assigned:      unique best match, distance <= cutoff
       - tied:          best distance <= cutoff, but 2+ guides tied at it
       - too_far:       best distance > cutoff (never assignable regardless of ties)

Set CUTOFF below to whatever cutoff value was used when generating the CSVs
(default in the parser is 10).
"""

import os
import glob
import pandas as pd

OUT_DIR = ("/Users/*****/Library/CloudStorage/GoogleDrive-*****@stanford.edu/"
           "My Drive/01_satpathy_lab/01_experiments/PY101_CR_hemi_spleen/01_fastq/02_outputs/")
CUTOFF = 10  # must match the cutoff used to generate the *_reads_detailed.csv files


def summarize_file(path, cutoff):
    df = pd.read_csv(
        path,
        usecols=["Gene", "HammingDist"],
        dtype={"Gene": "string"},
        na_filter=False,  # keep the literal "None" strings written by the parser as-is
    )
    dist = pd.to_numeric(df["HammingDist"], errors="coerce")

    anchor_fail = dist.eq(-1)
    passed_anchor = ~anchor_fail
    assigned = df["Gene"].ne("None")
    unassigned_passed = passed_anchor & ~assigned

    n_total = len(df)
    n_anchor_fail = int(anchor_fail.sum())
    n_assigned = int(assigned.sum())
    n_tied = int((unassigned_passed & dist.le(cutoff)).sum())
    n_too_far = int((unassigned_passed & dist.gt(cutoff)).sum())

    # distance histogram for reads that passed the anchor, split by outcome
    hist = pd.DataFrame({
        "distance": dist[passed_anchor],
        "outcome": pd.Series(
            [""] * passed_anchor.sum(), index=dist[passed_anchor].index
        ),
    })
    hist.loc[assigned[passed_anchor.index][passed_anchor], "outcome"] = "assigned"
    hist.loc[(unassigned_passed & dist.le(cutoff)), "outcome"] = "tied"
    hist.loc[(unassigned_passed & dist.gt(cutoff)), "outcome"] = "too_far"
    hist_counts = hist.groupby(["distance", "outcome"]).size()

    row = {
        "file": os.path.basename(path),
        "n_total": n_total,
        "n_anchor_fail": n_anchor_fail,
        "n_assigned": n_assigned,
        "n_tied": n_tied,
        "n_too_far": n_too_far,
    }
    return row, hist_counts


def main():
    files = sorted(glob.glob(os.path.join(OUT_DIR, "*_reads_detailed.csv")))
    if not files:
        raise SystemExit(f"No *_reads_detailed.csv files found in {OUT_DIR}")

    summary_rows = []
    total_hist = pd.Series(dtype="int64")

    for f in files:
        row, hist_counts = summarize_file(f, CUTOFF)
        summary_rows.append(row)
        total_hist = total_hist.add(hist_counts, fill_value=0)
        print(
            f"{row['file']}: total={row['n_total']}  "
            f"anchor_fail={row['n_anchor_fail']} ({row['n_anchor_fail']/row['n_total']:.1%})  "
            f"assigned={row['n_assigned']} ({row['n_assigned']/row['n_total']:.1%})  "
            f"tied={row['n_tied']}  too_far={row['n_too_far']}",
            flush=True,
        )

    summary = pd.DataFrame(summary_rows)
    totals = summary[["n_total", "n_anchor_fail", "n_assigned", "n_tied", "n_too_far"]].sum()

    print("\n=== TOTALS across all files ===")
    print(totals.to_string())
    print(f"\nanchor-fail rate: {totals['n_anchor_fail'] / totals['n_total']:.2%}")
    print(f"assigned rate:    {totals['n_assigned'] / totals['n_total']:.2%}")
    print(f"tied rate:        {totals['n_tied'] / totals['n_total']:.2%}")
    print(f"too-far rate:     {totals['n_too_far'] / totals['n_total']:.2%}")

    print(f"\n=== Distance x outcome frequency table (reads that passed the anchor, cutoff={CUTOFF}) ===")
    dist_table = total_hist.unstack(fill_value=0).astype(int).sort_index()
    print(dist_table.to_string())

    summary_path = os.path.join(OUT_DIR, "match_quality_summary.csv")
    dist_table_path = os.path.join(OUT_DIR, "distance_outcome_table.csv")
    summary.to_csv(summary_path, index=False)
    dist_table.to_csv(dist_table_path)
    print(f"\nWrote {summary_path}")
    print(f"Wrote {dist_table_path}")


if __name__ == "__main__":
    main()
