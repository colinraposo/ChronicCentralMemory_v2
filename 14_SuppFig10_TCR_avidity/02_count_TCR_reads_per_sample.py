# ++++++++++++++++++++++++++++++++++++++ ++++++++++++++++++++++++++++++++++++++ +++++++++++++++++++++++++++++++++++ #
#  to run this whole script from the command line: ~/rstudio-py/bin/python 02_count_TCR_reads_per_sample.py
# ++++++++++++++++++++++++++++++++++++++ ++++++++++++++++++++++++++++++++++++++ +++++++++++++++++++++++++++++++++++ #

import gzip
import os
import sys
from collections import Counter
import pandas as pd
from concurrent.futures import ProcessPoolExecutor, as_completed

# =========================
# Constants
# =========================
UPSTREAM_CONSTANT   = "CAAAAAAGCAGGCTGCCACC"
DOWNSTREAM_CONSTANT = "GACCTGCGGAACGTCACACCT"
MAX_HAMMING = 2
MAX_WORKERS = 50

FASTQ_DIR = os.path.expanduser(
    "~/Experiments/CR179_RpPool1_Avidity/01_data/02_mergedreads/assembled/"
)
OUTPUT_DIR = os.path.expanduser(
    "~/Experiments/CR179_RpPool1_Avidity/01_data/04_counts/"
)
os.makedirs(OUTPUT_DIR, exist_ok=True)

# =========================
# Functions
# =========================
def extract_variable_regions(fastq_path, upstream, downstream):
    opener = gzip.open if fastq_path.endswith(".gz") else open
    with opener(fastq_path, "rt") as f:
        while True:
            header = f.readline()
            if not header:
                break
            seq = f.readline().strip().upper()
            f.readline()
            f.readline()
            i = seq.find(upstream)
            if i == -1:
                continue
            j = seq.find(downstream, i + len(upstream))
            if j == -1:
                continue
            yield seq[i + len(upstream):j]

def hamming(a, b):
    if len(a) != len(b):
        return None
    return sum(x != y for x, y in zip(a, b))

def get_variable(seq, upstream, downstream):
    i = seq.find(upstream)
    if i == -1:
        return None
    j = seq.find(downstream, i + len(upstream))
    if j == -1:
        return None
    return seq[i + len(upstream):j]

# =========================
# Load whitelist (once)
# =========================
whitelist_path = os.path.expanduser(
    "~/Experiments/CR179_RpPool1_Avidity/01_data/00_reference_seqs/RP_Pool1_TCR_Insterts.csv"
)
df_ref = pd.read_csv(whitelist_path)
df_ref["amplicon"] = df_ref["amplicon"].str.upper()
df_ref["variable_region"] = df_ref["amplicon"].apply(
    lambda x: get_variable(x, UPSTREAM_CONSTANT, DOWNSTREAM_CONSTANT)
)
df_ref = df_ref.dropna(subset=["variable_region"])
WHITELIST = list(zip(df_ref["variable_region"], df_ref["clonotype"]))

# =========================
# Worker
# =========================
def process_fastq(fastq_file):
    fastq_path = os.path.join(FASTQ_DIR, fastq_file)

    read_counts = Counter(
        extract_variable_regions(fastq_path, UPSTREAM_CONSTANT, DOWNSTREAM_CONSTANT)
    )

    assigned_counts = {}

    for seq, seq_count in read_counts.items():
        best_match = None
        best_dist = MAX_HAMMING + 1

        for ref_seq, clonotype in WHITELIST:
            if len(seq) != len(ref_seq):
                continue
            d = hamming(seq, ref_seq)
            if d is not None and d < best_dist:
                best_dist = d
                best_match = clonotype
                if d == 0:
                    break

        if best_match is not None and best_dist <= MAX_HAMMING:
            assigned_counts[best_match] = assigned_counts.get(best_match, 0) + seq_count
        else:
            assigned_counts["uncategorized"] = assigned_counts.get("uncategorized", 0) + seq_count

    df_counts = (
        pd.Series(assigned_counts)
        .reset_index()
        .rename(columns={"index": "clonotype", 0: "count"})
        .sort_values("count", ascending=False)
        .reset_index(drop=True)
    )

    # sample_<first two characters before underscore>
    sample_id = fastq_file.split("_")[0][:2]
    out_path = os.path.join(OUTPUT_DIR, f"sample_{sample_id}.csv")
    df_counts.to_csv(out_path, index=False)


    return fastq_file, df_counts["count"].sum()

# =========================
# Parallel entry point
# =========================
if __name__ == "__main__":

    fastq_files = sorted(
        f for f in os.listdir(FASTQ_DIR)
        if f.endswith(".fastq") or f.endswith(".fastq.gz")
    )

    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as executor:
        futures = [executor.submit(process_fastq, f) for f in fastq_files]

        for fut in as_completed(futures):
            fname, total = fut.result()
            print(f"Completed {fname}, Total Reads = {total}")
