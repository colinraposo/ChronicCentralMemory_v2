# python in rstudio - comment out to run as a job
reticulate::repl_python()

# libraries
import subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

base_dir = Path("~/Experiments/CR179_RpPool1_Avidity/01_data/01_fastq_run1").expanduser()
output_dir = Path("~/Experiments/CR179_RpPool1_Avidity/01_data/02_mergedreads").expanduser()
output_dir.mkdir(exist_ok=True)

PEAR = "/home/colin/miniconda3/bin/pear"

# ===== run in parallel ===== 
# Collect all R1/R2 pairs across all sub-directories
pairs = []
for subdir in sorted(d for d in base_dir.iterdir() if d.is_dir()):
    r1_files = sorted(subdir.glob("*_R1*.fastq*"))
    r2_files = sorted(subdir.glob("*_R2*.fastq*"))
    pairs.extend([(r1, r2, subdir.name) for r1, r2 in zip(r1_files, r2_files)])

def merge_pair(args):
    r1, r2, subname = args
    out_prefix = output_dir / f"{subname}_{r1.stem}_merged"
    subprocess.run([
        PEAR,
        "-f", str(r1),
        "-r", str(r2),
        "-o", str(out_prefix)
    ], check=True)
    print(f"Merged: {out_prefix}.assembled.fastq")

with ThreadPoolExecutor(max_workers=50) as executor:
    executor.map(merge_pair, pairs)
    
# ===== organize output folders ===== 
import shutil

# Define new subdirectories
assembled_dir = output_dir / "assembled"
unassembled_dir = output_dir / "unassembled"
discarded_dir = output_dir / "discarded"

for d in [assembled_dir, unassembled_dir, discarded_dir]:
    d.mkdir(exist_ok=True)

# Move files based on suffix
for f in output_dir.iterdir():
    if f.is_file():
        name = f.name.lower()
        if ".assembled.fastq" in name:
            shutil.move(str(f), assembled_dir / f.name)
        elif ".unassembled.forward.fastq" in name or ".unassembled.reverse.fastq" in name:
            shutil.move(str(f), unassembled_dir / f.name)
        elif ".discarded.fastq" in name:
            shutil.move(str(f), discarded_dir / f.name)
    


