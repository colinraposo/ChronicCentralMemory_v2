# python in rstudio
reticulate::repl_python()

### Load Packages
import os
import regex as re
import gzip
import pandas as pd
import strsimpy as st
from hermetrics.osa import Osa

osa = Osa()

### Set Directory
os.chdir("/Users/*****/Library/CloudStorage/GoogleDrive-*****@stanford.edu/My Drive/01_satpathy_lab/01_experiments/PY079_TRM_Single_KO_Cloning")


### Organize Input/Output
# input (fastq files)
in_dir1 = "/Users/*****/Library/CloudStorage/GoogleDrive-*****@stanford.edu/My Drive/01_satpathy_lab/01_experiments/PY079_TRM_Single_KO_Cloning/03_fastq/01_fastq_files/"

# output
out_dir = "/Users/*****/Library/CloudStorage/GoogleDrive-*****@stanford.edu/My Drive/01_satpathy_lab/01_experiments/PY079_TRM_Single_KO_Cloning/03_fastq/02_outputs/"

# sgrna file
sgID_file = '/Users/*****/Library/CloudStorage/GoogleDrive-*****@stanford.edu/My Drive/01_satpathy_lab/01_experiments/PY079_TRM_Single_KO_Cloning/01_target_selection/PY077_single_KO_sgRNA_Library_idt.csv'

## Sequence Format
# 10 bp of Argon + 20 bp sgRNA + 12 bp backbone + 10 bp UMI + 10 bp tracrRNA
regex = re.compile('CGAAACACCG' + '(.{20})' + 'GTTTGAGAGCTA' + '(.{10})' + 'TAGCAAGTTC')

### Helper Functions
# find guide IDs - exact or best match
# returns dict with sgVal index and hamming distance from the exact match
# sets sgVal to None if distance is beyond the cutoff
def find_sgID(sgID, cutoff):
    try:
      val = list(key["sgRNA"].values()).index(sgID)
      match = 0
    except:
      counts = []
      for guide in list(key["sgRNA"].values()):
        counts.append(osa.distance(sgID, guide))
      match = min(counts)
      if(match <= cutoff and counts.count(match) == 1):
        val = counts.index(match)
      else:
        val=None
    return dict(sgVal=val, dist=match)

# fill in the rest of the parsing table in the correct format
def fillTable(parse, cutoff, found=None):
    if(found is None):
        found = find_sgID(parse.group(1), cutoff)
    if(found['sgVal'] is None):
        return [parse.group(0), parse.group(1), parse.group(2), None, found['dist']]
    
    # Get the corrected sgRNA from the library
    corrected_sgRNA = list(key["sgRNA"].values())[found['sgVal']]
    
    # Output the corrected sgRNA instead of the raw sequence
    ## ['R1-full','corrected sgRNA','UMI','Gene','HammingDist']
    return [parse.group(0), corrected_sgRNA, parse.group(2), key["Gene"][found['sgVal']], found['dist']]

# extract barcodes/sgRNA from each fastq file
# results in 1 line in table per read
def extractData(file, curr_in_dir, detailed=False, cutoff=10):
    
    ## modified for single read
    File1=file

    # Open fastq Read1 file
    f1 = gzip.open(curr_in_dir+File1,'rt')

    ## guide: TGTGGAAAGGACGAAACACCG + (.{20}) + GTTTGAGAGCTA + (.{10}) + TAGCAAGTTC
    ## first pass to parse out relevant sequences
    subset = [['R1-full','sgRNA','UMI','Gene','HammingDist']]
    line_seq1 = 1
    ## for filling rest of columns when no alignment
    none = [None,None,None,-1]
    counter=0
    
    ## read file lines
    while (line_seq1):
      
      # R1 file
      line1 = f1.readline().rstrip() # line1 skip; run information
      line_seq1 = f1.readline().rstrip() # line2 sequence
      line1 = f1.readline().rstrip() # line3 skip
      line_qua1 = f1.readline().rstrip() # line4 sequencing quality
      
      ## check for sequence match
      k1 = regex.search(line_seq1) # align R1
      
      ## fill table
      if(k1):
        ## if there was an alignment match
        m = find_sgID(k1.group(1), cutoff)
        subset.append(fillTable(k1,cutoff,m))
      else:
        ## if no match
        subset.append([line_seq1] + none)
      
      ## just for progress updates to stay sane
      counter+= 1
      if(not counter%100000): print(str(int(counter/100000)) + '00k reads\n', flush=True)
      
    f1.close()

    ## output table
    with open(out_dir+re.sub("_S([0-9]|[1-9][0-9])_.+.fastq.gz","_reads_detailed.csv",file), "w") as out:
      for w in subset:
        out.write(",".join(str(v) for v in w)+"\n")

### Process FastQ File
# upload key
# must be global variable
key = pd.read_csv(sgID_file, sep = ",").to_dict()

# get all qualifying file names from input folder
file_list1 = [f for f in os.listdir(in_dir1) if (f.endswith('_R1_001.fastq.gz'))]
file_list1.sort()
for file in file_list1:
  print('file: ' + file, flush = True)
  extractData(file, in_dir1, detailed = True)




