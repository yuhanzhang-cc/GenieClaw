#!/usr/bin/env python
"""Step 1: Run pipeline for all 13 sgRNAs"""

import pandas as pd
import subprocess
import sys
from pathlib import Path

# 服务器上的路径
BASE_DIR = Path("/home/cxsy2/.openclaw/workspace/crispr_offtarget_agent")
TEST_DIR = BASE_DIR / "test" / "2025-04-09_guide_seq_benchmark"
INDIVIDUAL_DIR = TEST_DIR / "01_individual_sgrna"
INDIVIDUAL_DIR.mkdir(parents=True, exist_ok=True)

# Load sgRNA list
sgRNAs = pd.read_csv(TEST_DIR / "sgrna_list.csv")

print("="*60)
print("Step 1: Running pipeline for all 13 sgRNAs")
print("="*60)

for idx, row in sgRNAs.iterrows():
    name = row['Targetsite']
    seq = row['Target_Sequence']
    
    print(f"\n[{idx+1}/13] {name}")
    
    # Filter sites
    df = pd.read_excel(BASE_DIR / "data/raw/guide_seq_supp_table2.xlsx", sheet_name="Sheet1")
    sites = df[df['Targetsite'] == name]
    
    if len(sites) == 0:
        print(f"    ⚠️ No sites, skipping")
        continue
    
    # Prepare BED
    bed_file = INDIVIDUAL_DIR / f"{name}_offtarget_sites.bed"
    bed_data = sites[['#Chromosome', 'Start', 'End', 'Name', 'Mismatch Total', 'Strand']]
    bed_data.to_csv(bed_file, sep='\t', index=False, header=False)
    
    # Sort BED
    sorted_bed = INDIVIDUAL_DIR / f"{name}_offtarget_sites.sorted.bed"
    subprocess.run(f"bedtools sort -i {bed_file} > {sorted_bed}", shell=True)
    
    # Run pipeline
    outdir = INDIVIDUAL_DIR / "agent_output" / name
    outdir.mkdir(parents=True, exist_ok=True)
    
    cmd = [
        sys.executable, '-m', 'src.main',
        '--sgRNA', seq,
        '--offtargets', str(sorted_bed),
        '--annotation', str(BASE_DIR / "data/raw/Homo_sapiens.GRCh38.112.sorted.gtf"),
        '--outdir', str(outdir),
        '--config', str(BASE_DIR / "config/default.yaml")
    ]
    
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
        print(f"    ✅ Done")
    except Exception as e:
        print(f"    ❌ Failed: {e}")

print("\n✅ Step 1 complete!")