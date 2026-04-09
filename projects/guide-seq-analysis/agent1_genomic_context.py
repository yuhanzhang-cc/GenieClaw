#!/usr/bin/env python3
"""
Agent 1: Genomic Context Annotator
使用 bedtools intersect 注释每个脱靶位点的基因组区域类型
"""

import pandas as pd
import subprocess
import os
import gzip

def prepare_gtf_regions(gtf_gz_path, output_dir):
    """从 GTF 文件提取不同区域类型的 BED 文件"""
    
    regions = {
        'exon': [],
        'intron': [],  # 需要通过 gene 和 exon 计算
        'promoter': [],  # TSS ±2kb
        'utr5': [],
        'utr3': [],
        'intergenic': []  # 需要特殊处理
    }
    
    print(f"Parsing GTF file: {gtf_gz_path}")
    
    with gzip.open(gtf_gz_path, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            
            parts = line.strip().split('\t')
            if len(parts) < 9:
                continue
                
            chrom, source, feature, start, end, score, strand, frame, attrs = parts
            
            # 只处理主要染色体
            if not chrom.startswith('chr'):
                chrom = f'chr{chrom}'
            
            if feature == 'exon':
                regions['exon'].append((chrom, int(start)-1, int(end), strand))
            elif feature == 'five_prime_utr':
                regions['utr5'].append((chrom, int(start)-1, int(end), strand))
            elif feature == 'three_prime_utr':
                regions['utr3'].append((chrom, int(start)-1, int(end), strand))
            elif feature == 'gene':
                # 计算 promoter (TSS ±2kb)
                if strand == '+':
                    tss = int(start)
                    prom_start = max(0, tss - 2001)
                    prom_end = tss + 2000
                else:
                    tss = int(end)
                    prom_start = max(0, tss - 2000)
                    prom_end = tss + 2001
                regions['promoter'].append((chrom, prom_start, prom_end, strand))
    
    # 保存各区域 BED 文件
    bed_files = {}
    for region_type, intervals in regions.items():
        if intervals:
            bed_path = os.path.join(output_dir, f'{region_type}.bed')
            with open(bed_path, 'w') as f:
                for chrom, start, end, strand in intervals:
                    f.write(f'{chrom}\t{start}\t{end}\t{region_type}\t0\t{strand}\n')
            bed_files[region_type] = bed_path
            print(f"  {region_type}: {len(intervals)} regions -> {bed_path}")
    
    return bed_files

def annotate_with_bedtools(offtarget_bed, region_beds, output_dir):
    """使用 bedtools intersect 注释脱靶位点"""
    
    annotated = pd.read_csv(offtarget_bed, sep='\t', header=None,
                           names=['chrom', 'start', 'end', 'name', 'score', 'strand'])
    annotated['region_type'] = 'intergenic'  # 默认
    annotated['gene_name'] = 'NA'
    annotated['gene_id'] = 'NA'
    
    # 优先级: exon > utr5 > utr3 > promoter > intron > intergenic
    priority = ['exon', 'utr5', 'utr3', 'promoter']
    
    for region_type in priority:
        if region_type not in region_beds:
            continue
            
        bed_path = region_beds[region_type]
        
        # 运行 bedtools intersect
        cmd = ['bedtools', 'intersect', '-a', offtarget_bed, '-b', bed_path, 
               '-wa', '-wb', '-loj']
        
        try:
            result = subprocess.run(cmd, capture_output=True, text=True)
            
            for line in result.stdout.strip().split('\n'):
                if not line:
                    continue
                parts = line.split('\t')
                if len(parts) >= 12:
                    name = parts[3]
                    hit_region = parts[9]
                    
                    # 只更新如果当前是更低优先级
                    current_idx = annotated[annotated['name'] == name].index
                    if len(current_idx) > 0:
                        idx = current_idx[0]
                        current = annotated.at[idx, 'region_type']
                        if current == 'intergenic' or priority.index(region_type) < priority.index(current):
                            annotated.at[idx, 'region_type'] = region_type
                            
        except Exception as e:
            print(f"Warning: bedtools intersect failed for {region_type}: {e}")
    
    # 保存结果
    output_path = os.path.join(output_dir, 'agent1_genomic_context.csv')
    annotated.to_csv(output_path, index=False)
    print(f"\n✅ Agent 1 完成: {output_path}")
    
    # 统计
    print("\n区域类型分布:")
    print(annotated['region_type'].value_counts())
    
    return annotated

if __name__ == '__main__':
    import sys
    
    offtarget_bed = 'input/offtarget_sites.bed'
    gtf_path = 'reference/Homo_sapiens.GRCh38.112.gtf.gz'
    output_dir = 'output'
    
    os.makedirs(output_dir, exist_ok=True)
    os.makedirs('reference/beds', exist_ok=True)
    
    if not os.path.exists(gtf_path):
        print(f"Error: GTF file not found: {gtf_path}")
        print("Please download it first:")
        print("wget https://ftp.ensembl.org/pub/release-112/gtf/homo_sapiens/Homo_sapiens.GRCh38.112.gtf.gz -P reference/")
        sys.exit(1)
    
    # 准备区域 BED 文件
    region_beds = prepare_gtf_regions(gtf_path, 'reference/beds')
    
    # 运行注释
    result = annotate_with_bedtools(offtarget_bed, region_beds, output_dir)
    print(f"\n总共注释了 {len(result)} 个脱靶位点")
