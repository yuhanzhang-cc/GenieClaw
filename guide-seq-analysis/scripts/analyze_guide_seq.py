#!/usr/bin/env python3
"""
Guide-seq 脱靶位点识别脚本
简化版实现，用于演示分析流程
"""

import pandas as pd
import pysam
import argparse
from collections import defaultdict
import re

def hamming_distance(s1, s2):
    """计算两个序列的汉明距离"""
    if len(s1) != len(s2):
        return float('inf')
    return sum(c1 != c2 for c1, c2 in zip(s1, s2))

def find_pam_sites(sequence, pam_pattern="NGG"):
    """
    在序列中查找 PAM 位点
    NGG 模式: 任意碱基 + GG
    """
    pam_positions = []
    for i in range(len(sequence) - 2):
        if sequence[i+1:i+3] == "GG":
            pam_positions.append(i)
    return pam_positions

def identify_off_targets_from_bam(bam_file, gRNA_seq, output_prefix, 
                                   max_mismatches=6, min_read_count=2):
    """
    从 BAM 文件中识别脱靶位点
    
    Parameters:
    -----------
    bam_file : str
        比对后的 BAM 文件路径
    gRNA_seq : str
        gRNA 序列 (20bp，不含 PAM)
    output_prefix : str
        输出文件前缀
    max_mismatches : int
        最大允许错配数
    min_read_count : int
        最小 read count 阈值
    """
    
    print(f"Analyzing BAM file: {bam_file}")
    print(f"gRNA sequence: {gRNA_seq}")
    print(f"Max mismatches: {max_mismatches}")
    
    # 存储位点信息
    site_counts = defaultdict(int)
    site_info = {}
    
    with pysam.AlignmentFile(bam_file, "rb") as bam:
        total_reads = 0
        mapped_reads = 0
        
        for read in bam:
            total_reads += 1
            
            if read.is_unmapped:
                continue
            
            mapped_reads += 1
            
            # 获取比对位置
            chrom = bam.get_reference_name(read.reference_id)
            pos = read.reference_start
            strand = '-' if read.is_reverse else '+'
            
            # 创建位点标识
            site_key = (chrom, pos, strand)
            site_counts[site_key] += 1
            
            if site_key not in site_info:
                site_info[site_key] = {
                    'chrom': chrom,
                    'start': pos,
                    'end': pos + 23,  # 20bp gRNA + 3bp PAM
                    'strand': strand,
                    'reads': []
                }
            site_info[site_key]['reads'].append(read.query_name)
    
    print(f"\nTotal reads: {total_reads}")
    print(f"Mapped reads: {mapped_reads}")
    print(f"Unique sites: {len(site_counts)}")
    
    # 创建结果 DataFrame
    results = []
    for site_key, count in site_counts.items():
        if count >= min_read_count:
            info = site_info[site_key]
            results.append({
                'chrom': info['chrom'],
                'start': info['start'],
                'end': info['end'],
                'strand': info['strand'],
                'read_count': count,
                'site_id': f"{info['chrom']}:{info['start']}-{info['end']}"
            })
    
    # 排序并保存
    df = pd.DataFrame(results)
    if len(df) > 0:
        df = df.sort_values('read_count', ascending=False)
        
        # 保存完整结果
        output_csv = f"{output_prefix}_off_targets.csv"
        df.to_csv(output_csv, index=False)
        print(f"\nResults saved to: {output_csv}")
        
        # 保存 BED 格式
        bed_file = f"{output_prefix}_off_targets.bed"
        with open(bed_file, 'w') as f:
            for _, row in df.iterrows():
                name = f"OT_{row.name}"
                score = row['read_count']
                f.write(f"{row['chrom']}\t{row['start']}\t{row['end']}\t{name}\t{score}\t{row['strand']}\n")
        print(f"BED file saved to: {bed_file}")
        
        # 打印摘要
        print("\n=== Top 10 Off-target Sites ===")
        print(df.head(10)[['chrom', 'start', 'read_count', 'strand']].to_string(index=False))
        
        # 统计信息
        print("\n=== Summary Statistics ===")
        print(f"Total sites with ≥{min_read_count} reads: {len(df)}")
        print(f"Max read count: {df['read_count'].max()}")
        print(f"Median read count: {df['read_count'].median():.1f}")
        
        return df
    else:
        print("No off-target sites found with sufficient read count")
        return pd.DataFrame()

def simulate_guide_seq_data(output_prefix, n_sites=100, random_seed=42):
    """
    生成模拟的 Guide-seq 数据用于测试
    """
    import numpy as np
    np.random.seed(random_seed)
    
    # 模拟脱靶位点
    chromosomes = [f"chr{i}" for i in list(range(1, 23)) + ['X', 'Y']]
    
    results = []
    
    # On-target 位点 (高 read count)
    results.append({
        'chrom': 'chr12',
        'start': 6534521,
        'end': 6534544,
        'strand': '+',
        'read_count': np.random.poisson(1000),
        'site_type': 'on-target',
        'site_id': 'chr12:6534521-6534544'
    })
    
    # Off-target 位点
    for i in range(n_sites - 1):
        chrom = np.random.choice(chromosomes)
        pos = np.random.randint(1, 250000000)
        # 模拟 read count 分布 (大多数位点 read count 低)
        read_count = np.random.exponential(10)
        if read_count < 1:
            read_count = 1
        
        results.append({
            'chrom': chrom,
            'start': pos,
            'end': pos + 23,
            'strand': np.random.choice(['+', '-']),
            'read_count': int(read_count),
            'site_type': 'off-target',
            'site_id': f"{chrom}:{pos}-{pos+23}"
        })
    
    df = pd.DataFrame(results)
    df = df.sort_values('read_count', ascending=False)
    
    # 保存
    df.to_csv(f"{output_prefix}_simulated.csv", index=False)
    print(f"Simulated data saved to: {output_prefix}_simulated.csv")
    
    return df

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Guide-seq Off-target Analysis')
    parser.add_argument('--bam', help='Input BAM file')
    parser.add_argument('--grna', help='gRNA sequence (20bp)')
    parser.add_argument('--output', default='guide_seq_results', help='Output prefix')
    parser.add_argument('--max-mismatches', type=int, default=6, help='Max mismatches')
    parser.add_argument('--min-reads', type=int, default=2, help='Min read count')
    parser.add_argument('--simulate', action='store_true', help='Generate simulated data')
    
    args = parser.parse_args()
    
    if args.simulate:
        # 生成模拟数据
        simulate_guide_seq_data(args.output)
    elif args.bam and args.grna:
        # 分析真实数据
        identify_off_targets_from_bam(
            args.bam, 
            args.grna, 
            args.output,
            args.max_mismatches,
            args.min_reads
        )
    else:
        parser.print_help()
