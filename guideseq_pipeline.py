#!/usr/bin/env python3
"""
GUIDE-seq 数据解析与 Pipeline 运行脚本

功能：
1. 读取 GUIDE-seq Excel/CSV 文件
2. 转换为 BED6 格式和实验验证 CSV
3. 运行完整的 CRISPR off-target analysis pipeline
"""

import pandas as pd
import numpy as np
from pathlib import Path
import subprocess
import sys
import tempfile
import os

# 添加 crispr_offtarget_agent 到路径
sys.path.insert(0, '/home/cxsy2/.openclaw/workspace/crispr_offtarget_agent')

from src.pipeline import Pipeline
from src.models.schema import OffTargetSite


def parse_guideseq_file(input_path: Path) -> pd.DataFrame:
    """
    读取 GUIDE-seq 数据文件（Excel 或 CSV）
    
    支持格式：
    - .xlsx, .xls: Excel 文件
    - .csv, .tsv, .txt: 文本文件
    """
    suffix = input_path.suffix.lower()
    
    if suffix in ['.xlsx', '.xls']:
        df = pd.read_excel(input_path)
    elif suffix == '.csv':
        df = pd.read_csv(input_path)
    elif suffix in ['.tsv', '.txt']:
        df = pd.read_csv(input_path, sep='\t')
    else:
        raise ValueError(f"不支持的文件格式: {suffix}")
    
    print(f"✓ 读取文件: {input_path}")
    print(f"  共 {len(df)} 行, {len(df.columns)} 列")
    print(f"  列名: {list(df.columns)}")
    
    return df


def standardize_columns(df: pd.DataFrame) -> pd.DataFrame:
    """
    标准化列名映射
    
    输入列名 → 标准列名：
    - 染色体 → chrom（统一为 chr1, chr2 格式）
    - Start → start
    - End → end
    - Name → name
    - GUIDE-Seq Reads → experimental_activity
    - Strand → strand
    - Mismatch Total → mismatch_count
    - Target_Sequence → target_sequence
    - Cells → cell_type
    """
    df_renamed = df.copy()
    
    # 检测文件类型并相应处理
    # GUIDE-seq 输出格式检测：如果有 "BED off-target start" 列，使用它
    if 'BED off-target start' in df_renamed.columns:
        # 这是 GUIDE-seq 标准输出格式
        print("  检测到 GUIDE-seq 标准输出格式")
        # 解析 BED off-target Chromosome (格式如 chr15:44108746-44110769)
        chrom_parsed = df_renamed['BED off-target Chromosome'].astype(str).str.extract(r'(chr\d+|chrX|chrY|chrM)')
        df_renamed['chrom'] = chrom_parsed[0]
        df_renamed['start'] = pd.to_numeric(df_renamed['BED off-target start'], errors='coerce')
        df_renamed['end'] = pd.to_numeric(df_renamed['BED off-target end'], errors='coerce')
        df_renamed['name'] = df_renamed['BED off-target name']
    else:
        # 通用列名映射
        column_mapping = {
            'chromosome': 'chrom',
            'chrom': 'chrom',
            'Chromosome': 'chrom',
            'chr': 'chrom',
            '#BED Chromosome': 'chrom_raw',
            'start': 'start',
            'Start': 'start',
            'start_position': 'start',
            'BED Min.Position': 'start',
            'end': 'end',
            'End': 'end',
            'end_position': 'end',
            'BED Max.Position': 'end',
            'name': 'name',
            'Name': 'name',
            'site_name': 'name',
            'BED Name': 'name',
        }
        
        for old_col, new_col in column_mapping.items():
            if old_col in df_renamed.columns and new_col not in df_renamed.columns:
                df_renamed.rename(columns={old_col: new_col}, inplace=True)
    
    # 实验 reads 数（多列备选）
    activity_cols = ['bi.sum.mi', 'total.sum', 'GUIDE-Seq Reads', 'guide-seq reads', 'reads']
    for col in activity_cols:
        if col in df_renamed.columns:
            df_renamed['experimental_activity'] = df_renamed[col]
            break
    
    # 错配数
    mismatch_cols = ['Mismatches', 'mismatches', 'Mismatch Total', 'mismatch_count']
    for col in mismatch_cols:
        if col in df_renamed.columns:
            df_renamed['mismatch_count'] = df_renamed[col]
            break
    
    # 链
    if 'Strand' in df_renamed.columns:
        df_renamed['strand'] = df_renamed['Strand']
    elif 'strand' not in df_renamed.columns:
        df_renamed['strand'] = '+'
    
    # 细胞类型
    if 'Cells' in df_renamed.columns:
        df_renamed['cell_type'] = df_renamed['Cells']
    elif 'cell_type' not in df_renamed.columns:
        df_renamed['cell_type'] = 'unknown'
    
    # sgRNA 序列
    if 'Target Sequence' in df_renamed.columns:
        df_renamed['target_sequence'] = df_renamed['Target Sequence']
    elif 'Targetsite' in df_renamed.columns:
        df_renamed['target_sequence'] = df_renamed['Targetsite']
    
    # 处理特殊的 chrom 格式（如 chr15:44108746-44110769）
    if 'chrom_raw' in df_renamed.columns:
        chrom_parsed = df_renamed['chrom_raw'].astype(str).str.extract(r'(chr\d+|chrX|chrY|chrM)')
        df_renamed['chrom'] = chrom_parsed[0]
    
    # 确保 chrom 列有 chr 前缀
    if 'chrom' in df_renamed.columns:
        def fix_chrom(x):
            if pd.isna(x):
                return 'chr0'
            x = str(x)
            if x.startswith('chr'):
                return x
            try:
                return f'chr{int(float(x))}'
            except:
                return x
        df_renamed['chrom'] = df_renamed['chrom'].apply(fix_chrom)
    
    # 确保 start/end 是数值类型
    for col in ['start', 'end']:
        if col in df_renamed.columns:
            df_renamed[col] = pd.to_numeric(df_renamed[col], errors='coerce')
    
    # 确保 strand 列为 + 或 -
    if 'strand' in df_renamed.columns:
        df_renamed['strand'] = df_renamed['strand'].astype(str).apply(
            lambda x: '+' if x in ['+', '1', 'plus', 'Plus', 'forward'] else '-'
        )
    
    print(f"\n✓ 标准化后的列名: {[c for c in df_renamed.columns if not c.startswith('#')]}")
    return df_renamed


def generate_bed_file(df: pd.DataFrame, output_path: Path) -> Path:
    """
    生成 BED6 格式文件
    
    BED6 格式: chrom start end name score strand
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)
    
    # 处理可能的缺失值
    bed_df = pd.DataFrame({
        'chrom': df['chrom'].fillna('chr0'),
        'start': df['start'].fillna(0).astype(int),
        'end': df['end'].fillna(0).astype(int),
        'name': df['name'].fillna('unknown'),
        'score': df['mismatch_count'].fillna(0).astype(int),
        'strand': df['strand'].fillna('+'),
    })
    
    bed_df.to_csv(output_path, sep='\t', header=False, index=False)
    print(f"\n✓ 生成 BED 文件: {output_path}")
    print(f"  共 {len(bed_df)} 个位点")
    
    return output_path


def generate_validation_csv(df: pd.DataFrame, output_path: Path) -> Path:
    """
    生成实验验证 CSV 文件
    
    包含: name, experimental_activity, cell_type
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)
    
    validation_df = pd.DataFrame({
        'name': df['name'],
        'experimental_activity': df.get('experimental_activity', 0),
        'cell_type': df.get('cell_type', 'unknown'),
    })
    
    # 如果有 Off-Target Sequence，也加上
    if 'Off-Target Sequence' in df.columns:
        validation_df['offtarget_sequence'] = df['Off-Target Sequence']
    elif 'Sequence' in df.columns:
        validation_df['offtarget_sequence'] = df['Sequence']
    
    validation_df.to_csv(output_path, index=False)
    print(f"✓ 生成验证 CSV: {output_path}")
    
    return output_path


def download_genome_annotation(output_dir: Path) -> Path:
    """
    下载人类基因组注释（如果还没有）
    """
    gtf_path = output_dir / "Homo_sapiens.GRCh38.112.gtf.gz"
    gtf_unzipped = output_dir / "Homo_sapiens.GRCh38.112.gtf"
    
    if gtf_unzipped.exists():
        print(f"✓ 使用已有注释文件: {gtf_unzipped}")
        return gtf_unzipped
    
    if not gtf_path.exists():
        print(f"\n📥 下载基因组注释...")
        url = "https://ftp.ensembl.org/pub/release-112/gtf/homo_sapiens/Homo_sapiens.GRCh38.112.gtf.gz"
        subprocess.run(['wget', '-P', str(output_dir), url], check=True)
        print(f"✓ 下载完成: {gtf_path}")
    else:
        print(f"✓ 使用已有压缩文件: {gtf_path}")
    
    # 解压
    if not gtf_unzipped.exists():
        print("📦 解压 GTF 文件...")
        subprocess.run(['gunzip', '-k', str(gtf_path)], check=True)
        print(f"✓ 解压完成: {gtf_unzipped}")
    
    return gtf_unzipped


def run_pipeline(sgRNA: str, bed_path: Path, gtf_path: Path, outdir: Path):
    """
    运行完整的 analysis pipeline
    """
    print(f"\n{'='*60}")
    print(f"🚀 运行 CRISPR Off-Target Analysis Pipeline")
    print(f"{'='*60}")
    print(f"sgRNA: {sgRNA}")
    print(f"BED: {bed_path}")
    print(f"GTF: {gtf_path}")
    print(f"输出: {outdir}")
    print(f"{'='*60}\n")
    
    pipeline = Pipeline(log_level="INFO")
    result = pipeline.run(
        sgRNA=sgRNA,
        offtargets_path=bed_path,
        annotation_path=gtf_path,
        outdir=outdir,
    )
    
    return result


def main():
    """主函数"""
    import argparse
    
    parser = argparse.ArgumentParser(description='GUIDE-seq 数据解析与 Pipeline 运行')
    parser.add_argument('input', type=Path, help='输入文件 (Excel/CSV/TSV)')
    parser.add_argument('--sgRNA', type=str, required=True, help='sgRNA 序列')
    parser.add_argument('--outdir', type=Path, default=Path('output'), help='输出目录')
    parser.add_argument('--skip-download', action='store_true', help='跳过基因组注释下载')
    
    args = parser.parse_args()
    
    # 创建输出目录
    args.outdir.mkdir(parents=True, exist_ok=True)
    input_dir = args.outdir / "input"
    input_dir.mkdir(exist_ok=True)
    
    # 第一步：读取和解析数据
    print(f"\n{'='*60}")
    print("📊 第一步：数据解析与格式转换")
    print(f"{'='*60}\n")
    
    df = parse_guideseq_file(args.input)
    df = standardize_columns(df)
    
    # 生成 BED 和 CSV 文件
    bed_path = input_dir / "offtarget_sites.bed"
    validation_path = input_dir / "experimental_validation.csv"
    
    generate_bed_file(df, bed_path)
    generate_validation_csv(df, validation_path)
    
    # 第二步：下载基因组注释
    print(f"\n{'='*60}")
    print("📥 第二步：准备基因组注释")
    print(f"{'='*60}\n")
    
    if not args.skip_download:
        gtf_path = download_genome_annotation(input_dir)
    else:
        gtf_path = input_dir / "Homo_sapiens.GRCh38.112.gtf"
        if not gtf_path.exists():
            print(f"⚠️  未找到 GTF 文件: {gtf_path}")
            print("   使用 demo 数据...")
            gtf_path = Path('/home/cxsy2/.openclaw/workspace/crispr_offtarget_agent/demo/genes.gtf')
    
    # 第三步：运行 Pipeline
    result_dir = args.outdir / "results"
    result = run_pipeline(args.sgRNA, bed_path, gtf_path, result_dir)
    
    # 输出摘要
    print(f"\n{'='*60}")
    print("📋 分析完成摘要")
    print(f"{'='*60}")
    print(f"总位点数: {result.total_sites}")
    print(f"高风险: {result.high_risk_count}")
    print(f"中风险: {result.medium_risk_count}")
    print(f"低风险: {result.low_risk_count}")
    print(f"\n输出文件:")
    print(f"  - {result_dir / 'annotated_sites.csv'}")
    print(f"  - {result_dir / 'scored_sites.csv'}")
    print(f"  - {result_dir / 'summary.txt'}")
    print(f"  - {result_dir / 'report.json'}")
    print(f"{'='*60}\n")
    
    # 打印摘要内容
    summary_path = result_dir / "summary.txt"
    if summary_path.exists():
        print(summary_path.read_text())


if __name__ == "__main__":
    main()
