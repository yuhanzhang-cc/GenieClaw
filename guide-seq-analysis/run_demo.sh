#!/bin/bash
# run_guide_seq_demo.sh - Guide-seq 分析演示脚本

set -e

echo "=========================================="
echo "Guide-seq Analysis Pipeline Demo"
echo "=========================================="

# 创建目录
mkdir -p data results

# 检查脚本是否存在
if [ ! -f "scripts/analyze_guide_seq.py" ]; then
    echo "Error: analyze_guide_seq.py not found"
    exit 1
fi

# 步骤 1: 生成模拟数据
echo ""
echo "[Step 1] Generating simulated Guide-seq data..."
python3 scripts/analyze_guide_seq.py \
    --output results/demo \
    --simulate

# 步骤 2: 可视化结果
echo ""
echo "[Step 2] Generating visualizations..."
python3 scripts/visualize_guide_seq.py \
    results/demo_simulated.csv \
    --output results/demo

echo ""
echo "=========================================="
echo "Analysis Complete!"
echo "=========================================="
echo ""
echo "Output files:"
echo "  - results/demo_simulated.csv (Raw data)"
echo "  - results/demo_summary.png (Summary plots)"
echo "  - results/demo_genome.png (Genome distribution)"
echo "  - results/demo_report.md (Analysis report)"
echo ""

# 显示报告内容
echo "--- Report Preview ---"
head -30 results/demo_report.md
