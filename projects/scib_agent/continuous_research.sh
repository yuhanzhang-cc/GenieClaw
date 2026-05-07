#!/bin/bash
# 持续科研脚本 - 让AI能够24/7自主运行

WORK_DIR="/home/cxsy2/.openclaw/workspace/projects/scib_agent/autonomous_run"
LOG_FILE="$WORK_DIR/continuous.log"

echo "🚀 启动持续科研模式"
echo "开始时间: $(date)"
echo "日志文件: $LOG_FILE"

mkdir -p "$WORK_DIR"

# 每30分钟运行一次科研迭代
while true; do
    echo ""
    echo "========================================"
    echo "新一轮科研迭代: $(date)"
    echo "========================================"
    
    cd /home/cxsy2/.openclaw/workspace/projects/scib_agent
    python3 autonomous_research.py >> "$LOG_FILE" 2>&1
    
    echo "本轮完成，休息30分钟..."
    sleep 1800
done
