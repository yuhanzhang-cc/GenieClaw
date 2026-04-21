#!/bin/bash
# 启动 scRNA 分析 Agent

# 设置环境
export AGENT_NAME="scRNA"
export AGENT_WORKSPACE="$HOME/.openclaw/workspace/agents/scrna"

# 启动 OpenClaw Agent
echo "🧫 启动单细胞组学分析 Agent..."
echo ""

# 使用 OpenClaw 启动指定配置的 Agent
openclaw agent \
  --identity "$AGENT_WORKSPACE/IDENTITY.md" \
  --tools "$AGENT_WORKSPACE/TOOLS.md" \
  --model moonshot/kimi-k2.5 \
  "$@"
