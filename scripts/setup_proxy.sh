#!/bin/bash
# 配置代理环境变量
# 使用方法: source ~/.openclaw/workspace/scripts/setup_proxy.sh

export http_proxy="socks5h://localhost:11080"
export https_proxy="socks5h://localhost:11080"
export HTTP_PROXY="socks5h://localhost:11080"
export HTTPS_PROXY="socks5h://localhost:11080"
export ALL_PROXY="socks5h://localhost:11080"

# Git 代理配置
git config --global http.proxy socks5h://localhost:11080
git config --global https.proxy socks5h://localhost:11080

echo "✅ 代理已配置: socks5h://localhost:11080"
echo "测试: curl -s https://github.com"
