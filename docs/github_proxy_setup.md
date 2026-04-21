# GitHub 访问代理配置指南

## 当前状态
- 服务器只能访问国内网站
- GitHub/Google 等国外网站无法直接访问
- 需要通过你的本地电脑代理转发

## 配置步骤

### 1. 本地电脑（你的电脑）

**前提条件：**
- 你的电脑有梯子（SOCKS5 代理，通常是 1080 或 7890 端口）
- 能通过 SSH 连接到服务器

**运行命令：**

```bash
# 基础命令（需要保持终端开启）
ssh -R 11080:localhost:1080 -N 你的服务器用户名@服务器IP

# 自动重连版本（推荐）
autossh -M 0 -o "ServerAliveInterval 30" -o "ServerAliveCountMax 3" \
  -R 11080:localhost:1080 -N 你的服务器用户名@服务器IP
```

**参数说明：**
- `1080`：你的梯子 SOCKS5 端口（Clash 默认 7890，V2Ray 默认 1080，根据你的软件调整）
- `11080`：服务器上的转发端口
- `-N`：只转发，不执行命令

### 2. 服务器端（已配置）

代理配置文件：`~/.openclaw/workspace/scripts/setup_proxy.sh`

**使用方法：**
```bash
source ~/.openclaw/workspace/scripts/setup_proxy.sh
```

**验证代理：**
```bash
curl -s https://github.com | head -5
git clone https://github.com/scverse/scanpy.git --depth 1
```

### 3. 保持持续运行

**Mac - 使用 LaunchAgent：**

创建 `~/Library/LaunchAgents/com.ssh.tunnel.plist`：
```xml
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
    <key>Label</key>
    <string>com.ssh.tunnel</string>
    <key>ProgramArguments</key>
    <array>
        <string>/usr/bin/autossh</string>
        <string>-M</string>
        <string>0</string>
        <string>-o</string>
        <string>ServerAliveInterval=30</string>
        <string>-o</string>
        <string>ServerAliveCountMax=3</string>
        <string>-R</string>
        <string>11080:localhost:1080</string>
        <string>-N</string>
        <string>你的服务器用户名@服务器IP</string>
    </array>
    <key>RunAtLoad</key>
    <true/>
    <key>KeepAlive</key>
    <true/>
</dict>
</plist>
```

启用：
```bash
launchctl load ~/Library/LaunchAgents/com.ssh.tunnel.plist
```

**Linux - 使用 systemd：**

创建 `~/.config/systemd/user/ssh-tunnel.service`：
```ini
[Unit]
Description=SSH Tunnel to Local Proxy
After=network.target

[Service]
Type=simple
ExecStart=/usr/bin/autossh -M 0 -o "ServerAliveInterval 30" -o "ServerAliveCountMax 3" -R 11080:localhost:1080 -N 你的服务器用户名@服务器IP
Restart=always
RestartSec=10

[Install]
WantedBy=default.target
```

启用：
```bash
systemctl --user enable ssh-tunnel
systemctl --user start ssh-tunnel
```

**Windows - 使用任务计划程序：**

1. 创建批处理文件 `ssh-tunnel.bat`：
```batch
@echo off
:loop
ssh -R 11080:localhost:1080 -N 你的服务器用户名@服务器IP
timeout /t 10 /nobreak
goto loop
```

2. 使用任务计划程序创建开机启动任务

## 故障排除

### 检查隧道是否建立
在服务器上运行：
```bash
netstat -tlnp | grep 11080
# 应该显示 127.0.0.1:11080
```

### 检查代理是否工作
```bash
source ~/.openclaw/workspace/scripts/setup_proxy.sh
curl -s https://api.github.com | head -5
```

### 常见问题

1. **Connection refused**：本地梯子没开或端口不对
2. **Permission denied**：SSH 密钥问题
3. **Timeout**：网络不稳定，检查 autossh 是否运行

## 安全提示

- 确保 SSH 使用密钥认证，不要密码
- 限制服务器只能访问必要的端口
- 不使用时关闭隧道

---
*配置时间: 2026-04-20*
