#!/usr/bin/env python3
"""
收集更多 scIB benchmark 数据
从 Figshare 和公开资源下载
"""

import os
import requests
from pathlib import Path
import json

# scIB benchmark 数据集列表
SCIB_DATASETS = {
    'mouse_atlas': {
        'url': 'https://ndownloader.figshare.com/files/24539828',
        'filename': 'mouse_atlas.h5ad',
        'description': 'Mouse atlas (brain, lung, etc.)'
    },
    'human_immune': {
        'url': 'https://ndownloader.figshare.com/files/24539831',
        'filename': 'human_immune.h5ad', 
        'description': 'Human immune cells'
    },
    'human_lung': {
        'url': 'https://ndownloader.figshare.com/files/24539834',
        'filename': 'human_lung.h5ad',
        'description': 'Human lung atlas'
    },
    'mouse_immune': {
        'url': 'https://ndownloader.figshare.com/files/24539837',
        'filename': 'mouse_immune.h5ad',
        'description': 'Mouse immune cells'
    },
}

DATA_DIR = Path('/home/cxsy2/.openclaw/workspace/data/scib_benchmark/more_datasets')
DATA_DIR.mkdir(exist_ok=True)


def download_file(url, filename, timeout=300):
    """下载文件"""
    filepath = DATA_DIR / filename
    
    if filepath.exists():
        print(f"  ⏩ {filename} 已存在，跳过")
        return True
    
    print(f"  📥 下载 {filename}...")
    try:
        response = requests.get(url, timeout=timeout, stream=True)
        response.raise_for_status()
        
        total_size = int(response.headers.get('content-length', 0))
        downloaded = 0
        
        with open(filepath, 'wb') as f:
            for chunk in response.iter_content(chunk_size=8192):
                if chunk:
                    f.write(chunk)
                    downloaded += len(chunk)
                    if total_size > 0:
                        percent = (downloaded / total_size) * 100
                        print(f"\r    进度: {percent:.1f}%", end='', flush=True)
        
        print(f"\n  ✅ 完成: {filepath}")
        return True
        
    except Exception as e:
        print(f"\n  ❌ 失败: {e}")
        if filepath.exists():
            filepath.unlink()
        return False


def main():
    print("="*70)
    print("📥 收集更多 scIB benchmark 数据")
    print("="*70)
    
    success_count = 0
    failed_count = 0
    
    for name, info in SCIB_DATASETS.items():
        print(f"\n{name}:")
        print(f"  描述: {info['description']}")
        
        if download_file(info['url'], info['filename']):
            success_count += 1
        else:
            failed_count += 1
    
    print(f"\n{'='*70}")
    print("下载完成!")
    print(f"  成功: {success_count}")
    print(f"  失败: {failed_count}")
    print(f"  保存位置: {DATA_DIR}")


if __name__ == '__main__':
    main()
