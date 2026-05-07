#!/usr/bin/env python3
"""
多方法训练 - 测试所有可用的整合方法
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))

from smart_batch_training import SmartBatchTrainer
import subprocess


def check_method_availability():
    """检查哪些方法可用"""
    available = ['No Integration']  # 基线总是可用
    
    # 检查Harmony
    try:
        import harmonypy
        available.append('Harmony')
        print("✓ Harmony available")
    except ImportError:
        print("✗ Harmony not available")
    
    # 检查scVI
    try:
        import scvi
        available.append('scVI')
        print("✓ scVI available")
    except ImportError:
        print("✗ scVI not available")
    
    # 检查Scanorama
    try:
        import scanorama
        available.append('Scanorama')
        print("✓ Scanorama available")
    except ImportError:
        print("✗ Scanorama not available")
    
    # 检查BBKNN
    try:
        import bbknn
        available.append('BBKNN')
        print("✓ BBKNN available")
    except ImportError:
        print("✗ BBKNN not available")
    
    return available


def main():
    print("="*60)
    print("Multi-Method Training")
    print("="*60)
    
    # 检查可用方法
    methods = check_method_availability()
    print(f"\nAvailable methods: {methods}")
    
    if len(methods) < 3:
        print("\n⚠️  Warning: Less than 3 methods available")
        print("Consider installing more methods:")
        print("  pip install harmonypy scanorama bbknn")
    
    # 运行训练
    trainer = SmartBatchTrainer(
        variants_dir=Path("data/scib_benchmark/all_variants"),
        output_db="data/scib_benchmark/multi_method_training.db"
    )
    
    print(f"\nStarting training with {len(methods)} methods...")
    print(f"Expected runs: ~{98 * len(methods)} (98 variants × {len(methods)} methods)")
    
    trainer.run_training(methods=methods)


if __name__ == "__main__":
    main()
