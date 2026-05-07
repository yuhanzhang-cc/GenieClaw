#!/usr/bin/env python3
"""
训练 Self-Updating Agent V3
使用合并数据: 原始 30 条 + 变体 45 条 = 75 条
"""

import json
import numpy as np
import pandas as pd
from pathlib import Path
from sklearn.ensemble import RandomForestRegressor, GradientBoostingRegressor
from sklearn.model_selection import train_test_split
from sklearn.metrics import mean_squared_error, r2_score, mean_absolute_error
import pickle


def load_all_data():
    """加载所有 benchmark 数据"""
    all_data = []
    
    # 1. 原始 10 方法数据
    results_dir = Path('/home/cxsy2/.openclaw/workspace/projects/scib_agent/benchmark_10methods_results')
    for result_file in results_dir.glob('*.json'):
        with open(result_file) as f:
            all_data.append(json.load(f))
    
    # 2. 变体数据
    variants_dir = Path('/home/cxsy2/.openclaw/workspace/projects/scib_agent/variants_benchmark_results')
    for result_file in variants_dir.glob('*.json'):
        with open(result_file) as f:
            all_data.append(json.load(f))
    
    return all_data


def prepare_training_data(all_data):
    """准备训练数据"""
    print("=" * 70)
    print("准备训练数据")
    print("=" * 70)
    
    X_list = []
    y_list = []
    metadata = []
    
    for dataset_data in all_data:
        dataset_name = dataset_data['dataset']
        features_dict = dataset_data.get('features', {})
        
        if not features_dict:
            continue
        
        # 构建特征向量
        feature_vector = [
            features_dict.get('n_cells', 0),
            features_dict.get('n_genes', 0),
            features_dict.get('n_batches', 0),
            features_dict.get('n_cell_types', 0),
            features_dict.get('batch_entropy', 0),
            features_dict.get('batch_balance_score', 0),
            features_dict.get('cells_per_batch_mean', 0),
            features_dict.get('cells_per_batch_std', 0),
            features_dict.get('cell_type_entropy', 0),
            features_dict.get('cell_type_per_batch_mean', 0),
            features_dict.get('pcr_batch_r2', 0),
            features_dict.get('batch_cell_type_overlap', 0),
            features_dict.get('sparsity', 0),
            features_dict.get('mean_counts_per_cell', 0),
            features_dict.get('median_genes_per_cell', 0),
            features_dict.get('feature_complexity', 0),
        ]
        
        for result in dataset_data['results']:
            if not result['success']:
                continue
            
            # One-hot encoding (10 methods)
            method_vector = [0] * 10
            method_list = ['No Integration', 'Harmony', 'scVI', 'Scanorama', 'BBKNN',
                          'ComBat', 'LIGER-simple', 'ICA', 'UMAP-embed', 'PCA-batch']
            
            if result['method'] in method_list:
                method_idx = method_list.index(result['method'])
                method_vector[method_idx] = 1
            
            combined_features = feature_vector + method_vector
            
            X_list.append(combined_features)
            y_list.append(result['performance']['total'])
            
            metadata.append({
                'dataset': dataset_name,
                'method': result['method'],
                'performance': result['performance']
            })
    
    X = np.array(X_list)
    y = np.array(y_list)
    
    print(f"✅ 总样本数: {len(X)}")
    print(f"✅ 特征维度: {X.shape[1]}")
    
    # 方法分布
    method_counts = {}
    for m in metadata:
        method_counts[m['method']] = method_counts.get(m['method'], 0) + 1
    print(f"\n方法分布:")
    for method, count in sorted(method_counts.items(), key=lambda x: x[1], reverse=True):
        print(f"   - {method}: {count}")
    
    return X, y, metadata


def train_models(X, y):
    """训练模型"""
    print(f"\n{'='*70}")
    print("训练预测模型")
    print('='*70)
    
    X_train, X_test, y_train, y_test = train_test_split(
        X, y, test_size=0.2, random_state=42
    )
    
    print(f"训练集: {len(X_train)} 样本")
    print(f"测试集: {len(X_test)} 样本")
    
    # Random Forest
    print(f"\n训练 Random Forest...")
    rf_model = RandomForestRegressor(
        n_estimators=200,
        max_depth=15,
        random_state=42,
        n_jobs=-1
    )
    rf_model.fit(X_train, y_train)
    
    # 评估
    y_pred_test = rf_model.predict(X_test)
    test_rmse = np.sqrt(mean_squared_error(y_test, y_pred_test))
    test_mae = mean_absolute_error(y_test, y_pred_test)
    test_r2 = r2_score(y_test, y_pred_test)
    
    print(f"\n模型性能:")
    print(f"  测试集 RMSE: {test_rmse:.4f}")
    print(f"  测试集 MAE: {test_mae:.4f}")
    print(f"  测试集 R²: {test_r2:.4f}")
    
    # 特征重要性
    feature_names = [
        'n_cells', 'n_genes', 'n_batches', 'n_cell_types',
        'batch_entropy', 'batch_balance', 'cells_per_batch_mean', 'cells_per_batch_std',
        'cell_type_entropy', 'cell_type_per_batch_mean', 'pcr_batch_r2', 'batch_celltype_overlap',
        'sparsity', 'mean_counts', 'median_genes', 'feature_complexity',
        'method_NoInt', 'method_Harmony', 'method_scVI', 'method_Scanorama',
        'method_BBKNN', 'method_ComBat', 'method_LIGER', 'method_ICA',
        'method_UMAP', 'method_PCA-batch'
    ]
    
    importance = rf_model.feature_importances_
    importance_df = pd.DataFrame({
        'feature': feature_names,
        'importance': importance
    }).sort_values('importance', ascending=False)
    
    print(f"\n特征重要性 (Top 10):")
    for _, row in importance_df.head(10).iterrows():
        print(f"  {row['feature']:<25}: {row['importance']:.4f}")
    
    return rf_model, test_rmse, test_mae, test_r2


def test_recommendation_accuracy(model):
    """测试推荐准确性"""
    print(f"\n{'='*70}")
    print("测试推荐准确性")
    print('='*70)
    
    all_data = load_all_data()
    
    correct = 0
    total = 0
    
    for dataset_data in all_data:
        dataset_name = dataset_data['dataset']
        features_dict = dataset_data.get('features', {})
        
        if not features_dict:
            continue
        
        # 构建数据集特征
        dataset_features = [
            features_dict.get('n_cells', 0),
            features_dict.get('n_genes', 0),
            features_dict.get('n_batches', 0),
            features_dict.get('n_cell_types', 0),
            features_dict.get('batch_entropy', 0),
            features_dict.get('batch_balance_score', 0),
            features_dict.get('cells_per_batch_mean', 0),
            features_dict.get('cells_per_batch_std', 0),
            features_dict.get('cell_type_entropy', 0),
            features_dict.get('cell_type_per_batch_mean', 0),
            features_dict.get('pcr_batch_r2', 0),
            features_dict.get('batch_cell_type_overlap', 0),
            features_dict.get('sparsity', 0),
            features_dict.get('mean_counts_per_cell', 0),
            features_dict.get('median_genes_per_cell', 0),
            features_dict.get('feature_complexity', 0),
        ]
        
        # 为每个方法预测
        method_list = ['No Integration', 'Harmony', 'scVI', 'Scanorama', 'BBKNN',
                      'ComBat', 'LIGER-simple', 'ICA', 'UMAP-embed', 'PCA-batch']
        
        predictions = {}
        for i, method in enumerate(method_list):
            method_vector = [0] * 10
            method_vector[i] = 1
            
            X_pred = np.array([dataset_features + method_vector])
            pred_score = model.predict(X_pred)[0]
            predictions[method] = pred_score
        
        recommended = max(predictions.keys(), key=lambda k: predictions[k])
        
        # 实际最佳
        best_actual = None
        best_score = -1
        for result in dataset_data['results']:
            if result['success'] and result['performance']['total'] > best_score:
                best_score = result['performance']['total']
                best_actual = result['method']
        
        is_correct = (recommended == best_actual)
        if is_correct:
            correct += 1
            status = "✅"
        else:
            status = "❌"
        
        if total < 5:  # 只显示前5个
            print(f"{status} {dataset_name}:")
            print(f"   推荐: {recommended} ({predictions[recommended]:.3f})")
            print(f"   实际: {best_actual} ({best_score:.3f})")
        
        total += 1
    
    accuracy = correct / total if total > 0 else 0
    print(f"\n推荐准确率: {correct}/{total} = {accuracy:.1%}")
    
    return accuracy


def save_model(model):
    """保存模型"""
    model_dir = Path('/home/cxsy2/.openclaw/workspace/projects/scib_agent/models')
    model_dir.mkdir(exist_ok=True)
    
    model_path = model_dir / 'agent_predictor_v3.pkl'
    with open(model_path, 'wb') as f:
        pickle.dump(model, f)
    
    print(f"\n✅ 模型已保存: {model_path}")


def main():
    print("="*70)
    print("🧬 训练 Self-Updating Agent V3")
    print("="*70)
    print("使用 75 条训练数据 (原始 30 + 变体 45)")
    
    # 加载数据
    all_data = load_all_data()
    print(f"\n加载了 {len(all_data)} 个数据集的结果")
    
    # 准备训练数据
    X, y, metadata = prepare_training_data(all_data)
    
    # 训练模型
    model, test_rmse, test_mae, test_r2 = train_models(X, y)
    
    # 测试推荐准确性
    accuracy = test_recommendation_accuracy(model)
    
    # 保存模型
    save_model(model)
    
    # 总结
    print(f"\n{'='*70}")
    print("训练完成!")
    print('='*70)
    print(f"模型性能:")
    print(f"  测试集 RMSE: {test_rmse:.4f}")
    print(f"  测试集 MAE: {test_mae:.4f}")
    print(f"  测试集 R²: {test_r2:.4f}")
    print(f"  推荐准确率: {accuracy:.1%}")
    print(f"\n模型已保存到: models/agent_predictor_v3.pkl")


if __name__ == '__main__':
    main()
