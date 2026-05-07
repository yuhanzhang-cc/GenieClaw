#!/usr/bin/env python3
"""
训练 Self-Updating Agent V2
使用 10 方法 benchmark 数据 (30 条记录)
"""

import json
import numpy as np
import pandas as pd
from pathlib import Path
from sklearn.ensemble import RandomForestRegressor, GradientBoostingRegressor
from sklearn.model_selection import train_test_split, cross_val_score
from sklearn.metrics import mean_squared_error, r2_score, mean_absolute_error
import pickle

from dataset_profiler import DatasetProfiler
from experience_db import ExperienceDB, ExperienceRecord


def load_benchmark_data():
    """加载 benchmark 数据"""
    results_dir = Path('/home/cxsy2/.openclaw/workspace/projects/scib_agent/benchmark_10methods_results')
    
    all_data = []
    for result_file in results_dir.glob('*.json'):
        with open(result_file) as f:
            data = json.load(f)
            all_data.append(data)
    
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
            print(f"⚠️  {dataset_name}: 无特征数据，跳过")
            continue
        
        # 构建特征向量 (16维数据集特征)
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
            
            # One-hot encoding for 10 methods
            method_vector = [0] * 10
            method_list = ['No Integration', 'Harmony', 'scVI', 'Scanorama', 'BBKNN',
                          'ComBat', 'LIGER-simple', 'ICA', 'UMAP-embed', 'PCA-batch']
            
            if result['method'] in method_list:
                method_idx = method_list.index(result['method'])
                method_vector[method_idx] = 1
            
            # 组合特征: 数据集特征 + 方法 one-hot
            combined_features = feature_vector + method_vector
            
            X_list.append(combined_features)
            y_list.append(result['performance']['total'])
            
            metadata.append({
                'dataset': dataset_name,
                'method': result['method'],
                'batch_correction': result['performance']['batch_correction'],
                'bio_conservation': result['performance']['bio_conservation'],
                'runtime': result['runtime']
            })
    
    X = np.array(X_list)
    y = np.array(y_list)
    
    print(f"✅ 总样本数: {len(X)}")
    print(f"✅ 特征维度: {X.shape[1]} (16 数据集特征 + 10 方法 one-hot)")
    print(f"✅ 方法分布:")
    
    method_counts = {}
    for m in metadata:
        method_counts[m['method']] = method_counts.get(m['method'], 0) + 1
    for method, count in sorted(method_counts.items()):
        print(f"   - {method}: {count}")
    
    return X, y, metadata


def train_models(X, y):
    """训练多个模型并选择最佳"""
    print(f"\n{'='*70}")
    print("训练预测模型")
    print('='*70)
    
    # 分割数据
    X_train, X_test, y_train, y_test = train_test_split(
        X, y, test_size=0.25, random_state=42, stratify=None
    )
    
    print(f"训练集: {len(X_train)} 样本")
    print(f"测试集: {len(X_test)} 样本")
    
    # 模型 1: Random Forest
    print(f"\n1. 训练 Random Forest...")
    rf_model = RandomForestRegressor(
        n_estimators=200,
        max_depth=15,
        min_samples_split=2,
        min_samples_leaf=1,
        random_state=42,
        n_jobs=-1
    )
    rf_model.fit(X_train, y_train)
    
    # 模型 2: Gradient Boosting
    print(f"2. 训练 Gradient Boosting...")
    gb_model = GradientBoostingRegressor(
        n_estimators=200,
        max_depth=5,
        learning_rate=0.1,
        random_state=42
    )
    gb_model.fit(X_train, y_train)
    
    # 评估
    models = {
        'Random Forest': rf_model,
        'Gradient Boosting': gb_model
    }
    
    results = {}
    for name, model in models.items():
        y_pred_train = model.predict(X_train)
        y_pred_test = model.predict(X_test)
        
        train_rmse = np.sqrt(mean_squared_error(y_train, y_pred_train))
        test_rmse = np.sqrt(mean_squared_error(y_test, y_pred_test))
        train_mae = mean_absolute_error(y_train, y_pred_train)
        test_mae = mean_absolute_error(y_test, y_pred_test)
        train_r2 = r2_score(y_train, y_pred_train)
        test_r2 = r2_score(y_test, y_pred_test)
        
        results[name] = {
            'model': model,
            'train_rmse': train_rmse,
            'test_rmse': test_rmse,
            'train_mae': train_mae,
            'test_mae': test_mae,
            'train_r2': train_r2,
            'test_r2': test_r2
        }
        
        print(f"\n{name}:")
        print(f"  训练 RMSE: {train_rmse:.4f}, 测试 RMSE: {test_rmse:.4f}")
        print(f"  训练 MAE: {train_mae:.4f}, 测试 MAE: {test_mae:.4f}")
        print(f"  训练 R²: {train_r2:.4f}, 测试 R²: {test_r2:.4f}")
    
    # 选择最佳模型 (基于测试 R²)
    best_model_name = max(results.keys(), key=lambda k: results[k]['test_r2'])
    best_model = results[best_model_name]['model']
    
    print(f"\n✅ 最佳模型: {best_model_name}")
    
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
    
    importance = best_model.feature_importances_
    importance_df = pd.DataFrame({
        'feature': feature_names,
        'importance': importance
    }).sort_values('importance', ascending=False)
    
    print(f"\n特征重要性 (Top 15):")
    for _, row in importance_df.head(15).iterrows():
        print(f"  {row['feature']:<25}: {row['importance']:.4f}")
    
    return best_model, results[best_model_name], X_test, y_test


def test_recommendation_accuracy(model, X_test, y_test, metadata_test):
    """测试推荐准确性"""
    print(f"\n{'='*70}")
    print("测试推荐准确性")
    print('='*70)
    
    # 为每个数据集测试推荐
    # 这里简化处理：假设我们知道数据集特征，测试模型能否选对最佳方法
    
    # 实际测试：用模型预测每个方法的效果，选择预测最高的
    correct = 0
    total = 0
    
    # 加载 benchmark 数据来测试
    all_data = load_benchmark_data()
    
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
        
        # 为每个方法预测效果
        method_list = ['No Integration', 'Harmony', 'scVI', 'Scanorama', 'BBKNN',
                      'ComBat', 'LIGER-simple', 'ICA', 'UMAP-embed', 'PCA-batch']
        
        predictions = {}
        for i, method in enumerate(method_list):
            method_vector = [0] * 10
            method_vector[i] = 1
            
            X_pred = np.array([dataset_features + method_vector])
            pred_score = model.predict(X_pred)[0]
            predictions[method] = pred_score
        
        # 模型推荐的最佳方法
        recommended = max(predictions.keys(), key=lambda k: predictions[k])
        
        # 实际最佳方法
        best_actual = None
        best_score = -1
        for result in dataset_data['results']:
            if result['success'] and result['performance']['total'] > best_score:
                best_score = result['performance']['total']
                best_actual = result['method']
        
        # 检查是否正确
        is_correct = (recommended == best_actual)
        if is_correct:
            correct += 1
            status = "✅"
        else:
            status = "❌"
        
        print(f"{status} {dataset_name}:")
        print(f"   推荐: {recommended} (预测: {predictions[recommended]:.3f})")
        print(f"   实际: {best_actual} (实际: {best_score:.3f})")
        
        # 显示 Top 3 预测
        top3 = sorted(predictions.items(), key=lambda x: x[1], reverse=True)[:3]
        print(f"   Top 3 预测: {', '.join([f'{m}({s:.3f})' for m, s in top3])}")
        
        total += 1
    
    accuracy = correct / total if total > 0 else 0
    print(f"\n推荐准确率: {correct}/{total} = {accuracy:.1%}")
    
    return accuracy


def save_model(model, metadata):
    """保存模型"""
    model_dir = Path('/home/cxsy2/.openclaw/workspace/projects/scib_agent/models')
    model_dir.mkdir(exist_ok=True)
    
    # 保存模型
    model_path = model_dir / 'agent_predictor_v2.pkl'
    with open(model_path, 'wb') as f:
        pickle.dump(model, f)
    
    # 保存元数据
    metadata_path = model_dir / 'agent_metadata_v2.json'
    with open(metadata_path, 'w') as f:
        json.dump({
            'n_samples': len(metadata),
            'methods': ['No Integration', 'Harmony', 'scVI', 'Scanorama', 'BBKNN',
                       'ComBat', 'LIGER-simple', 'ICA', 'UMAP-embed', 'PCA-batch'],
            'training_date': pd.Timestamp.now().isoformat(),
            'model_type': 'Random Forest + Gradient Boosting'
        }, f, indent=2)
    
    print(f"\n✅ 模型已保存: {model_path}")
    print(f"✅ 元数据已保存: {metadata_path}")


def main():
    print("="*70)
    print("🧬 训练 Self-Updating Agent V2")
    print("="*70)
    print("使用 10 方法 × 3 数据集 = 30 条训练数据")
    
    # 1. 加载数据
    all_data = load_benchmark_data()
    print(f"\n加载了 {len(all_data)} 个数据集的结果")
    
    # 2. 准备训练数据
    X, y, metadata = prepare_training_data(all_data)
    
    # 3. 训练模型
    best_model, best_results, X_test, y_test = train_models(X, y)
    
    # 4. 测试推荐准确性
    accuracy = test_recommendation_accuracy(best_model, X_test, y_test, metadata)
    
    # 5. 保存模型
    save_model(best_model, metadata)
    
    # 6. 总结
    print(f"\n{'='*70}")
    print("训练完成!")
    print('='*70)
    print(f"模型性能:")
    print(f"  测试集 RMSE: {best_results['test_rmse']:.4f}")
    print(f"  测试集 MAE: {best_results['test_mae']:.4f}")
    print(f"  测试集 R²: {best_results['test_r2']:.4f}")
    print(f"  推荐准确率: {accuracy:.1%}")
    print(f"\n模型已保存到: models/agent_predictor_v2.pkl")


if __name__ == '__main__':
    main()
