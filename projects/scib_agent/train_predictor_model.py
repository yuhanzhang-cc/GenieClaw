#!/usr/bin/env python3
"""
训练预测模型 - 基于经验数据训练方法推荐模型
"""

import sqlite3
import json
import numpy as np
import pandas as pd
from pathlib import Path
from datetime import datetime
from sklearn.ensemble import RandomForestRegressor, GradientBoostingRegressor
from sklearn.model_selection import cross_val_score, LeaveOneOut
from sklearn.preprocessing import StandardScaler
import pickle


class PredictorTrainer:
    """预测模型训练器"""
    
    def __init__(self, db_path: Path):
        self.db_path = db_path
        self.models = {}
        self.scaler = StandardScaler()
    
    def load_data(self) -> pd.DataFrame:
        """从数据库加载训练数据"""
        conn = sqlite3.connect(self.db_path)
        
        query = """
        SELECT e.*, d.features 
        FROM experiences e
        LEFT JOIN datasets d ON e.dataset_name = d.name
        """
        
        try:
            df = pd.read_sql_query(query, conn)
        except:
            # 如果没有datasets表，直接读experiences
            df = pd.read_sql_query("SELECT * FROM experiences", conn)
        
        conn.close()
        
        # 解析performance JSON
        def parse_perf(p):
            try:
                d = json.loads(p)
                return d.get('total', 0), d.get('batch_correction', 0), d.get('bio_conservation', 0)
            except:
                return 0, 0, 0
        
        df[['total_score', 'batch_correction', 'bio_conservation']] = df['performance'].apply(
            lambda x: pd.Series(parse_perf(x))
        )
        
        # 解析features JSON
        def parse_features(f):
            try:
                if pd.isna(f):
                    return {}
                return json.loads(f)
            except:
                return {}
        
        if 'features' in df.columns:
            feature_dicts = df['features'].apply(parse_features)
            feature_df = pd.json_normalize(feature_dicts)
            df = pd.concat([df, feature_df], axis=1)
        
        return df
    
    def prepare_features(self, df: pd.DataFrame) -> tuple:
        """准备特征矩阵"""
        # 数值特征列
        numeric_cols = [
            'n_cells', 'n_genes', 'n_batches', 'n_cell_types',
            'batch_entropy', 'cell_type_entropy', 'batch_cell_type_ratio',
            'sparsity', 'mean_counts'
        ]
        
        # 选择存在的列
        available_cols = [c for c in numeric_cols if c in df.columns]
        
        X = df[available_cols].fillna(0)
        
        # 添加方法one-hot编码
        method_dummies = pd.get_dummies(df['method'], prefix='method')
        X = pd.concat([X, method_dummies], axis=1)
        
        return X, available_cols
    
    def train(self, db_path: Path = None) -> dict:
        """训练预测模型"""
        if db_path:
            self.db_path = db_path
        
        print(f"Loading data from {self.db_path}...")
        df = self.load_data()
        
        print(f"Loaded {len(df)} records")
        print(f"Methods: {df['method'].unique()}")
        print(f"Datasets: {df['dataset_name'].nunique()}")
        
        # 准备特征
        X, feature_cols = self.prepare_features(df)
        y_total = df['total_score'].values
        y_batch = df['batch_correction'].values
        y_bio = df['bio_conservation'].values
        
        print(f"\nFeatures: {feature_cols}")
        print(f"Feature matrix shape: {X.shape}")
        
        # 标准化
        X_scaled = self.scaler.fit_transform(X)
        
        # 训练三个模型
        print("\nTraining models...")
        
        # 1. Total Score预测
        self.models['total'] = GradientBoostingRegressor(
            n_estimators=100, max_depth=5, random_state=42
        )
        self.models['total'].fit(X_scaled, y_total)
        
        # 2. Batch Correction预测
        self.models['batch'] = GradientBoostingRegressor(
            n_estimators=100, max_depth=5, random_state=42
        )
        self.models['batch'].fit(X_scaled, y_batch)
        
        # 3. Bio Conservation预测
        self.models['bio'] = GradientBoostingRegressor(
            n_estimators=100, max_depth=5, random_state=42
        )
        self.models['bio'].fit(X_scaled, y_bio)
        
        # 交叉验证
        print("\nCross-validation scores:")
        score_cols = {'total': 'total_score', 'batch': 'batch_correction', 'bio': 'bio_conservation'}
        for name, model in self.models.items():
            col = score_cols.get(name, 'total_score')
            scores = cross_val_score(model, X_scaled, 
                                    df[col].values,
                                    cv=min(5, len(df)), scoring='neg_mean_absolute_error')
            mae = -scores.mean()
            print(f"  {name}: MAE = {mae:.4f}")
        
        # 特征重要性
        print("\nFeature importance (total score):")
        importance = pd.DataFrame({
            'feature': X.columns,
            'importance': self.models['total'].feature_importances_
        }).sort_values('importance', ascending=False)
        print(importance.head(10).to_string(index=False))
        
        return {
            'n_samples': len(df),
            'n_features': X.shape[1],
            'feature_columns': list(X.columns),
            'methods': list(df['method'].unique())
        }
    
    def save(self, output_dir: Path):
        """保存模型"""
        output_dir.mkdir(parents=True, exist_ok=True)
        
        # 保存模型
        for name, model in self.models.items():
            path = output_dir / f"predictor_{name}.pkl"
            with open(path, 'wb') as f:
                pickle.dump(model, f)
        
        # 保存scaler
        with open(output_dir / 'scaler.pkl', 'wb') as f:
            pickle.dump(self.scaler, f)
        
        # 保存元数据
        metadata = {
            'trained_at': datetime.now().isoformat(),
            'db_path': str(self.db_path),
            'models': list(self.models.keys())
        }
        with open(output_dir / 'metadata.json', 'w') as f:
            json.dump(metadata, f, indent=2)
        
        print(f"\nModels saved to {output_dir}")
    
    def predict(self, features: dict, method: str) -> dict:
        """预测指定方法的性能"""
        # 构建特征向量
        X = pd.DataFrame([features])
        
        # 添加方法one-hot
        for m in self.models.keys():
            X[f'method_{m}'] = 0
        X[f'method_{method}'] = 1
        
        # 标准化
        X_scaled = self.scaler.transform(X)
        
        # 预测
        predictions = {
            'total': self.models['total'].predict(X_scaled)[0],
            'batch': self.models['batch'].predict(X_scaled)[0],
            'bio': self.models['bio'].predict(X_scaled)[0]
        }
        
        return predictions


def main():
    import argparse
    
    parser = argparse.ArgumentParser(description="Train predictor model")
    parser.add_argument("--db", type=Path, 
                       default=Path("data/scib_benchmark/smart_training_20260429.db"))
    parser.add_argument("--output", type=Path,
                       default=Path("projects/scib_agent/models"))
    
    args = parser.parse_args()
    
    trainer = PredictorTrainer(args.db)
    stats = trainer.train()
    trainer.save(args.output)
    
    print("\n" + "="*60)
    print("Training complete!")
    print(f"Samples: {stats['n_samples']}")
    print(f"Features: {stats['n_features']}")
    print(f"Methods: {stats['methods']}")
    print("="*60)


if __name__ == "__main__":
    main()
