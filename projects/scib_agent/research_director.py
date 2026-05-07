#!/usr/bin/env python3
"""
Research Director Agent - 科研导师Agent

职责：
1. 制定研究计划和里程碑
2. 评估实验结果和进展
3. 决定下一步行动
4. 在遇到瓶颈时提供指导

这是一个模拟的"热情的科研工作者"，推动科学发现
"""

import json
import random
from datetime import datetime
from pathlib import Path
from typing import List, Dict, Any


class ResearchDirector:
    """
    科研导师Agent
    
    性格特征：
    - 热情、鼓励性
    - 注重科学严谨性
    - 善于发现新问题
    - 推动快速迭代
    """
    
    def __init__(self, project_dir: str = "."):
        self.project_dir = Path(project_dir)
        self.state_file = self.project_dir / "research_state.json"
        self.log_file = self.project_dir / "research_log.md"
        
        self.milestones = []
        self.current_phase = "phase_1"
        self.experiment_count = 0
        self.discoveries = []
        
        self._load_state()
    
    def _load_state(self):
        """加载研究状态"""
        if self.state_file.exists():
            with open(self.state_file) as f:
                state = json.load(f)
                self.current_phase = state.get("phase", "phase_1")
                self.experiment_count = state.get("experiments", 0)
                self.discoveries = state.get("discoveries", [])
    
    def _save_state(self):
        """保存研究状态"""
        state = {
            "phase": self.current_phase,
            "experiments": self.experiment_count,
            "discoveries": self.discoveries,
            "last_update": datetime.now().isoformat()
        }
        with open(self.state_file, "w") as f:
            json.dump(state, f, indent=2)
    
    def _log(self, message: str, level: str = "INFO"):
        """记录研究日志"""
        timestamp = datetime.now().strftime("%Y-%m-%d %H:%M")
        log_entry = f"[{timestamp}] [{level}] {message}\n"
        
        with open(self.log_file, "a") as f:
            f.write(log_entry)
        
        print(log_entry.strip())
    
    def generate_mission(self, context: Dict[str, Any] = None) -> Dict[str, Any]:
        """
        生成当前任务指令
        
        根据当前阶段和已有结果，决定下一步做什么
        """
        self.experiment_count += 1
        
        missions = {
            "phase_1": {
                "name": "数据收集与基础模型",
                "tasks": [
                    {
                        "id": "exp_1",
                        "description": "生成10个多样化的数据集变体，覆盖不同批次效应强度、细胞类型重叠度、批次不平衡度",
                        "success_criteria": "成功生成10个数据集，每个都有独特的特征组合",
                        "estimated_time": "30分钟"
                    },
                    {
                        "id": "exp_2", 
                        "description": "在10个数据集上运行No Integration、Harmony、scVI三种方法，收集性能数据",
                        "success_criteria": "获得30个(数据集×方法)的性能记录",
                        "estimated_time": "2小时"
                    },
                    {
                        "id": "exp_3",
                        "description": "训练可整合性预测模型，验证在测试集上的预测误差",
                        "success_criteria": "预测误差<0.1，特征重要性分析显示批次效应R²是最重要因素",
                        "estimated_time": "30分钟"
                    }
                ]
            },
            "phase_2": {
                "name": "理论验证",
                "tasks": [
                    {
                        "id": "exp_4",
                        "description": "在3个独立的真实数据集上验证预测模型",
                        "success_criteria": "预测值与实际值的相关系数>0.8",
                        "estimated_time": "1小时"
                    },
                    {
                        "id": "exp_5",
                        "description": "探索Batch Correction和Bio Conservation之间的权衡关系，拟合Pareto前沿",
                        "success_criteria": "发现两者之间的定量关系（如反比关系）",
                        "estimated_time": "1小时"
                    }
                ]
            },
            "phase_3": {
                "name": "理论深化",
                "tasks": [
                    {
                        "id": "exp_6",
                        "description": "探索是否存在'可整合性相变'——即某些数据特征阈值导致整合性能突变",
                        "success_criteria": "发现至少一个临界点（如细胞类型重叠度<0.5时整合效果显著下降）",
                        "estimated_time": "2小时"
                    },
                    {
                        "id": "exp_7",
                        "description": "验证'不确定性原理'：Batch × Bio ≥ C 是否成立",
                        "success_criteria": "拟合出常数C，并验证其普适性",
                        "estimated_time": "2小时"
                    }
                ]
            }
        }
        
        current_mission = missions.get(self.current_phase, missions["phase_1"])
        
        # 根据已完成实验选择下一个任务
        pending_tasks = [t for t in current_mission["tasks"] 
                        if not self._is_task_completed(t["id"])]
        
        if pending_tasks:
            next_task = pending_tasks[0]
        else:
            # 当前阶段完成，进入下一阶段
            self._advance_phase()
            return self.generate_mission(context)
        
        return {
            "phase": self.current_phase,
            "phase_name": current_mission["name"],
            "task": next_task,
            "experiments_completed": self.experiment_count,
            "motivation": self._generate_motivation(),
            "guidance": self._generate_guidance(next_task)
        }
    
    def _is_task_completed(self, task_id: str) -> bool:
        """检查任务是否已完成"""
        # 简化：检查是否有对应的实验记录
        exp_file = self.project_dir / f"exp_{task_id}_result.json"
        return exp_file.exists()
    
    def _advance_phase(self):
        """推进到下一阶段"""
        phase_order = ["phase_1", "phase_2", "phase_3"]
        current_idx = phase_order.index(self.current_phase)
        
        if current_idx < len(phase_order) - 1:
            self.current_phase = phase_order[current_idx + 1]
            self._log(f"🎉 阶段 {phase_order[current_idx]} 完成！进入 {self.current_phase}", "MILESTONE")
        else:
            self._log("🎊 所有阶段完成！准备论文撰写。", "MILESTONE")
    
    def _generate_motivation(self) -> str:
        """生成激励性话语"""
        motivations = [
            "我们正在建立单细胞整合领域的'第一性原理'！",
            "这个发现可能会改变人们对批次整合的理解！",
            "每一次实验都在逼近科学的边界！",
            "想象一下，以后人们只需要输入数据特征，就能知道整合的极限！",
            "我们在做真正原创性的工作，不是简单的应用！",
            "这个理论的普适性可能会超出单细胞领域！"
        ]
        return random.choice(motivations)
    
    def _generate_guidance(self, task: Dict) -> str:
        """生成具体指导"""
        guidance_map = {
            "exp_1": "重点生成极端情况的数据集：极高批次效应、极低细胞类型重叠、极度不平衡批次",
            "exp_2": "如果计算资源有限，优先保证数据多样性而不是每个数据集都跑完",
            "exp_3": "关注特征重要性分析，这可能会揭示新的科学洞见",
            "exp_4": "选择特征分布与训练数据不同的真实数据集，测试泛化能力",
            "exp_5": "画出散点图，看看Batch和Bio是否呈现反比关系",
            "exp_6": "系统地改变一个特征，观察性能是否突然变化",
            "exp_7": "对所有数据点计算Batch×Bio，看是否有一个下界"
        }
        return guidance_map.get(task["id"], "按照标准流程执行")
    
    def evaluate_result(self, experiment_id: str, result: Dict[str, Any]) -> Dict[str, Any]:
        """
        评估实验结果
        
        判断实验是否成功，发现新问题，决定下一步
        """
        self._log(f"评估实验 {experiment_id} 结果...")
        
        evaluation = {
            "experiment_id": experiment_id,
            "success": False,
            "findings": [],
            "issues": [],
            "next_actions": []
        }
        
        # 根据实验类型评估
        if "prediction_error" in result:
            error = result["prediction_error"]
            if error < 0.1:
                evaluation["success"] = True
                evaluation["findings"].append(f"预测误差仅{error:.3f}，模型表现优秀！")
                self.discoveries.append(f"建立了准确的整合极限预测模型")
            elif error < 0.2:
                evaluation["findings"].append(f"预测误差{error:.3f}，可接受但需要改进")
                evaluation["next_actions"].append("增加训练数据或调整特征工程")
            else:
                evaluation["issues"].append(f"预测误差{error:.3f}，模型需要重大改进")
                evaluation["next_actions"].append("重新设计特征或更换模型架构")
        
        if "feature_importance" in result:
            top_feature = result["feature_importance"][0]
            evaluation["findings"].append(f"发现'{top_feature}'是最重要的预测因子！")
        
        if "correlation" in result:
            corr = result["correlation"]
            if abs(corr) > 0.7:
                evaluation["success"] = True
                evaluation["findings"].append(f"发现强相关性(r={corr:.2f})，可能存在普适规律！")
                self.discoveries.append(f"发现定量关系：相关系数{corr:.2f}")
        
        # 保存结果
        result_file = self.project_dir / f"{experiment_id}_result.json"
        with open(result_file, "w") as f:
            json.dump({
                "result": result,
                "evaluation": evaluation,
                "timestamp": datetime.now().isoformat()
            }, f, indent=2)
        
        self._save_state()
        
        return evaluation
    
    def handle_error(self, experiment_id: str, error: Exception) -> Dict[str, Any]:
        """
        处理实验中的错误
        
        提供解决方案或调整策略
        """
        error_str = str(error)
        
        self._log(f"实验 {experiment_id} 遇到错误: {error_str}", "ERROR")
        
        solutions = {
            "memory": {
                "pattern": ["memory", "OOM", "out of memory"],
                "solution": "减少数据集大小或批次大小，或使用内存更高效的方法"
            },
            "timeout": {
                "pattern": ["timeout", "took too long"],
                "solution": "简化实验（减少数据集/方法），或优化代码性能"
            },
            "dependency": {
                "pattern": ["ModuleNotFoundError", "ImportError", "not installed"],
                "solution": "安装缺失依赖，或跳过该方法"
            },
            "data": {
                "pattern": ["shape", "dimension", "index"],
                "solution": "检查数据预处理，确保格式正确"
            }
        }
        
        # 匹配错误类型
        matched_solution = None
        for error_type, info in solutions.items():
            if any(p.lower() in error_str.lower() for p in info["pattern"]):
                matched_solution = info["solution"]
                break
        
        if matched_solution:
            self._log(f"建议解决方案: {matched_solution}", "SOLUTION")
            return {
                "error_type": error_type,
                "solution": matched_solution,
                "retry": True
            }
        else:
            self._log("未识别的错误类型，建议简化实验或寻求帮助", "WARNING")
            return {
                "error_type": "unknown",
                "solution": "记录错误并简化实验设计",
                "retry": False
            }
    
    def get_status_report(self) -> str:
        """生成状态报告"""
        report = f"""
{'='*70}
📊 研究状态报告
{'='*70}
当前阶段: {self.current_phase}
已完成实验: {self.experiment_count}
重要发现: {len(self.discoveries)}

发现列表:
"""
        for i, discovery in enumerate(self.discoveries, 1):
            report += f"  {i}. {discovery}\n"
        
        report += f"\n下一步建议: 继续执行当前阶段的任务\n"
        report += "="*70
        
        return report


if __name__ == "__main__":
    # 演示
    director = ResearchDirector(".")
    
    print("\n🎭 Research Director Agent 演示")
    print("="*70)
    
    # 生成任务
    mission = director.generate_mission()
    print(f"\n📋 当前任务:")
    print(f"  阶段: {mission['phase_name']}")
    print(f"  任务: {mission['task']['description']}")
    print(f"  成功标准: {mission['task']['success_criteria']}")
    print(f"\n💡 指导: {mission['guidance']}")
    print(f"\n🔥 激励: {mission['motivation']}")
    
    # 模拟结果评估
    print("\n" + "="*70)
    print("模拟实验结果评估...")
    print("="*70)
    
    mock_result = {
        "prediction_error": 0.08,
        "feature_importance": ["pcr_batch_r2", "batch_cell_type_overlap", "batch_balance_score"]
    }
    
    evaluation = director.evaluate_result("exp_1", mock_result)
    print(f"\n评估结果:")
    print(f"  成功: {evaluation['success']}")
    print(f"  发现: {evaluation['findings']}")
    if evaluation['next_actions']:
        print(f"  下一步: {evaluation['next_actions']}")
    
    # 状态报告
    print("\n" + director.get_status_report())
