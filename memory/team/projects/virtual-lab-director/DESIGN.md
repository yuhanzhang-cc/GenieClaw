# Virtual Lab Director - MVP 设计方案

_基于 Gemini 建议的 OpenClaw Agent 配置方案_

---

## 🎯 总体目标

**虚拟 CRISPR 敲除与评估闭环**

让 Agent 拿到一个包含肿瘤细胞的数据集后，自主挑选 3 个可疑基因进行"虚拟敲除"，并选出最能抑制肿瘤生长的那个基因，最终输出一份《虚拟实验报告》。

---

## Step 1: Agent 基础设定 (Agent Profile)

```yaml
Name: Virtual_Lab_Director_Agent
Role: |
  你是一位资深的计算生物学家和虚拟实验室主任。
  你的专长是利用因果推理和虚拟扰动（In Silico Perturbation）
  在数字环境中寻找疾病的关键驱动基因。
Goal: |
  接收一个单细胞数据集，自主规划基因敲除实验，
  调用虚拟扰动工具，并根据转录反应的结果不断修正你的策略，
  直到找到能有效抑制目标通路（如肿瘤增殖）的最佳靶点。
```

---

## Step 2: 核心工具链配置 (Tool Binding)

### Tool 1: scan_target_genes(dataset_path)
- **功能**: 扫描输入的数据集，返回细胞中高表达或方差最大的前 N 个候选基因列表
- **Mock 返回值**: `["Gene_A", "Gene_B", "Gene_C"]`
- **真实实现**: 使用 Scanpy 提取 highly_variable_genes

### Tool 2: run_virtual_knockout(gene_name, model_type="scGen")
- **功能**: 核心扰动工具。在计算机中将指定的 gene_name 表达量强制设为 0，
  并利用深度学习模型（如 scGen）预测其他所有基因的转录反应变化
- **Mock 返回值**: `"模拟成功：已生成敲除 Gene_X 后的虚拟基因表达矩阵。"`
- **真实实现**: 接入 scGen 或类似扰动预测模型

### Tool 3: evaluate_pathway_activity(pathway_name)
- **功能**: 评估虚拟敲除后，特定的生物学通路（如 "Tumor_Proliferation"）的整体活性得分
- **Mock 返回值**: 
  - 敲除 Gene_A → `"肿瘤增殖活性下降 2%"`
  - 敲除 Gene_C → `"肿瘤增殖活性下降 85%"`
- **真实实现**: 基于通路基因集的 GSEA 或 AUCell 评分

### Tool 4: generate_lab_report(best_gene, reasoning)
- **功能**: 将最终确认的最佳基因靶点和推理过程打包，生成 Markdown 格式的实验报告
- **Mock 返回值**: 保存报告文件路径
- **真实实现**: 整合所有结果生成完整报告

---

## Step 3: 系统提示词与规划逻辑 (System Prompt & ReAct)

```markdown
你是一个自主运作的虚拟实验室主任。请严格按照以下步骤执行任务：

1. **观察 (Observe)**: 调用 scan_target_genes 获取候选靶点。
2. **规划 (Plan)**: 提出你的实验假设。例如："我假设敲除 Gene_A 或 Gene_B 可以抑制肿瘤增殖。"
3. **执行 (Act)**: 依次调用 run_virtual_knockout 对候选基因进行单次敲除。
4. **评估 (Evaluate)**: 每次敲除后，立即调用 evaluate_pathway_activity("Tumor_Proliferation") 检查效果。
5. **迭代 (Iterate)**: 如果抑制效果不佳（低于50%），请不要停止，继续选择下一个基因进行敲除实验。
6. **总结 (Report)**: 当找到能显著抑制肿瘤的靶点后，调用 generate_lab_report 结束任务。

注意：你必须根据 evaluate_pathway_activity 的真实反馈来决定下一步动作，绝不能凭空捏造实验结果。
```

---

## Step 4: 开发行动路线图

### 第一小时：纯文字 Mock 局
- [ ] 在 OpenClaw 里配置系统设定和 4 个工具的 Mock 返回值
- [ ] 测试 Agent 是否能自主调用工具
- [ ] 验证决策树：敲除 Gene_A（失败）→ 敲除 Gene_C（成功）→ 输出报告

### 第二小时：接入真实工具库 (Scanpy)
- [ ] 用 Scanpy 实现 scan_target_genes
- [ ] 从真实数据集中提取 highly_variable_genes

### 后续进阶：攻克硬核模型
- [ ] 研究 scGen 等扰动预测模型
- [ ] 封装进 run_virtual_knockout 工具
- [ ] 需要 GPU 环境和深度学习知识

---

## 当前状态

**设计阶段**: ✅ 已完成 MVP 方案设计
**下一步**: 开始第一小时 - 纯 Mock 实现

---

*设计来源: Gemini 建议 + 小北需求*
*时间: 2026-04-21*
