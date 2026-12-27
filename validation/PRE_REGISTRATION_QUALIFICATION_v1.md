# 预注册：ZVSS 资格化/过滤价值评估（v1，2026-12-25）

## 0. 背景与边界

前一轮已按 v1.4 完成 20 个 DEKOIS 2.0 holdout 靶点的 v2 排序评估：v2 的 AP 点估计略高，但 95% CI 跨 0；原 ZVSS 官方 rank 在 dev 和 holdout 上都低于 Vina。因此不能再把“ZVSS 是比 Vina 更强的排序器”作为主张。

本预注册检验另一个、尚未被前一轮正式检验的主张：**ZVSS 的资格化/过滤层（Tier A）能否在保持活性的同时，剔除 Vina 排序中的假阳性？** 这是对同一批 20 个 holdout 靶点的**新终点、二次分析**，不是独立重复；不得据此回头调整 v2 或 Tier 定义。结果无论正负都写入 `VALIDATION.md`。

## 1. 数据与运行

- 20 个 DEKOIS 2.0 holdout 靶点（与 v1.4 相同，名单在 `validation/results/` 与 `HOLDOUT_RESULTS.md`）。
- 每个靶点 40 active + 400 decoy 的固定子样本；Vina 1.2.7 seed 17、exhaustiveness 8、num_modes 9；每个化合物只用 Vina 最优 1 个 pose。
- 原始 ZVSS 官方流程（quick budget）的 `scoring/summary.json`；**qualified = Tier A**，Tier B/C/D = 不合格。这里不是 formal qualification（redock/膜/应变完整门控），因为 quick budget 未运行完整 formal 链；结论只能外推到 Tier A 这一层。
- 12 个 holdout 靶点已有原 ZVSS 结果；剩余 8 个按同一配置补跑，不根据结果选择。之前 v2 的 20/20 结果保持不变。
- 标签来自 DEKOIS 2.0；不使用 ligand property 特征（formal charge/logP/TPSA 等）。

## 2. 指标（全部预先固定）

对每个靶点：

### 2.1 Tier A 的 precision / recall

- `precision_A = actives in Tier A / |Tier A|`；
- `recall_A = actives in Tier A / all actives`；
- 同时报告 `prior = all actives / all compounds`，以及 `precision_A / prior`。
- 若 Tier A 只是把 90% 的化合物包进来、precision 与 prior 差不多，它就不是有筛选价值的资格化层。

### 2.2 固定 recall 下的假阳性（主终点）

- 主 recall：**R = 0.8**（40 active → 32 active）；次 recall：R = 0.9、R = 0.95。
- **Vina baseline**：按 Vina affinity 从好到差扫描所有化合物，直到召回 R 的 active；统计接受的 decoy 数（假阳性 FP）和接受的总化合物数 N。
- **Vina + Tier A 过滤**：仍按 Vina affinity 排序，但只接受 Tier A；继续扫描直到召回 R 的 active；统计 FP 和 N。
- 如果某靶点 Tier A 的 recall < R，则过滤后无法达到该 R；记录 `max_recall`，该靶点不进入 R 的配对比较，并明确报告不可达比例。**主要分析集 = 可达到 R=0.8 的靶点**；不可达本身是负结果。
- 主终点：`ΔFP(R=0.8) = FP(Vina+TierA) − FP(Vina)`；负值 = 过滤后假阳性更少。同时报告 `ΔN`、达到 R 所需的总化合物数、以及每个靶点的 FP 表。
- 统计：靶点等权宏平均；配对 bootstrap 20,000 次；95% CI；Wilcoxon 符号秩；win-rate（ΔFP<0 的比例）。

### 2.3 Top-k 命中率（次终点）

- k=20（约前 4.5%）；另报告 top 10%（`ceil(0.1n)`，约 44 个）。
- 对 Vina、原 ZVSS 官方 rank、Vina+TierA 过滤分别报告 **precision@k** 与 **recall@k**；靶点宏平均。
- 这部分是排序/富集指标，不是资格化指标；只作补充，不能替代 2.2 的主判定。

## 3. 判定规则

- **主判定**：`ΔFP(R=0.8)` 的 95% CI 完全小于 0（即过滤后假阳性显著更少），**且** `precision_A > prior` 的 95% CI 不跨 0（即 Tier A 确实富集 active），才可宣称“Tier A 资格化具有过滤价值”。
- 若主判定的任一条件不成立：结论为“未证明 Tier A 资格化有过滤价值”；不得改用 R=0.9、top-k 或 AUC 来宣布成功。
- 所有指标、可达比例、排除靶点、失败原因均报告；不做事后换阈值。
- 由于这是同一 holdout 的二次分析，结论标注为“预注册的二次分析”，不声称是独立重复验证。

## 4. 复现

- 评估脚本：`validation/scripts/qual_eval.py`；
- 聚合：`validation/scripts/qual_aggregate.py`；
- 逐靶点结果：`validation/results/*_qual_eval.json`；
- 运行记录：ubuntu-research `/home/star/yuanhe_validate`。
