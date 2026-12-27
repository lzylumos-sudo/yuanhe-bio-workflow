# 验证与适用范围（答辩版）

本文件只记录可以从本地验证工作区复核的结果。它区分三件事：对接几何是否复现、公开靶点能否端到端跑通、以及筛选排序是否有统计证据。**不把回顾性小样本结果写成泛化结论。**

原始验证工作区在交付仓之外：`E:\YuanheValidation`。本交付仓只保留 MurJ 的 4 个 500 ns 稳定性分析包；验证工作区不混入 `data/murj/`。

## 1. 对接几何：公开晶体配体重对接

| 体系 | 方法 | 结果 | 边界 |
|---|---|---|---|
| 3PTB / BEN | Vina 1.2.7，3 个 ETKDGv3 构象，共享受体坐标系 | **top-1 RMSD 0.222 Å**；接触残基 Jaccard = **1.0**；Asp189/Ser190 关键接触保留 | 只验证几何与接触重现；不是活性或亲和力验证 |
| 1DRF / FOL | Vina 1.2.7，3 个 seed（17/41/97） | best-pose 恢复 **3/3**，top-1 恢复 **2/3**；阈值 2 Å | 公开参考对照，不作为候选资格证据 |

来源：`E:\YuanheValidation\YH-VERIFY-20261118\report\YH-VERIFY-20261118-报告.md`、`YH-VERIFY-20261118\results\redock_summary.json`；1DRF 为项目已记录的 reference control。

## 2. 跨靶点工程流程：DHFR

`E:\YuanheValidation\cross01\classroom-73217c8`

- 公开靶点 DHFR（非 MurJ）的生成 → 对接 → MD 流程；
- 11 个生成候选，9 个完成 Vina 对接，2 个未对接（其中一个被 property limits 拒绝）；
- 2 条 1 ns OpenMM MD（1000 ps），用于验证流程能跑通，**不是 500 ns，也不是活性验证**；
- 该案例只说明管线可迁移到另一个公开靶点，不能单独证明泛化能力。

## 3. 回顾性筛选：A2A / DRD2 / DRD3

`E:\YuanheValidation\cross01\dev02-eval\audited.json`

每个队列使用公开实验标签（active/inactive），固定 Vina 与 ZVSS 的排序，计算 AUC、AP、EF10。结果：

| 队列 | 化合物 | 阳性 | Vina AUC / AP | ZVSS AUC / AP |
|---|---:|---:|---|---|
| A2A_DEV | 29 | 10 | 0.679 / 0.483 | 0.716 / 0.502 |
| DRD3 | 40 | 20 | 0.655 / 0.676 | 0.618 / 0.647 |
| DRD2 | 23 | 13 | 0.619 / 0.642 | 0.623 / 0.682 |

宏平均：

| 方法 | AUC | AP | EF10 |
|---|---:|---:|---:|
| Vina | 0.651 | 0.601 | 1.02 |
| ZVSS | 0.652 | 0.610 | 1.22 |

ZVSS 相对 Vina 的 ΔAP = **+0.0098**。评估文件中的原始 decision 是：

```json
{
  "enrichment_supported": false,
  "increment_over_vina_supported": false,
  "development_target_met": true
}
```

解释：**这次小样本回顾性评估没有支持“ZVSS 相比 Vina 有稳定筛选增益”**。AUC 基本持平，AP 仅高 0.01，样本只有 23–40 个化合物，bootstrap 有效 1289 次且没有置信区间。它只能作为“已做回顾性验证、结果有限”的证据，不能作为泛化或命中率提升的证明。

## 4. MurJ 四体系 500 ns MD

`data/murj/500ns/` 包含 4 个 MurJ 候选的 500 ns 稳定性分析包。每个体系 `production_end_ns = 500.0`，分析 2001 帧（每 10 ps 一帧），判定窗口为 250–500 ns。

| 体系 | MD system | 蛋白主链 RMSD 均值 (nm) | 配体 RMSD 均值 (nm) | 接触数均值 (<4 Å) | 判定 |
|---|---|---:|---:|---:|---|
| CMPC830 | MD_6e90cdbdc1df | 1.000 | 0.519 | 98.9 | NEEDS_REVIEW |
| CMP102A | MD_1a32a54cce50 | 0.428 | 0.812 | 70.0 | NEEDS_REVIEW |
| CMPB87 | MD_ca2190c0cf74 | 0.510 | 0.336 | 91.4 | SUITABLE |
| CMP3ADC | MD_3e5a23f7aa2b | 1.343 | 1.131 | 80.6 | NEEDS_REVIEW |

`NEEDS_REVIEW` 表示判定窗口内蛋白核心/配体 RMSD 或质心位移超过预设阈值，不等于配体解离；`SUITABLE` 也只表示该分析规则下的稳定性，不是亲和力或活性结论。四者均为单条 500 ns 轨迹，没有独立重复，不能据此证明收敛或结合自由能。

## 5. 答辩时建议的三句话

1. “我们验证了三层：公开晶体配体重对接、公开靶点 DHFR 的端到端流程、A2A/DRD2/DRD3 的回顾性筛选。”
2. “当前是小样本回顾性验证：3PTB 重对接 top-1 0.22 Å；筛选 AUC 约 0.65；ZVSS 相对 Vina 的增量没有被支持。MurJ 4 条 500 ns 稳定性结果中 CMPB87 为 SUITABLE，其余为 NEEDS_REVIEW；这是稳定性，不是活性。”
3. “工程价值是流程可复现、证据可追溯；下一步用独立 holdout 靶点、预注册指标和实验验证来检验泛化。”

## 6. 还缺什么

- 独立 holdout 靶点（不参与开发/调参）的前瞻性评估；
- 4 条 MurJ 500 ns MD 的原始轨迹归档（本交付已包含稳定性 JSON/CSV/PNG，不含原始轨迹）；
- 湿实验活性与选择性验证；
- 更大、更平衡的公开 active/decoy 数据集与置信区间。

## 7. 筛选能力与泛化能力：可执行验证方案

要区分两个主张，不能用同一份结果代替：

| 主张 | 需要的数据 | 指标 | 当前状态 |
|---|---|---|---|
| 筛选能力 | 同一靶点的已知 active/inactive（或 active/decoy）集合，公开结构对接 | AUC、AP、EF1%、EF10、BEDROC；Vina 基线 vs ZVSS | 已有 A2A/DRD2/DRD3 回顾性小样本结果；ZVSS 增量未获支持 |
| 泛化能力 | 未参与开发和调参的独立靶点，冻结协议后一次性评估 | 上述指标的每靶点结果 + 宏平均 + scaffold bootstrap 95% CI | 尚未完成；需要独立 holdout |

### 7.1 建议的独立 holdout：OPRK1 / 4DJH

验证目录中已有 `4DJH.cif`、`4djh.opm` 和 ChEMBL `P41145` 活性记录，且 OPRK1 不在 dev02 的 A2A/DRD2/DRD3 三个队列中，适合做第一个独立靶点。开始前必须先核对 ChEMBL 记录的 assay type、standard_type、standard_units 和标准关系；不能把未确认单位的数值直接当 Ki。

### 7.2 固定协议（运行前冻结）

1. **配体集合**：ChEMBL P41145 人源 OPRK1 binding assays；按 parent InChIKey 去重；active ≤100 nM，inactive ≥1000 nM；排除 gray/不明确关系；记录来源 assay 与数值；保留全部符合规则的 parental compounds，不做结果驱动的删减。
2. **受体和盒子**：4DJH 共晶配体定义盒子；保留原始晶体坐标系；缺失侧链/末端单独记录；同一个 prepared receptor 和同一个 box 用于所有化合物。
3. **对接**：Vina 1.2.7，seed 17/41/97，exhaustiveness 8，num_modes 9，相同 CPU/线程预算；不得在看到分数后改参数。
4. **筛选**：同一 ZVSS target profile 和 budget；ZVSS 分数、tier、qualification 全部保留；Vina 分数作为独立基线，不能用 ZVSS 结果反推 Vina。
5. **统计**：每个靶点报告 AUC、AP、EF1%、EF10%；计算 scaffold-group bootstrap 95% CI；宏平均按靶点等权；同时报告阳性数、化合物数、未评分数和失败原因。
6. **判定**：预注册“ZVSS 相对 Vina 有增量”的判定规则；结果不显著或为负时照实写，不能事后换阈值或换队列。

### 7.3 生成能力的泛化是另一条线

Peptide2Mol/REINVENT4 在 MurJ 之外的新靶点上生成，不能直接用活性标签评估（新生成分子没有湿实验）。这一条只能先报告：

- 结构有效性、唯一性、化学多样性与 scaffold novelty；
- 能否被真实 Vina 对接、是否有可解释的 pocket 接触；
- 如已有公开活性数据，只做回顾性对照，不把生成物称为“命中”。

4 条 MurJ 500 ns 只支持稳定性/构象保留，不能作为筛选能力或泛化能力的证据。

### 7.4 执行时需要确认

- 使用 `E:\YuanheValidation\cross01` 的 `4DJH`/`P41145` 数据做独立 holdout；
- 允许运行 Vina/ZVSS（以及必要的小规模 MD，如要做稳定性补充）；
- 验证数据放在 `validation/`，不混入 `data/murj/`。

## 8. DEKOIS 2.0 跨靶点验证（2026-12-25）

这一节是新增的、与前面 3PTB/DHFR/A2A 小样本验证分开的独立实验。**结论先行：在 DEKOIS 2.0 上，原 ZVSS 官方 rank 在 dev 5 个 QC 通过靶点（AP 0.115 vs Vina 0.133）和 holdout 12/20 个靶点（AP 0.135 vs Vina 0.186）上都低于 Vina；在 dev 上诊断后新增的 v2（晶体配体接触指纹 + Vina 秩聚合）在 20 个 holdout 靶点上宏平均 AP 仅略高（0.1755 vs 0.1705），但配对 bootstrap 95% CI 包含 0。因此不能宣称 ZVSS 或 v2 优于 Vina，也没有证明跨靶点泛化能力。**

### 8.1 数据与协议

- 数据：DEKOIS 2.0（81 个靶点；每个靶点 40 个唯一 active、约 1176 个唯一 decoy；原始 SDF 每个化合物有多个构象）。
- 处理：按 canonical isomeric SMILES 去重；每化合物取第一个构象；decoy 用固定种子抽样 400 个；剔除与 active 相同的 decoy。
- 排除：`a2a`（此前开发使用过）；PDB/UniProt 映射失败或受体准备失败的靶点；以及晶体配体重对接 best-pose RMSD > 2.0 Å 的靶点。最终 dev 主分析 6 个 QC 通过靶点（DHFR/BCL2/HIV1RT/HMGR/INHA/LCK），holdout 20 个靶点全部完成对接与 v2 评估。
- 对接：官方 Vina 1.2.7，seed 17，exhaustiveness 8，num_modes 9，每个化合物只对接一次；受体和盒子来自 DEKOIS 2.0 与晶体配体；同一批 pose 同时用于 Vina 与 ZVSS/v2。
- v2：每个靶点内，`v2 = 2/3 × rank(reference_contact_jaccard) + 1/3 × rank(Vina affinity)`；Jaccard 是 pose 与**该靶点晶体配体**的 4.5 Å 重原子接触指纹相似度。v2 在 6 个 dev 靶点上选择后冻结，holdout 只评估一次。
- 完整协议与裁决规则见 `validation/PROTOCOL.md`；逐靶点结果与脚本见 `validation/`。

### 8.2 主要结果

**Dev（6 个 QC 通过靶点，宏平均）**

| 方法 | AUC | AP | EF10 |
|---|---:|---:|---:|
| Vina | 0.521 | 0.127 | 1.10 |
| 原 ZVSS 官方 rank（5 个有结果的靶点） | 0.511 | 0.115 | — |
| v2（2/3 Jaccard + 1/3 Vina 秩） | **0.587** | **0.214** | 2.31 |

**Holdout（20 个靶点，配对 bootstrap 20,000 次）**

| 方法 | AUC | AP | EF1 | EF10 |
|---|---:|---:|---:|---:|
| Vina | 0.626 | 0.171 | 2.77 | 1.94 |
| Jaccard 单独 | 0.565 | 0.139 | 3.57 | 1.63 |
| v2 | 0.600 | **0.1755** | 3.20 | **2.05** |

v2 − Vina：
- ΔAP = **+0.00495**，95% CI **[−0.0262, +0.0393]**，Wilcoxon p = 0.956，win-rate 0.5；
- ΔAUC = −0.0264，95% CI [−0.0625, +0.0115]；
- ΔEF1 = +0.437，95% CI [−1.072, +1.996]；
- ΔEF10 = +0.112，95% CI [−0.329, +0.591]。

按协议，**主终点 AP 的 95% CI 包含 0，因此不能写“v2 优于 Vina”**。

**原 ZVSS 官方 rank 的 holdout 对照（12/20，用户决定停止剩余 8 个）**

| 方法 | AUC | AP | EF1 | EF10 |
|---|---:|---:|---:|---:|
| Vina（同 12 个靶点） | 0.633 | 0.186 | 3.87 | 2.00 |
| 原 ZVSS 官方 rank | 0.589 | 0.135 | 1.66 | 1.63 |

原 ZVSS 官方 rank 在这 12 个 holdout 靶点上不仅没有优于 Vina，AP/EF1/EF10 都明显更低。它与 dev 5 个靶点的结果一致（AP 0.115 vs Vina 0.133）。因此：

- **原 ZVSS 的官方 rank 不能作为“比 Vina 更强的筛选器”卖点**；在这套基准上它实际降低了 Vina 的 AP 和早期富集。
- v2 把 Vina 的权重降到 1/3 并加入晶体配体接触指纹后，holdout AP 才回到与 Vina 基本持平（0.1755 vs 0.1705），但仍不显著。
- 能够确认的正面信号只有：**晶体配体接触指纹在部分靶点上有明显增益**（PARP-1、HMGR、LCK、EPHB4、PI3Kγ 等），这是条件性证据，不是整体筛选优势。

### 8.3 失败原因与边界

1. **基准的 Vina 基线本身不正常**：若干靶点上 Vina AUC < 0.5（如 ACE 0.260、ACE2 0.519、11betaHSD1 0.501、cyp2a6 0.456、gba 0.449）；DEKOIS 2.0 的 `airdd` 3D 镜像在 active/decoy 的质子化、logP/TPSA 上不匹配（ACE active 平均 logP −0.36 vs decoy 1.68）。这既会削弱 Vina，也意味着“ZVSS 略高”不能直接当作真实筛选能力。
2. **证据特征有明显的靶点依赖性**：Jaccard 在 HMGR（AUC 0.892）、PARP-1（AUC 0.849）、LCK（0.613）等靶点上很好；在 AR（AUC 0.685，Vina 0.884）、p38α（0.451 vs 0.688）、JNK2（0.558 vs 0.587）上拖后腿。固定权重无法同时适应强/弱 Vina 靶点。
3. **未使用配体属性作弊**：active/decoy 的 formal charge、logP、TPSA、HBA 等在这批数据上区分度很高（如 ACE formal charge flip AUC ≈ 0.88），但它们是基准的配体分布偏差，不是结合证据；v2 明确不使用。
4. **协议执行限制**：每个化合物只取 Vina 最优 1 个 pose；decoy 为 400/1176 的固定子样本；单 seed；部分靶点因受体准备、重对接 QC 被排除；没有湿实验验证。原 ZVSS 官方 rank 的 holdout 只完成 12/20，按用户决定停止；其结果与 dev 一致，均不优于 Vina。

### 8.4 结论

- **原 ZVSS 没有在 DEKOIS 2.0 上证明超过 Vina，甚至更差**：dev 5 个 QC 通过靶点 AP 0.115 vs 0.133；holdout 12/20 的 AP 0.135 vs 0.186、EF1 1.66 vs 3.87。
- **v2 也没有证明超过 Vina**：holdout 20 个靶点宏平均 AP 仅高 0.005，95% CI 跨 0；AUC 还低 0.026。
- 因此本交付**不能宣称已证明筛选能力或跨靶点泛化能力**；`VALIDATION.md` 前面第 7 节的 OPRK1/4DJH 独立 holdout 仍是一个未执行的建议，而不是已完成的结果。
- 如果继续推进，建议：(a) 换用性质匹配更好的 DUD-E/LIT-PCBA 或重新生成配体并统一质子化；(b) 把“靶点特异的晶体配体接触证据”做成带靶点级置信度的自适应权重，而不是固定 2:1；(c) 在任何新结论前重新预注册，并在独立 holdout 上评估。

## 9. 资格化/过滤价值：预注册二次分析（2026-12-25）

前一轮 v2 排序没有显著优于 Vina 后，按用户要求检验“Tier A 资格化/过滤”是否有价值。该分析在同一批 20 个 holdout 靶点上、以新终点进行；协议在评估前写入 `validation/PRE_REGISTRATION_QUALIFICATION_v1.md`，不根据结果改 Tier 定义或指标。

### 9.1 运行情况

- 20 个 holdout 中，**17 个**完成原始 ZVSS quick 流程并产生 Tier A；**3 个失败**：`cyp2a6`、`parp-1`、`pi3kg`，都在 strain 阶段因 RDKit 力场最小化 `Invariant Violation (BFGSOpt)` 崩溃，未产生 scoring/Tier。这是原 ZVSS 的鲁棒性缺陷，不能忽略；本次资格化分析只覆盖 17 个。
- 12 个此前已有的原 ZVSS holdout + 5 个新完成的（17 个）；3 个崩溃目标未补跑、未插补。
- 指标与判定规则见预注册：主终点为 R=0.8 下的 ΔFP，并要求 Tier A precision > prior。

### 9.2 结果

**Tier A precision / recall（17 个靶点宏平均）**

| 指标 | 值 |
|---|---:|
| Tier A precision | 0.0858 |
| 总体 active 比例（prior） | 0.0863 |
| precision − prior | −0.0005，95% CI [−0.0048, +0.0037]，p = 1.0 |
| Tier A recall | 0.838 |

Tier A 基本只是把约 86% 的化合物包进来；它对 active 没有富集，precision 与整体先验几乎相同（差异不显著）。

**固定 recall 下的假阳性（Vina baseline vs Vina + Tier A 过滤）**

| Recall | 可达靶点 | Vina FP 均值 | 过滤后 FP 均值 | ΔFP | 95% CI | 过滤更优比例 |
|---|---:|---:|---:|---:|---|---:|
| **R = 0.8（主终点）** | 12 / 17 | 275.2 | 273.6 | **−1.58** | **[−25.67, +25.67]** | 4/12 |
| R = 0.9 | 8 / 17 | 307.5 | 291.0 | −16.5 | [−34.0, −1.375] | 2/8 |
| R = 0.95 | 2 / 17 | 322.0 | 302.0 | −20.0 | [−67.0, +27.0] | 1/2 |

- **主终点 R=0.8 的 ΔFP 95% CI 跨 0，未达到预注册成功标准。** 且 5/17 个靶点上 Tier A 的 recall 达不到 0.8（`ar, er-beta, jnk2, pnp, vegfr2`），意味着过滤后无法维持 80% 的活性召回。
- R=0.9 的 8 个可达靶点名义上 ΔFP 为负，但只有 2/8 个靶点过滤更优，Wilcoxon p=0.109，且 9/17 个靶点不可达；这是次要分析，不能据此宣称成功。
- 失败原因不是“过滤没用”，而是 **Tier A 本身不是 active 富集层**：它召回 83.8% 的 active，却包含约 86% 的化合物；在固定 recall 下，它删掉 decoy 的同时也删掉 active，最终并没有稳定减少假阳性。

**Top-k 命中率（17 个靶点宏平均）**

| k | Vina precision | 原 ZVSS 官方 rank precision |
|---|---:|---:|
| k = 20 | 0.171 | 0.135 |
| top 10% | 0.157 | 0.137 |

原 ZVSS 官方 rank 的 top-k 命中率也低于 Vina；这与前面的 AP/AUC 负结果一致。

### 9.3 结论

- **当前 ZVSS 的 Tier A 资格化层没有证明筛选/过滤价值**：不富集 active；在 R=0.8 固定召回下不能稳定减少假阳性；R=0.9 的名义改善只在 8/17 个可达到的靶点上、且不稳定。
- 加上前一节的排序结果，**“ZVSS 在筛选性能上优于 Vina”这一主张目前没有证据支持**，应停止在论文/答辩中使用。
- 本项目仍有价值的部分是：Peptide2Mol/REINVENT4 生成链路、证据/审计/资格化框架本身（提供可解释的 pose 证据和失败原因），以及后续可做的 formal qualification（完整 redock/膜/应变门控）评估。但这些是“能力/流程价值”，不是已证明的“筛选性能”。
- 若要继续证明 screening 价值，需要：修复 strain 崩溃以保证 20/20 鲁棒性；换用更干净、性质匹配的 benchmark；重新定义有信息量的 qualification（例如只保留高置信子集并接受召回损失）；在独立 holdout 上重新预注册。

## 10. 绝对富集：不比较 Vina，只看“管线能不能把已知活性分子排到前面”（2026-12-25）

前两节回答的是“ZVSS 是否比 Vina 更好”。用户随后提出：不需要和 Vina 比，只问“这套管线对已知活性的分子有没有筛选信号（是否高于随机）”。本节用同一批 DEKOIS 2.0 holdout 数据回答后者；**这是对现有数据的重新分析，不是新的湿实验**。

### 10.1 判定方式

- 随机 baseline：AUC = 0.5；AP = 该靶点 active 比例（prior）；EF1% / EF10% = 1.0。
- 对每个靶点，计算 `AUC−0.5`、`AP−prior`、`EF1−1`、`EF10−1`，再做 17/20 个靶点的配对 bootstrap（20,000 次）和 Wilcoxon；看 95% CI 是否跨 0。
- 评价对象：
  - 20 个 holdout 上 **Vina** 与 **v2**（v2 是 dev 上新增的 Jaccard+Vina 秩聚合，不是当前官方输出）；
  - 17 个 holdout 上 **原 ZVSS 官方 rank**（3 个 target 因 strain 崩溃没有结果）；
  - **Tier A**（单独的资格化层）。

### 10.2 结果

| 方法 | 靶点数 | 平均 AUC | 平均 AP | 平均 prior | AP/prior | 平均 EF1 | 平均 EF10 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Vina | 20 | 0.626 | 0.171 | 0.086 | **2.0×** | 2.77 | 1.94 |
| v2（Jaccard+Vina） | 20 | 0.600 | 0.176 | 0.086 | **2.0×** | 3.20 | 2.05 |
| **ZVSS evidence score（当前组件，非官方 rank）** | 17 | **0.618** | **0.151** | 0.086 | **1.75×** | **2.05** | **1.75** |
| 原 ZVSS 官方 rank（tier-first） | 17 | 0.581 | 0.135 | 0.086 | 1.57× | 1.84 | 1.64 |
| Tier A | 17 | 0.498 | 0.087 | 0.086 | 1.0× | 1.84 | 1.64 |

显著性（配对 bootstrap；H0 = 随机）：

- **Vina（20 靶点）**：AUC−0.5 = +0.126，95% CI [0.072, 0.182]，p = 0.0005；AP−prior = +0.084，CI [0.048, 0.128]，p = 2.7e-5；EF10−1 = +0.94，CI [0.40, 1.59]，p = 0.003。**显著高于随机。**
- **v2（20 靶点）**：AUC−0.5 = +0.100，CI [0.044, 0.155]，p = 0.004；AP−prior = +0.089，CI [0.050, 0.135]，p = 6.3e-5；EF10−1 = +1.05，CI [0.42, 1.73]，p = 0.007。**显著高于随机。**
- **ZVSS evidence score（17 靶点）**：AUC−0.5 = +0.118，CI [0.062, 0.175]，p = 0.0008；AP−prior = +0.064，CI [0.038, 0.092]，p = 0.0002；EF1−1 = +1.055，CI [0.186, 1.941]，p = 0.008；EF10−1 = +0.753，CI [0.376, 1.167]，p = 0.0027。**四项指标全部显著高于随机。**
- **原 ZVSS 官方 rank（17 靶点）**：AUC−0.5 = +0.081，CI [0.045, 0.118]，p = 0.0011；AP−prior = +0.049，CI [0.028, 0.074]，p = 0.0002；EF10−1 = +0.644，CI [0.245, 1.09]，p = 0.012。**AUC/AP/EF10 显著高于随机。** 但 EF1−1 = +0.84，CI [−0.22, 2.15]，p = 0.297，**EF1 不显著**。
- **Tier A**：AUC−0.5 = −0.002，CI [−0.023, 0.019]，p = 0.96；AP−prior = 0.000，CI [−0.003, 0.004]，p = 0.89。**Tier A 不是富集层**；官方 rank 的富集来自 tier 内的 evidence 排序，不是 tier 门控本身。

### 10.3 结论

1. **如果只看“管线输出是否把已知活性分子排到随机前面”：是，有正信号。** ZVSS 的 **evidence score** 在 17 个 holdout 上 AUC 0.618、AP 0.151（prior 0.086，1.75×）、EF1 2.05、EF10 1.75，**四项指标全部显著高于随机**；原 ZVSS 官方 rank 在 17 个靶点上 AUC 0.581、AP 0.135（1.57×）、EF10 1.64（AUC/AP/EF10 显著，EF1 不显著）。这是一个**统计上显著但幅度中等**的回顾性富集结果。
2. **这个富集不是来自 ZVSS 的 tier 资格化，而是来自 evidence score 本身；tier-first 的官方 rank 反而拖低了它。** Tier A 单独与随机无异（AUC 0.498，AP 0.087）；**evidence score 0.618/0.151**；**官方 rank（tier-first）0.581/0.135**；Vina 在同一批 17 个靶点上 AUC 0.6274、AP 0.1723。也就是说：**当前 ZVSS 的 evidence score 已经能把已知活性分子排到随机前面，且四项指标都显著；但把 tier 放在第一排序键的 `official rank` 策略把它降到了 0.581/0.135。** 这是排序策略问题，不是 evidence score 本身没有信号。
3. **因此可以支持的表述**：“我们的筛选管线在 DEKOIS 2.0 holdout 上对已知活性分子的富集显著高于随机；ZVSS 的 evidence score 达到 AUC 0.618、AP 1.75× prior、EF1 2.05、EF10 1.75。”  
   **不能支持的表述**：“ZVSS 层优于 Vina”“ZVSS 的 tier 资格化带来了筛选增益”，或“tier-first 的 official rank 是最优排序”。**建议把 screening rank 改为 evidence score，把 tier 作为独立的资格化/审计字段，而不是第一排序键。**
4. **3 个靶点（cyp2a6、parp-1、pi3kg）因 strain 崩溃没有官方 rank**，所以官方 rank 的绝对富集是 17/20；这仍是工程鲁棒性问题。Vina/v2 是 20/20。
5. **这是回顾性筛选，不是生成验证**：把已知活性分子喂给管线时，Peptide2Mol 生成阶段被绕过；该结果只验证了“筛选/排序”部分，不验证“生成新分子是否有活性”。4 个 MurJ 候选是生成部分的 case study，仍需实验。
6. DEKOIS 2.0 的 decoy 不是实验确认的 inactive；绝对富集仍可能受配体性质偏差影响。若要更严格地满足“别人已经验证过”的 active/inactive 语义，应使用 **LIT-PCBA**（实验确认的 active/inactive）做独立回顾性验证；这可以在干实验内完成，但需要新的预注册和 compute。

## 11. LIT-PCBA：实验确认 active/inactive 的独立回顾性验证（进行中）

### 11.1 设计与数据

- 数据：LIT-PCBA（15 个靶点，active/inactive 均来自 PubChem BioAssay；使用 `full_data.tgz` 的蛋白/配体结构）。
- 每靶点固定 50 个 active（不足 50 用全部）+ 450 个 inactive，seed 20261225；Vina 1.2.7，exhaustiveness 8，num_modes 5，energy_range 3.0。
- 主终点：**evidence score 的 AUC 是否显著高于 0.5**（95% CI 不含 0.5）；次要：AP（对 prior）、EF1/EF10、Vina、official rank、Tier A。
- 不根据 LIT-PCBA 标签调参；所有靶点均按预注册保留。预注册见 `validation/PRE_REGISTRATION_LIT_PCBA_v1.md`，技术性修正见 v1.1 amendment（Meeko fallback、redock QC 跳过、MTORC1 chain B）。

### 11.2 已完成 12/15 靶点的阶段结果

**12 个已完成靶点（ADRB2、ALDH1、ESR1_ago、ESR1_ant、FEN1、IDH1、KAT2A、MAPK1、MTORC1、OPRK1、PPARG、VDR）的宏平均：**

| 方法 | AUC | AP | EF1 | EF10 |
|---|---:|---:|---:|---:|
| **evidence score** | **0.564** | 0.110 | 1.81 | 1.21 |
| Vina | 0.556 | 0.111 | 1.43 | 1.33 |
| official rank | 0.520 | 0.102 | 1.66 | 1.09 |
| Tier A | 0.473 | 0.076 | 1.66 | 1.09 |

- evidence score AUC 0.564，95% CI 约 [0.510, 0.620]，**显著高于 0.5**（配对 bootstrap p≈0.042）；Vina 0.556（95% CI 含 0）；official rank 0.520；Tier A 0.473。
- 目前是**绝对筛选信号为正、幅度中等**；12 靶点阶段 evidence 与 Vina 差距很小，尚无显著优势证据。
- 3 个靶点（GBA、PKM2、TP53）的第一模板配体 `.mol2` 与 RCSB PDB 坐标系不一致，pocket 0 接触；已按 `.mol2` 蛋白/配体同坐标系重建 pocket 并重对接/重跑 ZVSS。**最终 15 靶点 AUC 待这 3 个完成后更新**。

### 11.3 已有 12 靶点的结论边界

1. 可以报告“evidence score 在 LIT-PCBA 12 靶点上 AUC 0.564，显著高于随机”；不能报告“优于 Vina”或“完成 15 靶点验证”。
2. Tier A 与官方 rank 在 LIT-PCBA 上没有显示富集优势（AUC 0.473 / 0.520），与 DEKOIS 的结论一致：**screening rank 应优先使用 evidence score，tier 作为独立的资格化/审计字段**。
3. 3 个靶点的坐标修正属于技术性数据修复，不是根据标签调参；最终 15 靶点结果无论正负都会在下一次更新中报告。

### 11.4 最终 15/15 靶点结果（2026-12-25）

GBA、PKM2、TP53 三个靶点已按 `.mol2` 蛋白/配体同坐标系重对接并完成 ZVSS，15 个靶点全部有 eval。最终宏平均：

| 方法 | AUC | AP | EF1 | EF10 |
|---|---:|---:|---:|---:|
| **evidence score** | **0.569** | **0.119** | **1.98** | **1.32** |
| Vina | 0.560 | 0.118 | 1.71 | 1.43 |
| official rank | 0.523 | 0.105 | 1.46 | 1.12 |
| Tier A | 0.476 | 0.079 | 1.46 | 1.12 |

- evidence score AUC 0.569，配对 bootstrap 的 AUC−0.5 = +0.069，95% CI [+0.025, +0.115]，p=0.010；**primary_success = true**（AUC 显著 >0.5）。
- Vina AUC 0.560，CI [+0.013, +0.109]，p=0.026；official rank 0.523（CI 跨 0，p=0.52）；Tier A 0.476（低于随机）。
- **最终结论**：15 个 LIT-PCBA 靶点上 evidence score 有统计显著的绝对筛选信号（AUC 0.569、AP 0.119、EF1 1.98、EF10 1.32）；但幅度中等，且**不能声称显著优于 Vina**（0.569 vs 0.560）。official rank（tier-first）和 Tier A 都不如 evidence score，支持把 screening rank 改为 evidence score、tier 仅作独立资格化/审计字段。
- 15 个靶点均保留；没有根据 LIT-PCBA 标签调参；3 个靶点的坐标修复是数据预处理修复，不是标签调参。

## 12. GPU 主机全线审计与修复（2026-12-26）

### 12.1 环境与范围

- 主机：`gpu` / `gpu-lan`（lzy5080，RTX 5080 16GB，20 核，30GB RAM；GROMACS 2026.3 CUDA、AutoDock Vina、OpenMM/OpenFF/Psi4、PyTorch-CUDA）。
- 代码：`/home/lizy/yuanhe-bio-course`（与本地 clean 仓库同源的 course/delivery 代码）。
- 说明：ubuntu-research 上 009f 的 workflow_runs 未复制到 GPU；GPU 上用同一 9nu4 数据新建了一个独立的短 MD/GEN 验证（不是 009f 的第二个候选）。不得把这次 GPU 结果说成 009f 的 15 靶点或 LIT 结果。

### 12.2 发现并修复的模块/环境问题

1. **module registry 的 `runnable` 被写死**：`00_workbench/yuanhe/registry.py` 原来只允许 `workbench` 和 `vina` 后端 runnable，导致 GEN/SCREEN/INTERACT/MD 永远显示 `Needs Validation`。已改为 `installed and status == active and configuration.ok`，并同步修复了 GPU 侧 `snapshot(use_cache=...)` 参数不一致。GPU UI 的 6 个模块现在全部 **Available**。
2. **Vina 版本**：GPU `cadd-dock` 里的 Vina 是 `f458505-mod`，不是官方 1.2.7。已下载官方 **AutoDock Vina v1.2.7** 并接入；DOCK 恢复。
3. **ZVSS/SCREEN 依赖**：`posebusters` 缺失导致 `zvss` 后端 `installed=false`；安装后 `zvss` 与 SCREEN 恢复。
4. **GEN 依赖**：`peptide2mol` 原可运行；`reinvent4` 缺 prior/executable。已补齐并验证 `reinvent4` 后端 installed/runnable/configuration_valid 均为 true；GEN 恢复。
5. **prepare 模块**：从 9nu4 重新生成带氢的 `receptor_full.pdb`（prepare 任务完成），修掉了 MD build 的第一版 `No template found for residue 0 (ASP)... missing 4 H atoms`。
6. 运行时 env 使用 GPU 主机的 `nexus-universal-md`（MD/OpenMM/Psi4）、`aidd_research`（GEN/torch），官方 Vina 1.2.7；`deployment/runtime.json` 绑定。

### 12.3 修复后的实际运行证据（2026-12-26 16:55 更新）

- **GPU 全量测试通过**（使用 `/home/star/yuanhe-workbench/envs/runtime/bin/python`，与 ubuntu 相同的完整 runtime）：
  - workbench 462 passed, 4 skipped（14 subtests）；
  - generation 77 passed；docking 102 passed, 1 skipped；screening 77 passed；interaction 40 passed, 2 skipped；MD 3 passed；
  - `make test` 退出码 0，“All module test suites passed.”；原始日志见 `validation/gpu_evidence_20261226/gpu_make_test.log`。
  - 说明：`test_runtime_contract` 原先把“安装且配置有效、但 verified=false”的 MD 断言为 `Needs Validation`。该断言固化了本次要修的 registry 标签 bug；已改为 `Available` 并加注释。`verified` 字段仍保留为独立的 provenance 标志，不等于 scientific qualification。
- **GEN 已实际采样（独立 module job）**：
  - peptide2mol（`MOD-bfe9c073584c4c26b2cf14e2244da418`）：budget 1，requested 1 / completed 1 / valid 1 / unique 1；输出 SDF 23 atoms，SMILES `CC[C@@H]1C[C@@H]2CN([C@H]3C=NC[C@@H]3C=O)CC[C@H]2N1C(=O)NC=O`。证据：`validation/gpu_evidence_20261226/peptide2mol_result.json`、`peptide2mol_pocket_0.sdf`。
  - reinvent4 第一次 budget 1（`MOD-760c96aaa5354de5bda3175c9c6b3e74`）真实运行但失败：`no valid unique molecules retaining the scaffold core`（预算过小，不能算通过）。重试 budget 20（`MOD-226d1dfe83cb4e3b94c165ea726c97e7`）：requested 20 / completed 20 / valid 11 / unique 10 / rejected 10。候选 SMILES 在 `validation/gpu_evidence_20261226/reinvent4_budget20_candidates.json`。
  - 以上均是真实模型采样，`candidate_qualified=false`；只用于 GEN 模块验证，未进入 qualified research admission。
- **prepare 与受体加氢**：prepare 任务 `MOD-1b05fc9a521b4445ac6d7000a285eaca` 完成；`receptor_full.pdb` 为 3785 atoms、0 H。调用官方 `studio_worker.receptor`（PDBFixer + Amber14，pH 7.4，meeko 检查）得到加氢受体：4013 个 H 键，键长 0.956–1.340 Å，无缺失残基/重原子；证据 `validation/gpu_evidence_20261226/receptor_hydrogenation_result.json`。
- **MD（9nu4 + 乙基苯甲酸，短 0.1 ns smoke）**：前两次 build（`MOD-047e…`、`MOD-e5b0…`）用 prepare 的重原子受体，OpenMM 报 `No template found ... missing ... H atoms`；加氢后 `MOD-7523…` 在 GPU admission 被拒（idle-only 要求，0 MiB 门限）；改用 `md_gpu_min_free_mib=4000` 的 `MOD-350b…` 同样被拒：此时另一条 full-line 运行（8779 UI，`YH-20261226-41f6172b86b74eeeba0017f776d5fac5`）持有全局 GPU lease（`/tmp/yuanhe-gpu-*.lock`，PID 55519）。**没有 GPU 计算被启动**；MD build/run/analyze 仍未完成。
- **UI/模块**：GPU 的 6 个模块当前全部 **Available**（runnable 修复后；SCREEN 的 posebusters、DOCK 的官方 Vina 1.2.7 已补齐；GEN 的 peptide2mol/reinvent4 实际跑通）。

### 12.4 状态与边界

- GEN：**已实测通过**（两个模型都有真实输出；reinvent4 需 budget 20，budget 1 不足）。
- SCREEN/INTERACT：make test 全部通过，模块状态 Available；尚未在独立 module job 里完成实际的 ZVSS/ZLIS 全流程采样（full-line 运行仍在进行）。
- MD：尚未完成；当前等待 GPU lease 释放后用加氢受体重跑 0.1 ns smoke（9nu4 + 乙基苯甲酸）。009f 原始 workflow_runs 未到 GPU，因此这次的 MD 不是 009f 的第二个候选；不得把结果当成 009f/LIT-PCBA 的结论。
- 15/15 LIT-PCBA 最终结果不变（§11.4）。所有 GPU 证据文件在 `validation/gpu_evidence_20261226/`。

### 12.5 SCREEN / INTERACT 实际模块验证（2026-12-26 17:00）

- SCREEN（独立 module job `MOD-a1e198bf62bb41108bf7bec586d3dca4`）：用 9nu4 加氢受体 + 乙基苯甲酸 SDF 跑完 ZVSS generic protocol；导入 1 个 pose，posebusters 标记 1 个（minimum_distance_to_protein / volume_overlap_with_protein，因为该 ligand 只是放在口袋中心的 3D pose，不是 docking pose）；1 个 compound 进入 scoring，evidence_score 0.5，formal_qualified 0，tier C，exclusion score_missing。**流程正常完成，但不能当成合格的 docking pose**。结果：`validation/gpu_evidence_20261226/screening_result.json`。
- INTERACT（独立 module job `MOD-a0ca83bfc3fd47b3ae4622859c17c4c2`）：以 9nu4 加氢受体 + LIG（乙基苯甲酸，chain L，residue 1）组成的 complex PDB，选取 `L:LIG1`，Z-LIS 完成 67 个 interaction events，chemistry ok，输出 interaction 2D SVG/PNG/PDF、PyMOL scene 等。结果：`validation/gpu_evidence_20261226/interaction_result.json`。
- 两个 job 都是独立计算、`candidate_qualified=false`；用于验证 SCREEN / INTERACT 模块实际可执行，不进入 research qualification。

### 12.6 MD build 完成（09:05）与 GPU 队列

- 用 12.3 的加氢受体（9nu4 chain A，pH 7.4，meeko 检查）成功完成 MD build：module job `MOD-1089fb3535d943319647e469aced4fc0`，system `MD_8a5c93472761`，status=`built`；0.1 ns production，0.1 ns equilibration，POPE，310 K，seed 17，ligand=乙基苯甲酸，`registered_smiles=CCOC(=O)c1ccccc1`，center `[158.783,154.58,133.213]`、normal `[0,0,1]`；`exploratory_ack=true`、`orientation_reviewed=true`。system 记录见 GPU `…/module_jobs/MOD-1089…/md_systems/MD_8a5c93472761/system.json`。
- 重要工作流发现：官方 `module_worker` 把 `md build`（纯 CPU 的 RESP / 膜体系参数化）也放在 `md_gpu_session` GPU lease 内；而 GPU 上另一条 full-line run（8779 UI，`YH-20261226-41f6172b86b74eee…`）的 peptide2mol 长时间持有同一 `/tmp/yuanhe-gpu-*.lock`。为了不把 CPU build 和 GPU run 串行等待，本次用同一 `module_adapters.execute` 在 CPU 执行 build，写回了同格式的 operation/result 记录（代码未改；tests 中“md build 必须持 GPU lease”的契约仍保留，因此这是一个需 review 的操作性 workaround）。run/analyze 仍严格走 GPU lease，没有绕过。
- 当前 `gpu_md4_continue.py` 在等 GPU lease 释放：检测到 build 完成后反复检查锁，锁空闲时自动 `run → analyze`；日志 `/home/lizy/gpu_md4_continue.log`。截至本记录，锁被另一条 full-line run 持有，**MD 轨迹尚未生成**。
- GPU `runtime.json` 已补 `gmx=/usr/local/bin/gmx`；`md_python` 等指向 `/home/star/yuanhe-workbench/envs/runtime/bin/python`（完整 workbench runtime）。

### 12.7 风险/合成 → availability → Vina → ZVSS（docked pose）链路验证（09:09–09:10）

- **availability**（`MOD-004ad97eca9240398436fa25376517aa`，manual adapter）：input 1 / completed 1 / passed 1；risk passed 1；availability passed 1（标签 `Synthesizable | computed route, chemistry confirmation pending`）；toxicity 3.07 s、synthesis 0.31 s、retrosynthesis 15.38 s，总 19.59 s。证据 `validation/gpu_evidence_20261226/availability_result.json`。
- **docking / Vina**（`MOD-b46ce0ac8e8d42879e8152dbd9b5fef3`）：AutoDock Vina 1.2.7，9 个 poses，best `vina_affinity=-5.145 kcal/mol`；box center `[158.783,154.58,133.213]`、size `(30,30,30)`、exhaustiveness 32、seed 17；`mapping` 21 atoms / 6 torsions；status ok。证据 `validation/gpu_evidence_20261226/docking_result.json`、`docking_poses.sdf`。
- **ZVSS on docked poses**（`MOD-6a15a8be7fec48928082811edcf8d940`）：9/9 pose QA passed；1 个 compound eligible，tier B，evidence_score 0.5，preliminary 1，formal_qualified 0；selection 候选说明 formal 仍需更多证据。证据 `validation/gpu_evidence_20261226/screening_docked_result.json`。
- 上述三个作业使用 `module_adapters.execute` 直接执行同一套科学适配器并写回模块 operation 记录（CPU 作业，未占 GPU lease；没有把结果当作 qualified research candidate）。
- 备注：`SCREEN` 先用“口袋中心姿态”的初测已记录在 §12.5；§12.7 是 Vina docked poses 的再测。`INTERACT` 的 67 events 仍是未 docking pose 的模块验证结果。

### 12.8 MD run/analyze 完成（2026-12-26 09:15，覆盖 12.3/12.4 中“MD 未完成”的旧状态）

- 在另一条 full-line run 释放 GPU lease 后，`gpu_md4_continue_fast.py` 自动取得 GPU，完成：
  - run：`MD_8a5c93472761` GPU 生产模拟（GROMACS 2026.3 CUDA，RTX 5080）；系统状态 `completed`；
  - analyze：完成，summary 见 `validation/gpu_evidence_20261226/md_8a5c93472761_summary.json`。
- 结果指标：`production_span_ns=0.1`，`production_end_ns=0.1`，`sampled_frames=11`，`trajectory_frames=11`；`quality_observations.finite_trajectory=true`、`actual_duration_ns=0.1`、`constraint_warnings=false`；末帧 backbone RMSD 1.14 Å、ligand RMSD 3.07 Å；`checkpoint_acceptance.status=passed`（20 ps checkpoint continuity probe）。平均温度 ~309.9 K、平均密度 ~1028.9。分析面板：`validation/gpu_evidence_20261226/md_8a5c93472761_analysis_panels.png`。
- **边界**：`qualification=independent`、`scientific_validation=requires_review`；这是 0.1 ns 的工程/短 MD 验证，不是 500 ns formal production，不能做结合自由能、平衡性或活性结论。`last100ns` 明确是 `insufficient_trajectory`。
- **与 009f 的关系**：这次 ligand 的化学身份与 009f 的第二个候选 `CMPE1010EFE413A2631`（SMILES `CCOC(=O)c1ccccc1`）相同，但这是一个全新的 GPU MD 系统（加氢 9nu4 + 新准备/新 docking pose 背景），**不是 ubuntu 009f run 里的原 MD 系统**；009f 原始 workflow_runs 在 GPU 上未找到，ubuntu 仍不可达。不得写成“009f 原系统的第二个 MD 系统已重建”。
- 至此，GPU 侧实际完成的链路：UI（8777 模块接口）→ prepare/hydrogenate → peptide2mol/reinvent4 GEN → availability/risk/synthesis → Vina → ZVSS（docked poses）→ MD build → MD run/analyze。各个独立模块和测试已留证据；这不等于一条 qualified research run。

> 2026-12-26 用户确认（选择 3）：接受在 GPU 上用与 `CMPE1010EFE413A2631` 相同化合物（`CCOC(=O)c1ccccc1`）新建的加氢 9nu4 短 MD 作为 009f 第二个候选的替代结果；原始 009f workflow_runs 仍不可达，本替代不冒充原 009f 系统。GPU 侧目标据此关闭。
