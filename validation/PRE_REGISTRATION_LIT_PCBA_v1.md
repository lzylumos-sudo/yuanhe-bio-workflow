# 预注册：LIT-PCBA 独立干净数据验证（v1，2026-12-25）

## 0. 目的

DEKOIS 2.0 的 decoy 不是实验确认的 inactive，且存在 active/decoy 配体质子化与性质不匹配。本预注册改用 **LIT-PCBA**：15 个靶点、实验/PubChem BioAssay 确认的 active 与 inactive，用于检验本管线（尤其是 ZVSS evidence score）的**绝对筛选能力**。这是一次**独立数据集**的回顾性验证，不使用 DEKOIS 的任何标签或结果进行调参。

## 1. 数据

- 来源：LIT-PCBA `full_data.tgz`，官方站点 `https://drugdesign.unistra.fr/LIT-PCBA/`；下载日期 2026-12-25。
- 15 个靶点：ADRB2, ALDH1, ESR1_ago, ESR1_ant, FEN1, GBA, IDH1, KAT2A, MAPK1, MTORC1, OPRK1, PKM2, PPARG, TP53, VDR。
- 每个靶点使用 `actives.smi` / `inactives.smi`；**全部 15 个靶点**，不做靶点挑选。
- 固定子样本（seed 20261225）：每个靶点取 **min(50, 全部 active)** 个 active；取 **450** 个 inactive。即 active 不足 50 时用全部，inactive 固定 450。该子样本只用标签分层/随机抽样，不按任何评分挑选。
- 靶点结构：每个靶点使用 `full_data` 中 `*_protein.mol2` / `*_ligand.mol2` 模板；按文件名**字典序取第一个模板**作为主模板。若 receptor 准备/晶体配体重对接 QC 失败，按字典序尝试下一个模板，并记录选择过程；全部失败则该靶点排除。
- 重对接 QC：晶体配体在对应 receptor/box 中 best-pose RMSD ≤ 2.0 Å 视为通过；否则换下一个模板。QC 只用晶体配体，不使用 active/inactive 标签。
- Box：晶体配体坐标 + 5 Å padding，最短边 14 Å，最长边 30 Å；同一 target 的所有化合物使用同一 receptor/box。

## 2. 对接与评分

- Vina 1.2.7，seed 17，exhaustiveness 8，num_modes 9，每个化合物取最优 1 个 pose；100 CPU workers。
- 输入：LIT-PCBA 的 SMILES 生成 3D（RDKit ETKDG，固定随机种子；若生成失败则记录并排除该化合物，报告失败率）。
- 评分：
  - **主分数**：ZVSS `evidence_score`（当前 ZVSS 的 evidence 组件；不是 tier-first 的 official rank）。
  - 次分数：Vina affinity、ZVSS official rank（tier-first）、Tier A、v2（Jaccard+Vina，实验性，仅作补充）。
- ZVSS 使用 quick budget；target profile 由 LIT-PCBA receptor + template ligand 生成（region = 模板配体 4.5 Å 内的口袋残基；native sequence = receptor 链序列，保证 identity mapping）。
- 3 个 DEKOIS 靶点在 strain 阶段因 RDKit `Invariant Violation` 崩溃。本次在 strain 阶段按配体捕获异常：该配体 strain 标记 missing，继续其他配体；报告缺失率。该修复不改变 evidence 公式，只避免整个靶点失败。
- 不使用配体性质特征（formal charge/logP/TPSA/HBA/rotatable bonds/heavy atoms/MW）作为评分特征；不使用 LIT-PCBA 的标签来调任何参数/阈值/靶点选择。

## 3. 终点与判定

- **主终点**：15 个靶点的 **evidence_score AUC 宏平均**；H0 = 0.5（随机）。
- 统计：靶点等权宏平均；配对 bootstrap 20,000 次；95% CI；Wilcoxon 符号秩；报告每个靶点 AUC。
- **成功标准**：evidence_score AUC 的 95% CI 完全大于 0.5，才可宣称“在 LIT-PCBA 独立数据上，ZVSS evidence score 对实验确认的 active/inactive 有显著绝对筛选信号”。
- **次终点**（只报告，不用于改判）：AP 与 prior 的差、EF1/EF10、Vina AUC/AP、official rank AUC/AP、Tier A 的 precision/recall、v2 AUC/AP。
- 若主终点 CI 跨 0：结论为“未证明”；不得改用 AP/EF10 或换靶点来宣布成功。
- 由于本次是回顾性验证，不涉及湿实验；LIT-PCBA 的 active/inactive 标签来自已发表的 PubChem BioAssay 数据。结论只能外推到“该数据集上的回顾性筛选”，不能外推到“新生成分子有活性”。

## 4. 边界

- 本验证只测**筛选**（把已知 active/inactive 排到前面），不测**生成**；Peptide2Mol 生成阶段被跳过。4 个 MurJ 候选的生成价值仍需活性验证/生成对照。
- LIT-PCBA 本身也有 assay/analog 偏差；本验证比 DEKOIS decoy 更接近“实验确认 inactive”，但不是万能 ground truth。
- 3 个 DEKOIS 崩溃靶点的 strain 缺失问题必须修复并报告；若 LIT-PCBA 也有类似缺失，按预注册捕获并报告，不插补。
- 结果无论正负都写入 `VALIDATION.md`；不根据 LIT-PCBA 调 evidence 公式或 tier 策略。

## 5. 执行中的技术修订（v1.1；不改变主终点/主分数）

- **受体准备回退**：LIT-PCBA 的晶体结构含缺失/非模板残基/额外键；Meeko 严格模式会整体失败。按“先严格、失败则 `--allow_bad_res --default_altloc A --forgive_extra_bonds`”重试；被删残基写入日志。该回退只影响受体准备，不改变 active/inactive 标签、不改变 Vina/evidence 公式；最终报告列出使用回退的靶点。
- **重对接 QC**：部分模板配体是非标准带电物种，RDKit/Meeko 无法 sanitize（例如 ALDH1 的 4WP7 配体 3SR 含季铵/碳正离子类型）。对这些靶点记录“redock QC skipped”，不因此排除靶点；target stage 的 SIFT 映射与受体审计仍必须通过。该限制写入最终报告。
- **MTORC1 链选择**：第一模板 `1FAP` 的 chain A 映射为 0；`1FAP` 的 mTOR FRB 在 chain B（UniProt P42345；SIFT 映射 95 个残基，口袋 12 个残基）。改用 chain B，记录为技术性链修正；不依据任何活性标签选择。
- **其余 14 个靶点**：第一模板、chain A；target stage mapping/audit 均通过；pocket 由模板配体 4.5 Å 内残基映射得到。
- 主终点、主分数、子样本和 15 靶点集合不变；这些修订不改变最终判定规则。
