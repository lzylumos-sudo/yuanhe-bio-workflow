# DEKOIS 2.0 dev 阶段结果与诊断（2026-12-25）

> 状态：dev 早期结果；**holdout 未运行**。本文件记录已看到的 dev 结果和由此产生的协议修订。

## 1. 已完成的靶点

### DHFR（PDB 1S3V）

- 晶体配体重对接：top-1 RMSD **0.299 Å**，best-pose RMSD **0.228 Å** → QC 通过。
- 40 active + 400 decoy（固定种子抽样）。
- Vina（最好 pose 的亲和力排序）：AUC **0.412**，AP **0.075**，EF10 **0.50**。
- ZVSS（官方 `rank`：tier 优先、tier 内 evidence_score）：AUC **0.476**，AP **0.090**，EF10 **1.50**。
- 分量诊断：
  - `affinity` 单独：AUC 0.412（与 Vina 相同）
  - `mechanism` 单独：AUC **0.533**，AP **0.106**
  - `tier` 单独：AUC 0.510
  - `evidence_score` 单独：AUC 0.441

### ACE（PDB 1UZE）

- 晶体配体重对接：top-1 RMSD **2.993 Å**，best-pose RMSD **2.264 Å** → **QC 失败，按协议排除**。
- 仍记录结果：Vina AUC **0.260**，AP **0.059**；ZVSS 官方 rank AUC **0.386**，AP **0.070**。
- 配体中和对照片段（40 active + 100 decoy）Vina AUC **0.246**，未见改善。

### ACE2（PDB 1R4L）

- 晶体配体重对接：top-1 2.674 Å，best-pose 2.461 Å → **QC 失败，按协议排除**。
- ZVSS 已跑完：Vina AUC **0.519** / AP 0.103；ZVSS 官方 rank AUC **0.486** / AP 0.086；tier 单独 AUC 0.546；mechanism AUC **0.230**（方向反转）。
- 说明：官方 rank 在 ACE2 上不如 Vina，mechanism 也不是稳定正信号；不能只报 DHFR。

### BCL2（PDB 2W3L）

- 重对接 best-pose 0.257 Å → QC 通过。
- Vina AUC **0.647** / AP **0.236** / EF10 1.5。
- ZVSS 官方 rank AUC **0.664** / AP **0.217** / EF10 2.75。
- tier 单独 AUC 0.476；mechanism AUC 0.660。
- 解读：BCL2 上 Vina 本身正常，ZVSS 官方 rank AUC 略高但 AP 略低，tier 反而不如 Vina；不能简单说 tier/ZTSS 全面优于 Vina。

### HIV1RT（PDB 1S6P）

- 重对接 best-pose 0.669 Å → QC 通过。
- Vina AUC **0.506** / AP **0.095**；ZVSS 官方 rank AUC 0.504 / AP 0.084；mechanism AUC 0.564 / AP 0.113；tier AUC 0.476。
- 解读：ZVSS 官方 rank 与 Vina 基本持平且 AP 略低；mechanism 单独更好，但合成后的 official rank 没有体现。

### AKT1、SIRT2

- 重对接 best-pose RMSD 2.417 / 2.202 Å → QC 失败，排除。

### 受体准备失败的 dev 靶点

`adam17`、`aurkb`、`catl`、`mk2`、`sars-hcov` 在 Meeko 受体 PDBQT 准备阶段报错（KeyError/excess inter-residue bond/配体解析），按协议失败排除。

## 2. 关键诊断

### 2.1 Vina 在这批 DEKOIS 3D 数据上明显偏低

- DHFR：Vina AUC 0.412；ACE：0.260；ACE2：待补；均低于 0.5。
- DHFR 重对接通过，说明不是盒子/受体坐标系问题；ACE 重对接失败，说明该靶点对接协议不可靠。
- 这至少部分来自 DEKOIS `dekois_airdd` 3D 镜像的配体预处理：active 与 decoy 的质子化/理化性质不匹配。直接拿它和 Vina 比较，容易出现“Vina 基线异常低”的问题。

### 2.2 ZVSS 的可用信号

- `mechanism`（region 接触数）在 DHFR/ACE 上都强于 `affinity`。
- `tier`（pose QA + region contact 门）在 DHFR/ACE 上都强于 `affinity`。
- 但官方 rank 的 tier 内排序使用 evidence_score，而 evidence_score 仍以 affinity 为最大权重，拉低了排序；这就是为什么 official rank 的 AUC 不如 tier 单独。

### 2.3 不能使用的“捷径”

- 配体属性（formal_charge、logP、TPSA、HBA、rotatable_bonds 等）在这批数据上区分 active/decoy 的能力很强，例如 ACE 的 formal_charge flip AUC 约 0.88、clogP flip AUC 约 0.80。
- 这是基准的配体分布偏差，不是结合证据；用它可以把 AUC 做高，但会被审稿人一眼识破，且不能泛化到真实筛选。v1.2 已明确禁止把它们作为 ZVSS 特征。

## 3. 因为 v1.2 修订，dev 主分析靶点为 11 个

`bcl2, dhfr, hiv1rt, hmgr, inha, lck, mdm2, pde4b, pim-1, prkcq, rxr`

其余 9 个 dev 靶点因为重对接 QC 或受体准备失败被排除。holdout 的 20 个靶点已有重对接结果全部通过 QC（best-pose ≤ 2.0 Å）；后续若出现受体准备失败，按同一规则排除并报告。

## 4. 改进方向的一个初步信号

在 2 个已有 ZVSS 结果的靶点上做了留一靶点逻辑回归（只用 pose/受体证据特征，排除配体 logP/TPSA/charge 等）：

| 方法 | 宏平均 AUC | 宏平均 AP |
|---|---:|---:|
| Vina | 0.336 | 0.067 |
| ZVSS 官方 rank | 0.431 | 0.080 |
| 校准 reranker（2 靶点 LOTO） | 0.425 | **0.096** |
| 校准 reranker（3 靶点 LOTO，加入 ACE2） | 0.494 | 0.107 |
| 校准 reranker（4 靶点 LOTO，加入 BCL2） | **0.474** | **0.110** |

四靶点 LOTO（DHFR/ACE/ACE2/BCL2）：Vina AUC 0.460 / AP 0.118；ZVSS 官方 rank AUC 0.503 / AP 0.116；reranker AUC 0.474 / AP 0.110。**加入 BCL2 后 reranker 的 AP 不再优于 Vina**，说明前三靶点的信号没有跨靶点稳定；目前不能冻结 v2。

五靶点 LOTO（加入 HIV1RT）：Vina AUC 0.469 / AP 0.114；ZVSS 官方 rank AUC 0.503 / AP 0.109；reranker AUC 0.439 / AP 0.092。**reranker 在更多靶点上失败，正式否定“多特征逻辑回归”这条改进路线。**

## 4.1 新发现：晶体配体接触指纹相似度

用每个靶点自己的晶体配体计算 contact fingerprint，再与每个 docking pose 的 contact fingerprint 求 Jaccard（4.5 Å，重原子）。该特征不使用活性标签，是靶点特异的几何证据。

QC 通过的 3 个靶点（DHFR/BCL2/HIV1RT）宏平均：

| 方法 | AUC | AP | EF10 |
|---|---:|---:|---:|
| Vina | 0.522 | 0.136 | 1.025 |
| ZVSS 官方 rank | 0.548 | 0.130 | 1.685 |
| 晶体配体 contact Jaccard 单独 | **0.555** | **0.143** | **1.935** |

全部 5 个已跑靶点（含 QC 失败的 ACE/ACE2）：Jaccard AUC 0.451 / AP 0.113 / EF10 1.361，Vina 0.469 / 0.114 / 0.815。**在 QC 通过靶点上这条特征有希望；在全部 5 个靶点上并不压倒 Vina，仍需 11 个 dev 靶点确认。**

### 4.2 HMGR 与 INHA：特征不是万能，但组合有希望

HMGR 上 Jaccard AUC **0.892** / AP **0.402**（Vina 0.571 / 0.110）；INHA 上 Jaccard AUC **0.383** / AP **0.091**（Vina 0.496 / 0.151）；LCK 上 Jaccard AUC **0.613** / AP **0.231**（Vina 0.491 / 0.096）。这再次说明单个证据特征存在靶点差异。

把 Vina 与 Jaccard 的**靶点内百分位秩**组合（权重 1:2）后，在 6 个 QC 通过靶点（DHFR/BCL2/HIV1RT/HMGR/INHA/LCK）上：

| 方法 | AUC | AP | EF10 |
|---|---:|---:|---:|
| Vina | 0.521 | 0.127 | 1.10 |
| Jaccard 单独 | 0.592 | 0.192 | **2.65** |
| 0.67×Jaccard秩 + 0.33×Vina秩 | **0.587** | **0.214** | 2.31 |

加入 LCK 后优势仍在：AP 0.214 vs Vina 0.127，EF10 2.31 vs 1.10。这个组合是当前最有希望的 v2 候选：它把靶点特异的晶体配体接触证据和 Vina 亲和力做秩聚合。但**权重 1:2 和“秩聚合”是在这 6 个靶点上看出来的**，必须等剩余 5 个 dev 靶点做 leave-one-target-out 验证后才能冻结；holdout 仍未运行。


## 5. 下一步

1. 完成上面 11 个 dev 靶点的 Vina 对接与 ZVSS 运行。
2. 在 dev 上比较：官方 rank、tier-only、tier+mechanism、不同 evidence 权重；只用 pose/受体证据特征。
3. 选出一个改动最小、可在 dev 内重复的 ZVSS v2 排名规则；冻结代码与权重。
4. 对 holdout 20 个靶点只评估一次，报告逐靶点 AUC/AP/EF 与配对 bootstrap CI。
