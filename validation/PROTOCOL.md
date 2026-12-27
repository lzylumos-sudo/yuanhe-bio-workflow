# 预注册：ZVSS 筛选能力与跨靶点泛化评估（DEKOIS 2.0）

- 版本：v1.4（2026-12-25；在任何 holdout 评分之前。v1.3-draft→v1.4：在 6 个 QC 通过 dev 靶点上冻结 v2“2/3 Jaccard 秩 + 1/3 Vina 秩”；剩余 5 个 dev 只验证、不再调权重）
- 版本历史：v1.2（2026-12-25；在任何 holdout 评分之前。v1.0→v1.1：每化合物只用 Vina 最优 1 个 pose。v1.1→v1.2：加入晶体配体重对接 QC、明确以 ZVSS 官方 `rank`（tier 优先、tier 内 evidence_score）为主分数，并禁止把配体理化性质当作评分特征。每次修订都记录了原因。）
- 目的：在未参与 ZVSS 开发/调参的公开靶点上，比较 ZVSS evidence ranking 与 Vina 单一分数的活性/诱饵排序能力，并检验跨靶点泛化。
- 重要边界：这里说的“泛化”是**跨靶点泛化**（新靶点、已有实验标签的回顾性基准）。不是前瞻性候选发现，也不是湿实验验证。

## 1. 数据集

- 来源：DEKOIS 2.0（81 个靶点；每个靶点 40 个唯一 active、1176 个唯一 decoy；原始 SDF 中同一化合物有多个构象）。
- 处理：按 canonical isomeric SMILES（去显式氢、保留手性）去重；每个化合物只保留原始文件中的第一个构象；剔除与 active 相同的 decoy。每个靶点保留全部 40 个 active；decoy 用固定种子抽样 400 个。
- 抽样规则：`seed = int(sha256("DEKOIS2.0|" + target + "|20261225").hexdigest()[:8], 16)`；decoy 先按 canonical SMILES 排序，再用 `random.Random(seed).sample(decoys, 400)`。
- 排除：`a2a`（此前开发集使用过）；`17betahsd1`、`thrombin`、`tie2`、`tpa`、`upa` 因 PDB/UniProt 映射失败；`mmp2` 因晶体配体接触残基中仅 7/29 能映射到 UniProt。剩余 52 个靶点。

## 2. 预注册划分

固定随机种子 20261225，对 52 个合格靶点随机划分为：

- **开发集 dev（20）**：ace, ace2, adam17, akt1, aurkb, bcl2, catl, dhfr, hiv1rt, hmgr, inha, lck, mdm2, mk2, pde4b, pim-1, prkcq, rxr, sars-hcov, sirt2
- **最终 holdout（20）**：11betahsd1, ar, ctsk, cyp2a6, ephb4, er-beta, gba, gr, itk, jnk1, jnk2, jnk3, p38-alpha, parp-1, pi3kg, pnp, ppara, qpct, rock-1, vegfr2
- **备用 reserve（12）**：alr2, cox1, fkbp1a, gsk3b, hsp90, jak3, pim-2, pr, src, tk, tp, ts

holdout 在方法冻结前不用于任何评分、权重选择或特征筛选；reserve 用于在需要新协议版本时作为第二独立 holdout，使用时必须另行预注册并同时报告前一 holdout 的结果。

## 3. 对接与 ZVSS 协议

- 受体：DEKOIS 2.0 提供的 `receptor.pdb`，不重新加氢/修复；用 Meeko 0.8.0 `mk_prepare_receptor.py` 转 PDBQT。
- 盒子：晶体配体（`ligand.sdf` 第一帧）重原子坐标外扩 5 Å，最小边长 14 Å；同一个靶点所有配体共用。
- 配体准备：RDKit `AddHs(addCoords=True)` 保留原始构象后交给 Meeko 0.8.0；不生成新构象。
- 对接：官方 AutoDock Vina 1.2.7 二进制；单靶点单 seed=17；`exhaustiveness=8`、`num_modes=9`、`energy_range=3.0`、`cpu=1`。每个化合物只对接一次。
- 受体/盒子/配体预处理对 Vina 与 ZVSS 完全相同；两者使用同一批 poses。
- ZVSS：用 `03_virtual_screening` 原代码（commit 489396d）；target profile 的 pocket 由晶体配体 4.5 Å 内接触残基定义，并通过 SIFTS 转换为 UniProt 编号，仅保留可映射且 construct_match=true 的残基；一个 `pocket` side；`screening_mode: generic`、membrane unavailable、budget `quick`。
- ZVSS 运行：`import → pose_qa → mechanism → motion → strain → membrane → scoring → selection`；使用每化合物 1 个 pose（同上）；本预注册的主指标只用 `evidence_score`（当前默认权重 affinity 0.34 / mechanism 0.18 / pose_quality 0.12，归一化后按实际可用分量重归一）。Vina 基线用同一批 9 个 pose 中最低（最负）的 affinity。
- 不使用 redock、membrane-aware、GNINA、CNN；因此本基准检验的是**同一批 Vina poses 上的证据重排能力**，不是新的对接引擎或膜环境能力。

## 4. 主要终点与统计

- 每个靶点：ROC AUC、average precision (AP)、EF1%、EF10%（active 比例 40/440；EF 以随机排序的期望命中数为基准）。
- 主终点：20 个 holdout 靶点的**宏平均 AP**；对比 ΔAP = AP(ZVSS) − AP(Vina)。
- 统计：按靶点配对；对 20 个靶点的 Δ 做 20,000 次 bootstrap，报告 95% CI；同时报告 win-rate（ZVSS 优于 Vina 的靶点数）和 Wilcoxon signed-rank 双侧 p 值（探索性）。
- 次要终点：ΔAUC、ΔEF10、ΔEF1%，同样报告逐靶点和宏平均；不用次要终点替代主终点。
- 成功判定（预注册）：仅当 holdout 宏平均 ΔAP > 0 且其 95% CI 下限 > 0，才表述为“ZVSS 在本基准上的筛选排序优于 Vina”。如果 CI 包含 0 或为负，结论必须写成“未证明优于 Vina”，不能通过更换指标、删除靶点或调参来改写。
- 失败/未评估的化合物必须保留在记录里；删除只允许按预先写明的化学解析/对接失败规则，并报告数量。

## 5. 改进流程（只用 dev）

1. 在 dev 上报告当前 ZVSS 与 Vina 的逐靶点结果、分量消融（affinity-only、+mechanism、+pose_quality、+strain/QA flags）和失败模式。
2. 诊断后可以在 dev 上修改 ZVSS 特征/权重/排序规则；任何新特征必须对所有靶点使用同一规则、不得使用靶点标签或 holdout 信息。
3. 改进后的方法必须在 dev 上通过内部验证（建议按靶点做 leave-one-target-out 或 2-fold），然后冻结代码/配置/权重并计算 SHA256。
4. 冻结后对 holdout 只评估一次。若失败，保留结果；可以在 reserve 上预注册新版本再做一次独立评估，但必须同时公布前一 holdout 失败结果，不得只报成功。
5. 所有改动写入 `VALIDATION.md` 的验证章节，附逐靶点 CSV/JSON 和可复现命令。

## 6. 已知限制（预先声明）

- DEKOIS 2.0 是回顾性基准；active/decoy 标签来自公共数据库，不代表本项目的候选活性。
- 每个化合物只取第一个构象；单 seed；400/1176 decoy 抽样；这些都限制了与文献数值的直接可比性。
- 本协议检验的是“同一批 Vina 最优 pose 上，ZVSS 的证据层是否能改善排序”；不能单独证明 ZVSS 能改善对接本身，也不能检验 ZVSS 的多 pose 选择能力。
- 如果结果不支持 ZVSS 优于 Vina，这本身是结论：当前证据层没有跨靶点增益，需要重新设计或收窄主张。

## 7. 当前状态

- 已在 `ubuntu-research`（10.194.53.196，用户 star）准备独立 venv、官方 Vina 1.2.7、DEKOIS 2.0 数据与 ZVSS 代码。
- 已完成 DHFR 靶点的端到端工程验证（target mapping、box、docking、ZVSS 全流程）。
- 本文件写入时尚未查看 dev 或 holdout 的完整评分结果；holdout 尚未运行。


## 8. v1.2 修订记录（2026-12-25，holdout 未运行）

### 8.1 晶体配体重对接 QC

- 每个靶点用其 `ligand.sdf` 的晶体配体，在同一个盒子/受体/协议下重对接。
- 统计 top-1 RMSD 和 best-pose RMSD。
- **预注册 QC 规则：best-pose RMSD > 2.0 Å 的靶点视为对接协议在该靶点上不可靠，排除出主分析**；同时报告 top-1 RMSD 和排除列表。
- 已测到的 dev 排除：`ace`（2.264 Å）、`ace2`（2.461 Å）、`akt1`（2.417 Å）、`sirt2`（2.202 Å）。
- 另有 5 个 dev 靶点在 Meeko 受体 PDBQT 准备阶段失败（`adam17`、`aurkb`、`catl`、`mk2`、`sars-hcov`），也按协议失败排除。
- 因此 dev 主分析可用靶点为 11 个：`bcl2, dhfr, hiv1rt, hmgr, inha, lck, mdm2, pde4b, pim-1, prkcq, rxr`。
- holdout 的 20 个靶点在已有重对接结果中全部 best-pose ≤ 2.0 Å；若某个 holdout 在对接阶段也出现受体准备失败，则按同一规则排除并报告，不替换。
- 这不是按活性结果筛选靶点；QC 只看晶体配体重对接几何。

### 8.2 ZVSS 主分数

- ZVSS 代码的官方排名是 `ranking` 里的 `rank`：先按 tier（A>B>C>D），tier 内按 evidence_score。
- **主分析使用官方 `rank`（分数 = −rank）**；`evidence_score` 单独、tier 单独、mechanism 单独等作为消融/诊断，不作为主结论。
- 目的：避免把“只看得分、忽略资格门”当成 ZVSS 的正式输出。

### 8.3 禁止使用配体理化性质作为评分特征

- 在 DEKOIS 2.0 的 `dekois_airdd` 3D 镜像中，active 与 decoy 的质子化/理化分布不一致：例如 ACE active 平均 logP −0.36、多数带负电，decoy 平均 logP 1.68、多数中性；DHFR active 平均 TPSA 120，decoy 103。
- 这些属性会给出很高的“表观 AUC”（如 ACE formal_charge 的 flip AUC 约 0.88），但这是基准的配体分布偏差，不是结合证据。
- 因此 v1.2 起，改进 ZVSS 时**只用 pose/受体证据**（pose QA、region contacts、polar/hbond 接触、strain、对接几何一致性等），不使用 logP/TPSA/formal_charge/rotatable_bonds/heavy_atoms 等配体属性；如果报告这些属性，只作为基准偏差诊断。

### 8.4 当前状态

- 已完成的 dev 结果（QC 前）：DHFR 通过重对接；ACE 未通过。详见 `DEV_RESULTS_20261225.md`。
- holdout 仍未运行、未查看任何 holdout 的 Vina/ZVSS 评分。
- 后续改进只能在 dev 上进行；holdout 冻结后只评一次。


## 9. 候选 v2（v1.3-draft，未冻结）

- 在 dev 上发现：把每个 pose 与**该靶点自己的晶体配体**的接触指纹做 Jaccard（4.5 Å 重原子接触）是靶点特异的证据；它不使用活性标签，也不使用配体的 logP/TPSA/charge 等性质。
- 在 QC 通过的 6 个已跑 dev 靶点（DHFR/BCL2/HIV1RT/HMGR/INHA/LCK）上，该特征宏平均 AUC 0.592 / AP 0.192 / EF10 2.65；Vina 0.521 / 0.127 / 1.10。
- 在全部 5 个已跑 dev 靶点（含 QC 失败的 ACE/ACE2）上，该特征 AUC 0.451 / AP 0.113 / EF10 1.361；Vina 0.469 / 0.114 / 0.815。**信号不完全一致，因此尚未冻结。**
- 当前最有希望的候选：靶点内百分位秩聚合 `0.67 × rank(reference_contact_jaccard) + 0.33 × rank(Vina affinity)`；在 6 个 QC 通过 dev 靶点上 AUC 0.587 / AP 0.214 / EF10 2.31，优于 Vina 的 0.521 / 0.127 / 1.10。**权重 1:2 与秩聚合是在 dev 上看到的，属于候选方案，尚未冻结**；必须在剩余 dev 靶点上做 leave-one-target-out，固定权重后才能对 holdout 评估。holdout 仍未运行。
- 任何 v2 冻结后，`VALIDATION.md` 必须明确写出：原 ZVSS 官方 rank 在 dev 上并未稳定优于 Vina；v2 是在 dev 上诊断后加入的新证据特征；不得把 v2 的结果说成原 ZVSS 的效果。


## 10. v2 冻结（2026-12-25，holdout 未运行）

- **v2 排名规则冻结为**：对每个靶点，先计算每个化合物的 `reference_contact_jaccard` 和 Vina 最好 pose 的 affinity；在靶点内分别转为百分位秩（0-1，越高越好）；最终 `v2_score = (2/3) × rank_jaccard + (1/3) × rank_vina`，按 v2_score 降序。
- 该规则是在 6 个 QC 通过 dev 靶点（DHFR/BCL2/HIV1RT/HMGR/INHA/LCK）上诊断后选出的；之后**不再调整权重或特征**。
- 剩余 5 个 QC 通过 dev 靶点（mdm2/pde4b/pim-1/prkcq/rxr）作为 **dev validation**，只用于检查 v2 是否在这些未参与选权的靶点上仍优于 Vina；不用于再次改权重。
- 主对照仍为 Vina（同一批 poses 的最好 affinity）和原 ZVSS 官方 rank；主终点仍为靶点宏平均 AP，附 AUC/EF1/EF10 和配对 bootstrap 95% CI。
- **holdout 20 个靶点只评估一次**；无论结果好坏都写入 `VALIDATION.md`。如果 holdout 的 ΔAP 95% CI 不排除 0，则结论为“v2 未证明优于 Vina”，不得改成其他指标来宣布成功。
- 这不是对原 ZVSS 的否定/替代的隐藏处理：最终报告必须同时给出原 ZVSS 官方 rank、Vina、v2 三组结果，并说明 v2 是 dev 诊断后新增的参考接触特征方案。
