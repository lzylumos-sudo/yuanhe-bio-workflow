# 元核管线 · 汇报 PPT 完整大纲（2026-12-26 最新版）

**建议时长**：12–15 分钟主讲 + 3–5 分钟 Q&A  
**形式**：中文、16:9、可编辑 PPTX；老师和同学混合听众  
**主线**：**从“能跑”到“能信”**——四周把一条从生成到 MD 的管线，做成可追溯、可验证、知道边界的证据链。  
**不要做成**：功能清单 / 仓库大扫除 / 工具说明书。

---

## 0. 一句话主张

> 我没有证明它比 Vina 强；我证明了在 15 个实验 active/inactive 的 LIT-PCBA 靶点上，evidence score 的绝对富集显著高于随机，并且明确知道它不能说什么。

最终可 defensible 的核心数字：

- LIT-PCBA：**15/15 靶点**
- evidence AUC **0.569**
- AUC−0.5 = **+0.069**，95% CI **[+0.025, +0.115]**，**p = 0.010**
- AP **0.119**，EF1 **1.98**，EF10 **1.32**
- 对照：Vina AUC 0.560；official tier-first rank 0.523；Tier A 0.476
- 边界：**不能声称显著优于 Vina；不是湿实验验证。**

---

## 1. 四周叙事

四个动词：**校准 → 跑通 → 证伪 → 界定**。

| 周 | 这一周回答的问题 | 主要工作 / 证据 | 要留在脑子里的东西 |
|---|---|---|---|
| 第 1 周 | 尺子准吗？ | 3PTB 重对接 top-1 RMSD 0.222 Å，接触 Jaccard 1.0；1DRF best pose 3/3、top-1 2/3；DHFR 11 个生成候选 → 9 个完成对接 → 2 条 1 ns MD | 先校准，再评估 |
| 第 2 周 | 管线能走通吗？ | 全管线；009f 两个候选 Tier B、formal=0；4 条 MurJ 500 ns 稳定性包，CMPB87 为 SUITABLE，其余 3 条 NEEDS_REVIEW | 能跑 ≠ 可信 |
| 第 3 周 | 独立数据支持吗？ | DEKOIS 2.0 holdout 20 靶点：v2 与 Vina AP 基本持平，ΔAP 95% CI 跨 0；原 official rank 也低于 Vina；Tier A 不富集 | 负结果改变了主张 |
| 第 4 周 | 我到底能说什么？ | 预注册 LIT-PCBA 15/15；AUC 0.569，p=0.010；GPU 上全量测试通过、6 模块 Available、实际跑过 GEN/Vina/ZVSS/MD | 把结论和边界写在一起 |

> 脚注：第 1–4 周是汇报叙事的阶段划分，不是虚构的日期；如果实际日历不同，只换周标题。

---

## 2. 12 页主 deck

### 第 1 页｜封面（0:00–0:25）

- 主标题：**从“能跑”到“能信”**
- 副标题：一条分子生成—筛选—MD 管线的四周
- 小字：MurJ 靶点 · 15 个 LIT-PCBA 靶点 · 预注册验证
- 视觉：9nu4 蛋白结构 + pocket 的干净渲染；左下角可放课程名/姓名/日期。
- 讲稿：
  > “今天我想讲的不是‘我做了多少模块’，而是一条管线如何从能跑，走到能信。”

### 第 2 页｜先给结论（0:25–1:35）

- 主视觉：4 条 AUC 横条 + AUC=0.5 参考线：
  - **evidence 0.569**
  - Vina 0.560
  - official tier-first rank 0.523
  - Tier A 0.476
- 大字：15/15 · **AUC 0.569** · p=0.010
- 小字：AUC−0.5 = +0.069，95% CI [+0.025, +0.115]
- 页脚边界：**显著高于随机；不能声称显著优于 Vina。**
- 讲稿：
  > “LIT-PCBA 有 15 个带实验 active/inactive 标签的靶点。evidence score 的 AUC 是 0.569，显著高于随机；但它没有超过 Vina 的 0.560。我的四周，就是让这条管线能得到一个不夸张、但站得住的结论。”

### 第 3 页｜四周路线（1:35–2:20）

- 视觉：横向 4 段时间线，每周一个关键词 + 一个数字：
  - 第 1 周 **校准** — 0.222 Å
  - 第 2 周 **跑通** — 4 × 500 ns
  - 第 3 周 **证伪** — ΔAP 95% CI 跨 0
  - 第 4 周 **界定** — 15/15，AUC 0.569
- 标题：**校准 → 跑通 → 证伪 → 界定**
- 下面一行小字：生成 → 筛选 → 可信？  
- 讲稿：
  > “这四个阶段不是四个功能，是四个问题：尺子准吗？管线能走通吗？独立数据支持吗？我到底能说什么？”

### 第 4 页｜第 1 周：先校准尺子

- 主视觉：3PTB 配体叠合图，或小 RMSD 条形图。
- 文字要点：
  - 3PTB / BEN：top-1 RMSD **0.222 Å**；接触 Jaccard 1.0；Asp189/Ser190 保留
  - 1DRF / FOL：best pose 3/3，top-1 2/3
  - DHFR：11 个生成候选 → 9 个完成对接 → 2 条 1 ns MD
- 页脚：**这些是几何/流程 sanity check，不是活性结论。**
- 讲稿：
  > “在判断任何候选之前，我先证明我的坐标、对接和流程没出错。这里看的是重现，不是活性。”

### 第 5 页｜第 2 周：把管线接起来

- 主视觉：一条完整流程图（不要截终端）：

```
prepare → peptide2mol → core/receptor review → reinvent4
        → risk → availability → Vina docking → ZVSS screening
        → interaction → membrane / GROMACS MD → reports
```

- 在 risk、availability、ZVSS、MD 处画“闸门”。
- 页脚三点：
  - risk / availability：硬闸门；没有通过不进入下一步
  - 009f：两个候选均 Tier B，**formal=0**
  - “缺失证据保持缺失，从不变成通过”
- 讲稿：
  > “这里最想讲的不是模块数量，而是设计原则：每一步有代价、有证据、有状态。没有通过，就不进入下一步。”

### 第 6 页｜第 2 周：4 × 500 ns，不等于 4 个 hit

- 主视觉：4 行状态表；标题写“250–500 ns 判定窗口，2001 帧”。
- 表格：
  - CMPC830 — NEEDS_REVIEW
  - CMP102A — NEEDS_REVIEW
  - CMPB87 — **SUITABLE**
  - CMP3ADC — NEEDS_REVIEW
- 页脚：**SUITABLE 仅表示预设稳定性规则下合适，不是活性；单条轨迹，不能证明收敛或结合自由能。**
- 讲稿：
  > “我没有只放 SUITABLE 的那一个。NEEDS_REVIEW 也留在报告里。MD 帮我做稳定性 triage，不能替我宣布这个分子是 hit。”

### 第 7 页｜第 3 周：DEKOIS——第一次独立检验，输了

- 主视觉：森林图：Vina vs v2 的 AP 及 95% CI，0 线加粗。
- 数据：
  - 20 个 holdout；Vina AUC 0.626 / AP 0.171
  - v2 AUC 0.600 / AP 0.1755
  - ΔAP +0.00495，95% CI [−0.0262, +0.0393]，p=0.956
  - 原 ZVSS official rank（12/20）：AP 0.135 vs Vina 0.186
  - Tier A 不是富集层
- 页脚：**负结果；不能声称 ZVSS/v2 优于 Vina。**
- 讲稿：
  > “第三周，独立数据把我的原假设打掉了。这不是脚注，它改变了后面的路线：我要重新问，什么是这套数据真正能支持的。”

### 第 8 页｜第 3 周：转折——有没有绝对筛选信号？

- 主视觉：左右对比：
  - 左：evidence score 相对随机的富集（17/20 有结果的 holdout）
    - AUC **0.618**
    - AP **0.151**（约 1.75× prior）
    - EF1 **2.05**，EF10 **1.75**
    - 四项显著高于随机
  - 右：排序策略
    - official tier-first rank AUC 0.581
    - Tier A AUC 0.498，不富集
    - 把 **evidence score 放在第一排序键**，tier 做审计
- 页脚：**同一批数据的二次分析，不是新的独立验证；下一步用预注册 LIT-PCBA。**
- 讲稿：
  > “所以第四周我没有换个阈值继续刷，而是去做预注册的 LIT-PCBA。这个转折是整场报告的核心。”

### 第 9 页｜第 4 周：LIT-PCBA 15/15

- 主视觉：一张 AUC 横条图 + 0.5 参考线；主数字 0.569。
- 数据：
  - 15/15 靶点；evidence AUC **0.569**
  - AUC−0.5 = +0.069，95% CI [+0.025, +0.115]，p=0.010
  - AP **0.119**，EF1 **1.98**，EF10 **1.32**
  - 对照：Vina AUC 0.560；official rank 0.523；Tier A 0.476
- 页脚三句：
  - 预注册评估；15 个靶点全报；无按标签调参
  - **LIT-PCBA 验证的是筛选排序，不是生成分子活性**
  - 显著高于随机，幅度中等；不能说优于 Vina
- 讲稿：
  > “这是最终能 defend 的主结果。AUC 0.569，p=0.010；但不能说它显著优于 Vina，也不说它是湿实验验证。预注册、15 个靶点全部报告，这是四周之后我能收住的地方。”

### 第 10 页｜第 4 周：把证据链做可复现

- 主视觉：一条 reproducibility rail / 清单（不要放终端截图）
- 已实际完成：
  - 全量 `make test` 通过：workbench 462 / generation 77 / docking 102 / screening 77 / interaction 40 / MD 3 passed（另有 skipped）
  - 6 个模块 **Available**
  - 真正跑过：peptide2mol、reinvent4、Vina、ZVSS、interaction、availability、0.1 ns MD
  - peptide2mol：1 个 valid unique；reinvent4：budget 20 → 10 unique；Vina best **−5.145 kcal/mol**；ZVSS 9/9 pose QA passed，tier B
  - GPU 0.1 ns MD：11 帧，finite_trajectory=true，checkpoint continuity passed
- 页脚：**0.1 ns MD 是工程 smoke；不等同于 formal 500 ns 生产模拟。**
- 讲稿：
  > “第四周补的是工程视角：不是模块显示 Available，而是我真的跑过；不是结果只在 PPT 里，而是别人可以重跑出来。”

### 第 11 页｜我能说什么、不能说什么

- 两栏“claim ladder”：
  - **能说**
    - 管线完整、可追溯、可在 GPU 复现
    - 生成链路真实跑通
    - LIT-PCBA 15 靶点上绝对富集显著高于随机
    - 结果带证据、失败原因、资格化边界
  - **不能说**
    - 优于 Vina
    - 跨靶点泛化
    - 有湿实验活性
    - 0.1 / 500 ns MD 给出亲和力或收敛结论
    - Tier A 是富集层
- 讲稿：
  > “这是我最想让大家记住的一页。四周之后，我更清楚我的贡献是一个可以审查证据的管线，和一套知道自己边界的结论。”

### 第 12 页｜下一步与 take-home

- 下一步：
  - 独立 prospective holdout（预注册）
  - 湿实验验证 / 更正式 MD 重复
  - 提升筛选鲁棒性（原 strain 失败的靶点、screening 鲁棒性）
- 最后一句大字：
  > **四周最大的收获，不是把 AUC 做到多高，而是知道 0.569 能支持什么、不能支持什么。**
- 结尾：谢谢，欢迎提问。

---

## 3. Backup slides（只被问到再翻）

### B1｜LIT-PCBA 15 靶点表
- 每个靶点的 AUC/AP/EF1/EF10 + n；evidence vs Vina、official rank、Tier A。
- 数据来源：`yuanhe-bio-course/validation/` 和 `VALIDATION.md` §11.4。
- 3 个靶点（GBA/PKM2/TP53）用 LIT-PCBA 的 mol2 坐标系重建 pocket 并重跑；这是**坐标修复**，不是按标签调参。

### B2｜DEKOIS 2.0 协议
- 20 个 holdout；v2 在 dev 6 QC 通过靶点上冻结，holdout 只评估一次。
- v2 = 2/3 × rank(reference contact Jaccard) + 1/3 × rank(Vina affinity)。
- 原 ZVSS official rank 12/20；3 个 holdout 旧版 strain 阶段退化/崩溃（当时结果保留在报告；不能隐藏）。
- 所有数字和负结果都写进 `VALIDATION.md` §8–§10。

### B3｜统计口径与数字解释
- AUC 0.5 = 随机；AP 要跟先验比；EF1/EF10 = 随机为 1。
- LIT：配对 bootstrap，看 AUC−0.5 的 95% CI 是否跨 0。
- 不能说“0.569 很高”；正确说法是“显著但中等”。
- 预注册：`validation/PRE_REGISTRATION_LIT_PCBA_v1.md`。

### B4｜MD / GPU 细节
- 4 × MurJ 500 ns：2001 帧/体系；判定窗口 250–500 ns；CMPB87 为 SUITABLE，其余 NEEDS_REVIEW。
- 5080：6 模块 Available；VTX 5080 16GB；GROMACS 2026.3 CUDA；官方 Vina 1.2.7；GPU 测试全过。
- 0.1 ns MD：11 帧、finite trajectory、checkpoint continuity passed；工程 smoke。
- 数据：`validation/gpu_evidence_20261226/`、`data/murj/500ns/`。

### B5｜Q&A cheat sheet
| 提问 | 用一句话答 |
|---|---|
| AUC 0.569 算高吗？ | 不高；0.5 是随机，0.569 显著但幅度中等。 |
| 比 Vina 好吗？ | 没有证据，不能说。LIT 0.569 vs 0.560；DEKOIS CI 跨 0。 |
| 是否按标签调参？ | LIT 预注册、15/15 全报；3 个靶点只做坐标/口袋坐标修复。 |
| 生成分子有活性吗？ | 没有湿实验；只能证明生成、有效性和可进入后续筛选。 |
| 为什么 MD 是 0.1 ns？ | 这是 GPU 工程 smoke；500 ns 结果也只支持稳定性 triage，不是活性/亲和力。 |
| 你们最大的创新？ | 不是新打分函数，而是从生成到 MD 的可追溯证据链，并在独立数据上知道自己不能声称什么。 |
| LIT-PCBA 数据会不会泄漏？ | 预注册、固定协议、15 靶点全报、无按标签调参；这是回顾性验证，独立 prospective 未做。 |

---

## 4. 讲法：三段必须讲好的话

### 开场（照念也可以）

> “我先说最后一个结果：15 个 LIT-PCBA 靶点，evidence AUC 0.569，p=0.010。它显著高于随机，但没有超过 Vina 的 0.560。接下来 12 分钟，我讲我如何得到这个结果，以及我为什么不会把它讲得更大。”

### 两个转折

> “流程能跑，不代表可信。所以第三周我拿独立数据考试。”
>
> “第一次考试我没赢。它打掉了我的原假设，但也把问题变清楚了。”

### 结尾

> “四周最大的收获，不是把 AUC 做到多高，而是知道 0.569 能支持什么、不能支持什么。”

---

## 5. 节奏与删减

- 默认 12–15 分钟：12 页约 1 分钟/页；第 2、7、8、9、11 页是重点，多留时间。
- 只有 8 分钟：讲第 2、3、4、7、8、9、11 页；第 4/6/10 页可跳过或一句话带过。
- 20 分钟：加 backup B1/B2/B4，再讲一次 LIT 15 靶点表。
- 每页：先给结论句 → 指图 → 一句边界；不要念 bullet。
- 翻页前用过渡句总结上一页，不要突然换话题。

---

## 6. 视觉规范

- 16:9；暖白底 / 深蓝字 / 青绿强调；橙红只用于负结果和边界。
- 标题 30–32 pt；关键数字 60–80 pt；正文 18–22 pt；图表标签 ≥14 pt。
- 每页只放一张主图；保留 n、p、95% CI、0.5 参考线。
- 图表由真实 JSON 生成，不用手绘数字。数据来源脚注可写 `VALIDATION.md §…`。
- 封面/第 4 页可以使用一张蛋白结构图；其余页不要堆 3D 图。
- 不放终端截图；不用模板化三卡片；流程图、森林图、横条图、状态表就够。
- 页码、页脚统一；末尾不用“感谢聆听”，用 take-home。

---

## 7. 参考来源（数据）

- `yuanhe-bio-course/VALIDATION.md` §1–§12
- `yuanhe-bio-course/data/murj/500ns/`
- `yuanhe-bio-course/validation/`（DEKOIS、LIT、预注册）
- `yuanhe-bio-course/validation/gpu_evidence_20261226/`（GPU 实际运行证据）
- `yuanhe-bio-course/README.md`、`DEPLOY.md`
