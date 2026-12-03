/* Presentation-only Chinese/English UI. Scientific values, input values, JSON,
 * table data, files and engine logs are deliberately left byte-for-byte alone. */
(() => {
  'use strict';
  const catalog = Object.fromEntries(`
Editable single-attachment suggestions|可编辑的单连接点核心建议
Extend a completed trajectory from its verified checkpoint|从已核验的终点检查点延长轨迹
The extension is a linked job. The original production duration and candidate qualification stay frozen.|续跑将保存为当前研究的关联子作业，原生产时长和候选资格保留在原记录中。
Additional production time / ns|追加生产时长 / ns
Start / resume checkpoint extension|从检查点开始或恢复延长作业
Verified trajectory interval|已核验的时间和步数区间
System details|体系详情
This checkpoint extension already completed|该检查点对应的延长作业已经完成。
Continuation completion evidence changed|延长作业的完成证据已改变。
Remove this reviewed core|撤下此已复核的核心
Reviewed core limit reached. Remove a reviewed core before adding another seed.|已达到当前任务的核心数上限。请先撤下一个已复核的核心，再添加其他种子。
This seed has no reviewed core|该种子没有已复核的核心。
Choose atoms or a suggested core to preview the attachment boundary.|请点击原子或选择一组建议原子，预览核心的实际连接边界。
Selected atoms|选中的原子
Retained atoms|实际保留的原子
Attachment bonds (retained → outside)|切断的连接键（保留侧 → 外侧）
LibInvent scaffold|LibInvent 采样骨架
Select valid core atoms|请选择有效的核心原子。
No single attachment bond leaves the required ring/linker framework intact.|没有找到能保留必要环与连接链的单连接键。
seed has no ring/linker Murcko scaffold|该种子没有可保留的 Murcko 环与连接链骨架。
Upload your inputs, choose the chains and compute plan, then save the run.|上传输入文件，选择受体链、肽链和计算规模，然后保存任务。
Candidate source|候选分子来源
Models and uploaded library|模型生成并加入上传的分子库
Generate with both models|使用两个模型生成分子
Uploaded library only|只使用上传的分子库
Choose sources from available inputs|根据现有输入选择来源（兼容历史任务）
Compute plan|计算规模
Chains in uploaded PDB|上传结构中的链及残基编号范围
Use selected receptor chain residue range|采用所选受体链的完整残基范围
Use configured plan|使用当前配置的计算规模
Short workflow verification (1 ns)|短流程验收（每个体系生产 1 ns）
Sampling and MD budget|采样与分子动力学预算
Screening target profile|筛选靶标配置
Generic — use the uploaded receptor|通用靶标（generic）· 使用上传的受体
EcMurJ — bundled 9NU4 structure and P0AF16 sequence|EcMurJ · 使用随工作台提供的 9NU4 结构和 P0AF16 序列
Screening depth|筛选深度
This research run uses the screening depth selected at creation.|本任务按新建时选定的筛选深度执行。
Copy this plan and choose a different screening depth|复制配置并调整筛选深度
Pre-docking model settings|对接前筛选模型设置
Docking search settings|对接搜索设置
Initial docking|初轮对接
Refined docking|精细对接
Receptors|受体数量
Ligand states|配体状态数
Docking seeds|对接随机种子数
Exhaustiveness|搜索强度
Poses per search|每次搜索保留的构象数
Selection criterion|候选选择依据
Diversity|分子多样性
Docking score|对接评分
REINVENT4 device|REINVENT4 计算设备
Automatic|自动选择
Stages|个阶段
Peptide2Mol samples|Peptide2Mol 采样次数
Maximum reviewed cores|最多复核核心数
REINVENT4 samples|REINVENT4 采样次数
Generated molecule limit|生成分子数上限
Imported molecule limit|外部分子数上限
Initial docking limit|初轮对接分子数上限
Refined docking limit|精细对接分子数上限
Structural review limit|结构复核分子数上限
MD candidate limit|MD 候选数上限
Production per candidate (ns)|每个体系的生产时长（ns）
Simultaneous MD jobs|并行 MD 任务数
Wet-lab target minimum|拟交接实验的最少候选数
Wet-lab target maximum|拟交接实验的最多候选数
Generation workers|生成模型并行进程数
Concurrent Vina jobs|Vina 并行任务数
CPU threads per Vina job|每个 Vina 任务的 CPU 线程数
Total Vina CPU threads|Vina 总线程预算
MD timeout (seconds)|MD 任务超时（秒）
Reserved disk space (GiB)|预留磁盘空间（GiB）
Peptide2Mol GPU memory (MiB)|Peptide2Mol 所需显存（MiB）
Minimum free GPU memory for MD (MiB)|MD 要求的最少空闲显存（MiB）
Create derived run|创建派生任务
Frozen settings and execution records|冻结配置与执行记录
Leave unreviewed candidates pending. Approval records the named reviewer’s assessment.|未复核的候选可直接导出为待审。勾选批准会记录具名复核人的判断。
Export review package|导出交接包
Download review manifest (JSON)|下载复核清单（JSON）
Review date|复核日期
Structural evidence reviewed|已复核结构证据
Synthesis evidence reviewed|已复核合成证据
Download candidate synthesis evidence|下载该候选的合成证据
Uncertainties and limitations|不确定性与局限
Approve this candidate for handoff|批准该候选交接
Complete the review fields before approving a candidate|请先填好姓名、日期和不确定性，复核结构及合成证据，再批准候选。
Check the uploaded chains and residue range, then run complex preparation.|检查上传结构的链和残基范围，然后点击“运行当前阶段”。
Run Peptide2Mol and inspect the generated seeds.|运行 Peptide2Mol，然后查看生成的种子分子。
Select the seed core atoms and save your review before running REINVENT4.|先选择种子分子中需要保留的核心原子并保存，再运行 REINVENT4。
Run structural alerts. Review any flagged molecules in the evidence form.|运行结构风险筛查。如有需要人工复核的分子，可打开证据表单逐个检查。
Run pre-docking screening and inspect the candidate decisions and synthesis routes.|运行对接前筛选，查看候选的筛选结论及合成路线。
Prepare the receptor, preview the box and apply the review before starting docking.|先准备受体，预览并确认对接盒，然后运行对接。
Run screening on the docked poses and inspect the resulting candidate list.|对已完成对接的构象运行筛选，查看产出的候选清单。
Select a pose, build its membrane system, then review the system and start or resume the queue.|选择具体构象并构建膜体系，然后复核体系，在队列中启动或续跑。
Open the trajectory plots or export the results and review package.|查看轨迹分析图，或导出复现记录和交接包。
Go to next unfinished stage|前往下一个待处理阶段
Missing sidechains: one-template initialization (author chain:residue)|缺失侧链：使用一个固定模板初始化（原链名:残基号）
Missing-sidechain template rationale|缺失侧链模板初始化依据
template_initialization|缺失侧链模板初始化审计
Explicitly rebuild selected sidechains (backbone and all other original heavy atoms stay fixed)|明确重建所选侧链（保留主链及其余原重原子）
Sidechains to rebuild: author chain:residue, comma-separated (for example A:165)|待重建侧链：原链名:残基号，逗号分隔（例如 A:165）
Side-chain reconstruction rationale|侧链重建依据
Existing sidechains are not rebuilt automatically. Selected sidechains are local models, not recovered experimental conformations. Amber14 prepares hydrogens after original heavy atoms are fixed.|不会自动重建现有侧链；所选侧链是局部模型，不代表恢复实验构象。固定原重原子后使用 Amber14 准备氢原子。
Extension duration / ns|延长生产时长 / ns
Extend from verified checkpoint|从已验证的检查点续跑
Use the reviewed hydrogenated receptor for MD|MD 使用已复核的补氢受体
Registered screening SMILES (optional, compared with the uploaded SDF)|筛选登记 SMILES（可选，用于与上传的 SDF 核对）
Additional reviewed candidates under the same build conditions (one ID per line, in priority order)|同条件建系的其他已复核候选 ID（按优先级，每行一个，可留空）
No screened pose is available for construction.|当前没有可用于建系的筛选构象。
Additional screened pose|其他已筛选构象
Add to batch in this order|按此顺序加入批次
Remove|移除
Choose one pose per candidate|每个候选请选择一个构象
Choose built systems for the queue|请选择已建成的体系加入队列
No built systems are available.|目前没有已建成的体系。
Candidate ID is absent from this screening list|候选 ID 未出现在本次筛选清单
Yuanhe Bio|元核生物
Yuanhe SUDO|元核生物 SUDO
Yuanhe SUDO Research Workbench|元核 SUDO 科研工作台
Yuanhe Bio Platform|元核生物平台
AI-Driven Drug Discovery Platform|人工智能药物发现平台
WORKSPACE|工作空间
COMPUTE ENVIRONMENT|计算环境
◫　Research workbench|◫　科研工作台
＋　New research run|＋　新建科研任务
System & Versions|系统与版本
⚙　Environment and diagnostics|⚙　环境与诊断
◇　Historical structures and evidence|◇　历史结构与证据
Private research workspace|独立科研工作空间
GPU availability requires diagnostics|GPU 可用性需要环境诊断确认
From structure to candidates|从结构到候选分子
Track every stage. Preserve every record.|跟踪每个阶段，保留每次记录。
Research space|科研空间
Workflow overview|流程总览
Molecular design and screening|分子设计与筛选
Review structures, screen candidates and inspect molecular dynamics trajectories.|复核结构、筛选候选分子并查看分子动力学轨迹。
Research run|科研任务
Academic blind benchmarks|学术盲测
Freeze a public dataset and run Vina locally. Export the predictions before opening the reference labels.|选定公开数据包并冻结输入，在本机运行 Vina。揭盲前可以先导出冻结的预测结果。
Installed public datasets|本地公开数据包
Dataset|数据包
Choose a dataset|选择数据包
Loading datasets…|正在载入数据包…
Freeze benchmark inputs|冻结盲测输入
Benchmark runs|盲测任务
Saved benchmark run|已有盲测任务
Choose a benchmark run|选择盲测任务
Select a run to inspect its progress and results.|选择一个盲测任务，查看进度和结果。
Stop benchmark run|停止盲测任务
Start Vina|启动 Vina
Resume benchmark run|恢复盲测任务
Frozen predictions|冻结的预测结果
Predictions become available after scoring finishes.|评分完成后可下载预测文件。
Blind evaluation|揭盲评估
Reveal labels and evaluate|揭盲并评估
Frozen files and checksums|冻结文件与校验值
Inputs frozen|输入已冻结
Submitting request…|正在提交请求…
Preparing input files|正在准备输入
Vina docking|Vina 对接
Scoring predictions|正在评分
Failed|失败
Interrupted|已中断
Development panel. Its results guide method selection.|DEV 为开发组，用于选择评估方法。
Confirmation panel. Both holdouts in this group must finish before labels can be opened.|这是留出确认组。同组的两份留出数据都完成评分后才可揭盲。
Select an installed dataset to inspect its frozen scope.|选择已安装的数据包，查看将要冻结的范围。
No public datasets are installed.|尚未安装公开盲测数据包。
Dataset ID|数据包 ID
Split|数据划分
Benchmark group|盲测组
Calculation group|计算记录组
Original registration|首次登记
Start a new published-data replication group|新建已公布数据复算组
Published-data replication checks an existing result. Select the same replication ID for both holdouts.|复算使用已公布的数据检验原有结果。两份留出数据请选择同一个复算组 ID。
Replication with previously published labels. Its results are reported as repeat calculations.|本组使用标签已公布的数据，结果仅作为重复计算记录。
Published-data replication result.|已公布数据的复算结果。
Published labels compared.|已完成与已公布标签的比对。
Published labels have not yet been compared in this run.|本次复算尚未与已公布标签比对。
Evaluate against published labels|与已公布标签比对评估
Target|靶标
Molecules|分子数
Loading benchmark run…|正在载入盲测任务…
Run ID|任务 ID
Current operation|当前操作
Docked|已对接
Scored|已评分
Frozen scoring strategy|冻结的评分策略
Source commit|源代码提交
Worker SHA-256|评分程序 SHA-256
Protocol SHA-256|协议 SHA-256
Evaluate this group’s development panel before starting confirmation.|请先完成同组 DEV 的揭盲评估，再开始确认组计算。
Freeze all required predictions before revealing measured outcomes.|本次阶段所需的预测须全部冻结后才能揭盲。
Development result only.|本次为开发组评估。
Held-out confirmation result.|本次为留出组确认评估。
Evaluated method|本次评估方法
Assay panels|评估数据组
Top K|入选前 K 名
Hits in top K|前 K 名命中数
Strong binders in dataset|数据组内强结合分子数
Dataset size|数据组总分子数
Unscored in top K|前 K 名中未得到评分的分子数
Rank|名次
Blind ID|盲测编号
Measured activity|实测指标与数值
Strong binder (1 = yes)|实测强结合（1=是）
Counted hit (1 = yes)|计入排名命中（1=是）
Primary and preliminary shortlists|查看原生正式与初步候选名单
Primary shortlist|原生正式候选
Preliminary shortlist|原生初步候选
Shortlisted|入选数量
Hits on shortlist|名单内命中数
Method comparison across panels|跨数据组方法比较
The preregistered revision is selected for confirmation.|确认组将使用预注册的修订方法。
The preregistered primary method is selected for confirmation.|确认组将使用预注册的主方法。
Enrichment criterion met.|达到预定富集判据。
Evidence for enrichment is insufficient.|富集证据尚不充分。
Improvement over Vina met the criterion.|相对 Vina 的改进达到预定判据。
Evidence for improvement over Vina is insufficient.|相对 Vina 的改进证据尚不充分。
Method|方法
EF10 95% CI|EF10 的 95% 置信区间
ΔAP vs Vina|相对 Vina 的 ΔAP
ΔAP 95% CI|ΔAP 的 95% 置信区间
Confidence intervals unavailable.|本次评估无法给出置信区间。
Download frozen predictions (CSV)|下载冻结的预测结果（CSV）
Prediction file frozen.|预测文件已冻结。
Reference labels opened.|已揭盲。
Reference labels sealed.|参考标签仍处于封存状态。
Download evaluation report (JSON)|下载评估报告（JSON）
Benchmark run identity mismatch.|返回的盲测任务与选中任务不一致。
Reveal reference labels and evaluate the frozen predictions?|确认揭盲并评估已经冻结的预测？
Frontend and service versions differ. Reload matching files before writing.|无法确认界面与服务版本一致。请核对版本并刷新，再提交操作。
Research workbench|科研工作台
No structure loaded|尚未载入结构
Connecting|正在连接
Service connected|服务已连接
Version mismatch|版本不匹配
Service unavailable|服务不可用
Refresh|刷新
STRUCTURE → MOLECULE → EVIDENCE|结构 → 分子 → 证据
Your next discovery.|探索下一项发现
Connected.|连接完整研究流程
Structure-informed design. Controlled execution. Traceable evidence.|依据结构设计，按计划执行，保留可追溯证据。
01 / STRUCTURE|01 / 结构
02 / DESIGN|02 / 设计
03 / EVIDENCE|03 / 证据
ONE CONNECTED RESEARCH WORKSPACE|贯通各阶段的科研工作空间
Workflow workspace|工作流空间
8 STAGES|8 个阶段
Checking module integrity...|正在检查模块完整性…
Select run|选择任务
Select a research run|选择科研任务
Workflow completion|工作流完成进度
No run selected|尚未选择任务
Guided tools|引导工具
Independent modules|独立模块
Prepare, review and compute in the interface|在界面中准备、复核与计算
Background operations and diagnostics|后台操作与诊断
Start a traceable research run|开始可追溯的科研任务
Configuration required|需要配置
Each run stores independent input and configuration snapshots. Models and docking do not start automatically.|每个任务独立保存输入和配置快照；模型和对接不会自动启动。
Run this stage|运行当前阶段
Stop this stage|停止当前阶段
Stop all jobs in this run|停止本任务全部作业
Stage settings|阶段设置
Copy settings to new run|复制设置新建任务
Rescreen with verified upstream results|使用已核验上游结果重新筛选
Execution log and failure details|执行日志与失败详情
Structure viewer|结构查看器
3D · Interactive rotation|3D · 可交互旋转
Rotatable complex structure|可旋转的复合物结构
Research workflow diagram|科研流程图
Actual coordinates appear after import · Drag to rotate · Scroll to zoom|导入后显示实际坐标 · 拖动旋转 · 滚轮缩放
Molecules and stage artifacts|分子与阶段产物
Search by molecule ID or SMILES|按分子 ID 或 SMILES 搜索
Search molecules|搜索分子
No computed artifacts yet. Model outputs, docking scores and screening counts appear after execution.|尚无计算产物；执行后显示模型输出、对接分数和筛选计数。
Previous page|上一页
Next page|下一页
Platform version loading|正在读取平台版本
Noncommercial license|非商业使用许可证
License scope|许可范围
Model present ≠ Inference passed · Docking score ≠ Experimental activity|模型已安装 ≠ 推理已通过 · 对接分数 ≠ 实验活性
New research run|新建科研任务
Close|关闭
Cancel|取消
Configuration freezes when a run is created. Use model paths inside WSL; stages with missing settings are blocked.|任务创建时冻结配置。请填写服务器端模型路径；缺少必要设置的阶段将被阻止。
Upload complex PDB|上传复合物 PDB
Upload external molecules CSV (optional; requires smiles column)|上传外部分子 CSV（可选，必须含 smiles 列）
External molecules CSV (project-relative path; optional)|外部分子 CSV（项目相对路径，可选）
Advanced settings (complete JSON)|高级设置（完整 JSON）
run configuration JSON|任务配置 JSON
Save run · without starting computation|保存任务 · 不启动计算
Complex PDB(project-relative path)|复合物 PDB（项目相对路径）
Receptor chain|受体链
Peptide chain|肽链
First receptor residue|受体起始残基编号
Last receptor residue|受体末尾残基编号
Historical sampling budget|历史模式采样预算
Random seed|随机种子
Complex preparation|复合物准备
Peptide2Mol generation|Peptide2Mol 分子生成
REINVENT4 generation|REINVENT4 分子生成
Substructure risk screening|子结构风险筛查
Pre-Docking Screening|对接前筛查
Pre-docking availability screening|对接前可得性筛查
Virtual screening|虚拟筛选
Post-docking virtual screening|对接后虚拟筛选
Interaction analysis|相互作用分析
Candidate docking|候选分子对接
Public 1DRF docking control|公开 1DRF 对接对照
Create a run to begin|新建任务后开始
Not run|尚未运行
Running|运行中
Computation complete|计算完成
Execution failed|执行失败
Prerequisites missing|缺少前置条件
Stopped|已停止
Run interrupted|运行中断
Completed|已完成
Passed|通过
Excluded|已排除
Review or evidence pending|待复核或待补证据
Exact structure duplicates|结构完全相同的重复分子
Synthesis route label counts|合成路线标签计数
Main rejection reasons|主要排除原因
Qualified count shortfall|合格数量缺口
Imported unique molecules|导入的唯一分子
Molecules available after QC|通过 QC 后可用分子
QC pending|QC 待完成
All poses failed QC|全部构象未通过 QC
Input molecules|输入分子
Remaining molecules|剩余分子
Requested samples|请求采样数
Sampled|已采样
Unique molecules|唯一分子
Failed molecules|失败分子
Processed molecules|已处理分子
Docked poses|已对接构象
Complex|复合物
Receptor atoms|受体原子
Pocket atoms|口袋原子
Completed trajectories|已完成轨迹
Experimental validation|实验验证
Short-MD quality passed|短程 MD 质量检查通过
Qualified molecules|合格分子
Preliminary/Exploratory candidates|初步／探索性候选
MD-assessed molecules|已完成 MD 评估的分子
Partial outputs verified|部分输出已核验
Loading selected run…|正在加载所选任务…
Computation in progress|正在计算
Workflow complete|工作流完成
Workflow progress|工作流进度
Revise pre-docking evidence (preserve records)|修订对接前证据（保留原记录）
Create or select a research run first|请先创建或选择科研任务
Create a run first|请先创建任务
Select a research run|请选择科研任务
Review the system first|请先复核体系
No preparation task running|当前无准备任务运行
Stop this operation|停止此操作
Verify upstream and continue MD|核验上游并继续 MD
MD continuation audit|MD 续算审计
① Prepare and review receptor / Docking box|① 准备并复核受体／对接盒
Receptor preparation and docking box|受体准备与对接盒
Preparation pH|准备时的 pH
Allow missing side-chain completion (no missing-loop rebuilding)|允许补全缺失侧链（不重建缺失环区）
Allow missing regions as independent chain fragments (artificial termini; exploratory only)|允许将缺失区域两端作为独立链片段（人工末端，仅探索性）
Long peptide connections are blocked by default. Fragment preparation adds explicit chain breaks and artificial termini while preserving author residue identifiers and existing heavy atoms; it does not rebuild missing loops.|默认阻止异常长肽键。片段准备会明确断链并建立人工末端，保留原残基编号及现有重原子，不重建缺失环区。
Add hydrogens and inspect receptor|加氢并检查受体
Select prepared receptor|选择已准备受体
Pocket residue numbers (comma-separated)|口袋残基编号（逗号分隔）
Calculate and preview box from selected residues|根据所选残基计算并预览对接盒
Preview adjusted box|预览调整后的对接盒
I reviewed the receptor, termini, pH assumptions and box coverage|我已复核受体、末端、pH 假设及对接盒覆盖范围
Apply receptor and docking box|应用受体及对接盒
② Select molecular core|② 选择分子核心
Core selection|核心选择
Core retention rationale|保留核心的理由
Save core|保存核心
③ Choose screening depth|③ 选择筛选深度
Virtual screening and redocking|虚拟筛选与重对接
Budget|计算预算
Quick screening: skip redocking|快速筛选：跳过重对接
Redocking trial: up to 5 molecules × 3 seeds|重对接试运行：最多 5 个分子 × 3 个种子
Full screening: up to 200 molecules redocked|完整筛选：最多对 200 个分子重对接
Save screening plan|保存筛选计划
④ Select candidate and build membrane|④ 选择候选并构建膜体系
Build ligand/–MurJ membrane system|构建配体／受体膜体系
Complete screening and confirm candidate poses first|请先完成筛选并确认候选构象
Screening candidate|筛选候选
Idealized membrane lipid|理想化膜脂
Salt concentration / mol/L|盐浓度 / mol/L
Temperature / K|温度 / K
Solvent padding / nm|溶剂边距 / nm
NPT Total equilibration duration / ns|NPT 总平衡时长 / ns
Single trajectory production / ns|单条生产轨迹时长 / ns
GPU device index|GPU 设备索引
Stable backbone / TM core selection|稳定骨架／跨膜核心选择表达式
Reviewed PB slab thickness / Å|已复核的 PB 膜层厚度 / Å
Membrane PB geometry source / rationale|膜 PB 几何来源／理由
I reviewed PB slab geometry and parameters|我已复核 PB 膜层几何与参数
Initial velocity seed (one trajectory)|初始速度种子（单条轨迹）
Trajectory output interval / ps|轨迹输出间隔 / ps
Checkpoint interval / wall-clock minutes|检查点保存间隔 / 实际分钟
HF / RESP CPU threads|HF／RESP 的 CPU 线程数
Enable MM/PBSA analysis (formal production window)|启用 MM/PBSA 分析（正式生产轨迹窗口）
PB window start / ns|PB 窗口起点 / ns
PB window end / ns|PB 窗口终点 / ns
PB sampling stride / saved frames|PB 采样间隔 / 已保存帧
PB solute dielectric|PB 溶质介电常数
PB solvent dielectric|PB 溶剂介电常数
PB membrane dielectric|PB 膜介电常数
PB pore treatment (poretype)|PB 孔道处理（poretype）
Orientation source or positioning rationale|取向来源或定位依据
I reviewed membrane orientation, receptor construct and candidate pose|我已复核膜取向、受体构建体及候选构象
Explicitly treat unqualified candidates as exploratory simulations|明确将未合格候选仅用于探索性模拟
Rebuild previously failed construction and preserve its evidence|重新构建此前失败的体系，并保留失败证据
Reason for rebuilding failed construction|重新构建失败体系的理由
Not applicable: one trajectory|不适用：仅一条轨迹
Potential energy / kJ mol⁻¹|势能 / kJ mol⁻¹
Pressure / bar|压力 / bar
Residue RMSF / Å|残基 RMSF / Å
Hover, tap, or use ← → to inspect recorded values.|悬停、点击或使用左右方向键查看记录值。
If every simulation phase is complete, starting this stage only verifies saved hashes, step counts and checkpoints, then analyzes on CPU. Incomplete or changed evidence is rejected; no new dynamics are launched by CPU finalization.|如果所有模拟阶段均已完成，再启动本阶段只会核验保存的哈希、步数和检查点，然后在 CPU 上分析。缺失或被改动的证据会被拒绝；CPU 收尾不会重新运行动力学。
Membrane orientation preview: wireframes represent layers around the center ±15 Å ; actual thickness depends on the selected lipid|膜取向预览：线框表示中心上下15 Å的参考层，实际膜厚取决于所选膜脂。
Preview membrane orientation|预览膜取向
Parameterize and build membrane system|参数化并构建膜体系
⑤ Equilibration, production and checkpoint recovery|⑤ 平衡、生产模拟与检查点恢复
GROMACS Run and resume|GROMACS 运行与续算
Built systems|已构建体系
Preview built membrane system|预览已构建膜体系
I reviewed system structure, candidate mapping, parameters and equilibration plan|我已复核体系结构、候选对应关系、参数和平衡计划
Use for GROMACS stage|用于 GROMACS 阶段
Start / Resume from checkpoint|启动／从检查点续算
Analyze completed production trajectory|分析已完成的生产轨迹
⑥ Trajectory and analysis plots|⑥ 轨迹与分析图
Trajectory and traceable analysis|轨迹与可追溯分析
Trajectory frame|轨迹帧
System|体系
No MD systems in this project.|当前项目还没有分子动力学体系。
No analysis yet. Run Analyze completed production trajectory first.|尚无分析结果。请先执行“分析已完成的生产轨迹”。
Core metric: protein-aligned ligand RMSD, 400–500 ns|核心指标：蛋白对齐后的配体 RMSD，400–500 ns
MM/PBSA (kcal/mol; entropy not included)|MM/PBSA（kcal/mol；不含熵项）
Full analysis and per-residue data|完整分析与逐残基数据
Export reproduction records|导出复现记录
Export this run|导出当前任务
Include raw trajectories and large binary artifacts|包含原始轨迹及大型二进制产物
Build and download archive|生成并下载归档
Download run records ZIP|下载任务记录 ZIP
⑦ Optional controls and trajectory comparison|⑦ 可选对照与轨迹比较
Optional controls and additional trajectories|可选对照与额外轨迹
Independent Python path (blank uses configured environment)|独立 Python 路径（留空使用已配置环境）
Run independent docking: 1DRF crystal ligand, three seeds|运行独立对接：1DRF 晶体配体、三个种子
Reassess archived redocking and formal qualification|复核归档重对接结果与正式资格
Compare peptide contacts, geometric controls and ranking ablation|比较肽接触、几何对照与排序消融
Build the candidate membrane system before creating repeats.|请先构建候选膜体系，再建立重复模拟。
Starting system for repeats|重复模拟的起始体系
Reviewed starting coordinates and velocity seed 17 for this optional additional trajectory|已复核额外轨迹的起始坐标及速度种子 17
Create an optional additional trajectory (seed 17)|创建可选额外轨迹（种子 17）
Use selected trajectories for GROMACS stage|将所选轨迹用于 GROMACS 阶段
Compare selected repeat trajectories and block statistics|比较所选重复轨迹与分块统计
Runtime environment and capability checks|运行环境与能力检查
Chemistry Python|化学计算 Python
Virtual screening Python|虚拟筛选 Python
Receptor preparation Python|受体准备 Python
PyMOL scene renderer Python|PyMOL 场景渲染 Python
Peptide2Mol Python|Peptide2Mol Python
REINVENT4 Executable|REINVENT4 可执行文件
REINVENT4 Python (optional; resolved from executable)|REINVENT4 Python（可选，可从可执行文件解析）
Official Vina 1.2.7 Executable|官方 Vina 1.2.7 可执行文件
Membrane construction / Analysis Python|膜构建／分析 Python
GROMACS Executable|GROMACS 可执行文件
Save environment settings|保存环境设置
Check saved environment before creating a run|创建任务前检查已保存环境
Check selected run and frozen settings|检查所选任务及冻结设置
Show latest deployment diagnostic report|显示最近部署诊断报告
Research configuration / MD / wet-lab handoff|科研配置／MD／湿实验交接
Derive Top N selection (reuse verified results)|派生 Top N 筛选任务（复用已核验结果）
Review and export wet-lab handoff|复核并导出湿实验交接
Scientific protocols|科学计算协议
Select a run to see its original identities.|选择任务以查看其原始版本身份。
Revise pre-docking evidence|修订对接前证据
Reviewer|复核人
Reason for this revision|本次修订原因
Current alerts, routes and existing review records|当前警示、路线及已有复核记录
Add an individual evidence review|添加单项证据复核
Candidate|候选分子
Select a candidate|选择候选分子
Structural alert|结构警示
Synthesis route|合成路线
Select evidence to review|选择待复核证据
Review date|复核日期
Evidence and chemical reasoning|证据及化学推理
I have checked the target identity, stereochemistry and reaction selectivity.|我已核查目标身份、立体化学及反应选择性。
Advanced review records (JSON)|高级复核记录（JSON）
New evidence review records (JSON array)|新增证据复核记录（JSON 数组）
No new reviews added. Saving can rerun unchanged evidence after a UI repair.|尚未添加复核；保存后可重新运行未改变的证据，用于界面修复后的恢复。
Add review record|添加复核记录
Save evidence revision|保存证据修订
Hard exclusions and incomplete synthesis routes remain blocked. Each review applies only to its recorded molecule and evidence.|硬性排除与不完整合成路线仍然阻断。每条复核仅适用于其记录的分子和证据。
Select a candidate and reviewable evidence, then enter reviewer, date and chemical reasoning.|请选择候选及可复核证据，并填写复核人、日期和化学推理。
Chemistry confirmation is required for a route review.|路线复核需要明确确认化学身份与选择性。
Evidence records must be a JSON array|证据记录必须是 JSON 数组
Opening or cancelling leaves results unchanged. Save preserves old results and marks the affected stages for rerun; it does not qualify any molecule.|打开或取消不会改变结果。保存会保留旧结果并将相关阶段标为待重跑，不会使任何分子自动合格。
Screening mode|筛选模式
Maximum molecules retained|最多保留分子数
Missing model results|缺失模型结果的处理
Enable structural alerts (disable only for reviewed research policies)|启用结构警示（仅在已复核研究策略下允许关闭）
PAINS alert action|PAINS 警示处理
Brenk alert action|Brenk 警示处理
ADMET-AI environment Python|ADMET-AI 环境 Python
AI inference device|AI 推理设备
AI batch size|AI 批量大小
AI CPU threads|AI 的 CPU 线程数
SA maximum / 1–10, higher is harder|SA 上限 / 1–10，越高越难合成
SCScore maximum / 1–5, higher is harder|SCScore 上限 / 1–5，越高越难合成
Official SCScore 1024bool JSON.GZ weights|官方 SCScore 1024bool JSON.GZ 权重
SCScore weight SHA256|SCScore 权重 SHA256
Maximum priority molecules for retrosynthesis|优先逆合成搜索的分子上限
Candidate screening|候选分子筛查
Decision and identity|决策与分子身份
Endpoint|终点指标
Prediction|预测值
Unit|单位
Review threshold|复核阈值
Status|状态
AI toxicity predictions|AI 毒性预测
Synthesis assessment|合成评估
All alerts, model provenance, routes and planning building blocks|全部警示、模型来源、路线及规划原料
Predictions support research decisions. Missing results require review or stop the stage. Computed synthesis routes still require experimental validation.|预测用于辅助科研判断；缺失结果需复核或停止阶段。计算合成路线仍需实验验证。
Route models, search time/depth and per-rule overrides remain editable in the pre-docking JSON field. A complete validated computed route is required.|路线模型、搜索时间／深度及逐规则设置可在对接前 JSON 中编辑；仍要求完整且经校验的计算路线。
balanced|平衡模式（balanced）
discovery|发现模式（discovery）
delivery|交付模式（delivery）
review|待复核（review）
abort|中止（abort）
warn|警告（warn）
exclude|排除（exclude）
auto|自动（auto）
cpu|CPU
gpu|GPU
cuda|CUDA
Module|模块
Job|作业
Saved jobs|已保存作业
Saved module job|已保存的模块作业
Select a saved job|选择已保存作业
Save input snapshot|保存输入快照
Frozen parameters and input hashes|冻结参数与输入哈希
Built system|已构建体系
Built MD system|已构建 MD 体系
Review rationale|复核依据
Start module|启动模块
Build membrane system|构建膜体系
Run / resume MD|运行／继续 MD
Analyze completed MD|分析已完成 MD
Stop job|停止作业
Execution history|执行历史
Artifacts|产物文件
Execution log|执行日志
Detailed result and evidence|详细结果与证据
Input saved; computation has not started|输入已保存，计算尚未启动
Resume prepared MD|继续已准备 MD
Checking service version…|正在检查服务版本…
MD: construct a membrane system|MD：构建膜体系
MD: run a prepared GROMACS input|MD：运行已准备的 GROMACS 输入
Sampling attempts|采样尝试次数
Reviewed scaffold SMILES with one [*:1] attachment|已复核的核心 SMILES，含一个 [*:1] 连接点
Pocket radius / angstrom|口袋半径 / Å
Box center / angstrom (x, y, z)|对接盒中心 / Å（x, y, z）
Box size / angstrom (x, y, z)|对接盒尺寸 / Å（x, y, z）
Receptor, ligand state and box review rationale|受体、配体状态及对接盒复核依据
Ligand selector, e.g. BEN or A:BEN1|配体选择器，例如 BEN 或 A:BEN1
Membrane center / angstrom (x, y, z)|膜中心 / Å（x, y, z）
Membrane normal (x, y, z)|膜法向量（x, y, z）
Membrane orientation source and review rationale|膜取向来源与复核依据
Lipid|膜脂
Production duration / ns (independent scope)|生产模拟时长 / ns（独立模块范围）
Equilibration duration / ns|平衡时长 / ns
GPU admission free MiB (0: idle only; positive: explicit shared admission, not a memory quota)|GPU 准入空闲显存 / MiB（0：仅空闲设备；正值：明确共享准入，非显存配额）
Execution device|执行设备
CPU threads|CPU 线程数
System, force field and equilibration review rationale|体系、力场及平衡过程复核依据
I understand the independent scope and have reviewed the supplied input.|我了解独立计算范围，并已复核所提供的输入。
I reviewed the built system, membrane orientation, ligand identity and force field.|我已复核所构建体系、膜取向、配体身份及力场。
Start any module with your own input. Each job keeps its input snapshot, settings, logs and downloadable results.|可使用自己的输入独立启动模块。每个作业保留输入快照、设置、日志和可下载结果。
Independent computation does not admit a candidate to the qualified research pipeline. Scientific screening rules remain active.|独立计算不会将候选自动纳入正式合格流程，科学筛选规则仍然生效。
Inspect system artifacts before starting MD. Downloads preserve the recorded files.|启动 MD 前请检查体系产物；下载会保留原记录文件。
Upload a protein/peptide complex and extract the pocket. No generation required.|上传蛋白／肽复合物并提取口袋，无需先运行分子生成。
Upload an already prepared pocket PDB. Uses the pinned real model and counts actual attempts.|上传已准备的口袋 PDB；使用固定版本的真实模型，并记录实际尝试次数。
Supply an explicit scaffold; no Peptide2Mol output is required.|提供明确核心，无需 Peptide2Mol 输出。
Upload a molecule library. Existing rules and exclusions remain active.|上传分子库；已有规则和排除条件仍然生效。
Upload a molecule library. Runs both strict risk and availability gates, including synthesis-route evidence.|上传分子库；执行风险和可得性两项严格门禁，包括合成路线证据。
Upload one ligand and receptor. Recomputes both strict pre-docking gates before Vina; rejected candidates are not docked.|上传一个配体及受体；Vina 前重新执行两项严格前筛，被排除的候选不进行对接。
Fixed public 1DRF/FOL reference with three seeds. Produces reference evidence, never candidate qualification.|使用固定公开 1DRF／FOL 对照和三个种子，仅生成对照证据，不授予候选资格。
Upload receptor and scored poses in the same coordinate frame. Runs the generic screening protocol; missing evidence stays missing.|上传同一坐标系内的受体和带分数构象；运行通用筛选协议，不补造缺失证据。
Upload a complex and optional ligand chemical template. Calculates interactions without prior docking.|上传复合物及可选配体化学模板；无需先对接即可计算相互作用。
Upload receptor and ligand directly. Build, inspect artifacts, review the system, then run and analyze with the existing MD engine.|直接上传受体与配体；构建并检查产物、复核体系，再用现有 MD 引擎运行和分析。
Upload a self-contained production TPR. Runs its recorded duration and verifies final step, checkpoint and completion; interrupted runs can resume.|上传自包含生产 TPR；按其记录时长运行，核查终步、检查点及完成状态，中断后可续算。
Strict pre-docking screening did not pass. No docking was started.|严格对接前筛查未通过，尚未启动对接。
No usable molecules were produced. Execution finished; output acceptance has not passed.|没有产生可用分子。执行已结束，但输出验收未通过。
Generated molecules proceed to screening and candidate review.|生成分子将继续进行筛选与候选复核。
Could not read input file|无法读取输入文件
Each file must be <= 64 MiB|每个文件不得超过 64 MiB
PDB Maximum 8 MB|PDB 文件最大 8 MB
CSV maximum 8 MB|CSV 文件最大 8 MB
Maximum input file size 8 MB|输入文件最大 8 MB
Wait for input uploads to finish|请等待输入文件上传完成
External molecules require a CSV file with a smiles column|外部分子需提供含 smiles 列的 CSV 文件
CSV requires one exact smiles column and unique column names|CSV 必须有且仅有一个精确命名为 smiles 的列，且列名不能重复
CSV row column count does not match its header|CSV 数据行列数与表头不一致
CSV contains an empty smiles field|CSV 中含空的 smiles 字段
CSV contains no molecule rows|CSV 中没有分子数据行
Service unavailable. Reconnect before creating a run.|服务暂不可用，请重新连接后再创建任务。
Reconnect to load modules and research runs.|请重新连接以加载模块与科研任务。
Frontend and service versions are not verified to match. Reload the page or deploy matching files before saving or starting computation.|尚未确认前后端版本一致；保存或启动前请刷新页面或部署匹配版本。
Service version is not verified. Refresh the page before starting or saving a job.|服务版本尚未核验；启动或保存前请刷新页面。
Service version unavailable. Refresh before submitting or starting jobs.|无法读取服务版本；提交或启动前请刷新。
Service version changed. Reload this page or deploy matching frontend and backend files before submitting jobs.|服务版本已变化；提交任务前请刷新页面或部署匹配的前后端。
Service version changed. Reload the page or deploy matching frontend and backend files before submitting jobs.|服务版本已变化；提交任务前请刷新页面或部署匹配的前后端。
Compute resource occupied. This request has not been queued. Wait for the active task to finish, refresh, then start again.|计算资源被占用，本请求未排队。请等待当前任务结束，刷新后重新启动。
Server busy. This request has not been queued. Wait for the active task to finish, then start again.|服务器忙，本请求未排队。请等待当前任务结束后重新启动。
Compute resource occupied. No new job will start automatically. Refresh or wait for availability, then start the job.|计算资源被占用，新作业不会自动启动。请刷新或等待资源可用后再启动。
Create frozen research task (no computation starts yet)?|创建冻结配置的科研任务？（此时不会启动计算）
Run this stage with the frozen research plan?|按冻结科研计划运行当前阶段？
Start this stage with frozen configuration?|按冻结配置启动当前阶段？
Selection changes JSON. Creates a new task; original is immutable.|筛选变更 JSON：将创建新任务，原任务保持不变。
This stage uses the structure and chain settings saved when the run was created.|当前阶段使用创建任务时保存的结构和链设置。
License and scope|许可与适用范围
← Return to workbench|← 返回工作台
The standard license text is unchanged. See scope below for third-party and existing-grant exceptions.|下方标准许可证原文保持不变；第三方组件及已有授权例外请见适用范围。
Yuanhe Bio / Research workbench|元核生物／科研工作台
Yuanhe SUDO / Research workbench|元核生物 SUDO／科研工作台
Yuanhe Bio Platform · System & Versions|元核生物平台 · 系统与版本
I reviewed the receptor, termini,pH assumptions and box coverage|我已复核受体、末端、pH 假设及对接盒覆盖范围
Wait for receptor preparation, then reopen this wizard|请等待受体准备完成，然后重新打开此向导
Orange wireframe: docking box; cyan: receptor; violet: reference peptide|橙色线框：对接盒；青色：受体；紫色：参考肽
Box adjusted; save review to apply|对接盒已调整；保存复核后应用
Select core atoms to preserve|选择要保留的核心原子
Select key atoms that must be retained. The core also automatically retains the complete ring/linker framework and shortest paths to selected atoms. Indices follow the actual SDF heavy-atom order. LibInvent requires exactly one attachment boundary; record the rationale.|选择必须保留的关键原子；核心算法还会自动保留全部环／连接骨架，以及连接关键原子的最短路径。索引遵循实际 SDF 重原子顺序。LibInvent 只接受一个连接边界，请记录理由。
First complete Peptide2Mol Generate|请先完成 Peptide2Mol 分子生成
Seed|种子分子
MurJ Small-molecule inhibitor design|MurJ 小分子抑制剂设计
Workflow steps|工作流步骤
Layout preview|布局预览
Unconnected stages use actual scaffolds from step 2 as layout placeholders only|未接通的阶段仅使用第 2 步真实核心作为布局占位
This page requires JavaScript.|此页面需要启用 JavaScript。
This console requires JavaScript.|此控制台需要启用 JavaScript。
Original generation, docking and screening outputs are hash-verified. Exploratory MD does not change formal qualification.|原始生成、对接及筛选输出均经过哈希核验；探索性 MD 不会改变正式资格。
Available after complex preparation, including while molecular generation is running. CPU preparation has an independent slot; review and apply the result before docking. Construct and existing heavy-atom coordinates are preserved; protonation, artificial termini and new side chains require review.|复合物准备后即可使用，也可与分子生成同时进行。CPU 准备使用独立资源位；对接前需复核并应用结果。保留构建体及现有重原子坐标，质子化、人工末端及新增侧链均需复核。
Quick screening skips multiseed redocking. Redocking trials and/full screening retain strict qualification rules; preliminary and qualified candidates are counted separately.|快速筛选跳过多种子重对接；重对接试运行及完整筛选保留严格资格规则，初步候选与合格候选分别计数。
Uses Amber14/Lipid17 + GAFF2 / HF-RESP to construct an idealized single-lipid bilayer. Pure POPE/POPC does not represent a complete bacterial membrane. Preview and review orientation first; the default Z direction is not a validated membrane orientation.|使用 Amber14/Lipid17 + GAFF2／HF-RESP 构建理想化单一膜脂双层。纯 POPE／POPC 不代表完整细菌膜。请先预览并复核取向，默认 Z 方向不是已验证膜取向。
One 500 ns trajectory; core report: ligand heavy-atom RMSD after protein alignment, 400–500 ns mean and sample SD. PB uses the same window; entropy is not included.|正式方案为一条 500 ns 轨迹；核心报告采用蛋白对齐后的配体重原子 RMSD，统计 400–500 ns 的均值及样本标准差。PB 使用相同窗口，不包含熵项。
MM/PBSA is enabled and requires a complete formal production trajectory of at least 500 ns, reviewed membrane geometry and a valid sampling window.|已启用 MM/PBSA：需要至少 500 ns 的完整正式生产轨迹、已复核膜几何及有效采样窗口。
MM/PBSA is explicitly disabled for this system. Trajectory analysis remains available; short runs cannot provide the formal 400–500 ns statistics or PB energies.|当前体系已明确关闭 MM/PBSA，仍可分析轨迹；短运行无法提供正式 400–500 ns 统计或 PB 能量。
Formal MM/PBSA requires at least 500 ns. For a short engineering run, explicitly disable MM/PBSA; formal trajectory statistics remain unavailable.|正式 MM/PBSA 需要至少 500 ns。短程工程运行需明确关闭 MM/PBSA，正式轨迹统计仍不可用。
Execute minimization,NVT, two restrained NPT stages and unrestrained production in sequence. Input hash changes block resume; a checkpoint is required after cancellation.|依次执行能量最小化、NVT、两个受限 NPT 阶段及无约束生产模拟。输入哈希变化会阻止续算；取消后需要检查点才能恢复。
Includes inputs, frozen parameters, reviews, logs and analysis. Large trajectories are excluded unless requested. Active runs cannot be exported.|包含输入、冻结参数、复核、日志及分析。除非明确勾选，否则不含大型轨迹；运行中的任务不能导出。
The standard workflow uses one trajectory from steps ④–⑥. These controls and additional independent trajectories support further analysis; assess activity experimentally and convergence with trajectory diagnostics.|标准流程使用步骤 ④–⑥ 的一条轨迹。对照及额外独立轨迹用于进一步分析；活性需要实验评估，收敛需要轨迹诊断。
After installation, select executable paths and save. New runs use these settings; existing runs remain frozen. Diagnostics do not run the target experiment.|安装后选择可执行文件路径并保存；新任务使用这些设置，已有任务仍保持冻结。环境诊断不会运行目标实验。
Dependency installation and service restarts are managed by the administrator. Use deployment/WORKBENCH_DEPLOYMENT.md for the complete installation.|依赖安装与服务重启由管理员处理，完整安装说明见 deployment/WORKBENCH_DEPLOYMENT.md。
Save path edits before checking. This checks dependencies, model hashes, configured supply evidence and GPU runtime availability; it does not validate scientific results.|检查前请保存路径修改。本检查覆盖依赖、模型哈希、配置的供应证据及 GPU 运行环境，不验证科研结果。
Code and model availability do not establish real computational acceptance. Historical scaffolds are not counted as model outputs.|代码及模型可用不等于实际计算验收通过；历史核心不会计入模型输出。
`.trim().split('\n').map(line => { const split=line.indexOf('|');return [line.slice(0,split),line.slice(split+1)]; }));
  catalog['Independent modules | Yuanhe Bio']='独立模块｜元核生物';
  catalog['Independent modules | Yuanhe SUDO']='独立模块｜元核生物 SUDO';
  catalog['Academic blind benchmarks | Yuanhe SUDO']='学术盲测｜元核生物 SUDO';
  // Stage descriptions and report headings only; records and machine values stay unchanged.
  Object.assign(catalog, {
    'Separate protein and peptide; retain full receptor and local pocket':'分离蛋白与肽，保留完整受体及局部口袋',
    'Real model sampling and chemistry checks':'真实模型采样与化学结构检查',
    'Expand candidate molecules after core review':'复核核心后扩展候选分子',
    'Structure standardization and deduplication; rule matching, exclusion and human review':'结构标准化与去重；规则匹配、排除及人工复核',
    'AI toxicity, SA and SCScore, bounded retrosynthesis and diversity ranking':'AI 毒性预测、SA 与 SCScore、限定预算的逆合成搜索及多样性排序',
    'AI toxicity, SA and SCScore, bounded retrosynthesis, and diversity ranking':'AI 毒性预测、SA 与 SCScore、限定预算的逆合成搜索及多样性排序',
    'AutoDock Vina batch docking':'AutoDock Vina 批量对接',
    'CPU · affinity / kcal mol-1 · lower is better':'CPU · Vina 对接评分 / kcal mol-1 · 越低越优（不等于实验亲和力）',
    'Quality control, binding-mode and diversity screening':'质量控制、结合模式与多样性筛选',
    'Membrane minimization, equilibration, production and trajectory analysis':'膜体系能量最小化、平衡、生产模拟及轨迹分析',
    'stage':'阶段（stage）',
    'Stage':'阶段',
    'substage':'子阶段（substage）',
    'added_atom_refinement':'新增原子局部优化检查（added_atom_refinement）',
    'meeko_check':'Meeko 受体转换检查（meeko_check）',
    'sidechain_rebuild':'侧链重建记录（sidechain_rebuild）',
    'hydrogen_geometry':'氢原子几何检查（hydrogen_geometry）',
    'hydrogen_forcefield':'加氢力场（hydrogen_forcefield）'
  });

  const keys={version:'配置版本',profile:'运行档位',peptide_attempts:'Peptide2Mol 尝试次数',core_limit:'核心数量上限',reinvent_attempts:'REINVENT 尝试次数',generated_unique_limit:'生成唯一分子上限',external_limit:'外部分子上限',initial_limit:'初筛上限',refine_limit:'精筛上限',review_limit:'复核上限',md_limit:'MD 候选上限',md_production_ns:'MD 生产时长 / ns',md_replicas:'每候选轨迹数',md_concurrency:'MD 并发数',wetlab_min:'湿实验交接数量下限',wetlab_max:'湿实验交接数量上限',generation_workers:'生成进程数',reinvent_device:'REINVENT 设备',vina_workers:'Vina 并发数',vina_cpu:'每个 Vina 的 CPU 线程',vina_thread_budget:'Vina 总线程预算',initial:'初筛设置',refine:'精筛设置',selection_mode:'选择方式',risk_rules:'风险规则',risk_rules_review:'风险规则复核',receptor_ensemble:'受体集合',disk_reserve_gb:'磁盘保留空间 / GB',estimated_md_gb_per_candidate:'每候选预估 MD 空间 / GB',predocking:'对接前筛查配置',ligand_states:'配体状态',md_task_timeout_seconds:'MD 任务超时 / 秒',external_library:'外部分子库',peptide_gpu_memory_mib:'Peptide GPU 分配上限 / MiB',md_gpu_min_free_mib:'MD 准入空闲显存 / MiB',compound_id:'化合物 ID',molecule_id:'分子 ID',pose_id:'构象 ID',smiles:'SMILES',decision:'决策',labels:'标签',status_labels:'状态标签',severity:'严重程度',reason:'原因',qualification:'资格状态',tier:'层级',evidence_score:'证据分数',status:'状态',connectivity:'连通性',topology:'拓扑',fragmentation:'片段处理'};
  Object.entries(keys).forEach(([key,label])=>catalog[key]=label+'（'+key+'）');
  const status={pending:'尚未运行',running:'运行中',completed:'已完成',failed:'失败',blocked:'已阻断',cancelled:'已停止',interrupted:'已中断',built:'已构建',building:'构建中',queued:'已排队',unverified:'尚未验证',not_run:'未运行',available:'可用'};
  const action={run:'运行',build:'构建',analyze:'分析',receptor:'受体准备',md_build:'膜体系构建',md_run:'MD 运行',md_analyze:'轨迹分析',md_extend:'延长轨迹',environment:'环境检查'};
  const patterns=[
    [/^Download handoff \((\d+) ready\)$/,m=>`下载交接包（已就绪 ${m[1]} 个候选）`],
    [/^Atom (\d+) ([A-Z][a-z]?|\*)$/,m=>`原子 ${m[1]}（${m[2]}）`],
    [/^(MD_[A-Za-z0-9_-]+ · \+[\d.e+-]+ ns) · (running|completed|failed|interrupted|cancelled|blocked) · ([a-f0-9]{24})$/,m=>`${m[1]} · ${status[m[2]]} · ${m[3]}`],
    [/^seed yields (\d+) attachment points; expected 1-1$/,m=>`该选择有 ${m[1]} 个连接点，LibInvent 需要恰好 1 个。`],
    [/^(.+) · Current substage:(.+)$/,m=>`${catalog[m[1]]||m[1]} · 当前子阶段：${m[2]}`],

    [/^(\d+) \/ (\d+) stages$/,m=>`${m[1]} / ${m[2]} 个阶段`],
    [/^(Center|Side lengths) ([XYZ]) \/ Å$/,m=>`${m[1]==='Center'?'中心':'边长'} ${m[2]} / Å`],
    [/^Membrane (center|normal) ([XYZ])( \/ Å)?$/,m=>`膜${m[1]==='center'?'中心':'法向量'} ${m[2]}${m[3]||''}`],
    [/^Predict (AMES|hERG|DILI|LD50_Zhu)$/,m=>`预测 ${m[1]}`],
    [/^(AMES|hERG|DILI|LD50_Zhu) review threshold(.*)$/,m=>`${m[1]} 复核阈值${m[2].replace('probability','概率')}`],
    [/^(\d+) review record\(s\) ready to submit\.$/,m=>`${m[1]} 条复核记录待提交。`],
    [/^Selected:([\d, ]*)$/,m=>`已选原子：${m[1]}`],
    [/^(.+) · Settings$/,m=>`${catalog[m[1]]||m[1]} · 设置`],
    [/^(run|build|analyze): (pending|running|completed|failed|blocked|cancelled|interrupted)$/,m=>`${action[m[1]]}：${status[m[2]]}（${m[2]}）`],
    [/^(receptor|md_build|md_run|md_analyze|md_extend|environment) · (\w+) · (.+)$/,m=>`${action[m[1]]} · ${status[m[2]]||m[2]} · ${m[3]}`],
    [/^Executing: (.+)$/,m=>'正在执行：'+m[1].split(', ').map(v=>action[v]||v).join('、')],
    [/^Platform ([^ ]+) · Source (.+)$/,m=>`平台 ${m[1]} · 源码 ${m[2].replace(' · Local changes',' · 有本地修改')}`],
    [/^(\w+) · (Molecular Generation|Molecular Docking|Virtual Screening|Interaction Analysis|Molecular Dynamics|Research Workbench) · (.+)$/,m=>`${m[1]} · ${{'Molecular Generation':'分子生成','Molecular Docking':'分子对接','Virtual Screening':'虚拟筛选','Interaction Analysis':'相互作用分析','Molecular Dynamics':'分子动力学','Research Workbench':'科研工作台'}[m[2]]} · ${{'Needs Validation':'待验证','Available':'可用','Planned':'规划中'}[m[3]]||m[3]}`],
    [/^(complex|pocket|library|receptor|ligand|poses|template|production)( input| \(.+\))$/,m=>`${{complex:'复合物',pocket:'口袋',library:'分子库',receptor:'受体',ligand:'配体',poses:'构象',template:'化学模板',production:'生产模拟'}[m[1]]}${m[2].replace(' input','输入').replace(', optional','，可选')}`],
    [/^Malformed CSV: (.+)$/s,m=>`CSV 格式错误：${m[1]}`],
    [/^(.+) · (\d+) rows · File saved; chemistry will be screened$/,m=>`${m[1]} · ${m[2]} 行 · 文件已保存，化学结构将在筛查阶段检查`],
    [/^(.+) · Input snapshot saved$/,m=>`${m[1]} · 输入快照已保存`],
    [/^Deployment readiness: (.+)$/,m=>`部署就绪状态：${status[m[1]]||m[1]}`],
    [/^Actual sampling attempts: (\d+) · Valid molecules: ([^ ]+) · Unique molecules: ([^ ]+)$/,m=>`实际采样次数：${m[1]} · 有效分子：${m[2]} · 唯一分子：${m[3]}`],
    [/^Final step: (\d+) · Final time: (.+) ps · Checkpoint and trajectory verified$/,m=>`最终步数：${m[1]} · 最终时间：${m[2]} ps · 检查点及轨迹已核验`],
  ];
  let language='zh';
  try {language=localStorage.getItem('yuanhe.ui.language')==='en'?'en':'zh';} catch {}
  function translated(text) {
    if(language==='en'||typeof text!=='string')return text;
    const trimmed=text.trim();if(!trimmed)return text;
    let value=catalog[trimmed];
    if(value===undefined)for(const [pattern,render]of patterns){const match=trimmed.match(pattern);if(match){value=render(match);break;}}
    return value===undefined?text:text.slice(0,text.indexOf(trimmed))+value+text.slice(text.indexOf(trimmed)+trimmed.length);
  }
  // Native dialogs retain JSON/paths and user-entered defaults unchanged.
  function dialogText(value){const s=String(value);const index=s.indexOf('\n');return index<0?translated(s):translated(s.slice(0,index))+s.slice(index);}
  for(const name of ['confirm','alert','prompt']){const original=window[name].bind(window);window[name]=(message,...rest)=>original(dialogText(message),...rest);}
  const texts=new WeakMap(),attributes=new WeakMap();
  const excluded='script,style,pre,code,textarea,svg,canvas,td,#tableBody,[data-i18n="off"],[contenteditable="true"]';
  const errorAreas='#error,#moduleError,.tool-error,#formError,#settingsError,#evidenceRevisionError';
  function textNode(node){
    const parent=node.parentElement;if(!parent||parent.closest(excluded))return;
    let record=texts.get(node);
    if(!record||node.nodeValue!==record.display)record={original:node.nodeValue};
    let value=translated(record.original);
    if(language==='zh'&&value===record.original&&/[A-Za-z]/.test(value)&&parent.closest(errorAreas)&&value.trim())value='操作未完成，请检查以下原始错误信息：\n'+value;
    record.display=value;texts.set(node,record);if(node.nodeValue!==value)node.nodeValue=value;
  }
  function elementAttributes(element){
    if(element.closest(excluded)&&!element.matches('svg .core-hit[aria-label]'))return;
    // An option without a value attribute derives its machine value from text.
    // Freeze the existing value before translating its visible caption.
    if(element.tagName==='OPTION'&&!element.hasAttribute('value'))element.setAttribute('value',element.value);
    let records=attributes.get(element);if(!records){records={};attributes.set(element,records);}
    for(const name of ['aria-label','placeholder','title']){
      if(!element.hasAttribute(name))continue;const current=element.getAttribute(name);
      let record=records[name];if(!record||current!==record.display)record={original:current};
      const value=translated(record.original);record.display=value;records[name]=record;
      if(current!==value)element.setAttribute(name,value);
    }
  }
  function scan(root){
    if(root.nodeType===Node.TEXT_NODE){textNode(root);return;}
    if(root.nodeType!==Node.ELEMENT_NODE)return;
    elementAttributes(root);
    const walker=document.createTreeWalker(root,NodeFilter.SHOW_ELEMENT|NodeFilter.SHOW_TEXT);
    let node;while((node=walker.nextNode())){if(node.nodeType===Node.TEXT_NODE)textNode(node);else elementAttributes(node);}
  }
  let observer;
  function apply(root){observer?.disconnect();try{scan(root);document.documentElement.lang=language==='zh'?'zh-CN':'en';}finally{observer?.observe(document.body,{subtree:true,childList:true,characterData:true,attributes:true,attributeFilter:['aria-label','placeholder','title']});}}
  function boot(){
    const toggle=document.createElement('button');toggle.type='button';toggle.id='languageToggle';toggle.dataset.i18n='off';toggle.textContent=language==='zh'?'English':'中文';toggle.setAttribute('aria-label','切换界面语言 / Switch interface language');
    const headerActions=document.querySelector('header .header-right');
    if(headerActions)toggle.className='subtle';
    else toggle.style.cssText='position:fixed;right:18px;bottom:18px;z-index:1000;padding:8px 14px;border:1px solid #48786e;border-radius:8px;background:#163a33;color:#fff;font:14px system-ui;cursor:pointer';
    toggle.onclick=()=>{language=language==='zh'?'en':'zh';try{localStorage.setItem('yuanhe.ui.language',language);}catch{}toggle.textContent=language==='zh'?'English':'中文';apply(document.body);};
    (headerActions||document.body).append(toggle);apply(document.body);
    observer=new MutationObserver(records=>{
      const roots=new Set();for(const record of records){if(record.type==='childList')record.addedNodes.forEach(n=>roots.add(n));else roots.add(record.target);}
      observer.disconnect();try{for(const root of roots)if(root.isConnected)scan(root);}finally{observer.observe(document.body,{subtree:true,childList:true,characterData:true,attributes:true,attributeFilter:['aria-label','placeholder','title']});}
    });
    observer.observe(document.body,{subtree:true,childList:true,characterData:true,attributes:true,attributeFilter:['aria-label','placeholder','title']});
  }
  if(document.readyState==='loading')document.addEventListener('DOMContentLoaded',boot,{once:true});else boot();
  // Exposed only for presentation tests; never changes task configuration.
  window.YuanheUITranslation={translate:translated,dialogText,get language(){return language;}};
})();
