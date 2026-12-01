# SUDO 作业版：独立网页部署

本仓库是 `lzylumos-sudo/yuanhe-bio-workflow`。元核科研工作台的网页和后端均随仓库提供。当前电脑的独立 WSL 实例监听 8877，最终计算也可部署到另一台 Linux x86_64 GPU 服务器。

## 在这台 Windows 电脑打开工作台

双击 `deployment/open_sudo_workbench.cmd`。启动器唤起 WSL 中的独立服务，等待后端就绪，然后在默认浏览器打开元核科研工作台首页。再次双击可以回到同一实例，已有任务可在任务列表中选择。

同样采用 `~/YuanheHomework/source` 布局的新部署，可在安装依赖并配置好运行环境后，由管理员在对应的 WSL 用户下安装服务。

```bash
mkdir -p ~/.config/systemd/user
install -m 0644 ~/YuanheHomework/source/deployment/yuanhe-sudo-workbench.service ~/.config/systemd/user/
systemctl --user daemon-reload
systemctl --user enable --now yuanhe-sudo-workbench.service
```

启动器默认使用 Ubuntu-22.04。部署到其他 WSL 发行版时，可以通过 `YUANHE_WSL_DISTRO` 指定名称。服务中的备份目录和科研原始数据都应放在持久存储上。

## 在新服务器安装

1. 解压本次完整源码到独立目录，例如 `/srv/yuanhe-homework/source`。不要覆盖另一套正在运行的源码、数据库或轨迹。
2. 按 `deployment/WORKBENCH_DEPLOYMENT.md` 恢复固定版本的 Peptide2Mol/REINVENT4 上游源码与权重。检查清单内哈希；源码包不包含模型权重和本机环境。
3. 为该服务器创建独立运行前缀，例如 `/srv/yuanhe-homework/runtime`。依次使用现有安装器的 `runtime`、`renderer`、`peptide`、`reinvent`、`synthesis`、`vina` 步骤安装。安装器各步骤会保留日志，失败后应处理原因，不继续套用部分安装目录。
4. 安装适配服务器 GPU 的 CUDA GROMACS，设置 `YUANHE_GMX` 为实际二进制路径，再执行 `configure` 生成本机 `deployment/runtime.json`。不要复制本次验收中的 `/home/lzy/...` 环境路径到另一台机器。
5. 使用安装指南的 `check` 步骤检查环境。运行环境检查不等同于模型或科学流程验收。

示例启动命令：

```bash
cd /srv/yuanhe-homework/source
bash start_linux.sh --host 127.0.0.1 --port 8777
```

从自己的电脑访问服务器网页，可建立 SSH 隧道：

```bash
ssh -N -L 8877:127.0.0.1:8777 USER@SERVER
```

然后打开 `http://127.0.0.1:8877/`。需长期运行时，由服务器管理员将上述启动命令纳入现有服务管理，工作目录固定为该源码目录。不要在任务或轨迹仍运行时替换源码、更新依赖或重启服务。

## 只用网页进行研究操作

- 页面默认中文，可切换 English；工具名、参数机器键、原始日志、分子数据和 JSON 保留原意。
- 新建任务时上传复合物 PDB；可同时上传含 `smiles` 列的外部分子 CSV。界面显示保存路径与行数，创建任务时冻结文件哈希。外部分子与模型生成结果分别记录。
- 配置链、残基范围、采样预算和计算资源后保存。保存任务本身不会启动模型。
- 在“候选分子来源”中选择模型生成、仅用上传库，或同时使用两者。仅用上传库时，工作台列出从结构准备到 MD 的六个阶段。混合流程会检查两个生成阶段的完成记录。
- 可在“计算规模”中选短流程验收，查看并调整采样数量和每体系的生产时长；正式计算使用项目实际预算。每个阶段卡片给出下一个操作及相应工具入口。
- 按阶段启动计算，使用引导工具复核受体、分子核心、对接盒及膜体系。缺口造成的异常连接默认阻断；探索性片段假设必须明确勾选并留痕。
- 在风险和前筛阶段查看警示及证据；个别人工复核必须说明真实依据，不能把未知结果改成通过。
- 短程 MD 可显式关闭可选 MM/PBSA；正式分析窗口、科研门禁和候选资格不因短测试改变。
- 通过界面查看结果、下载复现记录和轨迹；重启或失败后保留原始文件，不覆盖旧任务伪造成功。
- 完成 MD 后打开“复核并导出湿实验交接”。可直接导出待审清单，或逐个查看该候选的证据、填写复核人、日期和不确定性后提交。界面提供 ZIP 交接包及单独的 JSON 清单。探索性候选须保留其资格标记。

## 环境与数据边界

`deployment/runtime.json` 是服务器本地配置，不随源代码提交。`inputs/`、`data/predocking_cache/`、`00_workbench/workflow_runs/`、`00_workbench/module_jobs/` 均属于本部署的数据，不与 BLIP 公司实例共用。

模型运行可能得到零个有效分子；这应保留为真实结果。公开对照只用于检查工程链路，不能冒充生成候选。验收结果以交付证据中的精确版本、输入、预算和状态为准；远端服务器在实际安装验收前仍属未验证。
