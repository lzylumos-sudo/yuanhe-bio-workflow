# 5080 台上演示手册

更新时间：2026-12-26 21:30（Asia/Shanghai）  
主机：`gpu`（Tailscale，`lzy5080`） · RTX 5080 16GB  
**演示主站：8777**（正式源码 `/home/lizy/yuanhe-bio-course`）

---

## 1. 演示前 10 分钟检查

在 Mac 的「终端」运行（只读健康检查）：

```bash
ssh gpu 'curl -s http://127.0.0.1:8777/api/health'
```

看到 `{"ok": true, "version": "0.11.0-dev.4"}` 就正常。  
如果失败：

1. 确认 **Tailscale 开着**；
2. 试 `ssh gpu hostname`，应输出 `lzy5080`；
3. 打开 `8778`（同一份代码、第二个服务实例）：
   `ssh -N -L 18778:127.0.0.1:8778 gpu`，然后浏览器开 `http://127.0.0.1:18778/`。

> 当前 `gpu-lan` 的 10.171.172.146 不通；用 Tailscale 的 `gpu` 别名。  
> 若在校园网恢复了 LAN 路由，可以把下面命令里的 `gpu` 换成 `gpu-lan`。

---

## 2. 一键打开（推荐）

双击本目录的：

**`03_打开5080演示.command`**

它会：

- 在本地开 `127.0.0.1:18777 → 5080:8777` 的 SSH 隧道；
- 等 `/api/health` 通过后自动打开浏览器；
- **保持终端窗口打开**，演示结束后按 `Ctrl-C` 或关窗口（隧道随之关闭）。

浏览器打开后：

- 主页面：`http://127.0.0.1:18777/`
- 独立模块页：`http://127.0.0.1:18777/modules.html`

> 这个脚本默认走 `gpu`。`YUANHE_REMOTE_PORT=8778 ./03_打开5080演示.command` 可切到 8778 备用端口（如果临时用终端执行）。

---

## 3. 台上演示顺序（约 3 分钟）

**不要现场从零跑完整的 500 ns / GEN 管线。** 展示已完成的真实运行更可靠。

### ① 主页面：6 模块 Available
打开 `http://127.0.0.1:18777/`，先展示六个模块状态：

GEN · DOCK · SCREEN · INTERACT · MD · WORKBENCH — 全部 **Available**

说一句：

> “这些不是漂亮的图标：我们在 5080 上把每个模块和整条链路都实际跑过；测试通过，状态才是 Available。”

### ② 独立模块页：已完成的任务
点 **Independent modules**（或直接打开 `/modules.html`），在 job 列表里选这些：

| 展示主题 | job ID |
|---|---|
| MD（最推荐） | `MOD-1089fb3535d943319647e469aced4fc0` |
| Vina docking | `MOD-b46ce0ac8e8d42879e8152dbd9b5fef3` |
| ZVSS screening（Vina docked poses） | `MOD-6a15a8be7fec48928082811edcf8d940` |
| availability / risk / synthesis | `MOD-004ad97eca9240398436fa25376517aa` |
| interaction | `MOD-a0ca83bfc3fd47b3ae4622859c17c4c2` |
| reinvent4 | `MOD-226d1dfe83cb4e3b94c165ea726c97e7` |
| peptide2mol | `MOD-bfe9c073584c4c26b2cf14e2244da418` |

**MD job**：展示 `run`/`analyze` completed、系统 `MD_8a5c93472761` completed、11 帧、`finite_trajectory=true`、checkpoint continuity passed；可翻到 analysis panel。
**Vina**：AutoDock Vina 1.2.7，9 个 poses，best −5.145 kcal/mol。
**ZVSS**：9/9 pose QA passed，1 个 compound，tier B，evidence_score 0.5。
**availability**：1/1 通过，toxicity + retrosynthesis + risk 都实际运行。

> 这些是 independent module jobs；`candidate_qualified=false`，不进入 qualified research admission。

### ③ 可选：完整 full-line 研究 run（8779）
若要展示一条完整 run 的阶段页面：

```bash
ssh -N -L 18779:127.0.0.1:8779 gpu
```

然后打开 `http://127.0.0.1:18779/`，选择 run：

`YH-20261226-41f6172b86b74eeeba0017f776d5fac5`

当前状态（今日 13:15 UTC 复核）：

- `prepare` completed
- `peptide2mol` completed
- `reinvent4` completed
- `risk` completed
- `availability` pending
- `docking` / `screening` / `gromacs` pending

**说明**：8779 是 `-gen` 副本，不是 8777 的主站；这个 run 是另一条 full-line 工程验证，**不要把它说成已经跑完全部阶段**。  
不想解释这些的话，不打开 8779，用 8777 即可。

---

## 4. 常见的现场问题

| 症状 | 处理 |
|---|---|
| `curl` 连不上 8777 | 查 Tailscale → `ssh gpu` → `/api/health`；再试 8778；最后退回 PPT 截图 |
| 隧道失败：`Address already in use` | 可能已有隧道：直接打开 `http://127.0.0.1:18777/`；或换本地端口（手工 `ssh -N -L 18776:127.0.0.1:8777 gpu`） |
| SSH 密码/密钥问题 | 使用本机已有 `~/.ssh/config` 的 `gpu` 别名；不要在这里重建密钥 |
| 页面加载慢 | 先在演示前预热一次，保持浏览器标签打开 |
| 老师问“能现场跑一下吗？” | 演示一个已完成 job 的页面；现场只说明“完整 peptide2mol 20 次采样约 20 分钟、500 ns MD 更长”，不现场跑 |
| 需要回退 | 直接切回 PPT；关键结果图在 `validation/gpu_evidence_20261226/` |

---

## 5. 备用：不用网络也能讲

- PPT 中已包含所有核心图。
- 本包 `yuanhe-bio-course/validation/gpu_evidence_20261226/` 内有：
  - `md_8a5c93472761_analysis_panels.png`
  - `gpu_make_test.log`
  - `peptide2mol_result.json`、`reinvent4_budget20_result.json`
  - `docking_result.json`、`screening_docked_result.json`、`interaction_result.json`
  - `availability_result.json`
  - `md_8a5c93472761_summary.json`

**兜底方案**：开一个本地 Finder/Preview 窗口，预先打开这些文件；网络完全不可用时也能接着讲。

---

## 6. 演示后

- 在跑脚本的终端按 `Ctrl-C` 关隧道。
- 如果只用了浏览器没开脚本，可不操作（隧道会自动随 ssh 退出）。
- 不要把 5080 的 8777 暴露到公网；它是单用户研究 workbench，没有账号/权限系统。
