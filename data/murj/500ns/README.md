# 前四个小分子 MD 数据（每个 500 ns，2026-11-17 导出）

## 总览

| 文件夹 | 体系 | Vina 初筛 / 精筛 | 判定 | 一句话 |
|---|---|---|---|---|
| 01_CMPC830 | MD_6e90cdbdc1df | -8.68 / -8.70 | NEEDS_REVIEW | 受体发生 ~1 nm 构象变化，配体紧结合（接触末值 121） |
| 02_CMP102A | MD_1a32a54cce50 | -8.56 / -8.58 | NEEDS_REVIEW | 受体稳定，配体在口袋内重排 ~0.8 nm（接触仍保持） |
| 03_CMPB87 | MD_ca2190c0cf74 | -8.80 / -8.78 | **SUITABLE** | 三者中最稳：配体 RMSD 0.33 nm、接触 100 |
| 04_CMP3ADC | MD_3e5a23f7aa2b | -8.564（初筛） | NEEDS_REVIEW | 受体动 1.36 nm、配体重排 1.1 nm，末态接触回升 115 |

## 每个文件夹内容（6 个文件）

| 文件 | 说明 |
|---|---|
| `<P>_MurJ_complex.pdb` | 500 ns 末帧蛋白-配体复合物（蛋白 7,799 ATOM + 配体 HETATM，链 L / 残基 901，PBC 整化，含 CONECT） |
| `<P>_MurJ_binding_site.pdb` | 结合位点视图（配体 10 Å 内蛋白原子 + 配体） |
| `<P>_stability.png` | 四联图：蛋白/配体 RMSD、质心位移、接触数（虚线=判定窗口起点 250 ns） |
| `<P>_stability.json` | 全部数值（全窗口 + 250-500 ns 判定窗口 + 2001 帧时间序列） |
| `<P>_report.md` | 中文稳定性报告 |
| `<P>_timeseries.csv` | 时间序列（time, protein RMSD, ligand RMSD, COM 位移, 接触数） |

## 判定标准（写入 JSON 的 rule 字段）

- 判定窗口：250-500 ns（前半段视为平衡期）
- NEEDS_REVIEW 触发条件：配体 RMSD 均值 > 0.5 nm，或质心位移 > 0.5 nm，或接触均值 < 30，或膜内核心 RMSD > 0.6 nm，或膜厚 std > 0.8 nm
- NEEDS_REVIEW 不等于配体解离；具体看每份报告里的解读

## 说明

- 第 5 个分子（CMP0C1637771039E1F6）在 273.8 ns 处暂停（检查点已保存），未包含在本目录
- 数据来源：GROMACS 500 ns 生产轨迹（每 10 ps 一帧），分析用 `gmx trjconv -pbc mol -center` 整化后计算
