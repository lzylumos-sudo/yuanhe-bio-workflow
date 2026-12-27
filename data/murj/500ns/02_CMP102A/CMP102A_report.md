# MD 稳定性报告（MD_1a32a54cce50 / CMP102A696EB60E16EA）

生产长度：500.0 ns（分析采样 2001 帧，PBC 已整化）
判定窗口：250.0-500.0 ns（前半段视为平衡期）

| 指标（判定窗口） | 数值 |
|---|---|
| 蛋白主链 RMSD (nm) | mean 0.428 / max 0.753 |
| 膜内核心 RMSD (nm) | mean 0.422 / max 0.738 |
| 配体重原子 RMSD (nm) | mean 0.812 / max 1.131 / final 0.798 |
| 配体质心位移 (nm) | mean 0.682 / final 0.650 |
| 蛋白-配体接触 (<4A) | mean 70.0 / min 29 / final 68 |
| 膜厚 (nm) | 4.80 ± 0.09 |
| 氢键代理 (mean/final) | 27.3 / 27 |

**判定：NEEDS_REVIEW**

原因：后半段配体 RMSD 均值 0.81 nm > 0.5；后半段配体质心位移 0.65 nm > 0.5

解读：受体稳定（核心 RMSD 0.42 nm），配体在口袋内发生约 0.80 nm 的重排但仍保持接触（末值 68、氢键 27），属于结合保留、姿势漂移。

![stability](CMP102A_stability.png)
