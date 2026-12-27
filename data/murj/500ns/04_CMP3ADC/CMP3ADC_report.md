# MD 稳定性报告（MD_3e5a23f7aa2b / CMP3ADC67081FFE2E29）

生产长度：500.0 ns（分析采样 2001 帧，PBC 已整化）
判定窗口：250.0-500.0 ns（前半段视为平衡期）

| 指标（判定窗口） | 数值 |
|---|---|
| 蛋白主链 RMSD (nm) | mean 1.343 / max 2.390 |
| 膜内核心 RMSD (nm) | mean 1.360 / max 2.427 |
| 配体重原子 RMSD (nm) | mean 1.131 / max 1.393 / final 1.163 |
| 配体质心位移 (nm) | mean 0.959 / final 1.032 |
| 蛋白-配体接触 (<4A) | mean 80.6 / min 26 / final 115 |
| 膜厚 (nm) | 4.80 ± 0.10 |
| 氢键代理 (mean/final) | 29.5 / 41 |

**判定：NEEDS_REVIEW**

原因：后半段配体 RMSD 均值 1.13 nm > 0.5；后半段配体质心位移 1.03 nm > 0.5；后半段膜内核心 RMSD 均值 1.36 nm > 0.6（受体核心未稳定）

解读：受体发生较大构象变化（核心 RMSD 1.36 nm），配体在口袋内重排约 1.2 nm，但末态接触回升到 115，属于受体动、配体保留。

![stability](CMP3ADC_stability.png)
