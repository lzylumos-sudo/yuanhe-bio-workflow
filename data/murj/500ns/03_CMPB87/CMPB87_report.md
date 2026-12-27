# MD 稳定性报告（MD_ca2190c0cf74 / CMPB87D9D4AC318E280）

生产长度：500.0 ns（分析采样 2001 帧，PBC 已整化）
判定窗口：250.0-500.0 ns（前半段视为平衡期）

| 指标（判定窗口） | 数值 |
|---|---|
| 蛋白主链 RMSD (nm) | mean 0.510 / max 0.964 |
| 膜内核心 RMSD (nm) | mean 0.503 / max 0.971 |
| 配体重原子 RMSD (nm) | mean 0.336 / max 0.518 / final 0.331 |
| 配体质心位移 (nm) | mean 0.195 / final 0.146 |
| 蛋白-配体接触 (<4A) | mean 91.4 / min 49 / final 100 |
| 膜厚 (nm) | 4.80 ± 0.08 |
| 氢键代理 (mean/final) | 34.1 / 40 |

**判定：SUITABLE**

解读：配体全程稳定（RMSD 末值 0.33 nm、质心位移 0.15 nm），接触末值 100，受体核心 RMSD 0.50 nm；判定通过。

![stability](CMPB87_stability.png)
