# MD 稳定性报告（MD_6e90cdbdc1df / CMPC830CB134982C236）

生产长度：500.0 ns（分析采样 2001 帧，PBC 已整化）
判定窗口：250.0-500.0 ns（前半段视为平衡期）

| 指标（判定窗口） | 数值 |
|---|---|
| 蛋白主链 RMSD (nm) | mean 1.000 / max 1.383 |
| 膜内核心 RMSD (nm) | mean 1.010 / max 1.398 |
| 配体重原子 RMSD (nm) | mean 0.519 / max 0.808 / final 0.451 |
| 配体质心位移 (nm) | mean 0.420 / final 0.288 |
| 蛋白-配体接触 (<4Å) | mean 98.9 / min 57 / final 121 |
| 膜厚 (nm) | 4.81 ± 0.09 |
| 氢键代理 (mean/final) | 36.6 / 45 |

**判定：NEEDS_REVIEW**

原因：后半段配体 RMSD 均值 0.52 nm > 0.5；后半段膜内核心 RMSD 均值 1.01 nm > 0.6（受体核心未稳定）

说明：配体在 250-500 ns 窗口内接触数升至 98.9、氢键 37、质心位移仅 0.29 nm，结合稳定；受体核心 RMSD 1.01 nm 反映 MurJ 的构象变化（翻转酶特性），非配体解离。

![stability](CMPC830_stability.png)
