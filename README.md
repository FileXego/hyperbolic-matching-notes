# 双曲曲面上的量子–经典最优匹配研究笔记

**Research notes on quantum–classical optimal matching on hyperbolic surfaces**  
FileXego · 2027-01-01 · 中文研究稿 XIII–XVI · 未经同行评审

> 研究对象是 [HyperbolicExplorer 提出的公开问题](https://github.com/HyperbolicExplorer/Quantum-Classical-Optimal-Matching)。这里记录阶段性推导、反例与数值复算。**原猜想仍未解决。** 本项目与原题作者及 OpenAI 的预印本项目相互独立，推导和代码有 ChatGPT / Codex 辅助，欢迎独立核查。

## 问题

观察一段长测地线后，如何从指定短窗选择一个高频驻波，使二者的质量分布尽可能接近，同时保证每个编号恰好以 $1/m$ 的概率入选？这一约束要求保留不同谱方向上的共同编号。每个坐标各自接近高斯，联合分布仍可能有偏差。

建议从 [XVI 的第 1 页](notes/XVI.pdf) 开始。第 2 至 5 页给出有限阶近似和反例，第 6 至 8 页给出另一种可计算的等权耦合。第 9 页说明两种张量几何预印本与本研究的联系及适用边界。

| 研究稿 | 内容 | PDF | 源码与复算数据 |
|---|---|---|---|
| XIII | 标签排名、条件熵与等权运输 | [阅读](notes/XIII.pdf) | [XIII.zip](reproduction/XIII.zip) |
| XIV | 移动方向、四阶矩和低阶检验的反例 | [阅读](notes/XIV.pdf) | [XIV.zip](reproduction/XIV.zip) |
| XV | 累积量、全阶 Hermite 系数和运输对偶 | [阅读](notes/XV.pdf) | [XV.zip](reproduction/XV.zip) |
| XVI | 按能量分组的联合矩、正多项式核和条件耦合 | [阅读](notes/XVI.pdf) | [XVI.zip](reproduction/XVI.zip) |

## 最新进展

记 $R=\log m$，$B\asymp R^{-1/2}$。设 $u(R)$ 为任意趋于无穷的函数。第 XVI 稿控制有限阶信息替换原信道时引入的平方运输误差。

- 在半径截除条件下，保留到 $O(uR^{9/4})$ 阶的联合矩，可使替换误差为 $o(B)$。
- 另假设加权能量 $M=O(B)$，并按能量给各标签增加一个档位标记，分档后保留 $O(uR)$ 阶即可。分组矩含有额外信息。
- 在抽象等权模型中，即使保留到某个小常数乘 $R$ 阶，仍存在矩完全相同、输出平方运输距离至少为正比例 $B$ 的两组标签。该反例限制的是统一恢复任意输出分布的能力。

这解决了近似所需的数据阶数问题的一部分。原短窗是否满足所需的谱统计条件、几何余项能否控制以及如何处理任意实特征基，仍待证明。

## 数值复算

第 XVI 稿采用独立的条件耦合算法。下表是同一张离散曲面、固定实基、最高编号段的归一化信道费用上界最大值。它们不能代替原匹配费用或渐近极限。

| 窗长指数 | 输入 | 窗口数 | XV | XVI |
|---|---|---:|---:|---:|
| 0.5 | 截除 | 1,986 | 1.268 | 0.963 |
| 0.7 | 截除 | 1,730 | 0.853 | 0.599 |
| 0.5 | 原始 | 1,986 | 2.928 | 1.531 |
| 0.7 | 原始 | 1,730 | 1.610 | 0.811 |

![截除窗口的逐窗上下界。橙色为 XV，绿色为 XVI，蓝色为 XIV 下界](src/high.svg)

各归档应单独解压。以下命令在仓库根目录执行，面向 Linux、Python 3.12。快速核对只需要 NumPy、SciPy 和 pandas。

```bash
sha256sum -c SHA256SUMS.txt
python -m zipfile -e reproduction/XVI.zip verify-XVI
cd verify-XVI
sha256sum -c SHA256SUMS.txt
python -m pip install numpy==2.3.5 scipy==1.17.0 pandas==2.2.3
python check.py
```

[第 XVI 稿复算说明](src/README.md) 列出全部命令。可在 [src](src) 浏览最新源码。完整输入、结果和运行说明都在相应 ZIP 内。第 XII 稿的两个拼接谱文件随包附上。复算从这些离散输入开始，不重建连续曲面的谱。图表使用浮点运算，没有区间认证。

## English summary

These notes study the equal-label Gaussian channel associated with a conjecture on hyperbolic surfaces. A positive polynomial kernel bounds the loss incurred by replacing the channel with a distribution determined by finitely many joint moments. Energy bins reduce the sufficient degree under a weighted energy hypothesis. A separate conditional coupling improves numerical upper bounds on one discretized surface. Neither the uniform spectral estimates nor the geometric remainder needed for the conjecture are established.

## 阅读材料

- [原题及其准确量词](https://github.com/HyperbolicExplorer/Quantum-Classical-Optimal-Matching)
- [Arithmetic tensor geometry](https://github.com/openai/math/tree/main/preprints/Arithmetic-tensor-geometry-December-11-2026)
- [The arithmetic tensor curve](https://github.com/openai/math/tree/main/preprints/The-arithmetic-tensor-curve-December-30-2026/guide)
- [NIST DLMF 18.9](https://dlmf.nist.gov/18.9)
- [Chebyshev moment matching](https://arxiv.org/abs/2408.12385)
