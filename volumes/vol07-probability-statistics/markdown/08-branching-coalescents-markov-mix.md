# 第 8 章 分枝过程、Kingman 合并过程与可逆 Markov 链截断

> [!TIP] 群体演化谱系树与有限状态随机游走的锐利混合阈值
> 本章将第 2 章鞅论与离散 Markov 链推向两个经典方向：时间前向的随机繁殖（Galton–Watson 分枝过程、Kesten–Stigum、连续随机树 CRT）与时间后向的谱系汇聚（Kingman $n$-合并、“从无穷坠落”与 Ewens 抽样），以及高维有限状态可逆 Markov 链的混合时间、耦合/路径耦合、谱隙与著名的截断（Cutoff）阈值现象。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 8.1 Galton–Watson 分枝过程与连续随机树

- TODO：生成函数迭代 $f_n(s)$ 与灭绝概率最小不动点定理；超临界 Kesten–Stigum $L\log L$ 定理（$Z_n/m^n \to W$ 非退化充要条件）。
- TODO：临界分支 Kolmogorov 灭绝速率 ${\mathbb{P}}(Z_n > 0) \sim \frac{2}{\sigma^2 n}$ 与 Yaglom 指数极限定理；Aldous 连续随机树（CRT，Brownian Excursion 编码）与超布朗运动概览。

## 8.2 Kingman 合并过程与可交换随机划分

- TODO：Moran/Wright–Fisher 种群模型标度极限导出 Kingman $n$-合并（每对以率 1 合并）；“从无穷坠落”（Coming Down from Infinity：$\sum_{k=2}^\infty \binom{k}{2}^{-1} = 2 < \infty$ 有限时间内化作有限块！）。
- TODO：带中性突变的 Ewens 抽样公式、中国餐馆过程（CRP，直连第 18 章 Dirichlet 过程）与 Poisson–Dirichlet 分布及 $\Lambda$-合并概览。

## 8.3 Markov 链混合时间、耦合与 Cutoff 截断现象

- TODO：全变差距离、耦合引理、Bubley–Dyer 路径耦合（用于图 $q$-着色 Glauber 动力学）、强平稳时（Strong Stationary Times，顶牌随机插入）。
- TODO：谱隙松弛时间与对数 Sobolev 常数（衔卷十·第 15 章）；Diaconis–Shahshahani 截断（Cutoff）现象完整证明：超立方体懒惰游走（$\frac{1}{4}n\ln n$）与 Bayer–Diaconis 鸽尾洗牌（GSR Riffle Shuffle：$\frac{3}{2}\log_2 n$，52 张牌约 7 次！）。

## 8.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy) (a) 模拟 Kingman $n=500$ 合并谱系并验证总树长与期望 $2\sum_{k=1}^{n-1} 1/k$（Watterson 估计）吻合；(b) 精确计算超立方体 $Q_n$（$n=10, 20, 40$）与 $S_n$ 鸽尾洗牌（使用 Eulerian 数）的全变差距离曲线，直观展示锐利 Cutoff 阶跃下降。
- TODO（习题，对应 `_sol_08.tex`）：(1) 易：求几何后代分布 Galton–Watson 过程显式 $f_n(s)$ 与灭绝概率；(2) 易：证明 Kingman 合并从无穷到 $1$ 个祖先的总期望时间为 $2$；(3) 中：用路径耦合证明最大度 $\Delta$ 图上 $q > 2\Delta$ 色 Glauber 采样在 $O(n\log n)$ 混合；(4) 中：用顶牌强平稳时证明顶牌插入洗牌混合时间 $\le n\ln n + cn$；(5) 难：证明超立方体 $Q_n$ 懒惰游走在 $t = \frac{1}{2}n\ln n + cn$ 处呈现 Cutoff（用 Fourier 分析上界 + Hamming 权重 CLT 下界）；(6) 编：验证 52 张牌 GSR 洗牌在 $k=5,6,7,8,9$ 步后的精确全变差距离。
