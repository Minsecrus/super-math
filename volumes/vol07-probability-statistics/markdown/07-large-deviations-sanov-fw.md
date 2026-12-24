# 第 7 章 完整大偏差理论：Sanov、Gärtner–Ellis 与 Freidlin–Wentzell 原理

> [!TIP] 用速率函数统一刻画经验测度与小噪声随机过程的指数罕见事件
> 本章将第 1 章一维 Cramér 定理提升为 Dembo–Zeitouni 完整大偏差（LDP）引擎：建立抽象 LDP、收缩原理与 Varadhan 拉普拉斯引理，证明处理相关序列的 Gärtner–Ellis 定理与测度层面的 Sanov 相对熵定理，并推导小噪声扩散逃逸与 Kramers 亚稳态跃迁的 Freidlin–Wentzell 作用量原理。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 7.1 抽象 LDP、收缩原理与 Varadhan 引理

- TODO：波兰空间上速率函数（下半连续）与良速率函数（紧子水平集）；弱 LDP 与指数紧性推出全 LDP。
- TODO：收缩原理（连续映射推送速率函数，Dawson–Gärtner 投射极限）、指数等价与 Varadhan 引理（$\lim \varepsilon \ln \mathbb{E}[e^{f/\varepsilon}] = \sup(f - I)$）及 Bryc 逆定理。

## 7.2 Gärtner–Ellis 定理与 Sanov 经验测度定理

- TODO：标度对数矩母函数 $\Lambda(\lambda)$ 本性光滑性（Essential Smoothness）、暴露点与非独立情形 Gärtner–Ellis 定理完整证明。
- TODO：Sanov 定理（经验测度 $L_n = \frac{1}{n}\sum \delta_{X_i}$ 的速率函数恰为相对熵 $D_{\mathrm{KL}}(\nu\|\mu)$）、Gibbs 条件极限定理（最大熵原理严格推导，衔接卷八·第 11 章 Lanford–Ruelle）与 Donsker–Varadhan Markov 链占据测度 LDP。

## 7.3 Schilder 与 Freidlin–Wentzell 小噪声扩散

- TODO：Schilder 定理（小噪声布朗运动 $\sqrt{\varepsilon} B_t$ 在 $C([0,1])$ 上的 Cameron–Martin 能量速率函数 $\frac{1}{2}\int |\dot{\phi}|^2$）。
- TODO：Freidlin–Wentzell 定理（$\mathrm{d} X^\varepsilon_t = b(X^\varepsilon_t)\,\mathrm{d} t + \sqrt{\varepsilon}\sigma\,\mathrm{d} B_t$）、准势函数（Quasipotential）、最可能逃逸路径（最小作用量方法 MAM）与 Kramers 亚稳态 Eyring–Kramers 逃逸时间定律（衔接第 3 章）。

## 7.4 代码镜像与习题规划（待补）

- TODO（陷阱）：区分普通点态大偏差与指数紧性缺失导致的弱 LDP 反例，以及非凸 Gärtner–Ellis $\Lambda(\lambda)$ 在不可微处上/下界不再重合（此时常对应一阶相变）。
- TODO（代码）：Python (NumPy/SciPy) (a) 用指数倾斜（Exponential Tilting）重要性采样高效估算 ${\mathbb{P}}(S_{100}/100 > 2.5)$ 并与 Sanov/Cramér 速率对数斜率比对；(b) 用弦/几何最小作用量法（gMAM）求解二维双井势与非梯度循环漂移 SDE 逃逸最概然路径（对比直觉梯度上升失败案例）。
- TODO（习题，对应 `_sol_07.tex`）：(1) 易：用 Sanov 定理推导 $n$ 次抛公平硬币出现超过 $3/4$ 正面的精确指数速率（KL 散度）；(2) 易：证明收缩原理在双射连续映射下直接还原速率函数；(3) 中：验证 $X_i \sim \mathcal{N}(0, 1)$ 满足 Gärtner–Ellis 并由收缩原理重导 $\chi^2/n$ 的速率函数；(4) 中：用 Gibbs 条件极限定理推导已知均值约束下的条件分布收敛至指数倾斜态；(5) 难：证明一维双井梯度系统 $b(x) = -V'(x)$ 的 Freidlin–Wentzell 准势恰等于 $2(V(x_s) - V(x_0))$；(6) 编：模拟 1D 双井小噪声 SDE 首达逃逸时间直方图验证指数分布与 Kramers 对数斜率 $\Delta V/\varepsilon$。
