# 第 14 章 有限概率、分布与基础统计直觉

> [!TIP] 不靠测度论也能看清随机性、推断与相关性
> 随机现象在日常直觉中最容易产生偏差——假阳性率、两两独立、回归误读、$p$ 值语义，全都需要清晰的数学骨架才能纠偏。本章以有限样本空间与初等微积分打通概率推断、常见分布、大数律、中心极限与最小二乘回归，作为卷七《超级概率统计》、卷九第 4 章（概率方法）与卷十（采样与学习）的直观入口。

## 14.1 古典/几何概型、条件概率与 Bayes 定理

### 14.1.1 样本空间、条件概率与独立性陷阱

在有限样本空间 $\Omega$ 上，事件 $A \subseteq \Omega$ 的概率 $\mathbb{P}(A) \in [0, 1]$ 满足 $\mathbb{P}(\Omega) = 1$ 与有限可加性（互斥事件 $\mathbb{P}(A \cup B) = \mathbb{P}(A) + \mathbb{P}(B)$）。一般满足 $\mathbb{P}(A \cup B) = \mathbb{P}(A) + \mathbb{P}(B) - \mathbb{P}(A \cap B)$（与第 3 章容斥原理同构）。连续区域上的**几何概型**则以长度/面积/体积之比替代元素个数之比。

若 $\mathbb{P}(B) > 0$，定义在 $B$ 发生条件下的**条件概率**与乘法公式：

$$
\mathbb{P}(A \mid B) \coloneqq \frac{\mathbb{P}(A \cap B)}{\mathbb{P}(B)}
  \;\Longleftrightarrow\;
  \mathbb{P}(A \cap B) = \mathbb{P}(A \mid B)\mathbb{P}(B).
$$

若 $\mathbb{P}(A \cap B) = \mathbb{P}(A)\mathbb{P}(B)$，称 $A, B$ **独立**。注意多个事件时，**两两独立并不蕴含相互独立**：连续抛两枚均匀硬币，设 $A =$“首次正面”、$B =$“第二次正面”、$C =$“两次同面”。易算 $\mathbb{P}(A) = \mathbb{P}(B) = \mathbb{P}(C) = \frac{1}{2}$，且任意两事件交集概率均为 $\frac{1}{4} = \frac{1}{2}\cdot\frac{1}{2}$（两两独立）；然而 $\mathbb{P}(A \cap B \cap C) = \mathbb{P}(\{\mathrm{HH}\}) = \frac{1}{4} \neq \frac{1}{8} = \mathbb{P}(A)\mathbb{P}(B)\mathbb{P}(C)$，故三者并不相互独立。

### 14.1.2 全概率公式与 Bayes 定理

设 $B_1, \dots, B_k$ 构成 $\Omega$ 的一个划分（两两互斥且并集为 $\Omega$，呼应第 1 章），且各 $\mathbb{P}(B_i) > 0$。则对任意事件 $A$ 有**全概率公式** $\mathbb{P}(A) = \sum_{j=1}^k \mathbb{P}(A \mid B_j)\mathbb{P}(B_j)$，反解条件概率即得 **Bayes 定理**：

$$
\mathbb{P}(B_i \mid A) = \frac{\mathbb{P}(A \mid B_i)\mathbb{P}(B_i)}{\sum_{j=1}^k \mathbb{P}(A \mid B_j)\mathbb{P}(B_j)}.
$$

 **例 1（假阳性率基率陷阱）**：某种罕见病在人群中患病率（先验）为 $\mathbb{P}(D) = 0.01$。检测试剂灵敏度 $\mathbb{P}(+ \mid D) = 0.99$，特异度 $\mathbb{P}(- \mid D^c) = 0.95$（故假阳性率 $\mathbb{P}(+ \mid D^c) = 0.05$）。某人检测呈阳性，他真正患病的后验概率是多少？代入 Bayes 定理：

$$
\mathbb{P}(D \mid +) = \frac{0.99 \times 0.01}{0.99 \times 0.01 + 0.05 \times 0.99} = \frac{1}{1 + 5} = \frac{1}{6} \approx 16.7\%.
$$

因为健康人群基数是患病人群的 $99$ 倍，即便假阳性率仅 $5\%$，假阳性绝对人数仍高达真阳性人数的 $5$ 倍。

 **例 2（Monty Hall 三门问题）**：三扇门后一车两羊，你先选门 $1$；主持人知晓车的位置，从门 $2, 3$ 中打开一扇有羊的门（比如门 $3$），问是否应改选门 $2$？初始你选中车的概率是 $\frac{1}{3}$，车在门 $2, 3$ 之一的总概率是 $\frac{2}{3}$；主持人有意识地排除门 $3$ 并不改变“你一开始没选对”这一 $\frac{2}{3}$ 的概率，因此它全部集中到了门 $2$ 上——**换门胜率为 $\frac{2}{3}$，不换为 $\frac{1}{3}$**（用 Bayes 公式严格核对：设事件 $O_3$ 为主持人打开门 $3$，车在门 $1, 2, 3$ 时 $\mathbb{P}(O_3 \mid C_i)$ 分别为 $\frac{1}{2}, 1, 0$，故 $\mathbb{P}(C_2 \mid O_3) = \frac{1\cdot 1/3}{\frac{1}{2}\cdot\frac{1}{3} + 1\cdot\frac{1}{3} + 0} = \frac{2}{3}$）。

## 14.2 随机变量、期望方差与常见分布

### 14.2.1 期望线性性、方差、协方差与相关系数

**随机变量** $X : \Omega \to {\mathbb{R}}$ 给每个样本结果赋予一个实数。离散型用概率质量函数 $p(x) = \mathbb{P}(X = x)$ 描述，连续型用概率密度函数 $f(x) \ge 0$（$\int_{-\infty}^\infty f(x)\,\mathrm{d} x = 1$）描述。

**期望** $\mathbb{E}[X]$ 是概率加权平均（离散为 $\sum x\,p(x)$，连续为 $\int x f(x)\,\mathrm{d} x$）。它最强大的性质是**期望线性性——完全不要求随机变量彼此独立**：

$$
\mathbb{E}[aX + bY + c] = a\mathbb{E}[X] + b\mathbb{E}[Y] + c.
$$

（离散有限情形证明只需交换二重求和次序。）回看第 3 章错排问题：$n$ 个人随机取帽，令指示变量 $I_i = 1$ 若第 $i$ 人拿到自己帽子，否则为 $0$。虽然各 $I_i$ 彼此*不独立*，但拿对帽子总数的期望立得

$$
\mathbb{E}\!\left[\sum_{i=1}^n I_i\right] = \sum_{i=1}^n \mathbb{E}[I_i] = \sum_{i=1}^n \frac{1}{n} = 1.
$$

（无论人数多少，平均总有 $1$ 人拿对自己的帽子。）

**方差** $\operatorname{Var}(X) \coloneqq \mathbb{E}[(X - \mathbb{E}[X])^2] = \mathbb{E}[X^2] - (\mathbb{E}[X])^2$ 衡量离散程度，满足 $\operatorname{Var}(aX + b) = a^2 \operatorname{Var}(X)$；两变量独立（只需不相关）时有 $\operatorname{Var}(X + Y) = \operatorname{Var}(X) + \operatorname{Var}(Y)$。一般地，定义**协方差** $\operatorname{Cov}(X, Y) \coloneqq \mathbb{E}[(X - \mu_X)(Y - \mu_Y)] = \mathbb{E}[XY] - \mu_X \mu_Y$ 与**相关系数**

$$
\rho_{XY} \coloneqq \frac{\operatorname{Cov}(X, Y)}{\sqrt{\operatorname{Var}(X)\operatorname{Var}(Y)}} \in [-1, 1].
$$

界 $|\rho_{XY}| \le 1$ 由第 5 章 Cauchy–Schwarz 不等式的期望版 $\bigl(\mathbb{E}[UV]\bigr)^2 \le \mathbb{E}[U^2]\mathbb{E}[V^2]$ 直接给出（取等仅当 $X, Y$ 间存在线性关系）。

### 14.2.2 六大核心概率分布原型

下表汇总初等与进阶阶段最高频的六个分布（连续情形的正态归一化常数 $\frac{1}{\sqrt{2\pi}}$ 直接源自第 12 章 Gauss 积分 $\int_{-\infty}^\infty e^{-t^2/2}\,\mathrm{d} t = \sqrt{2\pi}$）：




**表 14.1：六大常用分布原型、期望与方差**


| 分布名称 | 质量/密度函数 | 期望 $\mathbb{E}[X]$ | 方差 $\operatorname{Var}(X)$ |
| --- | --- | --- | --- |
| 二项 $\mathrm{Bin}(n, p)$ | $\binom{n}{k} p^k (1-p)^{n-k}$ | $np$ | $np(1-p)$ |
| 几何 $\mathrm{Geom}(p)$ | $(1-p)^{k-1} p$（$k \ge 1$） | $1/p$ | $(1-p)/p^2$ |
| Poisson $\mathrm{Pois}(\lambda)$ | $e^{-\lambda}\frac{\lambda^k}{k!}$（$k \ge 0$） | $\lambda$ | $\lambda$ |
| 均匀 $\mathrm{Unif}(a, b)$ | $\frac{1}{b-a}$，$x \in [a, b]$ | $\frac{a+b}{2}$ | $\frac{(b-a)^2}{12}$ |
| 指数 $\mathrm{Exp}(\lambda)$ | $\lambda e^{-\lambda x}$，$x \ge 0$ | $1/\lambda$ | $1/\lambda^2$ |
| 正态 $\mathcal{N}(\mu, \sigma^2)$ | $\frac{1}{\sqrt{2\pi}\sigma}\exp\!\bigl(-\frac{(x-\mu)^2}{2\sigma^2}\bigr)$ | $\mu$ | $\sigma^2$ |

其中 **Poisson 分布**是“高试验次数、低发生率”二项分布 $\mathrm{Bin}(n, \lambda/n)$ 在 $n \to \infty$ 下的极限；**指数分布**（及离散的几何分布）独具**无记忆性**：$\mathbb{P}(T > s + t \mid T > s) = \mathbb{P}(T > t)$（已等待 $s$ 分钟不改变还需再等 $t$ 分钟的概率，证明见习题 14.3）。

## 14.3 大数律、中心极限与基础统计推断直觉

### 14.3.1 Markov、Chebyshev 不等式、弱大数律与中心极限

随机变量偏离平均有多远？两行初等估计即可给出普适尾界：

> [!IMPORTANT] 定理 14.1（Markov 与 Chebyshev 不等式，及弱大数律）
> 1. **Markov 不等式**：若 $X \ge 0$ 且 $a > 0$，则 $\mathbb{P}(X \ge a) \le \frac{\mathbb{E}[X]}{a}$。
> 2. **Chebyshev 不等式**：若 $\mathbb{E}[X] = \mu,\; \operatorname{Var}(X) = \sigma^2 \in (0, \infty)$，则对任意 $k > 0$，
>
> $$
> \mathbb{P}\bigl(|X - \mu| \ge k\sigma\bigr) \le \frac{1}{k^2}.
> $$
> 3. **弱大数律（WLLN）**：设 $X_1, \dots, X_n$ 独立同分布（均值 $\mu$、方差 $\sigma^2 < \infty$），样本均值 $\bar{X}_n \coloneqq \frac{1}{n}\sum_{i=1}^n X_i$。则对任意 $\varepsilon > 0$，
>
> $$
> \lim_{n\to\infty}\mathbb{P}\bigl(|\bar{X}_n - \mu| \ge \varepsilon\bigr) = 0.
> $$

**证明.** **(1)** 记指示变量 $I = \mathbf{1}_{\{X \ge a\}}$。因 $X \ge 0$，逐点恒有 $a I \le X$。两边取期望得 $a\mathbb{P}(X \ge a) \le \mathbb{E}[X]$，除以 $a > 0$ 即得。

  **(2)** 对非负变量 $(X - \mu)^2$ 取阈值 $a = k^2\sigma^2$ 套用 (1)：

$$
\mathbb{P}(|X - \mu| \ge k\sigma) = \mathbb{P}\bigl((X - \mu)^2 \ge k^2\sigma^2\bigr) \le \frac{\mathbb{E}[(X - \mu)^2]}{k^2\sigma^2} = \frac{\sigma^2}{k^2\sigma^2} = \frac{1}{k^2}.
$$

  **(3)** 由独立性知 $\mathbb{E}[\bar{X}_n] = \mu$、$\operatorname{Var}(\bar{X}_n) = \frac{1}{n^2}\sum_{i=1}^n \sigma^2 = \frac{\sigma^2}{n}$。$\sigma = 0$ 时 $\bar{X}_n$ 以概率 $1$ 等于 $\mu$，结论显然成立。$\sigma > 0$ 时对 $\bar{X}_n$ 套用 (2) 并取 $k\sigma_{\bar{X}_n} = \varepsilon$，得

$$
\mathbb{P}(|\bar{X}_n - \mu| \ge \varepsilon) \le \frac{\operatorname{Var}(\bar{X}_n)}{\varepsilon^2} = \frac{\sigma^2}{n\varepsilon^2} \xrightarrow{n\to\infty} 0.
$$ $\blacksquare$

弱大数律说明样本均值稳定在真均值 $\mu$ 附近，而**中心极限定理（CLT）**进一步刻画了涨落的精确形状：不论原始分布是抛硬币、掷骰子还是偏斜的指数分布（只要 $\sigma^2 \in (0, \infty)$），标准化样本均值均依分布收敛于标准正态钟形曲线（严格证明见卷七第 1 章特征函数）：

$$
Z_n \coloneqq \frac{\bar{X}_n - \mu}{\sigma / \sqrt{n}} = \frac{\sum_{i=1}^n X_i - n\mu}{\sigma\sqrt{n}} \xrightarrow{\;d\;} \mathcal{N}(0, 1).
$$

![矢量示意图](./figures/tikz-34add6e871.svg)

### 14.3.2 点估计、置信区间、$p$ 值与一元线性回归

- **无偏估计与 Bessel 修正**：若 $\mathbb{E}[\hat{\theta}] = \theta$，称 $\hat{\theta}$ 为 $\theta$ 的**无偏估计**。样本均值 $\bar{X}$ 无偏估计 $\mu$；而样本方差需除以 $n - 1$（而非 $n$）：$S^2 \coloneqq \frac{1}{n - 1}\sum_{i=1}^n (X_i - \bar{X})^2$ 才满足 $\mathbb{E}[S^2] = \sigma^2$（因为围绕 $\bar{X}$ 的平方和比围绕真均值 $\mu$ 恰好系统性地小了 $\sigma^2$，见习题 14.4）。
- **置信区间（CI）**：例如正态均值 $95\%$ 置信区间 $\bar{X} \pm 1.96\,\sigma/\sqrt{n}$。正确理解是**频率意义**：若重复独立抽样 $100$ 次并各构造一个区间，长期约有 $95$ 个区间盖住固定真值 $\mu$（而非“真值 $\mu$ 有 $95\%$ 概率落进本次算出的具体区间”）。
- **$p$ 值**：在原假设 $H_0$ 成立前提下，观测到当前样本或更极端结果的概率。它**不是** $\mathbb{P}(H_0 \mid \text{数据})$，也不衡量效应量大小；结合 Bayes 假阳性率例子，样本量极小时仅凭 $p < 0.05$ 往往伴随较高的假发现风险。
- **一元最小二乘线性回归**：给定散点 $(x_i, y_i)$，寻找直线 $\hat{y} = \hat{\beta}_0 + \hat{\beta}_1 x$ 使残差平方和 $\sum_{i=1}^n (y_i - \beta_0 - \beta_1 x_i)^2$ 最小。这就是第 6 章正规方程 $M^\top M \hat{\beta} = M^\top y$ 的二维特例，解出：


$$
\hat{\beta}_1 = \frac{\sum_{i=1}^n (x_i - \bar{x})(y_i - \bar{y})}{\sum_{i=1}^n (x_i - \bar{x})^2} = \frac{s_{xy}}{s_x^2},
    \qquad
    \hat{\beta}_0 = \bar{y} - \hat{\beta}_1 \bar{x}.
$$

## 14.4 代码：Bayes 模拟、Poisson/正态收敛与最小二乘回归

### NumPy：假阳性 Bayes 模拟、Binomial–Poisson 收敛、CLT 与 OLS

下方脚本依次验证：假阳性罕见病检测的模拟后验阳性率约 $1/6$；$\mathrm{Bin}(1000, 3/1000)$ 与 $\mathrm{Pois}(3)$ 分布吻合；均匀分布样本均值的标准化直方落入 $[-1.96, 1.96]$ 的比例接近 $95\%$；以及手写最小二乘公式与 `np.linalg.lstsq` 精确一致。

```python
import math, numpy as np

rng = np.random.default_rng(2026)

# 1) 假阳性率 Bayes 模拟 (N=200000)
N = 200000
sick = rng.random(N) < 0.01
pos = np.where(sick, rng.random(N) < 0.99, rng.random(N) < 0.05)
ppv = float(np.sum(sick & pos) / np.sum(pos))
print(f"Bayes PPV sim={ppv:.4f}, exact=1/6={1/6:.4f}")

# 2) Bin(1000, 3/1000) -> Pois(3)
n, lam = 1000, 3.0
p = lam / n
max_diff = max(
    abs(math.comb(n, k) * (p**k) * ((1 - p)**(n - k))
        - math.exp(-lam) * (lam**k) / math.factorial(k))
    for k in range(12)
)
print(f"Bin->Pois max PMF diff (k=0..11): {max_diff:.2e}")

# 3) CLT: Unif(0, 1) (mu=0.5, sigma=1/sqrt(12)), 样本量 m=30, 重复 20000 次
U = rng.random(size=(20000, 30))
z = (np.mean(U, axis=1) - 0.5) / ((1.0 / math.sqrt(12.0)) / math.sqrt(30.0))
cov95 = float(np.mean(np.abs(z) <= 1.96))
print(f"CLT z: mean={np.mean(z):+.3f}, std={np.std(z):.3f}, P(|z|<=1.96)={cov95:.4f}")

# 4) OLS 回归手写公式 vs lstsq
x = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
y = np.array([2.1, 3.9, 6.2, 7.8, 10.1])
b1 = np.sum((x - x.mean()) * (y - y.mean())) / np.sum((x - x.mean()) ** 2)
b0 = y.mean() - b1 * x.mean()
M = np.column_stack([np.ones_like(x), x])
lst = np.linalg.lstsq(M, y, rcond=None)[0]
print(f"OLS formula=({b0:.4f}, {b1:.4f}) vs lstsq=({lst[0]:.4f}, {lst[1]:.4f})")
```

  **运行结果与观察**：假阳性模拟后验概率精准落在 $1/6 \approx 0.1667$ 附近（本次采样为 $0.1684$）；$\mathrm{Bin}(1000, 0.003)$ 与 $\mathrm{Pois}(3)$ 在 $k = 0\ldots 11$ 的最大质量差值仅 $3.37\times 10^{-4}$；$30$ 个均匀变量的标准化均值呈现均值为 $+0.010$、标准差为 $1.001$ 且 $94.87\%$ 落于 $[-1.96, 1.96]$ 的正态形态；手写 OLS 公式与矩阵最小二乘解完全吻合（截距 $0.05$，斜率 $1.99$）。

> [!WARNING] 三个最常见的统计与概率误读
> (1) **相关性当作因果，或把零相关当作独立**：设 $X \sim \mathrm{Unif}(-1, 1)$、$Y = X^2$，则 $\operatorname{Cov}(X, Y) = \mathbb{E}[X^3] = 0$（零线性相关），但 $Y$ 完全由 $X$ 决定（绝不独立）；
>   (2) **混淆 $\mathbb{P}(A \mid B)$ 与 $\mathbb{P}(B \mid A)$**：把“患病时阳性率 $99\%$”误读为“阳性时患病率 $99\%$”，忽略低先验基率；
>   (3) **混淆 $p$ 值与原假设为真的概率**：$p = 0.03$ 绝不表示“$H_0$ 有 $3\%$ 概率为真”。

> [!NOTE] 从有限概率走向卷七、卷九与卷十
> 至此，第零卷十四章构建的桥梁全部合龙。本章的 Bayes、期望线性性与 CLT 在卷七第 1–6 章升级为测度概率、鞅论、布朗运动、高维集中与极小极大统计理论；期望线性性也是卷九第 4 章概率方法与随机图阈值的核心引擎；OLS 正交投影与蒙特卡洛思想则直通卷十的数值采样、贝叶斯推断与机器学习。

## 本章习题

1. **14.1** **[基础]**
    承接正文罕见病检验例题（患病率 $1\%$、灵敏度 $99\%$、假阳性率 $5\%$）：假设该患者在**条件独立**下进行了第二次同款检测，结果**再次呈阳性**。用 Bayes 更新计算此人真正患病的后验概率（提示：直接将第一次的后验 $1/6$ 当作第二次的新先验）。
2. **14.2** **[基础]**
    (a) （**赠券收集问题**）麦片盒里随机藏有 $n$ 种等可能赠券之一，利用期望线性性证明：集齐全部 $n$ 种赠券所需的期望购买盒数恰好是 $n H_n = n\sum_{k=1}^n \frac{1}{k}$（提示：记 $T_k$ 为已有 $k - 1$ 种后抽到第 $k$ 种新赠券还需的盒数，服从几何分布）；
    (b) 设 $X$ 均匀取自 $\{-1, 0, 1\}$，令 $Y = X^2$，验证 $\operatorname{Cov}(X, Y) = 0$ 并说明 $X, Y$ 不独立。
3. **14.3** **[进阶]**
    (a) 固定 $\lambda > 0$ 与非负整数 $k$，严格证明 Poisson 极限定理：

$$
\lim_{n\to\infty}\binom{n}{k}\left(\frac{\lambda}{n}\right)^k\left(1 - \frac{\lambda}{n}\right)^{n-k} = e^{-\lambda}\frac{\lambda^k}{k!}.
$$

    (b) 证明指数分布 $T \sim \mathrm{Exp}(\lambda)$ 的无记忆性：对任意 $s, t > 0$，有 $\mathbb{P}(T > s + t \mid T > s) = \mathbb{P}(T > t)$。
4. **14.4** **[进阶]**
    (a) 设独立同分布样本 $X_1, \dots, X_n$ 均值 $\mu$、方差 $\sigma^2$。完整证明 **Bessel 修正**无偏性：$\mathbb{E}\!\left[\frac{1}{n - 1}\sum_{i=1}^n (X_i - \bar{X})^2\right] = \sigma^2$（提示：先展开恒等式 $\sum (X_i - \mu)^2 = \sum (X_i - \bar{X})^2 + n(\bar{X} - \mu)^2$）；
    (b) 已知某分布均值 $50$、标准差 $4$，用 Chebyshev 不等式给出样本值落在 $(40, 60)$ 内的概率下界。
5. **14.5** **[挑战]**
    （**OLS 最小二乘推导与决定系数 $R^2 = \rho_{xy}^2$**）
    (a) 通过对残差平方和 $L(\beta_0, \beta_1) = \sum_{i=1}^n (y_i - \beta_0 - \beta_1 x_i)^2$ 求偏导并置零（以及核验与第 6 章正规方程一致），推导 $\hat{\beta}_1 = \frac{s_{xy}}{s_x^2}$ 与 $\hat{\beta}_0 = \bar{y} - \hat{\beta}_1 \bar{x}$；
    (b) 定义拟合值 $\hat{y}_i = \hat{\beta}_0 + \hat{\beta}_1 x_i$、残差 $e_i = y_i - \hat{y}_i$。证明正交分解 $\sum (y_i - \bar{y})^2 = \sum (\hat{y}_i - \bar{y})^2 + \sum e_i^2$，并据此证明决定系数 $R^2 \coloneqq \frac{\mathrm{SSR}}{\mathrm{SST}}$ 恰好等于样本相关系数的平方 $r_{xy}^2$。
6. **14.6** **[编程]**
    编写 Python（NumPy）脚本完成三项蒙特卡洛实验：(a) 模拟 $50000$ 次 Monty Hall 三门问题，分别统计“坚持原选择”与“换门”的胜率；(b) 对 $n = 10$ 种赠券模拟 $10000$ 次集齐过程，对比平均购买盒数与理论值 $10 H_{10}$；(c) 从指数分布 $\mathrm{Exp}(1)$（$\mu = 1, \sigma = 1$）中每次抽取 $m = 40$ 个样本计算标准化均值，重复 $20000$ 次，验证均值约 $0$、标准差约 $1$ 且落入 $[-1.96, 1.96]$ 的比例接近 $0.95$。
