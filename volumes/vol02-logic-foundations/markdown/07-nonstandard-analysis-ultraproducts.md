# 第 7 章 超积、Ł o\'s 定理与非标准分析

> [!TIP] 用超滤子严格实现无穷小量与局部–整体极限
> 超积（ultraproduct）将一族代数或分析结构的“几乎处处真值”凝聚为一个单一结构。借助 Ł{}o\'s 基本定理，它既在纯模型论内部给出紧致性的代数重证与 $\overline{{\mathbb{F}}_p}$ 到 ${\mathbb{C}}$、${\mathbb{Q}}_p$ 到 ${\mathbb{F}}_p((t))$ 的跨特征/跨局部域迁移桥梁（Lefschetz 原理与 Ax–Kochen–Ershov 原理），又通过在实数上取超幂构造严格含无穷小量与无穷大元的超实数 ${}^*{\mathbb{R}}$，结合饱和性与 Loeb 测度将随机游走直接化为标准布朗运动。

## 7.1 超滤子、超积与 Ł o\'s 基本定理

### 7.1.1 非主超滤子、约化积与 Ł{}o\'s 定理

设 $I$ 为无限指标集。由全部余有限子集组成的 **Fréchet 滤子** $\mathcal{F}_{\mathrm{cof}}\coloneqq\{S\subseteq I : I\setminus S \text{ 有限}\}$ 显然满足有限交性质。由 Zorn 引理，任意具备有限交性质的集族皆可扩张为一个极大真滤子——即**超滤子** $\mathcal{U}$。包含 $\mathcal{F}_{\mathrm{cof}}$ 的超滤子必不含任何单点集 $\{i\}$，称为**非主超滤子**（nonprincipal ultrafilter；相反，主超滤子形如 $\{S\subseteq I : i_0\in S\}$，对应的超积仅退化为单个因子 $\mathcal{M}_{i_0}$）。

给定同一语言 $\mathcal{L}$ 的结构族 $\{\mathcal{M}_i\}_{i\in I}$ 与任意真滤子 $\mathcal{F}$，在笛卡尔积 $\prod_{i\in I} M_i$ 上按 $f\sim_{\mathcal{F}} g \iff \{i\in I : f(i)=g(i)\}\in\mathcal{F}$ 作商，并在 $\mathcal{F}$-大集上逐坐标解释常元、函数与关系，所得结构称为**约化积**；当 $\mathcal{F}=\mathcal{U}$ 为超滤子时，即称为**超积** $\mathcal{M}\coloneqq\prod_{i\in I}\mathcal{M}_i/\mathcal{U}$（若所有因子相同，称为**超幂** $\mathcal{M}_0^I/\mathcal{U}$）。

第 1 章定理 1.6(2) 已陈述并证出了 **Ł{}o\'s 基本定理**：对一切一阶公式 $\varphi(x_1,\dots,x_k)$ 与等价类 $[f_1],\dots,[f_k]\in M$，

$$
\prod_{i\in I}\mathcal{M}_i/\mathcal{U} \models \varphi([f_1],\dots,[f_k])
  \iff \bigl\{i\in I : \mathcal{M}_i\models\varphi(f_1(i),\dots,f_k(i))\bigr\}\in\mathcal{U}.
$$

（归纳关键点：否定由超滤子极大性传递，存在量词由选择公理在 $\mathcal{U}$-大集上逐点选取见证元传递。）更进一步，**Keisler–Shelah 定理**刻画了初等等价的纯代数等价条件：两个同一语言的结构 $\mathcal{A}\equiv\mathcal{B}$，当且仅当存在某个指标集 $I$ 与超滤子 $\mathcal{U}$ 使得两者的超幂**同构**：$\mathcal{A}^I/\mathcal{U} \cong \mathcal{B}^I/\mathcal{U}$。

### 7.1.2 代数与数论应用：Lefschetz 原理与 Ax–Kochen–Ershov 原理

超积将“在所有大素数 $p$ 上成立”转化为单一特征 $0$ 结构上的真值：

1. **Lefschetz 原理**：令 $P$ 为全体素数集，$\mathcal{U}$ 为 $P$ 上非主超滤子。由 Ł{}o\'s 定理，超积 $K\coloneqq\prod_{p\in P}\overline{{\mathbb{F}}_p}/\mathcal{U}$ 满足一切代数闭域公理，且对每个素数 $q$ 均有 $\{p\in P : p\neq q\}\in\mathcal{U}$，故 $K$ 具有特征 $0$。又其基数为 $2^{\aleph_0}=|{\mathbb{C}}|$（因 $|K|\le\aleph_0^{\aleph_0}=2^{\aleph_0}$，且由 $\aleph_1$-饱和或计数易见 $|K|\ge 2^{\aleph_0}$）。由 $\mathrm{ACF}_0$ 不可数范畴性，立即得域同构

$$
\prod_{p\in P}\overline{{\mathbb{F}}_p}/\mathcal{U} \;\cong\; {\mathbb{C}}.
$$

  由此立得 Ax–Grothendieck 定理的极简重证：任意固定次数的单射多项式映射在每个有限域代数闭包 $\overline{{\mathbb{F}}_p}$ 上必满射，故在超积 $\cong{\mathbb{C}}$ 上必满射。
2. **Ax–Kochen–Ershov 原理（衔卷六·第 1 章）**：对于每个素数 $p$，比较 $p$-进数域 ${\mathbb{Q}}_p$ 与特征 $p$ 形式洛朗级数域 ${\mathbb{F}}_p((t))$（二者拥有相同的剩余域 ${\mathbb{F}}_p$ 与值群 ${\mathbb{Z}}$）。Ax–Kochen 与 Ershov 证明：取任意非主超滤子 $\mathcal{U}$ 于素数集 $P$ 上，两者的超积初等等价（在连续统假设下甚至同构）：

$$
\prod_{p\in P}{\mathbb{Q}}_p/\mathcal{U} \;\equiv\; \prod_{p\in P}{\mathbb{F}}_p((t))/\mathcal{U}.
$$

  推论是：对于*任意固定一阶句子* $\varphi$，存在阈值 $p_0(\varphi)$ 使得对一切素数 $p > p_0(\varphi)$ 均有 ${\mathbb{Q}}_p\models\varphi \iff {\mathbb{F}}_p((t))\models\varphi$。经典应用即 Artin 猜想的渐近版本：任意次数 $d$、变元数 $n > d^2$ 的齐次多项式在 ${\mathbb{F}}_p((t))$ 上恒有非平凡零点（Lang 定理），故对一切充分大素数 $p > p_0(d)$ 在 ${\mathbb{Q}}_p$ 上亦必有非平凡零点（即便全局上 Terjanian 在 $d=4, p=2$ 构造了反例）。

## 7.2 超实数 ${}^*{\mathbb{R}}$、迁移原理与饱和性

### 7.2.1 超实数域、无穷小晕与标准部分映射

在自然数集 ${\mathbb{N}}$ 上固定非主超滤子 $\mathcal{U}$，构造超幂 ${}^*{\mathbb{R}} \coloneqq {\mathbb{R}}^{\mathbb{N}} / \mathcal{U}$。通过常值序列 $r\mapsto [(r,r,r,\dots)]$ 将 ${\mathbb{R}}$ 初等嵌入 ${}^*{\mathbb{R}}$（以下视 ${\mathbb{R}}\subseteq {}^*{\mathbb{R}}$）。按 Ł{}o\'s 定理，${}^*{\mathbb{R}}$ 仍是一个有序域，且满足**迁移原理**（Transfer Principle）：任意一阶句子（允许以实数、实函数、实关系为符号，即超结构语言）在 ${\mathbb{R}}$ 中成立，当且仅当其带星号解释在 ${}^*{\mathbb{R}}$ 中成立。

因 $\mathcal{U}$ 非主，序列 $\varepsilon \coloneqq [(1, \frac{1}{2}, \frac{1}{3}, \dots)]$ 满足对一切正实数 $r>0$ 均有 $\{n : 0 < 1/n < r\}\in\mathcal{U}$，故 $0 < \varepsilon < r$（正**无穷小量**）；其倒数 $\omega = 1/\varepsilon = [(1,2,3,\dots)]$ 则为正**无限大元**。据此将 ${}^*{\mathbb{R}}$ 划分为三层：

- **无穷小元**：$\mu(0)\coloneqq\{x\in {}^*{\mathbb{R}} : \forall r\in{\mathbb{R}}_{>0},\; |x|<r\}$（某实数 $a$ 的**晕/单子**为 $\mu(a)\coloneqq a + \mu(0)$，记 $x\approx y \iff x-y\in\mu(0)$）；
- **有限元**：$\mathrm{fin}({}^*{\mathbb{R}})\coloneqq\{x\in {}^*{\mathbb{R}} : \exists r\in{\mathbb{R}}_{>0},\; |x|\le r\}$；
- **无限大元**：${}^*{\mathbb{R}}\setminus\mathrm{fin}({}^*{\mathbb{R}})$。

> [!IMPORTANT] 命题 7.1（标准部分映射）
> 每个有限超实数 $x\in\mathrm{fin}({}^*{\mathbb{R}})$ 均存在**唯一**的标准实数 $r\in{\mathbb{R}}$ 使得 $x\approx r$，记作 $r = \operatorname{st}(x)$。且 $\operatorname{st}:\mathrm{fin}({}^*{\mathbb{R}})\to{\mathbb{R}}$ 是保序环同态（核为无穷小理想 $\mu(0)$，故 $\mathrm{fin}({}^*{\mathbb{R}})/\mu(0)\cong{\mathbb{R}}$）。

**证明.** 令 $S\coloneqq\{a\in{\mathbb{R}} : a\le x\}$。因 $x$ 有限，存在 $R>0$ 使 $-R\le x\le R$，故 $S$ 非空且有上界 $R$。由实数完备性取上确界 $r\coloneqq\sup S\in{\mathbb{R}}$。对任意 $\delta\in{\mathbb{R}}_{>0}$：因 $r-\delta < r$ 不是上界，存在 $a\in S$ 使 $r-\delta < a\le x$；因 $r+\delta > r$ 必不在 $S$ 中，故 $x < r+\delta$。于是 $|x-r|<\delta$（$\forall\delta>0$），即 $x\approx r$。唯一性：若 $r_1\approx x\approx r_2$，则 $|r_1-r_2|$ 小于一切正实数，故 $r_1=r_2$。保加减乘与序关系由无穷小构成 $\mathrm{fin}({}^*{\mathbb{R}})$ 的真理想直接验证。 $\blacksquare$

### 7.2.2 内集 vs 外集、溢出原理与可数饱和性

在超积 ${}^*{\mathbb{R}}$ 的任意子集 $A\subseteq {}^*{\mathbb{R}}$ 中，区分两类截然不同的对象：

- **内集**（internal set）：由一族标准子集 $A_n\subseteq{\mathbb{R}}$ 沿超滤子生成的集合 $[A_n]\coloneqq\{[x_n] : \{n : x_n\in A_n\}\in\mathcal{U}\}$（等价于可用带超实数参数的一阶公式从超结构内部定义）；**所有内集都服从迁移原理**（如非空有上界的内集必有最小上界）。
- **外集**（external set）：无法表示为 $[A_n]$ 形式的集合，如标准自然数集 ${\mathbb{N}}\subset {}^*{\mathbb{N}}$ 与无穷小晕 $\mu(0)\subset {}^*{\mathbb{R}}$。

> [!IMPORTANT] 引理 7.2（溢出原理与可数饱和性）
> 1. **溢出原理（Overspill）**：若内集 $A\subseteq {}^*{\mathbb{N}}$ 包含所有标准自然数（${\mathbb{N}}\subseteq A$），则必存在某个无限大超自然数 $\nu\in {}^*{\mathbb{N}}\setminus{\mathbb{N}}$ 使得 $\{0,1,\dots,\nu\}\subseteq A$（否则 $\{x : \{0,\dots,x\}\subseteq A\}={\mathbb{N}}$ 将是内集，与 ${\mathbb{N}}$ 为外集矛盾，见习题 7.2）。
> 2. **可数饱和性（$\aleph_1$-saturation）**：设 $\{A_k\}_{k<\omega}$ 为 ${}^*{\mathbb{R}}$ 中的可数递减非空内集族（$A_0\supseteq A_1\supseteq\cdots$）。则其交集必然非空：$\bigcap_{k<\omega} A_k \neq \emptyset$。

**(2) 证明.** 将每个内集写成 $A_k = [A_{k,n}]$（$A_{k,n}\subseteq{\mathbb{R}}$）。因 $A_k$ 非空且递减，对每个 $k\ge 0$ 集合 $S_k \coloneqq \{n\in{\mathbb{N}} : A_{0,n}\cap\dots\cap A_{k,n}\neq\emptyset\}\cap\{n : n\ge k\}$ 均属于 $\mathcal{U}$（由于 $\{A_k\}$ 有限交非空，且 $\mathcal{U}$ 非主含所有尾集）。显然 $S_0\supseteq S_1\supseteq\cdots$ 且 $\bigcap_k S_k=\emptyset$。对每个 $n\in{\mathbb{N}}$，定义 $k(n)$ 为使 $n\in S_k$ 的最大下标（若 $n\notin S_0$ 记为无效）；在 $A_{0,n}\cap\dots\cap A_{k(n),n}$ 中挑选一点 $x_n\in{\mathbb{R}}$。对任意固定 $m\in{\mathbb{N}}$，只要 $n\in S_m$ 就有 $k(n)\ge m$，故 $x_n\in A_{m,n}$。因 $S_m\in\mathcal{U}$，由 Ł{}o\'s 定义立得 $x\coloneqq[x_n]\in A_m$（$\forall m$），即 $x\in\bigcap_{k<\omega} A_k$。 $\blacksquare$

### 7.2.3 非标准微积分：紧致、连续与 Peano ODE 存在性

非标准刻画将经典 $\varepsilon$-$\delta$ 嵌套量词替换为直观的晕关系：

- **连续**：$f:D\to{\mathbb{R}}$ 在 $x_0\in D$ 连续 $\iff \forall x\in {}^*D,\; (x\approx x_0 \implies {}^*f(x)\approx f(x_0))$；
- **一致连续**：$f:D\to{\mathbb{R}}$ 在 $D$ 一致连续 $\iff \forall x,y\in {}^*D,\; (x\approx y \implies {}^*f(x)\approx {}^*f(y))$；
- **紧致**：$K\subseteq{\mathbb{R}}$ 紧致 $\iff$ 每个超实点 $x\in {}^*K$ 都是*近标准的*（存在 $r\in K$ 使 $x\approx r$）；由此两行即证闭区间连续函数必一致连续（见习题 7.3）。
- **Peano ODE 局部存在性**：对初值问题 $y'=f(t,y), y(0)=y_0$（$f$ 连续有界），取无限大 $H\in {}^*{\mathbb{N}}\setminus{\mathbb{N}}$ 与无穷小步长 $\Delta t = T/H$，将普通 Euler 折线通过迁移原理在超有限网格 $\{k\Delta t : 0\le k\le H\}$ 上跑完，得到内部折线 $Y(t)$；因其一致 Lipschitz 有界，取标准部分 $y(t)\coloneqq\operatorname{st}(Y(t))$ 即可严格验证 $y$ 满足积分方程 $y(t)=y_0+\int_0^t f(s,y(s))\,\mathrm{d} s$。

## 7.3 Loeb 测度与随机分析应用

### 7.3.1 Carathéodory 扩张与 Loeb 测度空间

在包含 $H\in {}^*{\mathbb{N}}\setminus{\mathbb{N}}$ 个点的超有限集合 $\Omega=\{0,1,\dots,H-1\}$ 上，令 $\mathcal{A}$ 为 $\Omega$ 的全体内部子集代数，并赋予内部均匀计数测度 $\nu(A)\coloneqq \frac{|A|}{H}\in {}^*[0,1]$。定义实值有限可加**前测度** $\mu_0(A)\coloneqq\operatorname{st}(\nu(A))\in[0,1]$。

> [!IMPORTANT] 定理 7.3（Loeb 测度存在定理）
> 前测度 $\mu_0:\mathcal{A}\to[0,1]$ 自动满足 $\sigma$-可加性条件，因而经 Carathéodory 外测度扩张（回调卷三·第 4 章）唯一延拓为一个完备的 $\sigma$-可加概率测度空间 $(\Omega, L(\mathcal{A}), \mu_L)$，称为 **Loeb 测度空间**。

**证明.** 检验 Carathéodory 延拓的 $\sigma$-可加性条件：设 $\{A_k\}_{k<\omega}\subseteq\mathcal{A}$ 为两两互斥内集，且其并集 $A\coloneqq\bigcup_{k<\omega} A_k$ 仍落入 $\mathcal{A}$ 内。考察递减内集族 $B_m\coloneqq A\setminus\bigcup_{k=0}^m A_k \in \mathcal{A}$。显然 $\bigcap_{m<\omega} B_m = \emptyset$。由引理 7.2(2)（**$\aleph_1$-饱和性**），必存在某个有限下标 $M\in{\mathbb{N}}$ 使 $B_M = \emptyset$，即 $A = \bigcup_{k=0}^M A_k$ 事实上只是一个*有限并*（从而对所有 $k>M$ 有 $A_k=\emptyset$）。因 $\mu_0$ 有限可加，立得 $\mu_0(A)=\sum_{k=0}^M \mu_0(A_k)=\sum_{k=0}^\infty \mu_0(A_k)$。 $\blacksquare$

### 7.3.2 Anderson 定理：超有限随机游走构建布朗运动

取超有限时间网格 $T=\{0, 1/H, 2/H, \dots, 1\}$（$H\in {}^*{\mathbb{N}}\setminus{\mathbb{N}}$），样本空间为全体长度为 $H$ 的内部符号序列 $\Omega=\{-1, +1\}^H$，配以 Loeb 均匀概率测度 $\mu_L$。定义内部随机游走（按 $\Delta t = 1/H$ 标度）：

$$
W(\omega, t) \;\coloneqq\; \frac{1}{\sqrt{H}}\sum_{k=1}^{\lfloor Ht \rfloor} \omega_k + \text{线性插值}.
$$

注意每一步的增量平方恰好确定地等于 $\bigl(\frac{\pm 1}{\sqrt{H}}\bigr)^2 = \frac{1}{H}$，累加至 $t$ 恰得二次变差 $[W]_t = t$。**Anderson 定理**证明：对 $\mu_L$-几乎所有样本路径 $\omega\in\Omega$，内部路径 $W(\omega,\cdot)$ 皆在 $[0,1]$ 上 $S$-连续（即 $s\approx t\implies W(\omega,s)\approx W(\omega,t)$），且其标准部分 $B(\omega, t)\coloneqq\operatorname{st}(W(\omega, t))$ 恰好构成一个**标准布朗运动**（回调卷七·第 3 章），甚至能将 It\^o 随机积分 $\int H\,\mathrm{d} B$ 还原为普通超有限黎曼–Stieltjes 和的标准部分。

同一超积范式也在组合与代数中催生了**伪有限群**与**超有限图极限**（如 Tao 利用超积把有限算术组合的 Balog–Szemerédi–Gowers 与正则性引理转化为 Loeb 测度空间上的遍历结构定理）。

> [!WARNING] 对“外集”误用迁移原理与非标准逻辑量词误读
> (1) **外集不可套用迁移原理**：无穷小晕 $\mu(0)$ 在 ${}^*{\mathbb{R}}$ 中非空且有上界（例如 $1$），却**不存在最小上界**（若 $u$ 是上界则 $u/2$ 仍是更小的正非无穷小上界）。这并不违反实数完备性的迁移定理，因为迁移仅保证“非空有上界*内集*必有最小上界”，而 $\mu(0)$ 是外集。
>   (2) **非主超滤子非构造性**：由 Zorn 引理存在非主超滤子无法显式写出（在无选择公理的 Solovay 模型中甚至不存在非主超滤子），但所有经迁移导出的标准实数定理本身不依赖特定超滤子的选取。

## 7.4 代码镜像：超有限随机游走与 Artin 形式数值检验

### Python (NumPy)：超有限随机游走二次变差与有限域二次/三次型零点检验

下方脚本模拟大步数 $N = 10^4$ 的标度对称随机游走（Anderson 构造的有限近似），验证二次变差 $[B]_t \approx t$ 与正态末值分布；随后在素数 $p\in\{3,5,7,11,13\}$ 上检验 ${\mathbb{F}}_p$ 上 $3$-元二次型（$n=3>d=2$，满足 Chevalley–Warning 条件）的非平凡零点存在性（对照 Chevalley–Warning 与 Ax–Kochen）。

```python
import math, numpy as np

# 1) Anderson 超有限随机游走有限近似 (N=10000 步, 1000 条样本轨)
rng = np.random.default_rng(2026)
N, M = 10000, 1000
steps = rng.choice([-1.0, 1.0], size=(M, N)) / math.sqrt(N)
W = np.cumsum(steps, axis=1)
qv_end = np.sum(steps ** 2, axis=1)
print(f"Walk QV at t=1: min={qv_end.min():.6f}, max={qv_end.max():.6f} (exact 1.0)")
print(f"W(1): mean={W[:, -1].mean():+.4f}, var={W[:, -1].var():.4f} (theory 0, 1)")
# 校验 t=0.5 处的二次变差
qv_half = np.sum(steps[:, :N//2] ** 2, axis=1)
print(f"Walk QV at t=0.5: {qv_half[0]:.6f} (exact 0.5)")

# 2) 检验 3 元二次型 x to 2 + y to 2 + z to 2 = 0 (mod p) 非平凡零点 (Chevalley-Warning: n=3 > d=2)
def has_nontriv_zero_q(p):
    sq = { (x * x) % p for x in range(p) }
    for x in range(p):
        for y in range(p):
            if x == 0 and y == 0:
                continue
            rem = (-(x * x + y * y)) % p
            if rem in sq:
                return True, (x, y)
    return False, None

for p in (3, 5, 7, 11, 13):
    ok, wit = has_nontriv_zero_q(p)
    print(f"x^2+y^2+z^2=0 mod {p:2d}: nontrivial zero={ok} (sample x,y={wit})")
```

  **运行结果与观察**：随机游走在每条路径上的二次变差精确恒等于 $t$（$t=1$ 时最小最大均精确为 $1.000000$，$t=0.5$ 时为 $0.500000$），末值均值接近 $0$、方差接近 $1$；全部测试素数上 $x^2+y^2+z^2\equiv 0\pmod{p}$ 均存在非平凡零点（这正是由 Chevalley–Warning 与 Hensel 引理支撑的 Ax–Kochen 局部零点原型）。

> [!NOTE] 从超积模型论走向公理集合论与力迫宇宙
> 至此第二编“模型论与非标准分析”收束。构造非主超滤子与证明 Keisler–Shelah、Loeb 测度过程中，我们反复借用了选择公理（Zorn 引理）与无限基数算术。第三编（第 8–11 章）将把聚光灯转向数学宇宙自身的地基：从 ZFC 公理系统、序数与基数算术出发，建构 Gödel 可构造宇宙 $L$、Cohen 力迫扩张 $M[G]$、大基数层级与描述集合论。

## 本章习题

1. **7.1** **[基础]**  设 $P$ 为全体素数集，$\mathcal{U}$ 为 $P$ 上非主超滤子。直接利用 Ł{}o\'s 定理严格证明超积 $K\coloneqq\prod_{p\in P}\overline{{\mathbb{F}}_p}/\mathcal{U}$ 是特征 $0$ 的代数闭域（即 $K\models\mathrm{ACF}_0$）。
2. **7.2** **[基础]**  (1) 证明标准自然数集 ${\mathbb{N}}$ 是 ${}^*{\mathbb{N}}$ 的**外集**（提示：若 ${\mathbb{N}}$ 为内集，则由迁移原理它有非空补集 ${}^*{\mathbb{N}}\setminus{\mathbb{N}}$ 含最小元 $\nu_0$，考察 $\nu_0 - 1$ 导出矛盾）；(2) 据此完整证明溢出原理（引理 7.2(1)）。
3. **7.3** **[进阶]**  利用第 7.2 节的非标准刻画，完整证明：闭区间 $[a,b]\subset{\mathbb{R}}$ 上的任意连续函数 $f:[a,b]\to{\mathbb{R}}$ 必在 $[a,b]$ 上一致连续（不直接引用 $\varepsilon$-$\delta$ 覆盖论证）。
4. **7.4** **[进阶]**  利用超实数 ${}^*{\mathbb{R}}$ 的近标准刻画与迁移原理，证明闭区间 $[a,b]$ 的 Heine–Borel 有限子覆盖定理：若开集族 $\{U_i\}_{i\in I}$ 覆盖 $[a,b]$，则必存在有限子集 $I_0\subseteq I$ 使 $\{U_i\}_{i\in I_0}$ 覆盖 $[a,b]$（提示：反设无有限子覆盖，对每个有限集 $F\subseteq I$ 取 $x_F\in[a,b]\setminus\bigcup_{i\in F} U_i$，利用紧致性/饱和性在 ${}^*[a,b]$ 中找出避开全部 ${}^*U_i$ 的点 $x^*$，取 $r=\operatorname{st}(x^*)$ 导出矛盾）。
5. **7.5** **[挑战]**  设 $f:[0,1]\to{\mathbb{R}}$ 为连续函数，$H\in {}^*{\mathbb{N}}\setminus{\mathbb{N}}$ 为无限大超自然数，$\Omega=\{0,1,\dots,H-1\}$ 上赋 Loeb 均匀概率测度 $\mu_L$。定义内部阶梯函数 $g(\omega)\coloneqq {}^*f(\omega/H)$，并证：(1) $\operatorname{st}(g(\omega)) = f(\operatorname{st}(\omega/H))$ 处处成立且 Loeb 可测；(2) 标准黎曼积分恰好等于超有限黎曼和的标准部分，进而等于 Loeb 积分：

$$
\int_0^1 f(x)\,\mathrm{d} x \;=\; \operatorname{st}\!\left(\frac{1}{H}\sum_{k=0}^{H-1} {}^*f\!\left(\frac{k}{H}\right)\right) \;=\; \int_\Omega \operatorname{st}\!\bigl(g(\omega)\bigr)\,\mathrm{d}\mu_L(\omega).
$$
6. **7.6** **[编程]**  编写 Python（NumPy）脚本模拟 $N=10^4$ 步标度对称随机游走（共 $5000$ 条轨迹），统计运行极大值 $M_1 = \max_{0\le k\le N} W(k/N)$ 的经验尾概率 $\mathbb{P}(M_1 \ge a)$（$a\in\{0.5, 1.0, 1.5, 2.0\}$），验证它精确趋近于反射原理理论值 $\mathbb{P}(|Z|\ge a) = \operatorname{erfc}(a/\sqrt{2})$。
