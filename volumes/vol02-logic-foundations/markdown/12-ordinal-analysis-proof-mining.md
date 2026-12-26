# 第 12 章 序数分析、Gentzen 相容性证明与证明挖掘

> [!TIP] 用可构造序数精确度量证明论强度并提取显式界
> Gödel 第二不完备性定理断言 Peano 算术（PA）无法自证相容性；序数分析（ordinal analysis）则更进一步，精确测定“使 $\mathrm{PRA}+\mathrm{TI}(\alpha)\vdash\mathrm{Con}(T)$ 成立的最小序数 $\alpha$”（对 PA 恰为 $\varepsilon_0$）。依托无穷 $\omega$-规则证明树的切消与快增长层级，本方法不仅给出 Goodstein 与 Paris–Harrington 独立性证明，还与 Gödel Dialectica 解释汇流为 Kohlenbach 证明挖掘，从非构造分析证明中抽出一致有效的定量亚稳态界。

## 12.1 序数记号系统、快增长层级与组合独立性

### 12.1.1 从 $\varepsilon_0$ 到 $\Gamma_0$ 与 Bachmann–Howard 序数

由第 8 章 Cantor 范式（CNF），$\varepsilon_0 = \sup\{\omega, \omega^\omega, \omega^{\omega^\omega}, \dots\}$ 是满足 $\omega^\alpha=\alpha$ 的最小序数；一切 $\alpha<\varepsilon_0$ 均可表示为仅含有限自然数、加法与以 $\omega$ 为底幂运算的良序树（称为序数记号系统），从而可在初等算术 PRA 中编码。

超越 $\varepsilon_0$ 后，定义 **Veblen 层级**（Veblen hierarchy）：

- $\varphi_0(\beta) \coloneqq \omega^\beta$；
- $\varphi_{\alpha+1}(\beta)$ 枚举 $\varphi_\alpha$ 的全部不动点（$\{\xi : \varphi_\alpha(\xi)=\xi\}$）之第 $\beta$ 项（故 $\varphi_1(0)=\varepsilon_0$）；
- 对极限序数 $\lambda$，$\varphi_\lambda(\beta)$ 枚举全部 $\varphi_\alpha$（$\alpha<\lambda$）的公共不动点之第 $\beta$ 项。

满足 $\varphi_\alpha(0)=\alpha$ 的最小序数记为 **Feferman–Schütte 序数** $\Gamma_0$，它标志着直谓（predicative）数学的极限（恰好是第 13 章 $\mathrm{ATR}_0$ 的证明论序数）。为刻画非直谓理论（如 $\mathrm{ID}_1$ 或 Kripke–Platek 集合论 $\mathrm{KP}$），引入首个不可数基数 $\Omega=\omega_1$ 与序数坍缩函数 $\psi$，得到 **Bachmann–Howard 序数** $\psi(\varepsilon_{\Omega+1})$。

### 12.1.2 基本序列与快增长层级

对 $\varepsilon_0$ 及以下的每个极限序数 $\lambda$，指派一列严格递增并收敛于 $\lambda$ 的**基本序列**（fundamental sequence）$\lambda[n]$（$n\in\omega$）：

$$
(\alpha+\omega^{\beta+1})[n] \coloneqq \alpha + \omega^\beta\cdot(n+1),\qquad
  (\alpha+\omega^\gamma)[n] \coloneqq \alpha + \omega^{\gamma[n]}\;(\gamma\text{ 极限}),
$$

以及 $\varepsilon_0[0]\coloneqq 1,\; \varepsilon_0[n+1]\coloneqq\omega^{\varepsilon_0[n]}$。据此定义 **Wainer 快增长层级**（fast-growing hierarchy）$\{f_\alpha\}_{\alpha\le\varepsilon_0}$：

$$
f_0(n) \coloneqq n+1,\qquad f_{\alpha+1}(n) \coloneqq f_\alpha^{(n+1)}(n),\qquad f_\lambda(n) \coloneqq f_{\lambda[n]}(n)\;(\lambda\text{ 极限}),
$$

其中 $f^{(k)}$ 表示 $k$ 次函数复合。易验闭式：$f_1(n)=2n+1$，$f_2(n)=2^{n+1}(n+1)-1$，$f_3(n)$ 的增长与高度为 $n$ 的指数塔相当，$f_\omega(n)=f_{\omega[n]}(n)=f_{n+1}(n)$ 与 Ackermann 函数同阶（且渐近支配一切原始递归函数，习题 12.3）；而著名的组合增长函数 $\mathrm{TREE}(n)$ 则远超 $f_{\Gamma_0}$ 与小 Veblen 序数层级。与之伴随的 **Hardy 层级** $h_0(n)=n,\, h_{\alpha+1}(n)=h_\alpha(n+1),\, h_\lambda(n)=h_{\lambda[n]}(n)$ 满足 $h_{\omega^\alpha}(n)=f_\alpha(n)$（对 $\alpha<\varepsilon_0$）。

### 12.1.3 Goodstein 定理与 Paris–Harrington 独立性

给定正整数 $m$ 与基底 $b\ge 2$，将 $m$ 写成 $b$-进制，再将指数以及指数的指数递归写成 $b$-进制，称为 $m$ 的**遗传 $b$-进制表示**。定义 **Goodstein 序列** $G(m)$：$a_0=m$；若 $a_k>0$，把 $a_k$ 的遗传 $(k+2)$-进制表示中所有出现的底数 $k+2$ 替换为 $k+3$（得到基底提升数 $B_{k+2\to k+3}(a_k)$），再减 $1$ 得 $a_{k+1}$；到达 $0$ 则终止。

尽管 $G(m)$ 在初期增长相当迅猛（例如 $G(4)$ 的峰值为天文数字），但**Goodstein 定理**断言：对每个 $m\in{\mathbb{N}}$，序列 $G(m)$ 必在有限步后归零。证明相当简明（习题 12.1）：将遗传 $(k+2)$-进制中的 $k+2$ 替换为序数 $\omega$ 得到序数 $\sigma_{k+2}(a_k)<\varepsilon_0$；提升基底不改变该序数，而减 $1$ 严格降低序数，由 $\varepsilon_0$ 良序性必在有限步抵达 $0$。

然而 **Kirby–Paris 定理**（1982）证明：Goodstein 定理在 PA 中不可证（因它恰好等价于断言某个类似 $h_{\varepsilon_0}$ 的函数全定义，超出 PA 的可证全递归函数上界 $<f_{\varepsilon_0}$）。同理，**Paris–Harrington 定理**（1977）对有限 Ramsey 定理仅加一项“同色子集 $H$ 是*相对大的*（$|H|\ge\min H$）”条件，所得真算术句子 $\mathrm{PH}$ 仍可在 ZFC 中（由无限 Ramsey 定理与紧致性）轻松证出，却在 PA 中不可证——因为其 Skolem 见证函数增长率恰达 $f_{\varepsilon_0}$ 量级，甚至在 PA 上等价于 PA 的 $1$-相容性（$\Sigma^0_1$-可靠性）。

## 12.2 Gentzen 相容性证明与无穷 $\omega$-规则切消

采用 Schütte 风格的单侧 Tait 演算（公式皆为否定范式 NNF，以自然数闭项 $s,t$ 表达原子等式/不等式，逻辑连结词为 $\land,\lor,\forall,\exists$，命题 $\neg\varphi$ 由 De Morgan 对偶递归定义）。定义公式的**逻辑秩** $\mathrm{rk}(\varphi)$：原子文字（文字及其否定）为 $0$，$\mathrm{rk}(\varphi\land\psi)=\mathrm{rk}(\varphi\lor\psi)=\max(\mathrm{rk}(\varphi),\mathrm{rk}(\psi))+1$，$\mathrm{rk}(\forall x\,\varphi)=\mathrm{rk}(\exists x\,\varphi)=\mathrm{rk}(\varphi)+1$。

记 $\vdash^\alpha_\rho \Gamma$ 表示存在一棵（可计算/原始递归编码的）无穷证明树，其根为有限闭句集 $\Gamma$、良基高度 $\le\alpha$、且树中全部割公式逻辑秩均严格小于 $\rho$。推理规则为：

- **公理**：若 $\Gamma$ 含某条真闭原子文字（如 $2+3=5$ 或 $0\neq 1$），则 $\vdash^0_\rho \Gamma$；
- **$\land$-规则**：由 $\vdash^{\alpha_0}_\rho \Gamma,\varphi_0$ 与 $\vdash^{\alpha_1}_\rho \Gamma,\varphi_1$ 推 $\vdash^\alpha_\rho \Gamma,\varphi_0\land\varphi_1$（$\alpha_0,\alpha_1<\alpha$）；
- **$\lor$-规则**：由 $\vdash^{\alpha_0}_\rho \Gamma,\varphi_j$（$j\in\{0,1\}$）推 $\vdash^\alpha_\rho \Gamma,\varphi_0\lor\varphi_1$（$\alpha_0<\alpha$）；
- **$\omega$-规则（全称）**：若对*每个*自然数 $n\in{\mathbb{N}}$ 均有 $\vdash^{\alpha_n}_\rho \Gamma,\varphi(\bar n)$（$\alpha_n<\alpha$），则推 $\vdash^\alpha_\rho \Gamma,\forall x\,\varphi(x)$；
- **$\exists$-规则**：由某个 $n\in{\mathbb{N}}$ 的 $\vdash^{\alpha_0}_\rho \Gamma,\varphi(\bar n)$ 推 $\vdash^\alpha_\rho \Gamma,\exists x\,\varphi(x)$（$\alpha_0<\alpha$）；
- **割规则（Cut）**：若 $\mathrm{rk}(\varphi)<\rho$，由 $\vdash^{\alpha_0}_\rho \Gamma,\varphi$ 与 $\vdash^{\alpha_1}_\rho \Gamma,\neg\varphi$ 推 $\vdash^\alpha_\rho \Gamma$（$\alpha_0,\alpha_1<\alpha$）。

（弱化规则由直接对树高归纳免费保持：若 $\vdash^\alpha_\rho\Gamma$ 且 $\Gamma\subseteq\Delta$，则 $\vdash^\alpha_\rho\Delta$。）

> [!IMPORTANT] 引理 12.1（降秩归约引理）
> 设 $\mathrm{rk}(\varphi)=\rho$。若 $\vdash^\alpha_\rho \Gamma,\varphi$ 且 $\vdash^\beta_\rho \Delta,\neg\varphi$，则 $\vdash^{\alpha\#\beta}_\rho \Gamma,\Delta$，其中 $\#$ 为 Hessenberg 自然和，即把两个 Cantor 范式中同指数项的系数相加所得的序数；它满足交换律，且对两边均严格递增。

**证明.** 参见习题 12.5 的完整分情形归纳证明（分别处理 $\rho=0$ 真假原子消去、$\land/\lor$ 逆引理与 $\forall/\exists$ 逆引理）。 $\blacksquare$

> [!IMPORTANT] 定理 12.2（Schütte $\omega$-切消与 Gentzen 定理）
> 1. **单步切消**：若 $\vdash^\alpha_{\rho+1}\Gamma$，则 $\vdash^{\omega^\alpha}_\rho\Gamma$。从 $\vdash^\alpha_\rho\Gamma$ 出发，迭代 $\rho$ 次得 $\vdash^{\omega_\rho(\alpha)}_0\Gamma$（其中 $\omega_0(\alpha)=\alpha,\,\omega_{k+1}(\alpha)=\omega^{\omega_k(\alpha)}$）。
> 2. **PA 嵌入**：若 $\mathrm{PA}\vdash\Gamma$，则存在有限自然数 $k, m<\omega$ 使 $\vdash^{\omega+k}_m\Gamma$（关键：任意数学归纳实例 $\varphi(0)\land\forall x\,(\varphi(x)\to\varphi(x+1))\to\forall x\,\varphi(x)$ 先按自然数 $n$ 用 $n$ 次割导出 $\varphi(\bar n)$，高度 $O(n)$，再用一次 $\omega$-规则汇合为高度 $\omega+O(1)$）。
> 3. **Gentzen 相容性定理**：在 $\mathrm{PRA}+\mathrm{TI}(\varepsilon_0)$（至 $\varepsilon_0$ 的无量词超限归纳）中可证明 $\mathrm{Con}(\mathrm{PA})$。

**(1) 与 (3) 证明.** **(1)** 对 $\alpha$ 作超限归纳。公理情形 $\omega^0=1\ge 0$。若末步为非割规则，前提高度 $\alpha_i<\alpha$，由归纳假设得 $\vdash^{\omega^{\alpha_i}}_\rho\Gamma_i$，重施同规则得高度 $\sup_i(\omega^{\alpha_i}+1)\le\omega^\alpha$（极限处因 $\alpha_i<\alpha\implies\omega^{\alpha_i}+1<\omega^{\alpha_i+1}\le\omega^\alpha$，后继处 $\alpha_i\le\beta\implies\omega^\beta+1<\omega^{\beta+1}$）。若末步为割规则（割公式 $\varphi$ 满足 $\mathrm{rk}(\varphi)\le\rho$，前提 $\alpha_0,\alpha_1<\alpha$），归纳假设给出 $\vdash^{\omega^{\alpha_0}}_\rho\Gamma,\varphi$ 与 $\vdash^{\omega^{\alpha_1}}_\rho\Gamma,\neg\varphi$。若 $\mathrm{rk}(\varphi)<\rho$，保留该割得高度 $\max(\omega^{\alpha_0},\omega^{\alpha_1})+1\le\omega^\alpha$；若 $\mathrm{rk}(\varphi)=\rho$，应用引理 12.1 立即得到 $\vdash^{\omega^{\alpha_0}\#\omega^{\alpha_1}}_\rho\Gamma$。由于 $\gamma\coloneqq\max(\alpha_0,\alpha_1)<\alpha$，有 $\omega^{\alpha_0}\#\omega^{\alpha_1}\le\omega^\gamma\cdot 2 < \omega^{\gamma+1}\le\omega^\alpha$，归纳完成。

  **(3)** 反设 $\mathrm{PA}$ 不相容，即 $\mathrm{PA}\vdash\emptyset$。由 (2) 得 $\vdash^{\omega+k}_m\emptyset$，再由 (1) 迭代 $m$ 次得无割证明 $\vdash^{\omega_m(\omega+k)}_0\emptyset$（高度 $\alpha^*\coloneqq\omega_m(\omega+k)<\varepsilon_0$）。然而在无割系统中，任何末步皆不可能推出空序列 $\emptyset$（公理需含真原子文字，其余逻辑规则结论至少含一个复合公式），或者更一般地用 $\mathrm{TI}(\varepsilon_0)$ 对任意 $\alpha<\varepsilon_0$ 验证无割证明树的语义健全性（结论序列必含至少一条真闭句），即得矛盾。注意到整个证明树变换均是原始递归算子，故 $\mathrm{PRA}+\mathrm{TI}(\varepsilon_0)\vdash\mathrm{Con}(\mathrm{PA})$。 $\blacksquare$

同一框架进一步给出 Kreisel–Wainer 刻画：PA 的可证全递归函数（即存在 $\Pi^0_2$ 公式 $\forall x\,\exists y\,\theta(x,y)$ 使 PA 证出全定义的函数）恰好是能在某个 $f_\alpha$（$\alpha<\varepsilon_0$）所界定的时间内计算的函数类。

## 12.3 Gödel Dialectica 翻译与证明挖掘

### 12.3.1 系统 $T$ 与 Dialectica 函数解释

Gödel **系统 $T$** 是带有限高阶类型（$\sigma,\tau ::= {\mathbb{N}} \mid \sigma\to\tau$）的原始递归泛函系统，含组合子 $K,S$ 与各阶原始递归子 $R_\sigma$。**Dialectica 翻译**将任意一阶算术公式 $\varphi$ 映射为形如

$$
\varphi^D \;\equiv\; \exists x\,\forall y\; \varphi_D(x, y)
$$

的 $\exists\forall$ 型高阶范式（其中 $\varphi_D$ 无量词，$x,y$ 为系统 $T$ 中的高阶泛函元组），规则如下：

- 原子公式 $\varphi$：$\varphi^D \equiv \varphi$（$x,y$ 为空元组）；
- 合取：若 $\varphi^D=\exists x\,\forall y\,\varphi_D(x,y)$ 且 $\psi^D=\exists u\,\forall v\,\psi_D(u,v)$，则 $(\varphi\land\psi)^D\equiv\exists x,u\,\forall y,v\,(\varphi_D(x,y)\land\psi_D(u,v))$；
- 析取：$(\varphi\lor\psi)^D\equiv\exists b,x,u\,\forall y,v\,\bigl((b=0\land\varphi_D(x,y))\lor(b\neq 0\land\psi_D(u,v))\bigr)$；
- 存在与全称：$(\exists z\,\varphi(z))^D\equiv\exists z,x\,\forall y\,\varphi_D(x,y,z)$；$(\forall z\,\varphi(z))^D\equiv\exists X\,\forall z,y\,\varphi_D(X(z),y,z)$（Skolem 泛函化）；
- 蕴涵：$(\varphi\to\psi)^D \equiv \exists U, Y\,\forall x, v\,\bigl(\varphi_D(x, Y(x,v)) \to \psi_D(U(x), v)\bigr)$（前件的反例 $Y$ 依赖 $x,v$，后件的见证 $U$ 依赖 $x$，见习题 12.4）。

以 $\varphi^N$ 记 $\varphi$ 的双重否定翻译（Gödel–Gentzen 翻译）。若经典系统 $\mathrm{PA}\vdash\varphi$，则系统 $T$ 中存在可计算高阶泛函元组 $t$ 使得 $\mathrm{HA}^\omega\vdash\forall y\,(\varphi^N)_D(t,y)$。其弱化变体即 **Kreisel 无反例解释**（No-Counterexample Interpretation）：对 $\forall x\,\exists y\,\forall z\,A(x,y,z)$（$A$ 无量词），提取泛函 $Y(x, f)$ 使 $\forall x\,\forall f\,A(x, Y(x,f), f(Y(x,f)))$。

### 12.3.2 Kohlenbach 证明挖掘与亚稳态界

**证明挖掘**（proof mining）将 Dialectica 解释推广至含抽象度量空间、Hilbert 空间与 Banach 空间的数学理论，核心在于提取**亚稳态**（metastability）的定量一致界。考虑 Hilbert 空间 $H$ 上线性压缩算子 $T$（$\|T\|\le1$） 的平均遍历平均值 $A_N f \coloneqq \frac{1}{N}\sum_{n=0}^{N-1} T^n f$（回调卷三第 19 章）。von Neumann 平均遍历定理断言 $\{A_N f\}$ 是 Cauchy 列：

$$
\forall\varepsilon>0\;\exists N\;\forall i,j\ge N,\quad \|A_i f - A_j f\| \le \varepsilon.
$$

该结论本身没有与 $H,T$ 无关的可计算收敛速率 $N(\varepsilon)$；然而其 Kreisel 无反例变换——**亚稳态**表述——为：

$$
\forall\varepsilon>0\;\forall F:{\mathbb{N}}\to{\mathbb{N}}\;\exists N\le\Phi(\varepsilon, F, \|f\|)\;\forall i,j\in[N, F(N)],\quad \|A_i f - A_j f\| \le \varepsilon.
$$

Avigad–Gerhardy–Towsner（2010）利用证明挖掘证明了该界 $\Phi$ 完全*不依赖*空间维数与算子 $T$（仅取决于 $\|f\|/\varepsilon$ 与窗函数 $F$），一个直接的能量估计如下。令 $B=\|f\|$，不妨令 $F(n)\ge n$。从 $x=f$、$d=0$ 开始，使 $x$ 始终为 $f,Tf,\dots,T^d f$ 的凸组合。取 $N=\max(1,\lceil 8dB/\varepsilon\rceil)$。因移位 $k$ 只改变平均和两端至多 $2k$ 项，$i\ge N$ 时有 $\|A_i x-A_i f\|\le 2dB/i\le\varepsilon/4$。若窗内有 $i,j$ 使 $\|A_i f-A_j f\|>\varepsilon$，则 $\|A_i x-A_j x\|>\varepsilon/2$。置 $x'=(A_i x+A_j x)/2$，由平行四边形恒等式得

$$
\|x'\|^2=\tfrac12(\|A_i x\|^2+\|A_j x\|^2)-\tfrac14\|A_i x-A_j x\|^2
  <\|x\|^2-\varepsilon^2/16.
$$

以 $x'$ 代替 $x$，把 $d$ 更新为 $d+F(N)$。能量非负，故至多 $\lfloor16B^2/\varepsilon^2\rfloor$ 次更新后必有稳定窗，按上述递推取所有候选 $N$ 的最大值即可作为 $\Phi$。

## 12.4 代码：Goodstein 轨迹、快增长与亚稳态验证

下面 Python 脚本完成三项验证：(a) 遗传基底提升演算追踪 $G(3)$ 完整归零轨迹与 $G(4)$ 前若干步增长；(b) 快增长层级 $f_0, f_1, f_2, f_3$ 小输入数值；(c) 对一个 $4$ 维旋转矩阵验证 $L^2$ 平均遍历序列在窗函数 $F(N)=2N$ 下的亚稳态稳定性。

```python
import math
import numpy as np

# (a) Hereditary base-b bump (b -> b + 1) and Goodstein sequence
def bump_hereditary(n, b):
    if n == 0:
        return 0
    res = 0
    e = 0
    while n > 0:
        digit = n % b
        if digit > 0:
            res += digit * ((b + 1) ** bump_hereditary(e, b))
        n //= b
        e += 1
    return res

def goodstein(m, max_steps=10):
    seq = [m]
    cur = m
    b = 2
    for _ in range(max_steps):
        if cur == 0:
            break
        cur = bump_hereditary(cur, b) - 1
        seq.append(cur)
        b += 1
    return seq

print("G(3) full trace:", goodstein(3, 20))
print("G(4) first 7 terms:", goodstein(4, 6))

# (b) Fast-growing hierarchy f-alpha with f-{k+1}(n) = f-k to {n+1}(n)
def f_hier(k, n):
    if k == 0:
        return n + 1
    val = n
    for _ in range(n + 1):
        val = f_hier(k - 1, val)
    return val

for k in range(3):
    print(f"f_{k}(0..4) =", [f_hier(k, n) for n in range(5)])
print("f_3(0) =", f_hier(3, 0), "| f_3(1) =", f_hier(3, 1))

# (c) L2 mean ergodic theorem metastability check on a 4D rotation matrix
theta = 0.37
T = np.array([
    [math.cos(theta), -math.sin(theta), 0.0, 0.0],
    [math.sin(theta),  math.cos(theta), 0.0, 0.0],
    [0.0, 0.0, math.cos(2.3 * theta), -math.sin(2.3 * theta)],
    [0.0, 0.0, math.sin(2.3 * theta),  math.cos(2.3 * theta)],
])
v = np.array([0.6, 0.4, 0.5, 0.47])
v /= np.linalg.norm(v)
eps = 0.15
max_N = 120
avgs = [None, v.copy()]  # avgs[n] is the mean of the first n iterates, starting at v
s = v.copy()
for n in range(2, 2 * max_N + 1):
    s = T @ s
    avgs.append((avgs[-1] * (n - 1) + s) / n)

found_N = None
for N in range(1, max_N + 1):
    window = avgs[N : 2 * N + 1]
    spread = max(np.linalg.norm(a - b) for i, a in enumerate(window) for b in window[i+1:])
    if spread <= eps:
        found_N = (N, spread)
        break
print("Metastability window [N, 2N] for eps=0.15:", found_N)
```

## 本章习题

1. **12.1** **[基础]**  设 $\sigma_b(n)\in\varepsilon_0$ 为将正整数 $n$ 的遗传 $b$-进制表示中所有底数 $b$ 替换为序数 $\omega$ 所得序数（$\sigma_b(0)=0$）。证明：对一切 $n>0$ 与 $b\ge 2$，均有 $\sigma_{b+1}\bigl(B_{b\to b+1}(n)-1\bigr) < \sigma_b(n)$，从而完整证出 Goodstein 定理。
2. **12.2** **[基础]**  手工逐步展开遗传进制表示并计算 Goodstein 序列 $G(3)$ 的完整轨迹（证明恰有 $6$ 项并在第 $5$ 次迭代归零）。
3. **12.3** **[进阶]**  对于 $f_0(n)=n+1$、$f_{k+1}(n)=f_k^{(n+1)}(n)$ 与 $f_\omega(n)=f_{n+1}(n)$，证明：每个原始递归函数 $g(x_1,\dots,x_r)$ 均存在 $k\ge 1$ 使得 $g(x_1,\dots,x_r) < f_k(\max(x_1,\dots,x_r)+1)$ 对一切自然数元组恒成立，进而 $f_\omega$ 渐近支配所有原始递归函数。
4. **12.4** **[进阶]**  依据 Dialectica 翻译规则，完整写出蕴涵式

$$
\bigl(\forall x\,\exists y\,A(x,y)\bigr) \;\to\; \bigl(\forall u\,\exists v\,B(u,v)\bigr)
$$

  （$A,B$ 无量词）的 Dialectica 范式，并说明每个见证泛函的依赖变量及类型签名。
5. **12.5** **[挑战]**  完整证明降秩归约引理（引理 12.1）：设 $\mathrm{rk}(\varphi)=\rho$，若 $\vdash^\alpha_\rho\Gamma,\varphi$ 且 $\vdash^\beta_\rho\Delta,\neg\varphi$，则 $\vdash^{\alpha\#\beta}_\rho\Gamma,\Delta$（须严密处理 $\rho=0$ 原子文字、$\land/\lor$ 逆引理以及 $\forall/\exists$ 逆引理全部情形）。
6. **12.6** **[编程]**  编写 Python 程序实现一个微型无量词/全称 $\omega$-证明树 AST（含真假文字、$\land,\lor,\omega,\exists$ 与 Cut 节点及序数高度标号，序数用 CNF 表示），实现单步降秩检查与高度变换 $\alpha\mapsto\omega^\alpha$ 验证器，并在一个含 $\omega^2$ 阶梯高度标号与秩 $1$ 割节点的示例树上校验切消后高度严格不超过 $\omega^\alpha$。
