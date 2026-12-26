# 第 3 章 量子可积系统：Bethe 拟设、转让矩阵与 Yangian 代数

> [!TIP] 以 Yang–Baxter 方程统一量子自旋链、二维格点模型与量子群
> 第 2 章展示了一维经典非线性偏微分方程的可积机制：将非线性方程改写为含谱参数的零曲率相容条件，进而由 Lax 矩阵的迹生成无穷族对合守恒量。在量子多体系统与二维经典统计力学中，经典场变量提升为希尔伯特空间上的非交换算子，零曲率条件相应地升格为算子值单值矩阵 $T(u)$ 的 RTT 关系，而维系其结合性与对称性的核心结构方程正是带谱参数的 Yang–Baxter 方程。
>
>   围绕这条主线，本章首先从二维六顶点模型与星–三角关系出发，构造有理与三角 $R$-矩阵，证明转移矩阵族两两对易，并通过对数导数提取周期一维 Heisenberg XXX 与 XXZ 自旋链哈密顿量；随后对比坐标 Bethe 拟设与 Faddeev 量子反散射方法（QISM）中的代数 Bethe 拟设，完整推导“无用项抵消”机制、反铁磁热力学极限下的 Hulthén 积分方程与低能自旋子色散；继而引入 Drinfeld Yangian 代数 $Y({\mathfrak{sl}}_2)$、量子仿射代数 $U_q(\widehat{{\mathfrak{sl}}}_2)$、Baxter $TQ$-方程、Gaudin/KZ 方程，以及随机六顶点模型与非对称简单排斥过程（ASEP）的规范相似变换；最后剖析 Bethe 拟设完备性中的奇异根陷阱与 Mukhin–Tarasov–Varchenko 代数判准，并给出全链路 Python 数值验证。

## 3.1 Yang–Baxter 方程、RTT 关系与二维顶点模型

设 $V$ 为有限维复向量空间（本章核心情形取 $V \coloneqq {\mathbb{C}}^2$，配标准基 $e_1 = \ket{\uparrow} = \binom{1}{0}$、$e_2 = \ket{\downarrow} = \binom{0}{1}$）。记 $P \in \operatorname{End}(V \otimes V)$ 为置换算子 $P(x \otimes y) = y \otimes x$。在张量基 $\{e_1\otimes e_1, e_1\otimes e_2, e_2\otimes e_1, e_2\otimes e_2\}$ 下，以 Pauli 矩阵 $\sigma^x, \sigma^y, \sigma^z$ 及升降算子 $\sigma^\pm = \frac{1}{2}(\sigma^x \pm i\sigma^y)$ 表示，有

$$
P = \left(\begin{smallmatrix} 1 & 0 & 0 & 0 \\ 0 & 0 & 1 & 0 \\ 0 & 1 & 0 & 0 \\ 0 & 0 & 0 & 1 \end{smallmatrix}\right)
    = \frac{1}{2}\Bigl(I \otimes I + \sum_{\alpha \in \{x,y,z\}} \sigma^\alpha \otimes \sigma^\alpha\Bigr). \tag{3.1}
$$

对三重张量积 $V_1 \otimes V_2 \otimes V_3$（$V_j \cong V$）及任意 $A \in \operatorname{End}(V \otimes V)$，记 $A_{12} \coloneqq A \otimes I_3$、$A_{23} \coloneqq I_1 \otimes A$ 与 $A_{13} \coloneqq P_{23} A_{12} P_{23}$，表示 $A$ 分别作用于对应编号的两个张量因子并在其余因子上为恒等算子。

### 3.1.1 带谱参数 Yang–Baxter 方程与六顶点模型

在卷四第 15 章中，量子群 $U_q({\mathfrak{sl}}_2)$ 的常值 $R$-矩阵赋予其表示范畴以辫幺半结构，诱导辫群在张量幂上的作用。引入复**谱参数**（spectral parameter）$u \in {\mathbb{C}}$，便得到支配量子可积系统与二维可解格点模型的核心三次方程。

> [!NOTE] 定义 3.1（带谱参数 Yang–Baxter 方程）
> 设 $R : {\mathbb{C}} \to \operatorname{End}(V \otimes V)$ 为亚纯（或解析）算子值函数。称 $R(u)$ 满足**带谱参数 Yang–Baxter 方程**（spectral-parameter Yang–Baxter equation，简称 YBE），若在 $\operatorname{End}(V_1 \otimes V_2 \otimes V_3)$ 中对一般 $u, v \in {\mathbb{C}}$ 成立
>
> $$
> R_{12}(u - v)\, R_{13}(u)\, R_{23}(v) = R_{23}(v)\, R_{13}(u)\, R_{12}(u - v). \tag{3.2}
> $$
>
>   定义辫形式算子 $\check{R}(u) \coloneqq P R(u)$，它在 $V_1 \otimes V_2 \otimes V_3$ 中等价地满足**辫形式 Yang–Baxter 方程**
>
> $$
> \check{R}_{12}(u - v)\, \check{R}_{23}(u)\, \check{R}_{12}(v) = \check{R}_{23}(v)\, \check{R}_{12}(u)\, \check{R}_{23}(u - v). \tag{3.3}
> $$
>
>   此外，若存在非零标量 $c_0$ 使 $R(0) = c_0 P$，称 $R$ 满足**正则性**（regularity）；若存在标量函数 $\zeta(u)$ 使 $R_{12}(u) R_{21}(-u) = \zeta(u) I$（其中 $R_{21}(u) \coloneqq P R_{12}(u) P$），称 $R$ 满足**幺正性**（unitarity）。

式 (3.2) 与 (3.3) 的等价性只需展开 $\check{R}_{12}(x) \check{R}_{23}(x+y) \check{R}_{12}(y) = P_{12} P_{23} P_{12} R_{23}(x) R_{13}(x+y) R_{12}(y)$ 并利用 $P_{12} P_{23} P_{12} = P_{23} P_{12} P_{23}$ 及替换 $(x, y) \mapsto (v, u-v)$ 即可验证。对三角解先以对角规范变换将两个非对角权重 $c$ 换为 $c\,e^{\pm iu}$，再令 $u$、$v$、$u - v$ 沿虚方向同趋无穷，式 (3.3) 便退化为卷四第 15 章的常值辫关系 $\check{R}_{12}\check{R}_{23}\check{R}_{12} = \check{R}_{23}\check{R}_{12}\check{R}_{23}$。

在二维正方格点统计力学中，**六顶点模型**（six-vertex model）将每条边赋予二值箭头（等价于自旋状态 $\uparrow, \downarrow$），并在每个顶点处施加**冰规则**（ice rule）：进入顶点的箭头数等于离开顶点的箭头数（恰为 $2$ 进 $2$ 出）。满足冰规则的局部构型共有 $6$ 种；在箭头反转对称假设下，它们按成对 Boltzmann 权重 $a, b, c$ 归类，自然编码为 $\operatorname{End}({\mathbb{C}}^2 \otimes {\mathbb{C}}^2)$ 上的 $4 \times 4$ 矩阵

$$
R(a, b, c) \coloneqq \begin{pmatrix} a & 0 & 0 & 0 \\ 0 & b & c & 0 \\ 0 & c & b & 0 \\ 0 & 0 & 0 & a \end{pmatrix}. \tag{3.4}
$$

式 (3.2) 在格点图景中即**星–三角恒等式**（star–triangle relation）：三条携带谱参数 $u_1, u_2, u_3$ 的格线两两相交，将其中一条线滑过另两条线的交点不改变配分权重之和。

> [!IMPORTANT] 命题 3.2（六顶点模型的三角与有理 $R$-矩阵解）
> 设 $R_k = R(a_k, b_k, c_k)$（$k = 1, 2, 3$）形如式 (3.4) 且 $a_k b_k c_k \neq 0$。
>
> 1. 三矩阵满足 $R_{12}^{(1)} R_{13}^{(2)} R_{23}^{(3)} = R_{23}^{(3)} R_{13}^{(2)} R_{12}^{(1)}$ 的必要条件是三者的各向异性不变量 $\Delta(a, b, c) \coloneqq \frac{a^2 + b^2 - c^2}{2ab}$ 两两相等，即 $\Delta_1 = \Delta_2 = \Delta_3$。
> 2. 固定 $\gamma \in {\mathbb{C}} \setminus \pi{\mathbb{Z}}$，三角六顶点 $R$-矩阵
>
> $$
> R_{\mathrm{XXZ}}(u) \coloneqq R\bigl(\sin(u + \gamma),\, \sin u,\, \sin\gamma\bigr) \tag{3.5}
> $$
>
>     具有与 $u$ 无关的不变量 $\Delta = \cos\gamma$，满足带谱参数 YBE (3.2)、正则性 $R_{\mathrm{XXZ}}(0) = \sin\gamma \cdot P$ 与幺正性 $R_{\mathrm{XXZ},12}(u) R_{\mathrm{XXZ},21}(-u) = \sin(\gamma + u)\sin(\gamma - u) I$。
> 3. 令 $u \mapsto -i\gamma u$ 并取各向同性极限 $\gamma \to 0$，得有理 $R$-矩阵（$\Delta = 1$）
>
> $$
> R(u) \coloneqq \lim_{\gamma \to 0} \frac{i}{\sin\gamma} R_{\mathrm{XXZ}}(-i\gamma u) = u I + i P, \tag{3.6}
> $$
>
>     它满足 (3.2)、$R(0) = iP$ 与 $R_{12}(u) R_{21}(-u) = -(u^2 + 1)I$。

**证明.** (1) 在 ${\mathbb{C}}^2 \otimes {\mathbb{C}}^2 \otimes {\mathbb{C}}^2$ 标准基下，由冰规则（总 $\sigma^z$ 守恒）与全局自旋反转对称，$8 \times 8$ 矩阵差 $R_{12}^{(1)} R_{13}^{(2)} R_{23}^{(3)} - R_{23}^{(3)} R_{13}^{(2)} R_{12}^{(1)}$ 的 $64$ 个分量中有 $52$ 个恒零，其余 $12$ 个分量归结为 $3$ 个独立标量方程：

$$
a_1 b_2 c_3 = a_2 b_1 c_3 + b_3 c_1 c_2, \quad
    a_1 a_3 c_2 = a_2 c_1 c_3 + b_1 b_3 c_2, \quad
    a_3 b_2 c_1 = a_2 b_3 c_1 + b_1 c_2 c_3. \tag{3.7}
$$

  由第三式解得 $b_1 = \frac{a_3 b_2 - a_2 b_3}{c_2 c_3} c_1$，代入第一式得 $a_1 b_2 c_2 c_3 = \bigl(a_2 a_3 b_2 + b_3(c_2^2 - a_2^2)\bigr) c_1$。将二式代入第二式并同乘 $b_2 c_3 / c_1$，整理得 $a_2 b_2 (a_3^2 + b_3^2 - c_3^2) = a_3 b_3 (a_2^2 + b_2^2 - c_2^2)$，即 $\Delta_3 = \Delta_2$；交换下标同理得 $\Delta_1 = \Delta_2$。

  (2) 对 $a(u) = \sin(u+\gamma)$、$b(u) = \sin u$、$c(u) = \sin\gamma$，由和差化积 $a(u)^2 + b(u)^2 - c(u)^2 = \sin^2(u+\gamma) + \sin(u+\gamma)\sin(u-\gamma) = 2\sin(u+\gamma)\sin u\cos\gamma$，故 $\Delta = \cos\gamma$。取 $u_1 = u - v$、$u_2 = u$、$u_3 = v$ 并约去 $\sin\gamma$，式 (3.7) 依次化为

$$
\begin{aligned}
\sin(u-v+\gamma)\sin u - \sin(u+\gamma)\sin(u-v) &= \sin\gamma\sin v, \\
    \sin(u-v+\gamma)\sin(v+\gamma) - \sin(u-v)\sin v &= \sin(u+\gamma)\sin\gamma, \\
    \sin(v+\gamma)\sin u - \sin(u+\gamma)\sin v &= \sin(u-v)\sin\gamma.
\end{aligned}
$$

  对左端应用积化和差 $\sin A\sin B = \frac{1}{2}[\cos(A-B)-\cos(A+B)]$，交叉余弦项两两抵消，三式恒成立。正则性由 $\sin 0 = 0$ 直接读出；由 $R_{\mathrm{XXZ},21}(-u) = R_{\mathrm{XXZ}}(-u)$ 及 $\sin^2\gamma - \sin^2 u = \sin(\gamma+u)\sin(\gamma-u)$ 即得幺正性。

  (3) 令 $u \mapsto -i\gamma u$ 后，$\frac{i}{\sin\gamma}\sin(\gamma - i\gamma u) \to u + i$、$\frac{i}{\sin\gamma}\sin(-i\gamma u) \to u$、$\frac{i}{\sin\gamma}\sin\gamma = i$，逐元取极限得 $R(u) = uI + iP$；YBE 经极限保持，幺正性由 $(uI+iP)(-uI+iP) = -(u^2+1)I$ 直接验证。 $\blacksquare$

六顶点模型相图由 $\Delta = \cos\gamma$ 刻画，包含三个基准特例：(1) **自由费米子线**（free-fermion line）：$\Delta = 0$（$\gamma = \frac{\pi}{2}$），权重满足 $a^2 + b^2 = c^2$，映射至无相互作用格点费米子（XX 自旋链）；(2) **二维正方冰模型**（square ice model）：取等权 $a = b = c = 1$（$\gamma = u = \frac{\pi}{3}$，$\Delta = \frac{1}{2}$），在热力学极限 $N \to \infty$ 下 Lieb 借助 Bethe 拟设求得单位格点残余熵精确值 $W = \lim_{N \to \infty} Z_N^{1/N} = \bigl(\frac{4}{3}\bigr)^{3/2} = \frac{8}{3\sqrt{3}} \approx 1.539601$（每格点熵 $s = \frac{3}{2}\ln\frac{4}{3}$）；(3) **各向同性有理点**：$\Delta = 1$ 对应 $\mathrm{SU}(2)$ 对称 Heisenberg XXX 链。

### 3.1.2 RTT 关系、转移矩阵对易族与局域哈密顿量

为将单点相互作用编织为 $L$ 格点周期量子链（总希尔伯特空间 ${\mathcal{H}} \coloneqq V_1 \otimes \cdots \otimes V_L \cong ({\mathbb{C}}^2)^{\otimes L}$），引入二维**辅助空间**（auxiliary space）$V_a \cong {\mathbb{C}}^2$。

> [!NOTE] 定义 3.3（Lax 算子、单值矩阵、RTT 关系与转移矩阵）
> 设 $R(u) \in \operatorname{End}(V \otimes V)$ 为 YBE 的解。
>
> 1. 称算子族 $L_{a,n}(u) \in \operatorname{End}(V_a \otimes V_n)$（$n = 1, \dots, L$）为第 $n$ 格点的**局域量子 Lax 算子**（local quantum Lax operator），若满足局域 RLL 交织关系
>
> $$
> R_{ab}(u - v)\, L_{a,n}(u)\, L_{b,n}(v) = L_{b,n}(v)\, L_{a,n}(u)\, R_{ab}(u - v). \tag{3.8}
> $$
>
>     取**基本（均匀）模型** $L_{a,n}(u) \coloneqq R_{a,n}(u)$ 时，式 (3.8) 即为 YBE (3.2)。
> 2. 定义沿量子链有序乘积构成的**单值矩阵**（monodromy matrix）$T_a(u) \in \operatorname{End}(V_a \otimes {\mathcal{H}})$：
>
> $$
> T_a(u) \coloneqq L_{a,1}(u)\, L_{a,2}(u) \cdots L_{a,L}(u)
>       = \begin{pmatrix} A(u) & B(u) \\ C(u) & D(u) \end{pmatrix}_a, \tag{3.9}
> $$
>
>     其中 $A(u), B(u), C(u), D(u) \in \operatorname{End}({\mathcal{H}})$。其整体交织关系
>
> $$
> R_{ab}(u - v)\, T_a(u)\, T_b(v) = T_b(v)\, T_a(u)\, R_{ab}(u - v) \tag{3.10}
> $$
>
>     称为 **RTT 关系**（RTT relation）。
> 3. 对辅助空间 $V_a$ 取偏迹，定义**转移矩阵**（transfer matrix，亦称**转让矩阵**）$t(u) \coloneqq \operatorname{Tr}_a T_a(u) = A(u) + D(u) \in \operatorname{End}({\mathcal{H}})$。

在二维 $L \times N_y$ 周期环面六顶点模型中，横向一行 $L$ 个顶点的权重矩阵对水平边界箭头求和后恰为转移矩阵 $t(u)$，因此整个环面的配分函数表示为 $Z_{L \times N_y} = \operatorname{Tr}_{{\mathcal{H}}}\bigl(t(u)^{N_y}\bigr)$。

> [!IMPORTANT] 定理 3.4（转移矩阵对易族与局域 XXX/XXZ 哈密顿量）
> 设 $R(u)$ 满足 YBE (3.2) 且对一般 $u \in {\mathbb{C}}$ 可逆，局域 Lax 算子 $L_{a,n}(u)$ 满足 (3.8)。
>
> 1. 单值矩阵 $T_a(u)$ 满足 RTT 关系 (3.10)，且转移矩阵构成单参数对易算子族：$[t(u), t(v)] = 0$（$\forall\, u, v \in {\mathbb{C}}$）。
> 2. 若进一步取均匀正则模型 $L_{a,n}(u) = R_{a,n}(u)$（$R(0) = c_0 P$，$c_0 \neq 0$），则 $t(0) = c_0^L U_L$（$U_L$ 为左循环移位算子 $U_L\ket{\alpha_1,\dots,\alpha_L} = \ket{\alpha_2,\dots,\alpha_L,\alpha_1}$），且对数导数提取最近邻两体局域算子（约定 $L + 1 \equiv 1$）：
>
> $$
> \left. c_0 \frac{\mathrm{d}}{\mathrm{d} u} \ln t(u) \right|_{u=0}
>       \coloneqq c_0\, t'(0)\, t(0)^{-1}
>       = \sum_{n=1}^{L} R'_{n, n+1}(0)\, P_{n, n+1}. \tag{3.11}
> $$
> 3. 对三角解 (3.5)（$c_0 = \sin\gamma$）与有理解 (3.6)（$c_0 = i$），式 (3.11) 分别导出周期 Heisenberg XXZ 与 XXX 自旋链哈密顿量（$S_n^\alpha \coloneqq \frac{1}{2}\sigma_n^\alpha$）：
>
> $$
> \begin{align*}
> H_{\mathrm{XXZ}}
>       &\coloneqq \frac{1}{4}\sum_{n=1}^{L}\bigl(\sigma_n^x\sigma_{n+1}^x + \sigma_n^y\sigma_{n+1}^y + \Delta\,\sigma_n^z\sigma_{n+1}^z\bigr)
>       = \left.\frac{\sin\gamma}{2}\frac{\mathrm{d}}{\mathrm{d} u}\ln t_{\mathrm{XXZ}}(u)\right|_{u=0} - \frac{L\Delta}{4} I, \tag{3.12} \\
>       H_{\mathrm{XXX}}
>       &\coloneqq \sum_{n=1}^{L}\sum_{\alpha \in \{x,y,z\}} S_n^\alpha S_{n+1}^\alpha
>       = \frac{1}{2}\sum_{n=1}^{L}\bigl(P_{n, n+1} - \tfrac{1}{2}I\bigr)
>       = \left.\frac{i}{2}\frac{\mathrm{d}}{\mathrm{d} u}\ln t(u)\right|_{u=0} - \frac{L}{4} I. \tag{3.13}
> \end{align*}
> $$

**证明.** (1) 对 $L$ 归纳验证 RTT 关系。$L = 1$ 即为 (3.8)。若 $T_a^{(L-1)}(u) = L_{a,1}(u)\cdots L_{a,L-1}(u)$ 满足 RTT，则因 $L_{a,L}(u)$ 与 $T_b^{(L-1)}(v)$ 作用于不同张量因子而彼此对易，有

$$
\begin{aligned}
R_{ab}(u-v) T_a(u) T_b(v)
    &= R_{ab}(u-v) T_a^{(L-1)}(u) T_b^{(L-1)}(v) L_{a,L}(u) L_{b,L}(v) \\
    &= T_b^{(L-1)}(v) T_a^{(L-1)}(u) R_{ab}(u-v) L_{a,L}(u) L_{b,L}(v) \\
    &= T_b^{(L-1)}(v) T_a^{(L-1)}(u) L_{b,L}(v) L_{a,L}(u) R_{ab}(u-v) = T_b(v) T_a(u) R_{ab}(u-v).
\end{aligned}
$$

  对一般 $u, v$，$R_{ab}(u-v)$ 可逆；式 (3.10) 右乘 $R_{ab}(u-v)^{-1}$ 并在 $V_a \otimes V_b$ 上取偏迹，由迹的循环不变性得 $t(u) t(v) = \operatorname{Tr}_{ab}\bigl(R_{ab}^{-1} T_b(v) T_a(u) R_{ab}\bigr) = t(v) t(u)$，由连续性延拓至全体 $u, v \in {\mathbb{C}}$。

  (2) 在 $u = 0$ 处 $L_{a,n}(0) = c_0 P_{a,n}$。将 $P_{a,1}\cdots P_{a,L}$ 依次作用于 $\ket{s}_a\ket{\alpha_1}_1\cdots\ket{\alpha_L}_L$ 得 $\ket{\alpha_1}_a\ket{\alpha_2}_1\cdots\ket{\alpha_L}_{L-1}\ket{s}_L$，取偏迹（令 $s = \alpha_1$ 求和）即得 $\operatorname{Tr}_a(P_{a,1}\cdots P_{a,L}) = U_L$ 与 $t(0) = c_0^L U_L$。对 $t(u)$ 在 $u = 0$ 求导并记 $h_{a,n} \coloneqq R'_{a,n}(0) P_{a,n}$，于 $R'_{a,n}(0)$ 右侧插入 $P_{a,n}^2 = I$：当 $2 \le n \le L$ 时利用 $P_{a,n-1} h_{a,n} = h_{n-1,n} P_{a,n-1}$ 将不含辅助下标 $a$ 的 $h_{n-1,n}$ 移出偏迹，得 $\operatorname{Tr}_a(P_{a,1}\cdots P_{a,n-1} R'_{a,n}(0) P_{a,n+1}\cdots P_{a,L}) = h_{n-1,n} U_L$；当 $n = 1$ 时由迹循环性将 $P_{a,L}$ 移至最左并利用 $P_{a,L} h_{a,1} = h_{L,1} P_{a,L}$ 得 $h_{L,1} U_L$。求和得 $t'(0) = c_0^{L-1}\bigl(\sum_{n=1}^{L} h_{n-1,n}\bigr) U_L$，右乘 $c_0\, t(0)^{-1} = c_0^{1-L} U_L^{-1}$ 并重标循环下标即证 (3.11)（由 $[t(u), t(0)] = 0$，$t'(0)$ 与 $t(0)^{-1}$ 对易）。

  (3) 对 $R_{\mathrm{XXZ}}(u)$ 有 $R'_{\mathrm{XXZ}}(0) = \operatorname{diag}(\cos\gamma, 1, 1, \cos\gamma)$，从而 $R'_{\mathrm{XXZ}}(0) P = \frac{1}{2}(\sigma^x\otimes\sigma^x + \sigma^y\otimes\sigma^y + \Delta\sigma^z\otimes\sigma^z + \Delta I)$（$\Delta = \cos\gamma$），代入 (3.11) 即得 (3.12)。对 $R(u) = uI + iP$，$R'(0) = I$ 且 $c_0 = i$，结合 (3.1) 即得 (3.13)。 $\blacksquare$

由 $[t(u), t(v)] = 0$，高阶对数导数 $Q_k \coloneqq \left.\frac{\mathrm{d}^{k-1}}{\mathrm{d} u^{k-1}}\ln t(u)\right|_{u=0}$（$k \ge 2$）给出无穷串与哈密顿量两两对易的局域守恒荷（$Q_k$ 相互作用跨度至多为 $k$），是第 2 章经典 Lax 守恒族 $\operatorname{Tr}(L^k)$ 在量子格点系统中的精确对应。

#### 例 3.5（$L = 4$ 周期冰模型与 XXX 链的对易检验）

  取 $L = 4$（$\dim{\mathcal{H}} = 16$）。在正方冰模型点 $a = b = c = 1$（$\gamma = u = \frac{\pi}{3}$），转移矩阵 $t_{\mathrm{ice}}$ 保持总磁化 $S_{\mathrm{tot}}^z$ 守恒。在 $M = 0, 4$ 一维扇区中 $t_{\mathrm{ice}} = 2$；在 $M = 2$ 六维扇区零动量偶宇称子空间求得最大特征值 $\lambda_{\max} = \frac{7 + \sqrt{33}}{2} \approx 6.372281$，故 $4 \times 4$ 周期环面冰模型的精确配分函数为 $Z_{4 \times 4}^{\mathrm{ice}} = \operatorname{Tr}(t_{\mathrm{ice}}^4) = 2970$，单位格点有效配分数 $\lambda_{\max}^{1/4} \approx 1.588816$，已接近 Lieb 热力学极限 $(4/3)^{3/2} \approx 1.539601$。同时，对 $R(u) = uI + iP$，式 (3.13) 精确重现 $16 \times 16$ 周期 XXX 哈密顿量矩阵，且对任意 $u_1, u_2$ 满足 $[t(u_1), t(u_2)] = 0$。

## 3.2 坐标 Bethe 拟设与代数 Bethe 拟设（QISM）

本节以周期一维 Heisenberg XXX 自旋链 (3.13) 为核心模型，先以坐标波函数展示两体弹性散射与多体因子化，再以量子反散射方法（QISM）的代数 Bethe 拟设一次性对角化全部对易守恒量，最后在热力学极限中精确求解反铁磁基态与低能自旋子谱。

### 3.2.1 坐标 Bethe 拟设、两磁振子散射与弦假设

令全向上铁磁参考态 $\ket{\Omega} \coloneqq \ket{\uparrow\uparrow\cdots\uparrow} \in {\mathcal{H}}$，则 $H_{\mathrm{XXX}}\ket{\Omega} = \frac{L}{4}\ket{\Omega}$。因 $H_{\mathrm{XXX}}$ 与全局 $\mathrm{SU}(2)$ 生成元 $S_{\mathrm{tot}}^\alpha \coloneqq \sum_{n=1}^L S_n^\alpha$ 对易，${\mathcal{H}}$ 按向下自旋数分解为 ${\mathcal{H}} = \bigoplus_{M=0}^{L} {\mathcal{H}}_M$，其中 ${\mathcal{H}}_M$ 由 $\ket{n_1,\dots,n_M} \coloneqq \sigma_{n_1}^-\cdots\sigma_{n_M}^-\ket{\Omega}$（$1 \le n_1 < \dots < n_M \le L$）张成。在单磁振子扇区 $M = 1$，可取平面波作为平移与能量的共同本征基 $\ket{\psi(p)} = \sum_{n=1}^L e^{ipn}\ket{n}$（$e^{ipL} = 1$），直接作用得

$$
H_{\mathrm{XXX}}\ket{\psi(p)} = \Bigl(\frac{L}{4} - \varepsilon_1(p)\Bigr)\ket{\psi(p)},
  \qquad \varepsilon_1(p) \coloneqq 1 - \cos p = 2\sin^2\frac{p}{2}. \tag{3.14}
$$

若改取铁磁耦合 $H_{\mathrm{FM}} \coloneqq -H_{\mathrm{XXX}}$，则 $\ket{\Omega}$ 为基态而磁振子具有正激发能 $+\varepsilon_1(p)$；对反铁磁耦合 $H_{\mathrm{XXX}}$，$\ket{\Omega}$ 为最高激发态，翻转自旋降低能量。二者共享完全相同的特征态与 Bethe 方程。

> [!IMPORTANT] 命题 3.6（坐标 Bethe 拟设与两磁振子散射矩阵）
> 在 $M = 2$ 扇区考察状态 $\ket{\Psi} = \sum_{1 \le n_1 < n_2 \le L} \psi(n_1, n_2)\ket{n_1, n_2}$，令 Bethe 波函数拟设为
>
> $$
> \psi(n_1, n_2) \coloneqq A_{12}\, e^{i(p_1 n_1 + p_2 n_2)} + A_{21}\, e^{i(p_2 n_1 + p_1 n_2)}. \tag{3.15}
> $$
>
>
> 1. $\ket{\Psi}$ 满足局部特征方程 $H_{\mathrm{XXX}}\ket{\Psi} = \bigl(\frac{L}{4} - \varepsilon_1(p_1) - \varepsilon_1(p_2)\bigr)\ket{\Psi}$ 当且仅当两体散射振幅满足
>
> $$
> S(p_2, p_1) \coloneqq \frac{A_{21}}{A_{12}} = -\frac{1 + e^{i(p_1 + p_2)} - 2 e^{ip_2}}{1 + e^{i(p_1 + p_2)} - 2 e^{ip_1}}. \tag{3.16}
> $$
> 2. 引入快度参数（rapidity）$\lambda_j \in {\mathbb{C}}$，令 $\cot\frac{p_j}{2} = 2\lambda_j$，等价地
>
> $$
> e^{ip_j} = \frac{\lambda_j + \frac{i}{2}}{\lambda_j - \frac{i}{2}},
>       \qquad \varepsilon_1(p_j) = \frac{1/2}{\lambda_j^2 + \frac{1}{4}}. \tag{3.17}
> $$
>
>     则散射矩阵化为 $S(\lambda_2, \lambda_1) = \frac{\lambda_1 - \lambda_2 - i}{\lambda_1 - \lambda_2 + i}$，而周期边界条件 $\psi(n_2, n_1 + L) = \psi(n_1, n_2)$ 给出 $M = 2$ 的周期 Bethe 方程：
>
> $$
> \left(\frac{\lambda_1 + \frac{i}{2}}{\lambda_1 - \frac{i}{2}}\right)^L = \frac{\lambda_1 - \lambda_2 + i}{\lambda_1 - \lambda_2 - i},
>       \qquad
>       \left(\frac{\lambda_2 + \frac{i}{2}}{\lambda_2 - \frac{i}{2}}\right)^L = \frac{\lambda_2 - \lambda_1 + i}{\lambda_2 - \lambda_1 - i}. \tag{3.18}
> $$

**证明.** (1) 利用 $H_{\mathrm{XXX}} - \frac{L}{4}I = \frac{1}{2}\sum_{m=1}^{L}(P_{m,m+1} - I)$。当 $n_2 > n_1 + 1$ 时两翻转自旋不相邻，各自独立跃迁，代入 (3.15) 自动产生特征值 $-\varepsilon_1(p_1) - \varepsilon_1(p_2)$。当 $n_2 = n_1 + 1$（记 $n_1 = n$）时，$(P_{n,n+1} - I)\ket{n, n+1} = 0$ 使实际跃迁少了 $\frac{1}{2}\bigl(\psi(n, n) + \psi(n+1, n+1) - 2\psi(n, n+1)\bigr)$。令该接触项为零并代入 (3.15)，消去公因子 $e^{i(p_1+p_2)n}$ 得 $A_{12}(1 + e^{i(p_1+p_2)} - 2e^{ip_2}) + A_{21}(1 + e^{i(p_1+p_2)} - 2e^{ip_1}) = 0$，即证 (3.16)。

  (2) 将 $e^{ip_j} = \frac{\lambda_j + i/2}{\lambda_j - i/2}$ 代入 (3.16) 分子并同乘 $(\lambda_1 - \frac{i}{2})(\lambda_2 - \frac{i}{2})$ 得 $(\lambda_1 - \frac{i}{2})(\lambda_2 - \frac{i}{2}) + (\lambda_1 + \frac{i}{2})(\lambda_2 + \frac{i}{2}) - 2(\lambda_1 - \frac{i}{2})(\lambda_2 + \frac{i}{2}) = -i(\lambda_1 - \lambda_2 - i)$；分母交换 $1 \leftrightarrow 2$ 得 $i(\lambda_1 - \lambda_2 + i)$，连同负号相除得 $\frac{A_{21}}{A_{12}} = \frac{\lambda_1 - \lambda_2 - i}{\lambda_1 - \lambda_2 + i}$。周期条件 $\psi(n_2, n_1 + L) = \psi(n_1, n_2)$ 要求 $A_{21} e^{ip_1 L} = A_{12}$ 与 $A_{12} e^{ip_2 L} = A_{21}$，代入 (3.17) 即得 (3.18)。 $\blacksquare$

对一般 $M \ge 2$，坐标 Bethe 拟设写成 $S_M$ 上的平面波叠加 $\psi(n_1,\dots,n_M) = \sum_{\pi \in S_M} A(\pi)\exp\bigl(i\sum_{j=1}^M p_{\pi(j)} n_j\bigr)$；不存在三体非弹性散射，相邻对换满足 $A(\pi s_k)/A(\pi) = S(\lambda_{\pi(k+1)}, \lambda_{\pi(k)})$，其相容性由标量 Yang–Baxter 恒等式保证。当 $L \to \infty$ 时，Bethe 方程允许复快度解：对 $M = 2$，取 $p_{1,2} = \frac{P}{2} \pm i\kappa$（$\kappa > 0$），波函数在 $n_2 - n_1 \to +\infty$ 衰减要求 $A_{12} = 0$，迫使 $\lambda_2 - \lambda_1 = i$，即中心为 $\lambda_0 \in {\mathbb{R}}$ 的**2-弦束缚态** $\lambda_{1,2} = \lambda_0 \mp \frac{i}{2}$，总动量满足 $e^{iP} = \frac{\lambda_0 + i}{\lambda_0 - i}$，激发能 $\Delta E_2(P) = -\frac{1}{\lambda_0^2 + 1} = -\frac{1}{2}(1 - \cos P)$。推广至一般 $M$，热力学极限中的**弦假设**（string hypothesis）将复根组织为长度为 $n$ 的等距复共轭串：

$$
\lambda_{\alpha, j}^{(n)} = \lambda_\alpha^{(n)} + \frac{i}{2}(n + 1 - 2j) + O(e^{-\delta L}),
  \qquad j = 1, \dots, n, \tag{3.19}
$$

中心 $\lambda_\alpha^{(n)} \in {\mathbb{R}}$ 代表 $n$ 个磁振子束缚成的复合准粒子（有限链上存在指数偏差，且个别高阶弦在大 $L$ 下可能分裂）。

### 3.2.2 Faddeev 量子反散射方法（QISM）与代数 Bethe 拟设

Faddeev 量子反散射方法（QISM）直接利用 RTT 关系 (3.10) 将 $B(u)$ 视作广义产生算子，一次性对角化整个转移矩阵族 $t(u) = A(u) + D(u)$。取 $R(u) = uI + iP$ 与 $L_{a,n}(u) = R_{a,n}(u)$，在辅助空间 $V_a$ 中写为

$$
L_{a,n}(u) = \begin{pmatrix} u + i\frac{I + \sigma_n^z}{2} & i\sigma_n^- \\ i\sigma_n^+ & u + i\frac{I - \sigma_n^z}{2} \end{pmatrix}_a. \tag{3.20}
$$

单值矩阵 $T_a(u) = L_{a,1}(u)\cdots L_{a,L}(u) = \left(\begin{smallmatrix} A(u) & B(u) \\ C(u) & D(u) \end{smallmatrix}\right)_a$ 的矩阵元服从下列交换关系。

> [!IMPORTANT] 引理 3.7（$ABCD$ 算子基本交换关系）
> 对于有理 $R$-矩阵 $R(u) = uI + iP$，RTT 关系 (3.10) 蕴含对一切 $u \neq v$：
>
> $$
> \begin{align*}
> \bigl[B(u),\, B(v)\bigr] &= 0, \tag{3.21} \\
>     A(u) B(v) &= \frac{u - v - i}{u - v}\, B(v) A(u) + \frac{i}{u - v}\, B(u) A(v), \tag{3.22} \\
>     D(u) B(v) &= \frac{u - v + i}{u - v}\, B(v) D(u) - \frac{i}{u - v}\, B(u) D(v). \tag{3.23}
> \end{align*}
> $$

**证明.** 记 $a(w) = w + i$、$b(w) = w$、$c(w) = i$（$w = u - v$）。在 $V_a \otimes V_b$ 标准基下，$(T_a(u) T_b(v))_{\alpha\beta,\gamma\delta} = T_{\alpha\gamma}(u) T_{\beta\delta}(v)$ 而 $(T_b(v) T_a(u))_{\alpha\beta,\gamma\delta} = T_{\beta\delta}(v) T_{\alpha\gamma}(u)$。逐项读出 RTT 方程 $R_{ab}(w) T_a(u) T_b(v) = T_b(v) T_a(u) R_{ab}(w)$ 的三个矩阵元：
  (1) $(11, 22)$ 分量得 $a(w) B(u) B(v) = B(v) B(u) a(w)$，即 $[B(u), B(v)] = 0$；
  (2) $(11, 21)$ 分量得 $a(u-v) B(u) A(v) = c(u-v) B(v) A(u) + b(u-v) A(v) B(u)$，交换 $u \leftrightarrow v$ 后解出 $A(u) B(v)$ 并代入 $a(v-u)/b(v-u) = (u-v-i)/(u-v)$、$-c(v-u)/b(v-u) = i/(u-v)$ 即得 (3.22)；
  (3) $(21, 22)$ 分量得 $c(u-v) B(u) D(v) + b(u-v) D(u) B(v) = a(u-v) B(v) D(u)$，解出 $D(u) B(v)$ 即得 (3.23)。 $\blacksquare$

由 (3.20)，每一局域矩阵作用于 $\ket{\uparrow}_n$ 均呈上三角形式 $L_{a,n}(u)\ket{\uparrow}_n = \left(\begin{smallmatrix} (u+i)\ket{\uparrow}_n & i\ket{\downarrow}_n \\ 0 & u\ket{\uparrow}_n \end{smallmatrix}\right)_a$，故**赝真空**（pseudovacuum）$\ket{\Omega} = \ket{\uparrow}^{\otimes L}$ 满足

$$
A(u)\ket{\Omega} = \alpha(u)\ket{\Omega}, \qquad
  D(u)\ket{\Omega} = \delta(u)\ket{\Omega}, \qquad
  C(u)\ket{\Omega} = 0, \tag{3.24}
$$

其中 $\alpha(u) \coloneqq (u + i)^L$、$\delta(u) \coloneqq u^L$。因 $B(u)$ 每次作用降低总磁化 $1$，定义**代数 Bethe 态**（algebraic Bethe state）$\ket{\Phi(u_1, \dots, u_M)} \coloneqq B(u_1)\cdots B(u_M)\ket{\Omega} \in {\mathcal{H}}_M$。

> [!IMPORTANT] 定理 3.8（代数 Bethe 拟设与无用项抵消）
> 设 $u_1, \dots, u_M \in {\mathbb{C}}$ 两两互异。
>
> 1. $A(u)$ 与 $D(u)$ 作用在 $\ket{\Phi(u_1, \dots, u_M)}$ 上分解为保留原态的“有用项”与替换单个参数的 $M$ 个“无用项”：
>
> $$
> \begin{align*}
> A(u)\ket{\Phi(\{u_k\})}
>       &= \alpha(u)\!\prod_{k=1}^{M}\frac{u - u_k - i}{u - u_k}\ket{\Phi(\{u_k\})}
>          + \sum_{j=1}^{M} M_j(u)\, B(u)\!\prod_{k \neq j} B(u_k)\ket{\Omega}, \tag{3.25} \\
>       D(u)\ket{\Phi(\{u_k\})}
>       &= \delta(u)\!\prod_{k=1}^{M}\frac{u - u_k + i}{u - u_k}\ket{\Phi(\{u_k\})}
>          + \sum_{j=1}^{M} N_j(u)\, B(u)\!\prod_{k \neq j} B(u_k)\ket{\Omega}, \tag{3.26}
> \end{align*}
> $$
>
>     其中 $M_j(u) = \frac{i}{u - u_j}\alpha(u_j)\prod_{k \neq j}\frac{u_j - u_k - i}{u_j - u_k}$，$N_j(u) = -\frac{i}{u - u_j}\delta(u_j)\prod_{k \neq j}\frac{u_j - u_k + i}{u_j - u_k}$。
> 2. 若 $\{u_j\}$ 满足**Bethe 拟设方程**（Bethe ansatz equations，简称 BAE）
>
> $$
> \frac{\alpha(u_j)}{\delta(u_j)} = \left(\frac{u_j + i}{u_j}\right)^L
>       = \prod_{\substack{k=1 \\ k \neq j}}^{M} \frac{u_j - u_k + i}{u_j - u_k - i},
>       \qquad j = 1, \dots, M, \tag{3.27}
> $$
>
>     则对一切 $j$ 有 $M_j(u) + N_j(u) = 0$。此时只要 $\ket{\Phi(\{u_k\})} \neq 0$，它便是全体 $t(u) = A(u) + D(u)$ 的公共特征态，特征值为
>
> $$
> \Lambda(u) = (u + i)^L \prod_{k=1}^{M}\frac{u - u_k - i}{u - u_k}
>                  + u^L \prod_{k=1}^{M}\frac{u - u_k + i}{u - u_k}. \tag{3.28}
> $$
> 3. 令 $\lambda_j \coloneqq u_j + \frac{i}{2}$，式 (3.27) 化为 $\bigl(\frac{\lambda_j + i/2}{\lambda_j - i/2}\bigr)^L = \prod_{k \neq j}\frac{\lambda_j - \lambda_k + i}{\lambda_j - \lambda_k - i}$；当 $L \ge 2$ 且 $u_j \neq 0, -i$ 时，该态具有精确能量与总动量：
>
> $$
> E = \frac{L}{4} - \sum_{k=1}^{M}\frac{1/2}{\lambda_k^2 + \frac{1}{4}},
>       \qquad
>       e^{iP} = i^{-L}\Lambda(0) = \prod_{k=1}^{M}\frac{\lambda_k + \frac{i}{2}}{\lambda_k - \frac{i}{2}}. \tag{3.29}
> $$

**证明.** (1) 反复应用 (3.22) 将 $A(u)$ 右移穿过 $B(u_1)\cdots B(u_M)$。每步产生两支：首支保持 $B$ 的参数，次支将 $A$ 与 $B$ 的参数对换。故结果必为 $\ket{\Phi(\{u_k\})}$ 与 $M$ 个状态 $B(u)\prod_{k\neq j} B(u_k)\ket{\Omega}$ 的线性组合。保持全部参数不变需每步取首支，末步 $A(u)\ket{\Omega} = \alpha(u)\ket{\Omega}$ 给出有用项系数。计算 $M_1(u)$：穿越 $B(u_1)$ 取次支得 $\frac{i}{u-u_1} B(u) A(u_1) B(u_2)\cdots B(u_M)\ket{\Omega}$；随后欲使结果不含 $B(u_1)$（即保留全部 $B(u_2)\cdots B(u_M)$），$A(u_1)$ 穿越其余 $M-1$ 个算子时须全取首支系数，因为一旦某步将 $u_1$ 与 $u_k$ 对换，结果中将重新出现 $B(u_1)$。由此唯一确定 $M_1(u) = \frac{i}{u-u_1}\alpha(u_1)\prod_{k=2}^M \frac{u_1 - u_k - i}{u_1 - u_k}$。对一般 $j$，利用 $[B(u), B(v)] = 0$ 先将 $B(u_j)$ 移至最左端再重复论证即得 $M_j(u)$。由 (3.23) 同理得 (3.26) 与 $N_j(u)$。

  (2) 将式 (3.27) 交叉相乘，得 $\alpha(u_j)\prod_{k\ne j}(u_j-u_k-i)=\delta(u_j)\prod_{k\ne j}(u_j-u_k+i)$，故 $M_j(u)+N_j(u)=0$，有用项之和即为 (3.28)。

  (3) 令 $\lambda_j = u_j + \frac{i}{2}$。因 $L \ge 2$ 且 $u_k \neq 0$，式 (3.28) 右端第二项为 $O(u^L)$，在 $u = 0$ 处值与一阶导数均消失。故 $\Lambda(0) = i^L \prod_{k=1}^M \frac{u_k + i}{u_k} = i^L \prod_{k=1}^M \frac{\lambda_k + i/2}{\lambda_k - i/2}$，由 $U_L = i^{-L} t(0)$ 得总动量；再由 (3.13) 求对数导数：

$$
E = \frac{i}{2}\left(\frac{L}{i} + \sum_{k=1}^{M}\Bigl(\frac{1}{u_k} - \frac{1}{u_k + i}\Bigr)\right) - \frac{L}{4}
      = \frac{L}{4} - \sum_{k=1}^{M}\frac{1/2}{(\lambda_k - \frac{i}{2})(\lambda_k + \frac{i}{2})},
$$

  即得 (3.29)。 $\blacksquare$

### 3.2.3 反铁磁热力学极限：Hulthén 积分方程与自旋子色散

记 $\theta_1(\lambda) \coloneqq 2\arctan(2\lambda)$、$\theta_2(\lambda) \coloneqq 2\arctan(\lambda)$。利用 $\frac{\lambda + ia}{\lambda - ia} = -\exp(-2i\arctan(\lambda/a))$（$a > 0$），对 Bethe 方程取 $i\ln$ 得**对数 Bethe 方程**（logarithmic Bethe equations）：

$$
L\,\theta_1(\lambda_j) - \sum_{k=1}^{M} \theta_2(\lambda_j - \lambda_k) = 2\pi I_j,
  \qquad j = 1, \dots, M, \tag{3.30}
$$

其中**Bethe 量子数** $I_j \in {\mathbb{Z}} + \frac{L - M + 1}{2}$ 两两互异（对有限实根有 $|I_j| \le \frac{L - M - 1}{2}$）。偶链长 $L$ 的反铁磁基态落于单态扇区 $M = \frac{L}{2}$，其全部根为实数，量子数以 $0$ 为中心紧密排满：$I_j = -\frac{M-1}{2}, -\frac{M-3}{2}, \dots, \frac{M-1}{2}$。

> [!IMPORTANT] 定理 3.9（Hulthén 积分方程、基态能量密度与自旋子色散）
> 考虑偶链长 $L \to \infty$ 下的反铁磁 Heisenberg XXX 自旋链 (3.13)。
>
> 1. 基态实 Bethe 根渐近密度 $\rho_0(\lambda)$ 满足 Fredholm 积分方程（**Hulthén 积分方程**）
>
> $$
> \rho_0(\lambda) + \int_{-\infty}^{\infty} a_2(\lambda - \mu)\,\rho_0(\mu)\,\mathrm{d}\mu = a_1(\lambda), \tag{3.31}
> $$
>
>     其中 $a_1(\lambda) \coloneqq \frac{1}{2\pi(\lambda^2 + 1/4)}$、$a_2(\lambda) \coloneqq \frac{1}{\pi(\lambda^2 + 1)}$。其唯一可积解与基态能量密度为
>
> $$
> \rho_0(\lambda) = \frac{1}{2\cosh(\pi\lambda)},
>       \qquad
>       e_0 \coloneqq \lim_{L \to \infty} \frac{E_0(L)}{L} = \frac{1}{4} - \ln 2. \tag{3.32}
> $$
> 2. 在反铁磁根海中移除一个实根（位于快度 $\lambda_h \in {\mathbb{R}}$ 的**空穴**）产生携带分数自旋 $\frac{1}{2}$ 的基本低能激发——**自旋子**（spinon），其修饰能量与动量满足 des Cloizeaux–Pearson 色散关系（$p_s \in (0, \pi)$）：
>
> $$
> \varepsilon_s(\lambda_h) = \frac{\pi}{2\cosh(\pi\lambda_h)},
>       \quad
>       p_s(\lambda_h) = \frac{\pi}{2} + \arctan\bigl(\sinh(\pi\lambda_h)\bigr),
>       \quad
>       \varepsilon_s(p_s) = \frac{\pi}{2}\sin p_s. \tag{3.33}
> $$
>
>     因物理态总自旋仅作整数改变，自旋子恒成对产生，构成无能隙两自旋子连续谱。

**证明.** (1) 定义单调计数函数 $x_L(\lambda) \coloneqq \frac{1}{2\pi}\theta_1(\lambda) - \frac{1}{2\pi L}\sum_{k=1}^M \theta_2(\lambda - \lambda_k)$，其在根处满足 $x_L(\lambda_j) = I_j / L$。在 $L \to \infty$、$M = L/2$ 下紧排量子数以步长 $1/L$ 填满 $[-1/4, 1/4]$，故根密度 $\rho_0(\lambda) \coloneqq \lim_{L \to \infty} x_L'(\lambda)$ 满足 $\frac{1}{L}\sum_k f(\lambda_k) \to \int_{-\infty}^\infty f(\mu)\rho_0(\mu)\,\mathrm{d}\mu$。由 $\theta_1'(\lambda) = 2\pi a_1(\lambda)$、$\theta_2'(\lambda) = 2\pi a_2(\lambda)$ 对计数函数微分即得 (3.31)。

  作 Fourier 变换 $\widehat{f}(k) \coloneqq \int_{-\infty}^{\infty} e^{-ik\lambda} f(\lambda)\,\mathrm{d}\lambda$。由 Cauchy 核变换 $\int_{-\infty}^{\infty} e^{-ik\lambda}\frac{a}{\pi(\lambda^2+a^2)}\,\mathrm{d}\lambda = e^{-a|k|}$（$a > 0$）得 $\widehat{a}_1(k) = e^{-|k|/2}$、$\widehat{a}_2(k) = e^{-|k|}$。经卷积定理，$(1 + e^{-|k|})\widehat{\rho}_0(k) = e^{-|k|/2}$，故 $\widehat{\rho}_0(k) = \frac{1}{2\cosh(k/2)}$（其零频值 $\widehat{\rho}_0(0) = \frac{1}{2}$ 恰与填充率 $M/L$ 吻合），逆变换经留数计算给出 $\rho_0(\lambda) = \frac{1}{2\cosh(\pi\lambda)}$。再由 (3.29) 与 Plancherel 恒等式：

$$
e_0 = \frac{1}{4} - \pi \int_{-\infty}^{\infty} a_1(\lambda)\rho_0(\lambda)\,\mathrm{d}\lambda
        = \frac{1}{4} - \frac{1}{2}\int_{-\infty}^{\infty} \frac{e^{-|k|}}{1 + e^{-|k|}}\,\mathrm{d} k
        = \frac{1}{4} - \int_{0}^{\infty} \frac{e^{-k}}{1 + e^{-k}}\,\mathrm{d} k
        = \frac{1}{4} - \ln 2.
$$

  (2) 在 $\lambda_h$ 处产生空穴在计数函数密度中引入源项 $\frac{1}{L}\delta(\lambda - \lambda_h)$，故根密度偏移 $\delta\rho \coloneqq \rho - \rho_0$ 满足 $(I + \mathcal{K})\delta\rho = -\frac{1}{L}\delta(\cdot - \lambda_h)$，其中 $(\mathcal{K} f)(\lambda) \coloneqq \int_{-\infty}^\infty a_2(\lambda - \mu)f(\mu)\,\mathrm{d}\mu$ 为 $L^2({\mathbb{R}})$ 上实自伴卷积算子。利用裸能量 $\varepsilon_0 = -\pi a_1$ 与 $(I + \mathcal{K})^{-1} a_1 = \rho_0$，得

$$
\varepsilon_s(\lambda_h) = L\langle \varepsilon_0,\, \delta\rho \rangle
    = -\pi L\bigl\langle a_1,\, (I + \mathcal{K})^{-1}\bigl(-\tfrac{1}{L}\delta_{\lambda_h}\bigr)\bigr\rangle
    = \pi\langle \rho_0,\, \delta_{\lambda_h}\rangle = \frac{\pi}{2\cosh(\pi\lambda_h)}.
$$

  同理，由裸动量导数 $p_0'(\lambda) = -2\pi a_1(\lambda)$ 得 $\frac{\mathrm{d} p_s}{\mathrm{d}\lambda_h} = 2\pi\rho_0(\lambda_h) = \frac{\pi}{\cosh(\pi\lambda_h)}$；积分并定 $p_s(-\infty) = 0$ 得 $p_s(\lambda_h) = \frac{\pi}{2} + \arctan(\sinh(\pi\lambda_h)) \in (0, \pi)$，于是 $\sin p_s = (\cosh(\pi\lambda_h))^{-1}$，立证 $\varepsilon_s(p_s) = \frac{\pi}{2}\sin p_s$。 $\blacksquare$

#### 例 3.10（$L = 4, M = 2$ 的精确实根与奇异单态）

  对 $L = 4, M = 2$，$S = 0$ 最高权单态共有 $N(4, 2) = \binom{4}{2} - \binom{4}{1} = 2$ 个。(1) 反铁磁基态对应 $I_{1,2} = \mp \frac{1}{2}$，由对称性 $\lambda_2 = -\lambda_1 = \lambda > 0$，式 (3.30) 化为 $6\arctan(2\lambda) = \pi$，解得 $\lambda = \frac{1}{2\sqrt{3}}$，代入 (3.29) 得精确基态能量 $E_0 = 1 - \frac{1}{1/12 + 1/4} = -2$。(2) 另一 $S = 0$ 单态能量为 $E = 0$，对应奇异根对 $\lambda_{1,2} = \pm \frac{i}{2}$（$u_1 = 0, u_2 = -i$），式 (3.27) 在 $u_1=0$ 处两边的分母都为零，须借助下节的 Baxter $TQ$-方程与离散 Wronskian 严格刻画。

## 3.3 Yangian 代数、仿射量子群与可积概率

若将单值矩阵 $T(u)$ 的矩阵元视作抽象生成元，RTT 关系 (3.10) 直接定义出无限维量子群——Drinfeld Yangian 与量子仿射代数，并通过半经典极限与规范变换通达 Gaudin/KZ 方程及可积概率。

### 3.3.1 Drinfeld Yangian $Y({\mathfrak{sl}}_2)$ 与 Drinfeld 多项式分类

将有理 $R$-矩阵 (3.6) 作坐标缩放 $u \mapsto i u$ 并除以 $i u$，化为标准代数归一化 $R_{\mathrm{Y}}(u) \coloneqq I + u^{-1} P$。

> [!NOTE] 定义 3.11（Yangian 代数 $Y({\mathfrak{gl}}_2)$ 与 $Y({\mathfrak{sl}}_2)$ 的 RTT 呈示）
> **Yangian 代数**（Yangian algebra）$Y({\mathfrak{gl}}_2)$ 是由可数族生成元 $\{t_{ij}^{(r)} \mid 1 \le i, j \le 2,\ r \ge 1\}$ 生成的含单位复结合代数。组装形式幂级数矩阵 $T(u) = (t_{ij}(u))_{i,j=1}^2$（$t_{ij}(u) \coloneqq \delta_{ij} + \sum_{r=1}^{\infty} t_{ij}^{(r)} u^{-r}$），其定义关系由 RTT 方程 $R_{\mathrm{Y},12}(u-v) T_1(u) T_2(v) = T_2(v) T_1(u) R_{\mathrm{Y},12}(u-v)$ 给出，等价于分量关系
>
> $$
> (u - v)\bigl[t_{ij}(u),\, t_{kl}(v)\bigr] = t_{kj}(v) t_{il}(u) - t_{kj}(u) t_{il}(v). \tag{3.34}
> $$
>
>   $Y({\mathfrak{gl}}_2)$ 构成非交换、非余交换的 Hopf 代数（衔接卷四第 15 章）：$\Delta(t_{ij}(u)) = \sum_{k=1}^2 t_{ik}(u) \otimes t_{kj}(u)$、$\varepsilon(t_{ij}(u)) = \delta_{ij}$、$S(T(u)) = T(u)^{-1}$。其**量子行列式**（quantum determinant）
>
> $$
> \operatorname{qdet} T(u) \coloneqq t_{11}(u) t_{22}(u - 1) - t_{12}(u) t_{21}(u - 1) \tag{3.35}
> $$
>
>   的展开系数生成中心 $Z(Y({\mathfrak{gl}}_2))$。商代数 $Y({\mathfrak{sl}}_2) \coloneqq Y({\mathfrak{gl}}_2) / (\operatorname{qdet} T(u) - 1)$（等价地，在所有 $T(u) \mapsto f(u)T(u)$ 下不变的子代数）称为 ${\mathfrak{sl}}_2$ 的 **Drinfeld Yangian**。

比较 (3.34) 两端 $u^0 v^{-1}$ 系数得 $[t_{ij}^{(1)}, t_{kl}^{(1)}] = \delta_{il} t_{kj}^{(1)} - \delta_{kj} t_{il}^{(1)}$，故 $E_{ji} \mapsto t_{ij}^{(1)}$ 嵌入 $U({\mathfrak{gl}}_2) \hookrightarrow Y({\mathfrak{gl}}_2)$；而余乘法 $\Delta(T(u)) = T_{[1]}(u) T_{[2]}(u)$ 正是单值矩阵沿链逐点相乘的代数本质。

> [!IMPORTANT] 定理 3.12（评估表示与 Drinfeld 多项式分类）
> 1. 对任意 $a \in {\mathbb{C}}$，映射 $\mathrm{ev}_a : Y({\mathfrak{gl}}_2) \to U({\mathfrak{gl}}_2)$，$t_{ij}(u) \mapsto \delta_{ij} + \frac{E_{ji}}{u - a}$ 是满代数同态（**评估同态**，evaluation homomorphism）。将不可约 $(m+1)$ 维模 $\operatorname{Sym}^m({\mathbb{C}}^2)$ 沿 $\mathrm{ev}_a$ 拉回记为评估模 $V^{(m)}(a)$；特别地，$V^{(1)}(a) = {\mathbb{C}}^2$ 上 $T(u)$ 恰为 $R_{\mathrm{Y}}(u - a)$，而 $V^{(1)}(a_1)\otimes\cdots\otimes V^{(1)}(a_L)$ 由 $\Delta^{(L-1)}$ 复现非均匀 XXX 单值矩阵。
> 2. （Drinfeld 分类定理）$Y({\mathfrak{sl}}_2)$ 的有限维不可约表示必存在唯一（差标量倍）最高权向量 $v_+$ 满足 $t_{21}(u) v_+ = 0$、$t_{ii}(u) v_+ = \lambda_i(u) v_+$。最高权模 $L(\lambda_1, \lambda_2)$ 为有限维当且仅当存在唯一首一多项式 $P(u) \in {\mathbb{C}}[u]$（**Drinfeld 多项式**），使得
>
> $$
> \frac{\lambda_1(u)}{\lambda_2(u)} = \frac{P(u + 1)}{P(u)}. \tag{3.36}
> $$
>
>     评估模 $V^{(m)}(a)$ 对应步长 $1$ 的算术弦 $P(u) = \prod_{k=0}^{m-1}(u - a + k)$；一般地，每一有限维不可约 $Y({\mathfrak{sl}}_2)$-模同构于评估模的张量积，各因子对应 $P(u)$ 根集分解出的一条算术弦，其中任意两弦或互相包含，或并集不成算术弦。

**证明.** (1) 将 $t_{ij}(u) = \delta_{ij} + \frac{E_{ji}}{u - a}$ 代入 (3.34)，右端二次项相消，一次项合并为 $(\frac{1}{u-a} - \frac{1}{v-a})(\delta_{kj} E_{li} - \delta_{il} E_{jk}) = \frac{u-v}{(u-a)(v-a)}[E_{ji}, E_{lk}]$，与左端一致，故 $\mathrm{ev}_a$ 为满同态。在 $V^{(m)}(a)$ 最高权向量 $v_+$ 上 $E_{12} v_+ = 0$、$E_{11} v_+ = m v_+$、$E_{22} v_+ = 0$，故 $\lambda_1(u)/\lambda_2(u) = \frac{u - a + m}{u - a} = \frac{P(u+1)}{P(u)}$（$P(u) = \prod_{k=0}^{m-1}(u - a + k)$）。
  (2) 完整分类论证依赖 Drinfeld 新呈示与 Chari–Pressley 不可约张量积判准：由余乘法，张量积的最高权比值等于各因子比值之积，对应 Drinfeld 多项式的乘积；反之有限维不可约模在 $U({\mathfrak{sl}}_2)$ 限制下必有极高权向量，经子商结构分析确定比值必具 (3.36) 形式，将 $P(u)$ 根集唯一分解为满足上述条件的算术弦即给出唯一的不可约评估张量积实现（细节从略）。 $\blacksquare$

### 3.3.2 量子仿射代数 $U_q(\widehat{{\mathfrak{sl}}}_2)$ 与 Baxter $TQ$-方程

将有理 Yangian 沿 $q$-形变推广，对应三角 $R$-矩阵 (3.5)（$q \coloneqq e^{i\gamma}$）的底层对称代数是**量子仿射代数**（quantum affine algebra）$U_q(\widehat{{\mathfrak{sl}}}_2)$。它是卷四第 15 章 $U_q({\mathfrak{sl}}_2)$ 的仿射推广，由 Chevalley 生成元 $\{e_i, f_i, k_i^{\pm 1} \mid i \in \{0, 1\}\}$ 满足仿射 Cartan 矩阵 $\left(\begin{smallmatrix} 2 & -2 \\ -2 & 2 \end{smallmatrix}\right)$ 的 $q$-Serre 关系生成。在零中心荷（$k_0 k_1 = 1$）评估模 $V_z \cong {\mathbb{C}}^2$（$z = e^{2iu}$）的张量积 $V_{z_1}\otimes V_{z_2}$ 上，其泛 $R$-矩阵恰重现 $R_{\mathrm{XXZ}}(u_1 - u_2)$。进一步地，取 $U_q(\widehat{{\mathfrak{sl}}}_2)$ Borel 子代数的无穷维 $q$-振子（prefundamental）表示之迹便得 Baxter 算子 $\mathbf{Q}(u)$，其表示环短正合列对应核心的**Baxter $TQ$-方程**。

> [!IMPORTANT] 定理 3.13（Baxter $TQ$-方程与离散 Wronskian 恒等式）
> 对周期 XXX 链，记 $\Lambda(u)$ 为 (3.28)，定义**Baxter $Q$-多项式** $Q(u) \coloneqq \prod_{k=1}^{M}(u - u_k)$（平移快度 $\lambda = u + \frac{i}{2}$ 下记 $\widetilde{\Lambda}(\lambda) \coloneqq \Lambda(\lambda - \frac{i}{2})$、$\widetilde{Q}(\lambda) \coloneqq \prod_{k=1}^{M}(\lambda - \lambda_k)$）。
>
> 1. $Q$ 与 $\Lambda$ 满足二阶有限差分方程（**Baxter $TQ$-方程**）：
>
> $$
> \begin{align*}
> \Lambda(u)\, Q(u) &= (u + i)^L Q(u - i) + u^L Q(u + i), \tag{3.37} \\
>       \widetilde{\Lambda}(\lambda)\, \widetilde{Q}(\lambda)
>       &= \bigl(\lambda + \tfrac{i}{2}\bigr)^L \widetilde{Q}(\lambda - i) + \bigl(\lambda - \tfrac{i}{2}\bigr)^L \widetilde{Q}(\lambda + i). \tag{3.38}
> \end{align*}
> $$
>
>     （XXZ 链对应 $\Lambda_{\mathrm{XXZ}}(u) Q(u) = \sin^L(u+\gamma) Q(u-\gamma) + \sin^L(u) Q(u+\gamma)$，其中 $Q(u) = \prod_{k=1}^M \sin(u - u_k)$。）
> 2. 若 $Q$ 的零点均为单根，则式 (3.37) 中 $\Lambda$ 为多项式当且仅当
>
> $$
> (u_j+i)^L Q(u_j-i)+u_j^L Q(u_j+i)=0,\qquad j=1,\dots,M.
> $$
>
>     当 $u_j\notin\{0,-i\}$ 且 $u_j-u_k\ne\pm i$（$j\ne k$）时，这组条件等价于分式 BAE (3.27)。
> 3. （离散 Wronskian / $QQ$-系统）若存在多项式 $Q_1(\lambda)$（次数 $M$）、$Q_2(\lambda)$（次数 $L - M + 1$）及常数 $c \neq 0$，满足
>
> $$
> W(Q_1, Q_2)(\lambda)
>       \coloneqq Q_1(\lambda + \tfrac{i}{2}) Q_2(\lambda - \tfrac{i}{2}) - Q_1(\lambda - \tfrac{i}{2}) Q_2(\lambda + \tfrac{i}{2})
>       = c\,\lambda^L, \tag{3.39}
> $$
>
>     则 $\widetilde{\Lambda}(\lambda) \coloneqq c^{-1}\bigl(Q_1(\lambda + i) Q_2(\lambda - i) - Q_1(\lambda - i) Q_2(\lambda + i)\bigr)$ 自动为 $L$ 次多项式，且 $Q_1, Q_2$ 同为 (3.38) 的线性无关解。

**证明.** (1) 由 $Q(u \mp i)/Q(u) = \prod_{k=1}^M \frac{u - u_k \mp i}{u - u_k}$，式 (3.28) 同乘 $Q(u)$ 得 (3.37)，替换 $u = \lambda - \frac{i}{2}$ 得 (3.38)。
  (2) 因 $Q$ 只有单根，式 (3.37) 右端能被 $Q$ 整除当且仅当它在每个 $u_j$ 处为零。在上述非奇异条件下，除以 $u_j^L Q(u_j-i)$ 即得

$$
\left(\frac{u_j+i}{u_j}\right)^L
    =-\frac{Q(u_j+i)}{Q(u_j-i)}
    =\prod_{k\ne j}\frac{u_j-u_k+i}{u_j-u_k-i}.
$$

  例 3.10 中 $Q(u)=u(u+i)$ 满足整除条件，但在 $u_j=0$ 处不能作此除法。
  (3) 对 $\alpha \in \{1, 2\}$，将两行相同的恒零行列式

$$
\det\left(\begin{smallmatrix}
      Q_\alpha(\lambda) & Q_\alpha(\lambda - i) & Q_\alpha(\lambda + i) \\
      Q_1(\lambda) & Q_1(\lambda - i) & Q_1(\lambda + i) \\
      Q_2(\lambda) & Q_2(\lambda - i) & Q_2(\lambda + i)
    \end{smallmatrix}\right) = 0
$$

  按第一行展开，余子式依次为 $-c\,\widetilde{\Lambda}(\lambda)$、$W(\lambda + \frac{i}{2}) = c(\lambda + \frac{i}{2})^L$ 与 $W(\lambda - \frac{i}{2}) = c(\lambda - \frac{i}{2})^L$，移项消去 $c$ 即证 $Q_1, Q_2$ 均满足 (3.38)。 $\blacksquare$

### 3.3.3 Gaudin 模型、KZ 方程与可积概率（ASEP / 随机六顶点模型）

> [!IMPORTANT] 命题 3.14（Gaudin 哈密顿量与 KZ 联络的平坦性）
> 设 $z_1, \dots, z_L \in {\mathbb{C}}$ 两两互异，$\hbar$ 为形式小参数。取非均匀有理 Lax 算子 $L_{a,n}(u) \coloneqq I + \frac{\hbar}{u - z_n} P_{a,n}$，记 $\Omega_{k,j} \coloneqq P_{k,j} - \frac{1}{2} I = 2\sum_{\alpha \in \{x,y,z\}} S_k^\alpha S_j^\alpha$。
>
> 1. 转移矩阵展开至二阶为 $t(u) = 2I + \hbar\sum_{n=1}^L \frac{I}{u-z_n} + \hbar^2 \sum_{1 \le m < n \le L} \frac{P_{m,n}}{(u-z_m)(u-z_n)} + O(\hbar^3)$。提取 $O(\hbar^2)$ 项在 $u = z_k$ 处留数（扣除标量移位）给出两两对易的 **Gaudin 哈密顿量**（Gaudin Hamiltonians）：
>
> $$
> H_k^{\mathrm{G}} \coloneqq \sum_{\substack{j=1 \\ j \neq k}}^{L} \frac{\Omega_{k,j}}{z_k - z_j},
>       \qquad \bigl[H_k^{\mathrm{G}},\, H_l^{\mathrm{G}}\bigr] = 0. \tag{3.40}
> $$
> 2. 对任意 $\kappa \in {\mathbb{C}}^\times$，在构型空间 ${\mathbb{C}}^L \setminus \bigcup_{j<k}\{z_j = z_k\}$ 上定义 **Knizhnik–Zamolodchikov（KZ）联络** $\nabla_k \coloneqq \partial_{z_k} - \kappa^{-1} H_k^{\mathrm{G}}$。则联络平坦（$[\nabla_k, \nabla_l] = 0$），故 KZ 偏微分方程组 $\kappa \partial_{z_k}\Psi = H_k^{\mathrm{G}}\Psi$ 完全相容。

**证明.** (1) 展开 $T_a(u) = \prod_{n=1}^L(I + \frac{\hbar}{u-z_n} P_{a,n})$ 至 $\hbar^2$ 阶并取 $\operatorname{Tr}_a$：由 (3.1)、$\operatorname{Tr}_a(I_a) = 2$、$\operatorname{Tr}_a(\sigma_a^\alpha) = 0$ 及 $\operatorname{Tr}_a(\sigma_a^\alpha \sigma_a^\beta) = 2\delta_{\alpha\beta}$ 得 $\operatorname{Tr}_a(P_{a,n}) = I$ 与 $\operatorname{Tr}_a(P_{a,m} P_{a,n}) = P_{m,n}$（$m \neq n$）。记 $t_2(u)$ 为 $\hbar^2$ 项系数，部分分式分解给出 $\operatorname{Res}_{u=z_k} t_2(u) = H_k^{\mathrm{G}} + \frac{1}{2}\sum_{j\neq k}\frac{I}{z_k - z_j}$。因 $[t(u), t(v)] = 0$ 对一切 $\hbar$ 成立且 $O(1), O(\hbar)$ 项均为标量，比较 $\hbar^4$ 系数得 $[t_2(u), t_2(v)] = 0$，取留数立证 $[H_k^{\mathrm{G}}, H_l^{\mathrm{G}}] = 0$。
  (2) 展开 $[\nabla_k, \nabla_l] = -\kappa^{-1}(\partial_{z_k} H_l^{\mathrm{G}} - \partial_{z_l} H_k^{\mathrm{G}}) + \kappa^{-2}[H_k^{\mathrm{G}}, H_l^{\mathrm{G}}]$：对 $k \neq l$，由 $\partial_{z_k} H_l^{\mathrm{G}} = \frac{\Omega_{k,l}}{(z_k - z_l)^2} = \partial_{z_l} H_k^{\mathrm{G}}$ 一阶项恒零，二阶项由 (1) 为零（等价于经典 $r$-矩阵 $r(z) = \Omega/z$ 满足经典 Yang–Baxter 方程）。 $\blacksquare$

临界极限 $\kappa \to 0$ 下，KZ 方程的 Schechtman–Varchenko 积分表示之鞍点方程退化为 Gaudin Bethe 方程；而 $\kappa \neq 0$ 时它正是第 15 章二维 WZW 共形场论关联函数的微分方程。另一方面，对六顶点 $R$-矩阵施加列随机归一化与对角规范相似变换，便直接衔接卷七第 14 章中的 TASEP 与 KPZ 普适类。

> [!IMPORTANT] 命题 3.15（随机六顶点模型与 ASEP 到扭曲 XXZ 链的规范相似变换）
> 设跳动率 $p > q > 0$，记不对称比 $\tau \coloneqq q / p \in (0, 1)$。
>
> 1. 定义**随机六顶点 $R$-矩阵**（stochastic six-vertex $R$-matrix）
>
> $$
> R^{\mathrm{st}}(z) \coloneqq \left(\begin{smallmatrix} 1 & 0 & 0 & 0 \\ 0 & b_1(z) & 1 - b_2(z) & 0 \\ 0 & 1 - b_1(z) & b_2(z) & 0 \\ 0 & 0 & 0 & 1 \end{smallmatrix}\right),
>       \quad
>       b_1(z) \coloneqq \frac{1 - z}{1 - \tau z},\quad b_2(z) \coloneqq \tau b_1(z). \tag{3.41}
> $$
>
>     则 $R^{\mathrm{st}}(z)$ 每列之和恒为 $1$（$z \in [0, 1]$ 时非负），满足乘性 YBE $R_{12}^{\mathrm{st}}(z/w) R_{13}^{\mathrm{st}}(z) R_{23}^{\mathrm{st}}(w) = R_{23}^{\mathrm{st}}(w) R_{13}^{\mathrm{st}}(z) R_{12}^{\mathrm{st}}(z/w)$ 与正则性 $R^{\mathrm{st}}(1) = P$。
> 2. 以 $\ket{0} = \ket{\uparrow}$ 表空位、$\ket{1} = \ket{\downarrow}$ 表粒子，在连续时间极限 $z = 1 - (1 - \tau)p\,\mathrm{d} t$ 下，$R^{\mathrm{st}}(z) P = I + M_{\mathrm{ASEP}}\,\mathrm{d} t + O(\mathrm{d} t^2)$，由 $-\left.(1 - \tau)p\frac{\mathrm{d}}{\mathrm{d} z}\ln t^{\mathrm{st}}(z)\right|_{z=1}$ 精确提取周期环上**非对称简单排斥过程**（ASEP）的 Markov 生成元 ${\mathcal{L}}_{\mathrm{ASEP}} = \sum_{n=1}^{L} M_{n,n+1}$，其中单键速率矩阵 $M_{n,n+1} = \left(\begin{smallmatrix} 0 & 0 & 0 & 0 \\ 0 & -q & p & 0 \\ 0 & q & -p & 0 \\ 0 & 0 & 0 & 0 \end{smallmatrix}\right)$。
> 3. 令对角规范矩阵 $D \coloneqq \bigotimes_{n=1}^{L} \operatorname{diag}(1, \alpha^n)$（$\alpha \coloneqq \sqrt{p/q}$）。对每条内部键 $(n, n+1)$（$1 \le n \le L-1$），相似变换将其化为铁磁 XXZ 相互作用加边界场（$\Delta_{\mathrm{ASEP}} \coloneqq \frac{p+q}{2\sqrt{pq}} \ge 1$）：
>
> $$
> D^{-1} M_{n,n+1} D
>       = \frac{\sqrt{pq}}{2}\Bigl(\sigma_n^x\sigma_{n+1}^x + \sigma_n^y\sigma_{n+1}^y + \Delta_{\mathrm{ASEP}}(\sigma_n^z\sigma_{n+1}^z - I)\Bigr)
>       + \frac{p - q}{4}\bigl(\sigma_n^z - \sigma_{n+1}^z\bigr); \tag{3.42}
> $$
>
>     周期环上 $\sum_{n=1}^L (\sigma_n^z - \sigma_{n+1}^z) = 0$，仅在闭合键 $(L, 1)$ 引入扭曲边界条件 $\sigma_{L+1}^\pm = (p/q)^{\mp L/2}\sigma_1^\pm$。

**证明.** (1) 列和为 $1$ 与 $R^{\mathrm{st}}(1) = P$ 直接可见。令 $z = e^{2iu}$、$\tau = e^{2i\gamma}$，三角六顶点 $R$-矩阵除以 $\sin(u + \gamma)$ 后写成乘性形式 $R^{\mathrm{sym}}(z) = R\bigl(1,\, \tau^{1/2} b_1(z),\, \frac{(1 - \tau) z^{1/2}}{1 - \tau z}\bigr)$。记 $K \coloneqq \operatorname{diag}(1, \tau^{1/2})$、$S(z) \coloneqq \operatorname{diag}(1, z^{1/2})$，逐元比较得

$$
R^{\mathrm{st}}(z/w) = (K \otimes I)\bigl(S(z) \otimes S(w)\bigr) R^{\mathrm{sym}}(z/w) \bigl(S(z) \otimes S(w)\bigr)^{-1} (I \otimes K^{-1}).
$$

  由冰规则，$R^{\mathrm{sym}}$ 与 $K \otimes K$ 交换，故这一扭转与规范变换均保持 YBE，$R^{\mathrm{st}}(z)$ 满足乘性 YBE。
  (2) 由 $b_1'(1) = -\frac{1}{1-\tau}$、$b_2'(1) = -\frac{\tau}{1-\tau}$，令 $z = 1 - (1-\tau)p\,\mathrm{d} t$ 得 $b_1 = p\,\mathrm{d} t + O(\mathrm{d} t^2)$、$b_2 = q\,\mathrm{d} t + O(\mathrm{d} t^2)$，故 $R^{\mathrm{st}}(z) P = I + M_{\mathrm{ASEP}}\,\mathrm{d} t + O(\mathrm{d} t^2)$，套用定理 3.4(2) 即得 ${\mathcal{L}}_{\mathrm{ASEP}}$。
  (3) 在基 $\{\ket{00}, \ket{01}, \ket{10}, \ket{11}\}$ 下，$D$ 在键 $(n, n+1)$ 上为 $\operatorname{diag}(1, \alpha^{n+1}, \alpha^n, \alpha^{2n+1})$，故 $D^{-1} M_{n,n+1} D$ 的 $(01,10)$ 与 $(10,01)$ 元分别为 $p\alpha^{-1} = \sqrt{pq}$ 与 $q\alpha = \sqrt{pq}$，对角元保持 $(0, -q, -p, 0)$。右端 $\frac{p+q}{4}(\sigma_n^z\sigma_{n+1}^z - I) + \frac{p-q}{4}(\sigma_n^z - \sigma_{n+1}^z) = \operatorname{diag}(0, -q, -p, 0)$ 且非对角元由 $\frac{\sqrt{pq}}{2}(\sigma_n^x\sigma_{n+1}^x + \sigma_n^y\sigma_{n+1}^y)$ 给出 $\sqrt{pq}$，式 (3.42) 逐元成立；闭合键 $(L, 1)$ 上非对角元分别乘以 $\alpha^{\pm(L-1)}$，对应磁通扭曲 $(p/q)^{\mp L/2}$。 $\blacksquare$

本章核心代数结构与物理、概率模型的对应关系汇聚为如下交换图：

![矢量示意图](./figures/tikz-ed7a02b024.svg)

#### 例 3.16（$L = 4$ 奇异单态的离散 Wronskian 解析构造）

  对例 3.10 中能量 $E = 0$ 的奇异根对 $\lambda_{1,2} = \pm \frac{i}{2}$，取 $Q_1(\lambda) \coloneqq \lambda^2 + \frac{1}{4}$。设 $3$ 次奇多项式 $Q_2(\lambda) = \lambda^3 + a\lambda$，直接展开得 $W(Q_1, Q_2)(\lambda) = -i\lambda^4 + 2i(\frac{a}{2} - \frac{5}{8})\lambda^2$。令 $\lambda^2$ 系数为零得唯一解 $a = \frac{5}{4}$，即 $Q_2(\lambda) = \lambda^3 + \frac{5}{4}\lambda$ 与 $W(Q_1, Q_2) = -i\lambda^4$。由定理 3.13(3) 立得无极点多项式特征值 $\widetilde{\Lambda}(\lambda) = i(Q_1(\lambda+i)Q_2(\lambda-i) - Q_1(\lambda-i)Q_2(\lambda+i)) = 2\lambda^4 + 3\lambda^2 - \frac{3}{8}$。在 $u = 0$（$\lambda = \frac{i}{2}$）处 $\widetilde{\Lambda}(\frac{i}{2}) = -1$（$P = \pi$）、$\widetilde{\Lambda}'(\frac{i}{2}) = 2i$，代入 (3.13) 精确得 $E = \frac{i}{2}\frac{2i}{-1} - 1 = 0$，无需取极限正则化即可完整恢复该奇异态。

## 3.4 Bethe 拟设的完备性判准、数值实验与跨领域贯通

有限链上朴素求解有理 Bethe 方程 (3.27) 并不能自动给出全部 $2^L$ 个线性无关特征态。本节先剖析完备性陷阱与现代代数判准，再以 Python 数值实验执行全链路验证。

> [!WARNING] Bethe 拟设的完备性陷阱：奇异根、最高权多重态与 MTV 代数判准
> 直接求解有理 Bethe 方程 (3.27) 面临三类结构性陷阱：
>   (1) **$\mathrm{SU}(2)$ 最高权缺失**：由有限、互异 Bethe 根构造的非零代数 Bethe 态 $\ket{\Phi(u_1,\dots,u_M)}$ 恒为全局 $\mathrm{SU}(2)$ 最高权向量（$S_{\mathrm{tot}}^+\ket{\Phi} = 0$，总自旋 $S = \frac{L}{2} - M$，故 $M \le \lfloor L/2 \rfloor$）。$M$ 扇区中最高权多重态重数为 $N(L, M) = \binom{L}{M} - \binom{L}{M-1}$，每一多重态内其余 $2S$ 个后代态须通过全局降算子 $S_{\mathrm{tot}}^- = \lim_{u \to \infty}\frac{1}{i u^{L-1}} B(u)$ 生成，等价于将部分 Bethe 根送至无穷远。
>   (2) **重复根与奇异 Bethe 根**：有理 BAE 存在相等根伪解（违背泡利排斥或导致态退化为零），清除分母后的方程还可能有含**奇异根对** $\{\frac{i}{2}, -\frac{i}{2}\}$ 的解（分式方程无定义，原态 $B(0)B(-i)\ket{\Omega}$ 退化）；且当 $L \ge 5$ 时存在**非物理奇异解**——虽满足形式正则化方程却不对应任何特征态。物理奇异根对须满足 Nepomechie–Wang 正则化判准：沿 $\lambda_1 = \frac{i}{2} + \varepsilon + c\varepsilon^L$、$\lambda_2 = -\frac{i}{2} + \varepsilon$ 取极限 $\varepsilon \to 0$ 时，其余根满足 $(-\prod_{k \ge 3}\frac{\lambda_k + i/2}{\lambda_k - i/2})^L = 1$。
>   (3) **代数完备性判准（Mukhin–Tarasov–Varchenko 定理）**：消除奇异根歧义的严格途径是将有理 BAE 替换为多项式 $QQ$-系统 (3.39)：**第二解 $Q_2(\lambda)$（次数 $L - M + 1$）的多项式性**恰好滤除全部非物理奇异解并保留例 3.16 这样的真物理奇异态。由 **Mukhin–Tarasov–Varchenko（MTV）定理**，由转移矩阵系数生成的交换 **Bethe 代数**（Bethe algebra）$\mathcal{B} \subset \operatorname{End}({\mathcal{H}})$ 在最高权子空间上构成极大交换子代数（存在循环向量），对一般扭曲或非均匀参数具有单谱。在此处的周期情形，联合特征值与离散 Wronskian 条件所确定的二维多项式空间 $\operatorname{span}\{Q_1,Q_2\}$ 一一对应（例如 $Q_2$ 加上 $Q_1$ 的常数倍不改变该空间），从而严格确立了代数完备性。

### Python / NumPy：XXX 链精确对角化与 Bethe 根比对、六顶点转移矩阵与 ASEP

下方自包含脚本同步完成三项验证：(1) 对 $L = 6, 8$ 周期 XXX 链做精确对角化，并用带精确 Gaudin 雅可比矩阵的 Newton 迭代求解全部实根扇区的对数 Bethe 方程，逐级比对能谱至 $10^{-12}$ 精度；(2) 构造 $L = 4$ 六顶点转移矩阵 $t_{\mathrm{XXZ}}(u)$，验证 $[t_{\mathrm{XXZ}}(u_1), t_{\mathrm{XXZ}}(u_2)] = 0$、核对对数导数提取 $H_{\mathrm{XXX}}$，并求 $4 \times 4$ 环面冰模型配分函数 $Z_{4 \times 4}^{\mathrm{ice}} = 2970$；(3) 验证 ASEP 单键生成元至铁磁 XXZ 的相似变换 (3.42)。

```python
from itertools import combinations
import numpy as np

def build_xxx(L: int) -> np.ndarray:
    # 构造周期 L 格点 Heisenberg XXX 链哈密顿量
    dim = 1 << L
    H = np.zeros((dim, dim), dtype=np.float64)
    for n in range(L):
        bn, bm = 1 << (L - 1 - n), 1 << (L - 1 - (n + 1) % L)
        for s in range(dim):
            if bool(s & bn) == bool(s & bm):
                H[s, s] += 0.25
            else:
                H[s, s] -= 0.25
                H[s ^ bn ^ bm, s] += 0.5
    return H

def solve_bethe(L: int, I_list) -> tuple[np.ndarray, float]:
    # 用带精确 Gaudin 雅可比矩阵的 Newton 法解对数 Bethe 方程
    I_arr = np.asarray(I_list, dtype=np.float64)
    lam = 0.5 * np.tan(np.clip(np.pi * I_arr / L, -1.4, 1.4))
    for _ in range(30):
        diff = lam[:, None] - lam[None, :]
        F = (2.0 * L * np.arctan(2.0 * lam)
             - np.sum(2.0 * np.arctan(diff), axis=1) - 2.0 * np.pi * I_arr)
        if np.max(np.abs(F)) < 1e-14:
            break
        K = 2.0 / (diff * diff + 1.0)
        np.fill_diagonal(K, 0.0)
        J = np.diag(L / (lam * lam + 0.25) - np.sum(K, axis=1)) + K
        lam = lam - np.linalg.solve(J, F)
    assert np.max(np.abs(F)) < 1e-13
    return lam, 0.25 * L - float(np.sum(0.5 / (lam * lam + 0.25)))

def build_6v_transfer(L: int, a: complex, b: complex, c: complex):
    # 构造周期 L 格点六顶点模型转移矩阵
    dim = 1 << L
    T00, T11 = np.eye(dim, dtype=complex), np.eye(dim, dtype=complex)
    T01, T10 = np.zeros((dim, dim), dtype=complex), np.zeros((dim, dim), dtype=complex)
    for n in range(L):
        bit = 1 << (L - 1 - n)
        L00 = np.zeros((dim, dim), dtype=complex)
        L01 = np.zeros((dim, dim), dtype=complex)
        L10 = np.zeros((dim, dim), dtype=complex)
        L11 = np.zeros((dim, dim), dtype=complex)
        for s in range(dim):
            if (s & bit) == 0:
                L00[s, s], L11[s, s], L01[s | bit, s] = a, b, c
            else:
                L00[s, s], L11[s, s], L10[s & ~bit, s] = b, a, c
        T00, T01, T10, T11 = (T00 @ L00 + T01 @ L10, T00 @ L01 + T01 @ L11,
                              T10 @ L00 + T11 @ L10, T10 @ L01 + T11 @ L11)
    return T00 + T11

def main() -> None:
    # 1. L=6, 8 周期 XXX 链精确对角化与全部实根 Bethe 能级逐级比对
    for L in (6, 8):
        H, total = build_xxx(L), 0
        for M in range(1, L // 2 + 1):
            idx = [s for s in range(1 << L) if bin(s).count("1") == M]
            ev = np.linalg.eigvalsh(H[np.ix_(idx, idx)])
            bnd = 0.5 * (L - M - 1)
            errs = [float(np.min(np.abs(ev - solve_bethe(L, c)[1])))
                    for c in combinations(np.arange(-bnd, bnd + 0.5), M)]
            assert max(errs) < 1e-12
            total += len(errs)
            if M == L // 2:
                I_gs = np.arange(-0.5 * (M - 1), 0.5 * (M - 1) + 0.5)
                _, E0 = solve_bethe(L, I_gs)
                assert abs(E0 - ev[0]) < 1e-12
                print(f"L={L}: E0={E0:.8f}, E0/L={E0/L:.8f}, matched={total}")

    # 2. L=4 六顶点转移矩阵对易、对数导数与 4x4 环面冰模型配分函数
    g = np.pi / 3.0
    t1 = build_6v_transfer(4, np.sin(0.4 + g), np.sin(0.4), np.sin(g))
    t2 = build_6v_transfer(4, np.sin(1.1 + g), np.sin(1.1), np.sin(g))
    assert float(np.linalg.norm(t1 @ t2 - t2 @ t1)) < 1e-13
    t_ice = build_6v_transfer(4, 1.0, 1.0, 1.0).real
    Z44 = float(np.trace(np.linalg.matrix_power(t_ice, 4)))
    lmax = float(np.max(np.linalg.eigvalsh(t_ice)))
    assert abs(Z44 - 2970.0) < 1e-9 and abs(lmax - 0.5 * (7 + np.sqrt(33))) < 1e-12
    eps = 1e-6
    t0 = build_6v_transfer(4, 1j, 0.0, 1j)
    dt0 = (build_6v_transfer(4, eps + 1j, eps, 1j)
           - build_6v_transfer(4, -eps + 1j, -eps, 1j)) / (2.0 * eps)
    assert float(np.linalg.norm(0.5j * dt0 @ np.linalg.inv(t0) - np.eye(16)
                                - build_xxx(4))) < 1e-10
    print(f"6V L=4: Z44={Z44:.0f}, lmax^(1/4)={lmax**0.25:.6f}, Lieb={(4/3)**1.5:.6f}")

    # 3. 验证单键 ASEP 生成元经对角相似变换化为铁磁 XXZ 加边界场
    pr, qr = 0.8, 0.2
    alp, D_b = np.sqrt(pr / qr), np.diag([1.0, pr / qr, np.sqrt(pr / qr), (pr / qr) ** 1.5])
    M_a = np.array([[0, 0, 0, 0], [0, -qr, pr, 0], [0, qr, -pr, 0], [0, 0, 0, 0]], float)
    sx, sy, sz = np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])
    Del = (pr + qr) / (2.0 * np.sqrt(pr * qr))
    H_b = (0.5 * np.sqrt(pr * qr) * (np.kron(sx, sx) + np.kron(sy, sy)
           + Del * (np.kron(sz, sz) - np.eye(4)))
           + 0.25 * (pr - qr) * (np.kron(sz, np.eye(2)) - np.kron(np.eye(2), sz))).real
    assert float(np.linalg.norm(np.linalg.inv(D_b) @ M_a @ D_b - H_b)) < 1e-14

if __name__ == "__main__":
    main()
```

> [!NOTE] 多维视角贯通：量子可积性、共形场论与可积概率
> 将本章内容置于全套理论的坐标网中，可见三条跨学科通道：
>   (1) **有限尺度标度与二维共形场论**（衔接第 15 章）：无能隙反铁磁 XXX 链在红外极限下由中心荷 $c = 1$ 的 $\mathrm{SU}(2)_1$ WZW 共形场论描述；由自旋子速度 $v_s = \frac{\pi}{2}$，基态能量的有限尺度展开满足 Cardy 普适公式
>
> $$
> \frac{E_0(L)}{L} = \Bigl(\frac{1}{4} - \ln 2\Bigr) - \frac{\pi c v_s}{6 L^2} + o(L^{-2})
>     = \Bigl(\frac{1}{4} - \ln 2\Bigr) - \frac{\pi^2}{12 L^2} + o(L^{-2}),
> $$
>
>   习题 3.6 的数值结果直观印证系数 $-\frac{\pi^2}{12} \approx -0.8225$；
>   (2) **表示论与几何表示论**（衔接卷四第 15 章）：有理与三角 $R$-矩阵分别生成 Yangian $Y({\mathfrak{sl}}_2)$ 与量子仿射代数 $U_q(\widehat{{\mathfrak{sl}}}_2)$，其有限维不可约模由 Drinfeld 多项式分类，而 MTV 定理把 Bethe 代数谱与实 Grassmannian 上的 Schubert 演算相联结；
>   (3) **非平衡统计力学与 KPZ 普适类**（衔接卷七第 14 章）：由命题 3.15，随机六顶点模型与一维 ASEP 与扭曲 XXZ 链规范等价，其多粒子 Bethe 波函数是导出 Tracy–Widom 涨落分布与 KPZ 固定点转移核的精确解析入口。

## 本章习题

1. **3.1** **[基础]**  直接展开证明有理 $R$-矩阵 $R(u) = uI + iP \in \operatorname{End}({\mathbb{C}}^2 \otimes {\mathbb{C}}^2)$ 满足带谱参数 Yang–Baxter 方程 $R_{12}(u - v) R_{13}(u) R_{23}(v) = R_{23}(v) R_{13}(u) R_{12}(u - v)$，并验证正则性 $R(0) = iP$ 与幺正性 $R_{12}(u) R_{21}(-u) = -(u^2 + 1)I$。
2. **3.2** **[基础]**  设 $L_{a,n}(u) = R_{a,n}(u) = uI + iP_{a,n}$、$T_a(u) = L_{a,1}(u)\cdots L_{a,L}(u)$、$t(u) = \operatorname{Tr}_a T_a(u)$。独立计算 $t(0)$ 与 $t'(0)$，证明 $\left. i\frac{\mathrm{d}}{\mathrm{d} u}\ln t(u)\right|_{u=0} = \sum_{n=1}^{L} P_{n,n+1}$（周期边界 $L + 1 \equiv 1$），进而导出周期 Heisenberg XXX 链最近邻交换哈密顿量。
3. **3.3** **[进阶]**  对周期 XXX 自旋链 $H_{\mathrm{XXX}} = \sum_{n=1}^L \sum_\alpha S_n^\alpha S_{n+1}^\alpha$，由两磁振子（$M = 2$）坐标 Bethe 拟设的相邻格点接触条件完整推导两体散射矩阵 $S(p_2, p_1)$ 与周期 Bethe 方程；随后取 $L \to \infty$，令复动量 $p_{1,2} = \frac{P}{2} \pm i\kappa$（$\kappa > 0$），求出两磁振子束缚态（2-弦）满足的条件及相对 $\ket{\Omega}$ 的激发能量 $\Delta E_2(P) = -\frac{1}{2}(1 - \cos P)$。
4. **3.4** **[进阶]**  仅利用引理 3.7 中的对易关系 $[B(u), B(v)] = 0$ 及 $A(u) B(v)$、$D(u) B(v)$ 的展开式，逐步计算 $A(u) B(u_1) B(u_2)\ket{\Omega}$ 与 $D(u) B(u_1) B(u_2)\ket{\Omega}$，通过显式合并两项中的无用项并令其系数为零，独立推导出 $M = 2$ 的代数 Bethe 方程与转移矩阵特征值 $\Lambda(u)$。
5. **3.5** **[挑战]**  从反铁磁 XXX 链的对数 Bethe 方程 (3.30) 出发，在 $L \to \infty$、$M = L/2$ 热力学极限下推导根密度 $\rho_0(\lambda)$ 满足的 Hulthén 积分方程 (3.31)；用 Fourier 变换严格求出 $\rho_0(\lambda) = \frac{1}{2\cosh(\pi\lambda)}$，检验归一化 $\int_{-\infty}^\infty \rho_0(\lambda)\,\mathrm{d}\lambda = \frac{1}{2}$，并借助 Plancherel 恒等式计算单位格点基态能量 $e_0 = \frac{1}{4} - \ln 2$。
6. **3.6** **[编程]**  编写 Python（NumPy）程序，利用带精确 Gaudin 雅可比矩阵的 Newton 法数值求解周期 XXX 链在 $L = 8, M = 4$ 反铁磁基态（量子数 $I = (-\frac{3}{2}, -\frac{1}{2}, \frac{1}{2}, \frac{3}{2})$）的 4 个实 Bethe 根 $\lambda_1, \dots, \lambda_4$，计算基态能量 $E_0$ 并与 $L = 8$ 精确对角化结果核对至 $10^{-12}$ 精度；同时计算 $-E_0 / L$ 与热力学极限 $\ln 2 - \frac{1}{4}$ 的误差，并跨 $L = 4, 6, 8, 10, 12$ 检验有限尺度修正 $L^2\bigl(E_0(L)/L - (\frac{1}{4} - \ln 2)\bigr)$ 向共形场论极限 $-\frac{\pi^2}{12}$ 的收敛趋势。
