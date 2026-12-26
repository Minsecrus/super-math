# 第 2 章 解析组合学：奇点分析与渐近估计

> [!TIP] 从形式符号到复平面奇点：奇点如何决定系数增长
> 第 1 章把组合对象装入形式幂级数 $A(z)=\sum_{n\ge 0} a_n z^n$，在不问收敛性的前提下推导精确恒等式与递推。然而在算法分析与大规模组合计数中，人们更关心规模 $n\to\infty$ 时 $a_n$ 的主导增长阶与次阶修正：例如含 $n$ 个内节点的二叉树总数 $C_n$ 随 $n$ 呈怎样的指数与多项式标度？将整数 $n$ 拆分为正整数之和的分拆数 $p(n)$ 为何既非多项式也非纯指数，而是亚指数 $\exp(\Theta(\sqrt{n}))$？
>
> 若收敛半径为正，生成函数 $A(z)$ 就在收敛圆盘内定义了解析函数，其解析结构直接决定了系数序列 $a_n$ 的渐近规律：
>
> 1. **奇点位置决定指数底数**：若 $A(z)$ 的收敛半径为 $\rho\in(0,\infty)$，则 $\limsup_{n\to\infty}|a_n|^{1/n}=\rho^{-1}$。若有多个主奇点，不同子序列的增长率可能不同。对于非负实系数级数，Pringsheim 定理保证了正实轴上的点 $z=\rho$ 必为奇点，使主奇点定位化归为一维实轴扫描。
> 2. **奇点形态决定多项式因子**：在收敛圆上的主奇点附近，$A(z)$ 的局部奇异展开（极点、代数分支点或对数奇点）可以通过 Hankel 围道变形“逐项迁移”为 $a_n$ 的渐近展开，例如平方根分支 $(1-z/\rho)^{1/2}$ 必然对应 $n^{-3/2}$ 标度。
> 3. **整函数与强奇点的鞍点估计**：当 $A(z)$ 为整函数（$\rho=\infty$，如 $e^z$ 或对合置换 EGF）或在主奇点呈指数级增长（如整数分拆 $P(z)$）时，Cauchy 围道无法贴近奇点；此时沿正实轴选取使 $|A(r)r^{-n}|$ 取极小的鞍点圆周 $|z|=r_n$，积分高度集中于实轴附近窄弧内，化为一维高斯积分。
>
> 本章将上述三条主线系统化为严格的复分析方法，使“从组合定义到渐近公式”的推导过程规范且可验证。

## 2.1 组合类符号方法与递归结构转译

第 1 章分别引入了无标号组合类的普通生成函数（OGF）与带标号组合类的指数生成函数（EGF）。在解析组合学中，这一对应被系统化为一套与具体计数技巧解耦的**符号方法**（symbolic method）：只要组合对象能由原子构件通过有限种容许构造（并、积、序列、多重集、集合与循环）递归装配而成，其生成函数方程便可机械地直接读出。

> [!NOTE] 定义 2.1（组合类与容许构造）
> 一个**组合类**（combinatorial class）是一个对 $(\mathcal{A}, |\cdot|)$，其中 $\mathcal{A}$ 为可数集合，大小函数 $|\cdot|:\mathcal{A}\to{\mathbb{Z}}_{\ge 0}$ 满足对每个 $n\ge 0$，子集 $\mathcal{A}_n \coloneqq \{\alpha\in\mathcal{A} : |\alpha|=n\}$ 均为有限集，记 $a_n\coloneqq|\mathcal{A}_n|$。称规模为 $0$ 的单元素类 $\mathcal{E}=\{\varepsilon\}$ 为空类（生成函数 $1$），规模为 $1$ 的单元素类 $\mathcal{Z}=\{\bullet\}$ 为原子类（生成函数 $z$）。
>
> 给定组合类 $\mathcal{A},\mathcal{B}$（约定构造序列、集合、多重集与循环时要求 $a_0=0$），定义以下基本构造：
>
> - **无交并** $\mathcal{A}+\mathcal{B}$ 与**笛卡尔积** $\mathcal{A}\times\mathcal{B}$（带标号情形为标号乘积 $\mathcal{A}\star\mathcal{B}$，重新分配 $1,\dots,|\alpha|+|\beta|$ 标号并保持内部相对顺序）；
> - **有限序列** $\mathrm{SEQ}(\mathcal{A}) \coloneqq \sum_{k\ge 0} \mathcal{A}^k$（无标号与带标号通用，其中 $\mathcal{A}^0=\mathcal{E}$）；
> - **无标号多重集** $\mathrm{MSET}(\mathcal{A})$（允许同一构件重复出现的无序有限族）与**无标号幂集** $\mathrm{PSET}(\mathcal{A})$（构件互异的无序有限族）；
> - **无标号循环** $\mathrm{CYC}(\mathcal{A})$（非空有限序列在循环移位群 $C_k$ 作用下的等价类）；
> - **带标号集合** $\mathrm{SET}(\mathcal{A})$（无序非空带标号构件的标号组装，除以 $k!$ 消序）与**带标号循环** $\mathrm{CYC}(\mathcal{A})$（$k\ge 1$ 个带标号构件排成定向环，除以 $k$ 消去循环起点）。

在无标号情形中，构件可能彼此同构，因此多重集与循环必须借助 Pólya 轮换结构处理重复对称性；在带标号情形中，各非空构件占据两两不相交的标号子集，作为带标号对象彼此相异，从而消重因子退化为简单的 $1/k!$ 或 $1/k$。

> [!IMPORTANT] 定理 2.2（符号转译定理）
> 设无标号组合类 $\mathcal{A},\mathcal{B}$ 的 OGF 为 $A(z), B(z)$，带标号组合类 $\mathcal{A},\mathcal{B}$ 的 EGF 为 $\widehat{A}(z), \widehat{B}(z)$，且作复合构造时均满足 $a_0=0$。则在形式幂级数环 ${\mathbb{Q}}[[z]]$ 中成立如下转译字典：
>
> 1. **无标号 OGF 转译**：
>
> $$
> \begin{aligned}
> \mathcal{A}+\mathcal{B} &\longmapsto A(z)+B(z), &
>     \mathcal{A}\times\mathcal{B} &\longmapsto A(z)B(z), \\
>     \mathrm{SEQ}(\mathcal{A}) &\longmapsto \frac{1}{1-A(z)}, &
>     \mathrm{MSET}(\mathcal{A}) &\longmapsto \exp\!\Bigl(\sum_{k\ge 1}\frac{A(z^k)}{k}\Bigr),
> \end{aligned}
> $$
>
>
> $$
> \begin{aligned}
> \mathrm{PSET}(\mathcal{A}) &\longmapsto \exp\!\Bigl(\sum_{k\ge 1}\frac{(-1)^{k-1}A(z^k)}{k}\Bigr), \\
>     \mathrm{CYC}(\mathcal{A}) &\longmapsto \sum_{k\ge 1}\frac{\varphi(k)}{k}\log\frac{1}{1-A(z^k)},
> \end{aligned}
> $$
>
>   其中 $\varphi$ 为 Euler $\varphi$ 函数。
> 2. **带标号 EGF 转译**：
>
> $$
> \begin{aligned}
> \mathcal{A}+\mathcal{B} &\longmapsto \widehat{A}(z)+\widehat{B}(z), &
>     \mathcal{A}\star\mathcal{B} &\longmapsto \widehat{A}(z)\widehat{B}(z), \\
>     \mathrm{SEQ}(\mathcal{A}) &\longmapsto \frac{1}{1-\widehat{A}(z)}, &
>     \mathrm{SET}(\mathcal{A}) &\longmapsto \exp\!\bigl(\widehat{A}(z)\bigr), \\
>     \mathrm{CYC}(\mathcal{A}) &\longmapsto \log\frac{1}{1-\widehat{A}(z)}.
> \end{aligned}
> $$

**证明.** 和、积、序列及带标号 $\mathrm{SET}$ 均已在第 1 章（含指数公式）中证明。下证剩余三项核心转译：

**(a) 无标号多重集 $\mathrm{MSET}(\mathcal{A})$ 与幂集 $\mathrm{PSET}(\mathcal{A})$**。对每个构件 $\alpha\in\mathcal{A}$，在多重集中它可独立出现 $0,1,2,\dots$ 次，每次贡献因子 $z^{|\alpha|}$，故总体满足 Euler 乘积 $\mathrm{MSET}(\mathcal{A})\longmapsto \prod_{\alpha\in\mathcal{A}}(1-z^{|\alpha|})^{-1} = \prod_{m\ge 1}(1-z^m)^{-a_m}$。由于 $a_0=0$，该无穷乘积在 ${\mathbb{Q}}[[z]]$ 中局部有限。取形式对数并交换局部有限双重和：

$$
\log \prod_{m\ge 1}(1-z^m)^{-a_m}
  = \sum_{m\ge 1} a_m \sum_{k\ge 1}\frac{z^{mk}}{k}
  = \sum_{k\ge 1}\frac{1}{k}\sum_{m\ge 1} a_m z^{mk}
  = \sum_{k\ge 1}\frac{A(z^k)}{k}.
$$

两端取形式指数即得 $\mathrm{MSET}$ 的 Pólya 指数公式。将 $(1-z^m)^{-a_m}$ 换为 $(1+z^m)^{a_m}$（每个构件至多出现一次）并利用 $\log(1+u)=\sum_{k\ge 1}(-1)^{k-1}u^k/k$，同理得 $\mathrm{PSET}$ 的公式。

**(b) 无标号循环 $\mathrm{CYC}(\mathcal{A})$**。长 $r\ge 1$ 的无标号循环是 $\mathcal{A}^r$ 在循环群 $C_r$ 作用下的轨道。给构件 $\alpha\in\mathcal{A}$ 赋权 $w(\alpha)=z^{|\alpha|}$，则 $j$ 次幂和为 $p_j = \sum_{\alpha\in\mathcal{A}} z^{j|\alpha|} = A(z^j)$。由第 1 章的 Pólya 计数定理与循环群轮换指标 $Z_{C_r}(s_1,\dots,s_r)=\frac{1}{r}\sum_{k\mid r}\varphi(k)s_k^{r/k}$，对所有 $r\ge 1$ 求和并令 $r=km$：

$$
\sum_{r\ge 1} \frac{1}{r}\sum_{k\mid r}\varphi(k) A(z^k)^{r/k}
  = \sum_{k\ge 1}\frac{\varphi(k)}{k}\sum_{m\ge 1}\frac{A(z^k)^m}{m}
  = \sum_{k\ge 1}\frac{\varphi(k)}{k}\log\frac{1}{1-A(z^k)}.
$$

**(c) 带标号循环 $\mathrm{CYC}(\mathcal{A})$**。固定 $k\ge 1$，将 $k$ 个非空带标号构件按顺序列成 $k$-元组对应 $\widehat{A}(z)^k$。由于各构件占用互不相交的非空标号集，循环移位群 $C_k$ 作用在有序 $k$-元组上无任何非平凡不动点，每条定向环轨道恰含 $k$ 个有序 $k$-元组。除以 $k$ 并对 $k\ge 1$ 求和，得 $\sum_{k\ge 1}\widehat{A}(z)^k/k = \log\frac{1}{1-\widehat{A}(z)}$。 $\blacksquare$

符号方法的主要优势在于*递归规格说明*：当组合对象由与自身同类的子对象装配而成时，转译字典立即给出隐式代数或超越函数方程。

#### 例 2.3（递归树族：无标号平面树与带标号 Cayley 有根树）

1. **无标号一般平面树与满二叉树**：一棵一般平面有根树由一个根节点与一列有序子树构成，规格为 $\mathcal{G} = \mathcal{Z}\times\mathrm{SEQ}(\mathcal{G})$，译为 $G(z) = \frac{z}{1-G(z)}$，解得 $G(z)=\frac{1-\sqrt{1-4z}}{2} = z C(z)$，其中 $C(z)=\frac{1-\sqrt{1-4z}}{2z}$ 为第 1 章的 Catalan 生成函数（满足 $C=1+z C^2$，对应满二叉树规格 $\mathcal{B} = \mathcal{E} + \mathcal{Z}\times\mathcal{B}\times\mathcal{B}$）。同理，**一元-二叉树**（每个节点有 $0,1$ 或 $2$ 棵有序子树）满足 $\mathcal{U} = \mathcal{Z}\times(\mathcal{E} + \mathcal{U} + \mathcal{U}\times\mathcal{U})$，即 $U(z) = z(1 + U(z) + U(z)^2)$，解得

$$
U(z) = \frac{1 - z - \sqrt{(1+z)(1-3z)}}{2z},
$$

  其系数 $u_{n+1}=M_n$ 恰为 **Motzkin 数**（$1,1,2,4,9,21,51,\dots$）。
2. **带标号有根树**（Cayley 树）：给 $n$ 个顶点赋予标号 $[n]$ 并指定一个根，去掉根后剩余部分是若干无序带标号有根子树的集合，故规格为 $\mathcal{T} = \mathcal{Z}\star\mathrm{SET}(\mathcal{T})$。由定理 2.2(2)，其 EGF $T(z)=\sum_{n\ge 1} t_n\frac{z^n}{n!}$ 满足隐式超越方程

$$
T(z) = z e^{T(z)}. \tag{2.1}
$$

  从第 2.2 节的围道留数（习题 2.4）可精确推出 $t_n = n^{n-1}$，进而无根标号树数为 $n^{n-2}$；进一步地，无须先求闭式，仅分析映射 $z=u e^{-u}$ 的临界点 $u=1$ 即可直接读出 $T(z)$ 的主奇点 $\rho=e^{-1}$ 与平方根奇性。

## 2.2 复平面主奇点、Pringsheim 定理与奇点迁移

现在将变元 $z$ 视为复变量。设 $f(z)=\sum_{n\ge 0} f_n z^n$ 在原点附近解析，其**收敛半径** $R = (\limsup_{n\to\infty}|f_n|^{1/n})^{-1} \in (0,\infty)$。回顾卷三第 7 章的 Cauchy 积分公式：对任意包围原点且位于解析盘 $|z|<R$ 内的正向简单闭曲线 $\gamma$，第 $n$ 项系数正是 $f(z)/z^{n+1}$ 在原点的**留数**：

$$
f_n = [z^n]f(z) = \frac{1}{2\pi i}\oint_{\gamma} \frac{f(z)}{z^{n+1}}\,\mathrm{d} z. \tag{2.2}
$$

(2.2) 立即将系数的指数增长率绑定在收敛圆 $|z|=R$ 上。

> [!NOTE] 定义 2.4（奇点与主奇点）
> 设 $f(z)$ 在开盘 $|z|<R$（$0<R<\infty$）内解析。称边界点 $\zeta$（$|\zeta|=R$）为 $f$ 的**正则点**，若存在 $\zeta$ 的开邻域 $U$ 及 $U$ 上的解析函数 $g$，使得 $g$ 在 $U\cap\{|z|<R\}$ 上与 $f$ 一致；否则称 $\zeta$ 为 $f$ 在收敛圆周上的**奇点**，亦称为**主奇点**（dominant singularity）。

由紧圆周 $|z|=R$ 的有限覆盖性可知，收敛圆上至少存在一个主奇点（否则 $f$ 可解析延拓至更大的圆盘 $|z|<R+\delta$，与收敛半径定义矛盾）。由此给出解析组合的第一条定量法则。

> [!IMPORTANT] 命题 2.5（指数增长律与 Cauchy 系数界）
> 设 $f(z)=\sum_{n\ge 0} f_n z^n$ 在原点解析且主奇点模长为 $R\in(0,\infty)$。则：
>
> 1. 对任意 $r\in(0,R)$ 与一切 $n\ge 0$，成立 Cauchy 系数上界 $|f_n| \le r^{-n}\max_{|z|=r}|f(z)|$；
> 2. 系数的指数增长阶严格由 $R^{-1}$ 决定，即对任意 $\varepsilon>0$，存在 $N_\varepsilon$ 使一切 $n\ge N_\varepsilon$ 满足 $|f_n| \le (R^{-1}+\varepsilon)^n$，且有无穷多个 $n$ 满足 $|f_n| \ge (R^{-1}-\varepsilon)^n$。

**证明.** (1) 在 (2.2) 中取圆周 $\gamma=\{z:|z|=r\}$，利用积分模长不等式得 $|f_n| \le \frac{1}{2\pi}\int_0^{2\pi} \frac{|f(r e^{i\theta})|}{r^{n+1}} r\,\mathrm{d}\theta \le r^{-n}\max_{|z|=r}|f(z)|$。
(2) 由 Cauchy–Hadamard 公式 $\limsup_{n\to\infty}|f_n|^{1/n} = R^{-1}$ 直接即得。 $\blacksquare$

对于一般复幂级数，主奇点可能藏在收敛圆周的任意辐角上；然而组合生成函数的系数恒为非负实数，这一代数正性赋予了主奇点极强的几何刚性。

> [!IMPORTANT] 定理 2.6（Pringsheim 定理）
> 设幂级数 $f(z)=\sum_{n\ge 0} f_n z^n$ 的所有系数满足 $f_n\ge 0$，且收敛半径为有限正数 $R\in(0,\infty)$。则正实轴上的点 $z=R$ 必是 $f(z)$ 的一个主奇点。

**证明.** 用反证法。假设 $z=R$ 是 $f$ 的正则点，则存在 $\delta\in(0,R)$ 使得 $f$ 在开盘 $D(R,2\delta)$ 内解析。取 $h\in(0,\delta/2)$ 并选定中心 $r \coloneqq R-h\in(0,R)$。对任意满足 $|z-r|\le 2h$ 的点均有 $|z-R|\le |z-r|+h \le 3h < 2\delta$，从而闭盘 $\overline{D}(r,2h)$ 完全含于 $D(R,2\delta)$ 内。由此可知 $f$ 在中心 $r$ 处的 Taylor 级数在点 $z=r+2h = R+h$ 处绝对收敛：

$$
f(R+h) = \sum_{m=0}^{\infty} \frac{f^{(m)}(r)}{m!} (2h)^m < \infty.
$$

另一方面，因 $r\in(0,R)$，在收敛盘内逐项求导得 $f^{(m)}(r)/m! = \sum_{n\ge m}\binom{n}{m} f_n r^{n-m}$。注意到全部项均非负（$f_n\ge 0, r>0, 2h>0$），由非负级数的 Tonelli/Fubini 交换求和次序定理：

$$
\sum_{m=0}^{\infty}\sum_{n=m}^{\infty} \binom{n}{m} f_n r^{n-m} (2h)^m
  = \sum_{n=0}^{\infty} f_n \sum_{m=0}^{n} \binom{n}{m} r^{n-m} (2h)^m
  = \sum_{n=0}^{\infty} f_n (r+2h)^n
  = \sum_{n=0}^{\infty} f_n (R+h)^n.
$$

由于左端收敛，右端正项级数 $\sum_{n\ge 0} f_n(R+h)^n$ 必收敛，推出 $f$ 的收敛半径至少为 $R+h > R$，与已知收敛半径恰为 $R$ 矛盾。故 $z=R$ 必为奇点。 $\blacksquare$

确定主奇点位置后，进一步提取次指数因子需区分两类情形：若 $f$ 在包含收敛圆的更大圆盘上仅具极点（亚纯情形），留数定理直接给出主项；若主奇点是代数分支点（如 $\sqrt{1-z}$）或对数奇点，则需在缺口区域内沿 Hankel 围道作奇点分析。

> [!IMPORTANT] 推论 2.7（亚纯函数极点渐近）
> 设 $R_1>0$，$f(z)$ 在原点解析、在闭盘 $|z|\le R_1$ 上亚纯且在边界 $|z|=R_1$ 上无极点，在开盘 $|z|<R_1$ 内具有有限个极点 $\alpha_1,\dots,\alpha_m$（满足 $0<|\alpha_j|<R_1$）。记 $f(z)$ 在 $\alpha_j$ 处的**主部**（Laurent 展开的负幂项和）为 $P_j(z) = \sum_{k=1}^{r_j} c_{j,k}(1-z/\alpha_j)^{-k}$。则存在多项式 $\Pi_j(n)$（次数为 $r_j-1$）使得
>
> $$
> [z^n]f(z) = \sum_{j=1}^{m} \Pi_j(n)\,\alpha_j^{-n} + O(R_1^{-n}),
>   \qquad
>   \Pi_j(n) = \sum_{k=1}^{r_j} c_{j,k}\binom{n+k-1}{k-1}.
> $$

**证明.** 令 $g(z) \coloneqq f(z) - \sum_{j=1}^m P_j(z)$。由于减去了每个极点处的全部负幂主部，$g(z)$ 在闭盘 $|z|\le R_1$ 上解析。在 (2.2) 中取围道 $|z|=R_1$ 并作模长估计，立得 $|[z^n]g(z)| \le R_1^{-n}\max_{|z|=R_1}|g(z)| = O(R_1^{-n})$。而对每个单项 $(1-z/\alpha_j)^{-k}$，由**广义二项式展开**（binomial expansion）直接有 $[z^n](1-z/\alpha_j)^{-k} = \binom{n+k-1}{k-1}\alpha_j^{-n}$，逐项相加即得结论。 $\blacksquare$

下面转向更普遍的代数-对数奇点。经变量缩放 $z\mapsto \rho z$（满足 $[z^n]f(z) = \rho^{-n}[u^n]f(\rho u)$），可将主奇点归一化至 $z=1$。奇点迁移需要函数在 $z=1$ 处具有一个向外张开的解析区域。

> [!NOTE] 定义 2.8（$\Delta$-域与 $\Delta$-解析性）
> 给定实数 $R>1$ 与半张角 $\phi\in(0,\pi/2)$，定义 $z=1$ 处的**$\Delta$-域**（$\Delta$-domain）为缺口圆盘
>
> $$
> \Delta(\phi, R) \coloneqq \bigl\{z\in{\mathbb{C}} : |z|<R,\ z\neq 1,\ |\arg(z-1)| > \phi\bigr\}.
> $$
>
> 若函数 $f(z)$ 在某个 $\Delta(\phi, R)$ 内解析，则称 $f$ 在 $z=1$ 处是**$\Delta$-解析**的。对任意 $\zeta\neq 0$，缩放像 $\zeta\cdot\Delta(\phi, R)$ 称为 $\zeta$ 处的 $\Delta$-域。

先对标准尺度函数 $(1-z)^{-\alpha}$ 建立精确的围道渐近公式，再证明一般余项可在 $\Delta$-域中无损迁移。

> [!IMPORTANT] 定理 2.9（标准幂函数的 Hankel 围道渐近）
> 对任意 $\alpha\in{\mathbb{C}}\setminus\{0,-1,-2,\dots\}$，当 $n\to\infty$ 时成立渐近公式
>
> $$
> [z^n](1-z)^{-\alpha}
>   = \frac{n^{\alpha-1}}{\Gamma(\alpha)}\!\left(1 + \frac{\alpha(\alpha-1)}{2n} + O\!\left(\frac{1}{n^2}\right)\right). \tag{2.3}
> $$

**证明.** 由广义二项式展开，$[z^n](1-z)^{-\alpha} = \binom{n+\alpha-1}{n} = \frac{\Gamma(n+\alpha)}{\Gamma(\alpha)\Gamma(n+1)}$，虽可借 Stirling 公式直接得出，但此处给出可无缝推广至对数因子与非整数幂的 **Hankel 围道**证明。

函数 $(1-z)^{-\alpha}$ 在割裂复平面 ${\mathbb{C}}\setminus[1,\infty)$ 上单值解析。对充分大的 $n$（$n>-\operatorname{Re}\alpha$），在 Cauchy 系数公式 (2.2) 中将围绕原点的正向小圆周向外扩张变形为顺着割线 $[1,\infty)$ 绕行点 $z=1$ 的顺时针（负向）Hankel 围道 $\mathcal{H}_n$：它由绕 $1$ 的半径 $1/n$ 圆弧与距正实轴 $[1,\infty)$ 上下各 $1/n$ 的两条水平射线组成（沿下侧从 $+\infty$ 来、顺时针绕过 $1$ 左侧、沿上侧回 $+\infty$；当外圆半径趋无穷时大圆弧因 $|z|^{-n-1-\operatorname{Re}\alpha}$ 快速衰减而积分为零）。

作标度变换 $z = 1 + t/n$（故 $1-z = -t/n$，$\mathrm{d} z = \mathrm{d} t/n$），围道 $\mathcal{H}_n$ 恰好映为与 $n$ 无关的顺时针 Hankel 围道 $\mathcal{H}$（沿距正实轴 $[0,\infty)$ 下侧距离 $1$ 从 $+\infty$ 来、顺时针绕单位圆弧过原点 $t=0$ 左侧、再沿上侧回 $+\infty$）。代入 (2.2) 得

$$
[z^n](1-z)^{-\alpha}
  = \frac{n^{\alpha-1}}{2\pi i}\int_{\mathcal{H}} (-t)^{-\alpha}\!\left(1 + \frac{t}{n}\right)^{-n-1}\mathrm{d} t.
$$

将 $\mathcal{H}$ 截断为近端 $\mathcal{H}'=\{t\in\mathcal{H} : \operatorname{Re} t \le \ln^2 n\}$ 与远尾 $\mathcal{H}''=\{t\in\mathcal{H} : \operatorname{Re} t > \ln^2 n\}$：

1. **远尾衰减**：在 $\mathcal{H}''$ 的两条水平射线 $t=u\pm i$ 上满足 $u>\ln^2 n$。记 $r\coloneqq\operatorname{Re}\alpha$ 与 $r_-\coloneqq\max(0,-r)$。当 $n$ 充分大时 $\ln^2 n\ge 1$ 且 $n>r_-$，于是在 $\mathcal{H}''$ 上有 $u\le |t|\le\sqrt{2}u$，从而存在仅依赖 $\alpha$ 的常数 $C_\alpha>0$ 使 $|(-t)^{-\alpha}|\le C_\alpha u^{-r}$；同时 $|1+t/n|\ge 1+u/n$。按 $u\le n$ 与 $u>n$ 将远尾积分分为两段：
  对 $u\in[\ln^2 n, n]$，由凹函数不等式对一切 $x\in[0,1]$ 成立的 $\ln(1+x)\ge (\ln 2)x$，得 $(1+u/n)^{-n-1}\le (1+u/n)^{-n}\le e^{-(\ln 2)u}$。于是两条射线在该段上的总积分绝对值受控于 $2C_\alpha\max(1,n^{-r})\int_{\ln^2 n}^{n} e^{-(\ln 2)u}\,\mathrm{d} u = O\bigl(\max(1,n^{-r})e^{-(\ln 2)\ln^2 n}\bigr)$；因 $\ln 2>\tfrac{1}{2}$，多项式因子被指数余量吸收，故此段为 $O\bigl(\exp(-\tfrac{1}{2}\ln^2 n)\bigr)$。
  对 $u>n$，作换元 $s=u/n\ge 1$，对一切 $s\ge 1$ 皆有 $s^{-r}\le (1+s)^{r_-}$；保留因子 $1+s$ 直接积分即得

$$
\begin{aligned}
\int_n^\infty u^{-r}\!\left(1+\frac{u}{n}\right)^{-n-1}\mathrm{d} u
    &\le n^{1-r}\int_1^\infty (1+s)^{-(n-r_-)-1}\,\mathrm{d} s \\
    &= \frac{n^{1-r}}{n-r_-}\,2^{-(n-r_-)}
     = O(n^{-r} 2^{-n}).
\end{aligned}
$$

  合并两段可知，整个远尾积分受控于 $O\bigl(\exp(-\tfrac{1}{2}\ln^2 n)\bigr)$，衰减速度快于 $n$ 的任意负幂。
2. **近端展开**：在 $\mathcal{H}'$ 上 $|t|/n = O(\ln^2 n/n)\to 0$，一致展开得

$$
\left(1+\frac{t}{n}\right)^{-n-1}
    = \exp\!\bigl(-(n+1)\ln(1+t/n)\bigr)
    = e^{-t}\!\left(1 + \frac{t^2-2t}{2n} + O\!\left(\frac{|t|^4+1}{n^2}\right)\right).
$$

  将近端积分补回全围道 $\mathcal{H}$（误差同为超多项式小量），并调用 Gamma 函数的 Hankel 围道表示（结合卷三第 8 章 $\Gamma$ 函数的亚纯延拓，沿正实轴 $[0,\infty)$ 收缩顺时针围道 $\mathcal{H}$ 并套用 Euler 余元公式 $\Gamma(s)\Gamma(1-s)=\pi/\sin(\pi s)$ 可得）：对任意 $s\in{\mathbb{C}}$，

$$
\frac{1}{2\pi i}\int_{\mathcal{H}} (-t)^{-s} e^{-t}\,\mathrm{d} t = \frac{1}{\Gamma(s)}.
$$

  逐项代入首项（$s=\alpha$）与 $1/n$ 修正项（利用 $t^2(-t)^{-\alpha}=(-t)^{-(\alpha-2)}$ 与 $-2t(-t)^{-\alpha}=2(-t)^{-(\alpha-1)}$）：

$$
\begin{aligned}
\frac{1}{2\pi i}\int_{\mathcal{H}} (-t)^{-\alpha}\frac{t^2-2t}{2} e^{-t}\,\mathrm{d} t
    &= \frac{1}{2\Gamma(\alpha-2)} + \frac{1}{\Gamma(\alpha-1)} \\
    &= \frac{(\alpha-1)(\alpha-2) + 2(\alpha-1)}{2\Gamma(\alpha)}
     = \frac{\alpha(\alpha-1)}{2\Gamma(\alpha)}.
\end{aligned}
$$

汇总近端主项与 $O(n^{-2})$ 误差，即证 (2.3)。 $\blacksquare$

> [!IMPORTANT] 定理 2.10（Flajolet–Odlyzko 奇点迁移定理）
> 设 $\alpha\in{\mathbb{R}}$，函数 $f(z)$ 在 $\Delta$-域 $\Delta(\phi, R)$ 内解析。
>
> 1. **大 $O$ 迁移**：若在 $\Delta(\phi, R)$ 中当 $z\to 1$ 时满足 $f(z) = O\bigl((1-z)^{-\alpha}\bigr)$，则 $[z^n]f(z) = O(n^{\alpha-1})$。
> 2. **小 $o$ 迁移**：若在 $\Delta(\phi, R)$ 中当 $z\to 1$ 时满足 $f(z) = o\bigl((1-z)^{-\alpha}\bigr)$，则 $[z^n]f(z) = o(n^{\alpha-1})$。
> 3. **综合迁移律**：若 $f(z)$ 在缩放 $\Delta$-域 $\rho\cdot\Delta(\phi,R)$ 内解析，且当 $z\to\rho$ 时具有局部奇异展开 $f(z) = c_0 + c_1(1-z/\rho)^{-\alpha} + o\bigl((1-z/\rho)^{-\alpha}\bigr)$（其中 $\alpha\notin\{0,-1,-2,\dots\}$），则
>
> $$
> [z^n]f(z) = \rho^{-n}n^{\alpha-1}\left(\frac{c_1}{\Gamma(\alpha)}+o(1)\right).
> $$

**证明.** 仅证 (1)（(2) 通过在 $|z-1|\le\delta$ 上令常数 $K_\delta\to 0$ 同样即得；(3) 将 $f(\rho u) - c_0 - c_1(1-u)^{-\alpha}$ 代入 (2) 并结合定理 2.9 立即推出）。

因 $f$ 在 $\Delta(\phi,R)$ 解析且当 $z\to 1$ 时 $|f(z)|\le K|1-z|^{-\alpha}$，选定 $R'\in(1,R)$ 与 $\phi'\in(\phi,\pi/2)$，使该估计在闭子域 $\overline{\Delta}(\phi', R')\setminus\{1\}$ 上对某常数 $K>0$ 一致成立。对充分大的 $n$，将 Cauchy 系数积分 (2.2) 的围道取为四段拼接的正向闭路径 $\gamma = \gamma_1\cup\gamma_2\cup\gamma_3\cup\gamma_4 \subset \Delta(\phi,R)$：

- $\gamma_1 = \{1 + \frac{1}{n}e^{i\theta} : \theta\in[\phi', 2\pi-\phi']\}$（绕 $1$ 的半径 $1/n$ 内圆弧）；
- $\gamma_2, \gamma_4$ 为沿射线 $\arg(z-1)=\pm\phi'$ 从半径 $1/n$ 伸展至外圆 $|z|=R'$ 的两条直线段；
- $\gamma_3$ 为外圆 $|z|=R'$ 上连接两直线段外端的优弧。

逐段估计 $I_j \coloneqq \frac{1}{2\pi i}\int_{\gamma_j} f(z) z^{-n-1}\,\mathrm{d} z$：

1. 在 $\gamma_1$ 上，$|1-z|=1/n$，$|z|\ge 1-1/n$，弧长 $\le 2\pi/n$，故

$$
|I_1| \le \frac{1}{2\pi}\cdot \frac{2\pi}{n}\cdot K n^{\alpha}\!\left(1-\frac{1}{n}\right)^{-n-1} = O(n^{\alpha-1}).
$$
2. 在 $\gamma_2$（以及对称的 $\gamma_4$）上，参数化为 $z = 1 + \frac{t}{n} e^{i\phi'}$（$t\in[1, t_n]$，其中 $t_n = O(n)$）。此时 $|1-z|=t/n$，且由于 $\cos\phi' > 0$，

$$
|z| = \left|1 + \frac{t}{n}e^{i\phi'}\right| \ge 1 + \frac{t\cos\phi'}{n}.
$$

  由于 $\gamma_2$ 位于 $|z|\le R'$ 内，必有 $u\coloneqq\frac{t\cos\phi'}{n}=\operatorname{Re} z - 1 \in (0, R'-1]$；由 $\ln(1+u)$ 在 $[0,R'-1]$ 上的凹性得 $\ln(1+u)\ge \frac{\ln R'}{R'-1}\,u$，从而令 $c\coloneqq \frac{\ln R'}{R'-1}\cos\phi'>0$，在整个区间 $t\in[1,t_n]$ 上一致成立 $\bigl(1+\frac{t\cos\phi'}{n}\bigr)^{-n-1} < \exp(-c t)$，于是

$$
\begin{aligned}
    |I_2| &\le \frac{K}{2\pi n}\int_{1}^{t_n} \left(\frac{t}{n}\right)^{-\alpha}\!\left(1+\frac{t\cos\phi'}{n}\right)^{-n-1}\mathrm{d} t \\
          &\le \frac{K}{2\pi}\,n^{\alpha-1}\int_{1}^{\infty} t^{-\alpha} e^{-c t}\,\mathrm{d} t = O(n^{\alpha-1}).
  \end{aligned}
$$
3. 在外圆弧 $\gamma_3$ 上，$|z|=R'>1$，$|f(z)|$ 有界，故 $|I_3| = O\bigl((R')^{-n}\bigr) = o(n^{\alpha-1})$。

合并四段即证 $|[z^n]f(z)| \le \sum_{j=1}^4 |I_j| = O(n^{\alpha-1})$。 $\blacksquare$

#### 例 2.11（多重极点与一元-二叉树 Motzkin 数的奇点迁移）

1. **多重极点部分分式**：考虑 $A(z)=\frac{1}{(1-z)^2(1+z)}$，其在收敛圆 $|z|=1$ 上有两个主奇点 $z=1$（二阶极点）与 $z=-1$（一阶极点）。在 $z=1$ 附近令 $u=1-z$，得 $A(z) = u^{-2}(2-u)^{-1} = \frac{1}{2}u^{-2} + \frac{1}{4}u^{-1} + O(1)$；在 $z=-1$ 处留数主部为 $\frac{1}{4(1+z)}$。减去三项主部后余式在全平面无极点且无穷远趋零，故恒为零，得精确展开

$$
[z^n]A(z) = \frac{n+1}{2} + \frac{1}{4} + \frac{(-1)^n}{4}.
$$

  二阶极点 $z=1$ 贡献线性增长主项 $\frac{n}{2}$，而同在收敛圆上的一阶极点 $z=-1$ 仅贡献常数量级振荡 $\frac{(-1)^n}{4}$。
2. **一元-二叉树（Motzkin 数）的平方根迁移**：回看例 2.3(1) 的 $U(z)=\frac{1-z-\sqrt{(1+z)(1-3z)}}{2z}$。其代数分支点为 $z=1/3$ 与 $z=-1$，故唯一主奇点在 $\rho=1/3$，且 $U(z)$ 在 $\frac{1}{3}\cdot\Delta(\phi,R)$（取 $R<3$ 避开 $-1$）内解析。令 $z=\frac{1}{3}(1-\varepsilon)$（$\varepsilon=1-3z\to 0$）：

$$
\frac{\sqrt{1+z}}{2z} = \frac{\sqrt{4/3}}{2/3}\bigl(1 + O(\varepsilon)\bigr) = \sqrt{3}\bigl(1 + O(\varepsilon)\bigr),
$$

  又 $\frac{1-z}{2z}=\frac{2+\varepsilon}{2(1-\varepsilon)}=1+\frac{3}{2}\varepsilon+O(\varepsilon^2)$，故 $U(z) = 1 - \sqrt{3}(1-3z)^{1/2} + \frac{3}{2}(1-3z) + O\bigl((1-3z)^{3/2}\bigr)$。由于 $[z^n](1-3z)=0$（$n\ge 2$），结合定理 2.9（$\alpha=-1/2$，$\Gamma(-1/2)=-2\sqrt{\pi}$）与定理 2.10(1)（对 $O((1-3z)^{3/2})$ 取 $\alpha=-3/2$ 得 $O(3^n n^{-5/2})$），立得

$$
u_n = [z^n]U(z)
    = -\sqrt{3}\cdot 3^n \frac{n^{-3/2}}{-2\sqrt{\pi}}\bigl(1 + O(n^{-1})\bigr)
    = \sqrt{\frac{3}{4\pi}}\,\frac{3^n}{n^{3/2}}\bigl(1 + O(n^{-1})\bigr).
$$

> [!WARNING] 反例：多主奇点周期振荡导致单主奇点公式失效
> Pringsheim 定理只保证 $z=R$ 是主奇点，绝不保证它是收敛圆上*唯一*的同阶主奇点。考虑具有周期支集的组合生成函数 $F(z)=(1-z^2)^{-1}$ 与 $H(z)=(1-z^3)^{-1}$：
>
> 1. $F(z)=(1-z^2)^{-1}$ 在单位圆上有两个同为一阶极点的主奇点 $z=\pm 1$，主部分别为 $\frac{1/2}{1-z}$ 与 $\frac{1/2}{1+z}$。若错误地只保留正实轴主奇点 $z=1$，单点迁移会给出 $[z^n]F(z) \stackrel{?}{\sim} \frac{1}{2}$；然而真实系数为 $[z^n]F(z) = \frac{1+(-1)^n}{2}$，在 $1$ 与 $0$ 之间交替振荡，对奇数 $n$ 的绝对误差恒为 $1/2$。
> 2. 同理，$H(z)=(1-z^3)^{-1}$ 在三次单位根 $1, \omega, \omega^2$（$\omega=e^{2\pi i/3}$）处有三个同阶主奇点，各点贡献相加才给出 $[z^n]H(z)=\frac{1+\omega^{-n}+\omega^{-2n}}{3}=\mathbf{1}_{3\mid n}$。
>
> 一般地，当收敛圆上存在多个同阶主奇点 $\zeta_1,\dots,\zeta_d$ 时，必须在多缺口域 $\bigcap_{j=1}^d \zeta_j\Delta(\phi,R)$ 内对每个主奇点分别迁移并*线性叠加*，缺一不可。

## 2.3 鞍点法、Hayman 可容许性与整数分拆渐近

许多核心组合生成函数并不适用于奇点迁移定理：例如指数级数 $e^z$、Bell 数 EGF $\exp(e^z-1)$ 与对合置换 EGF $\exp(z+z^2/2)$ 都是整函数（有限复平面内没有奇点）；而整数分拆 OGF $P(z)=\prod_{j\ge 1}(1-z^j)^{-1}$ 虽有收敛半径 $1$，但在 $z\to 1^-$ 时呈指数级增长 $\exp\bigl(\frac{\pi^2}{6(1-z)}\bigr)$ 且整个单位圆都是自然边界，完全不存在 $\Delta$-域解析延拓。

面对这类快速增长函数，应当回到 Cauchy 系数积分 (2.2)，不再将围道推向奇点，而是把圆周半径 $r\in(0,R)$ 精确选在正实轴上的**鞍点**处。设 $G(z)=\sum_{n\ge 0} g_n z^n$ 在 $|z|<R$（$0<R\le\infty$）解析且在正实轴 $(0,R)$ 上为正。记 $h(z)\coloneqq\ln G(z)$，则沿圆周 $z=r e^{i\theta}$ 有

$$
g_n = [z^n]G(z) = \frac{1}{2\pi r^n}\int_{-\pi}^{\pi} G(r e^{i\theta})\,e^{-in\theta}\,\mathrm{d}\theta. \tag{2.4}
$$

在 $\theta=0$ 附近展开对数相位 $\ln G(r e^{i\theta}) - in\theta$：

$$
\ln G(r e^{i\theta}) - in\theta
  = \ln G(r) + i\bigl(a(r) - n\bigr)\theta - \frac{b(r)}{2}\theta^2 + O\bigl(|\theta|^3\bigr),
$$

其中一阶与二阶对数矩函数定义为

$$
a(r) \coloneqq r\frac{G'(r)}{G(r)} = r h'(r),
  \qquad
  b(r) \coloneqq r a'(r) = r^2 h''(r) + r h'(r). \tag{2.5}
$$

当 $g_n\ge 0$ 且不全集中在单次幂上时，随机变量 $X_r$（取 $k$ 的概率为 $g_k r^k / G(r)$）的均值与方差恰为 $\mathbb{E}[X_r]=a(r)$ 与 $\operatorname{Var}(X_r)=b(r)>0$。因此 $a(r)$ 在 $(0,R)$ 上严格递增，当 $n$ 落在 $a$ 的值域中时，选取**鞍点方程** $a(r_n)=n$ 的唯一正根 $r_n$，正好同时消去相位中的线性振荡项 $i(a(r)-n)\theta$ 并使上界 $\frac{G(r)}{r^n}$ 达到极小。

> [!NOTE] 定义 2.12（Hayman 可容许函数）
> 设 $G(z)$ 在 $|z|<R$（$0<R\le\infty$）内解析且对某 $R_0\in[0,R)$ 在 $(R_0,R)$ 上恒正。称 $G$ 为**Hayman 可容许**（H-admissible）函数，若 $a(r), b(r)$ 如 (2.5) 定义，且存在定义在 $(R_0,R)$ 上的函数 $\theta_0(r)\in(0,\pi)$ 满足以下三条公理：
>
> 1. **捕获条件**：$\lim_{r\to R^-} a(r)=+\infty$ 且 $\lim_{r\to R^-} b(r)=+\infty$；
> 2. **局部高斯条件**：当 $r\to R^-$ 时，在中心弧 $|\theta|\le\theta_0(r)$ 上一致成立
>
> $$
> G(r e^{i\theta}) \sim G(r)\exp\!\bigl(i\theta\, a(r) - \tfrac{1}{2}\theta^2 b(r)\bigr);
> $$
> 3. **远尾衰减条件**：当 $r\to R^-$ 时，在余弧 $\theta_0(r)\le |\theta|\le\pi$ 上一致成立
>
> $$
> G(r e^{i\theta}) = o\!\left(\frac{G(r)}{\sqrt{b(r)}}\right).
> $$

> [!IMPORTANT] 定理 2.13（Hayman 鞍点渐近定理）
> 若 $G(z)=\sum_{n\ge 0} g_n z^n$ 是 Hayman 可容许函数，则对充分大的 $n$，鞍点方程 $a(r_n)=n$ 在 $(R_0,R)$ 内有解 $r_n\to R^-$，且成立统一渐近公式
>
> $$
> g_n = [z^n]G(z) \sim \frac{G(r_n)}{r_n^n \sqrt{2\pi b(r_n)}}, \qquad n\to\infty. \tag{2.6}
> $$

**证明.** 由条件 (H1) 与 $a(r)$ 的连续性，当 $n$ 充分大时存在 $r_n\in(R_0,R)$ 满足 $a(r_n)=n$ 且 $r_n\to R^-$。将 (2.4) 在半径 $r=r_n$ 处的积分拆为中心弧 $J_0$（$|\theta|\le\theta_0(r_n)$）与远尾 $J_1$（$\theta_0(r_n)\le |\theta|\le\pi$）：

1. **剪除远尾**：由条件 (H3)，在 $\theta_0(r_n)\le|\theta|\le\pi$ 上一致有 $|G(r_n e^{i\theta})| = o\bigl(G(r_n)/\sqrt{b(r_n)}\bigr)$，且积分区间总长不超过 $2\pi$，故

$$
|J_1| \le \frac{1}{2\pi r_n^n}\int_{\theta_0(r_n)\le|\theta|\le\pi} |G(r_n e^{i\theta})|\,\mathrm{d}\theta
    = o\!\left(\frac{G(r_n)}{r_n^n\sqrt{b(r_n)}}\right).
$$
2. **中心高斯近似**：因 $a(r_n)=n$，由条件 (H2) 在 $|\theta|\le\theta_0(r_n)$ 上一致有 $G(r_n e^{i\theta})e^{-in\theta} = G(r_n) e^{-\theta^2 b(r_n)/2}(1+o(1))$，故

$$
J_0 = \frac{G(r_n)}{2\pi r_n^n}\bigl(1+o(1)\bigr)\int_{-\theta_0(r_n)}^{\theta_0(r_n)} e^{-\theta^2 b(r_n)/2}\,\mathrm{d}\theta.
$$
3. **补全高斯尾**：在边界点 $\theta=\theta_0(r_n)$ 同时比较 (H2) 与 (H3)，得 $G(r_n)e^{-\theta_0^2 b(r_n)/2} \sim |G(r_n e^{i\theta_0})| = o\bigl(G(r_n)/\sqrt{b(r_n)}\bigr)$，结合 (H1) 中 $b(r_n)\to\infty$ 迫使 $\theta_0(r_n)\sqrt{b(r_n)}\to +\infty$。作变量替换 $u=\theta\sqrt{b(r_n)}$ 并调用标准**高斯积分** $\int_{-\infty}^{\infty} e^{-u^2/2}\,\mathrm{d} u = \sqrt{2\pi}$：

$$
\int_{-\theta_0(r_n)}^{\theta_0(r_n)} e^{-\theta^2 b(r_n)/2}\,\mathrm{d}\theta
    = \frac{1}{\sqrt{b(r_n)}}\int_{-\theta_0\sqrt{b}}^{\theta_0\sqrt{b}} e^{-u^2/2}\,\mathrm{d} u
    \sim \sqrt{\frac{2\pi}{b(r_n)}}.
$$

将 $J_0$ 与 $J_1$ 相加即证 (2.6)。 $\blacksquare$

作为鞍点法与 Hayman 判据的典范检验，我们直接由 $G(z)=e^z$ 导出 Stirling 阶乘公式，全程无需 Wallis 乘积或 Euler–Maclaurin 求和（与卷三第 8 章定理 8.9 的实轴 Laplace 积分证法互为对照）。

> [!IMPORTANT] 命题 2.14（鞍点法推导 Stirling 阶乘渐近）
> 函数 $G(z)=e^z$ 为 Hayman 可容许函数，由此可得 $[z^n]e^z = \frac{1}{n!} \sim \frac{e^n}{n^n\sqrt{2\pi n}}$。进一步估计余项可得 **Stirling 公式**
>
> $$
> n! = \sqrt{2\pi n}\left(\frac{n}{e}\right)^n\bigl(1 + O(n^{-1})\bigr).
> $$

**证明.** 对 $G(z)=e^z$（$R=\infty$），直接算得 $a(r)=r$、$b(r)=r$，显然当 $r\to\infty$ 时二者均趋于 $+\infty$（(H1) 成立），且鞍点方程 $a(r_n)=n$ 的精确解为 $r_n=n$。选取截断角 $\theta_0(r)\coloneqq r^{-2/5}$（注意满足尺度窗口 $b(r)^{-1/2} \ll \theta_0(r) \ll b(r)^{-1/3}$）：

- 在中心弧 $|\theta|\le r^{-2/5}$ 上，$e^{i\theta} - 1 - i\theta + \frac{1}{2}\theta^2 = O(|\theta|^3)$，于是 $r|e^{i\theta} - 1 - i\theta + \frac{1}{2}\theta^2| = O(r\theta_0^3) = O(r^{-1/5})\to 0$ 一致成立，立即验证 (H2)。
- 在余弧 $r^{-2/5}\le |\theta|\le\pi$ 上，利用凹性不等式 $1-\cos\theta \ge \frac{2}{\pi^2}\theta^2$，得

$$
\left|\frac{e^{r e^{i\theta}}}{e^r}\right|
    = e^{-r(1-\cos\theta)}
    \le \exp\!\left(-\frac{2}{\pi^2} r^{1/5}\right)
    = o(r^{-1/2}),
$$

  从而 (H3) 一致成立。

代入定理 2.13（$r_n=n, G(n)=e^n, b(n)=n$）立得 $\frac{1}{n!} \sim \frac{e^n}{n^n\sqrt{2\pi n}}$。在中心弧上令 $u=\sqrt n\,\theta$，则 $|u|\le n^{1/10}$，且一致有

$$
e^{n(e^{i\theta}-1-i\theta)}
  =e^{-u^2/2}\left(1-\frac{iu^3}{6\sqrt n}
    +O\!\left(\frac{u^4+u^6}{n}\right)\right).
$$

三次项在对称区间上积分为零。余项由高斯分布的四阶、六阶矩控制，故相对误差为 $O(n^{-1})$。 $\blacksquare$

现在转向组合数论中最深刻的鞍点对象——**整数分拆**（integer partition）。记 $p(n)$ 为将正整数 $n$ 写为无序正整数之和的方案数（约定 $p(0)=1$）。每个分拆恰是正整数原子类 $\mathcal{I}=\{1,2,3,\dots\}$（其 OGF 为 $I(z)=\sum_{j\ge 1} z^j$）上的无标号多重集 $\mathcal{P}=\mathrm{MSET}(\mathcal{I})$，故由定理 2.2(1) 得 Euler 乘积生成函数

$$
P(z) = \sum_{n=0}^{\infty} p(n) z^n = \prod_{j=1}^{\infty} \frac{1}{1 - z^j}, \qquad |z|<1. \tag{2.7}
$$

> [!IMPORTANT] 定理 2.15（整数分拆的约数和递推与 Hardy–Ramanujan 渐近）
> 设 $p(n)=[z^n]P(z)$ 为整数分拆数，$\sigma(k)\coloneqq\sum_{d\mid k} d$ 为正整数 $k$ 的**约数和**函数。则：
>
> 1. **精确递推**：对一切 $n\ge 1$ 成立
>
> $$
> n\,p(n) = \sum_{k=1}^{n} \sigma(k)\,p(n-k); \tag{2.8}
> $$
> 2. **对数鞍点上界**：对一切 $n\ge 1$ 有 $p(n) \le \exp\!\left(\pi\sqrt{\frac{2n}{3}}\right)$；
> 3. **Hardy–Ramanujan 主项渐近**：当 $n\to\infty$ 时，
>
> $$
> p(n) \sim \frac{1}{4n\sqrt{3}}\exp\!\left(\pi\sqrt{\frac{2n}{3}}\right). \tag{2.9}
> $$

**证明.** **(1) 对数导数递推**。对 (2.7) 取形式对数导数并乘以 $z$：

$$
\frac{z P'(z)}{P(z)}
  = \sum_{j=1}^{\infty} \frac{j z^j}{1 - z^j}
  = \sum_{j=1}^{\infty} \sum_{m=1}^{\infty} j z^{jm}
  = \sum_{k=1}^{\infty} \Bigl(\sum_{j\mid k} j\Bigr) z^k
  = \sum_{k=1}^{\infty} \sigma(k) z^k.
$$

交叉相乘 $z P'(z) = P(z)\sum_{k\ge 1}\sigma(k)z^k$ 并比较两端 $[z^n]$ 系数即得 (2.8)。

**(2) 实轴鞍点上界**。对任意实参数 $t>0$，令 $z=e^{-t}\in(0,1)$。因 $p(k)\ge 0$，显然 $p(n)e^{-nt} \le P(e^{-t})$，即 $p(n)\le e^{nt} P(e^{-t})$。对 (2.7) 取对数并换序：

$$
\ln P(e^{-t})
  = -\sum_{j=1}^{\infty} \ln(1 - e^{-jt})
  = \sum_{k=1}^{\infty} \frac{1}{k}\sum_{j=1}^{\infty} e^{-kjt}
  = \sum_{k=1}^{\infty} \frac{1}{k(e^{kt}-1)}.
$$

由初等不等式 $e^x - 1 > x$（对 $x>0$），立得逐项上界

$$
\ln P(e^{-t}) < \sum_{k=1}^{\infty} \frac{1}{k\cdot kt} = \frac{1}{t}\sum_{k=1}^{\infty}\frac{1}{k^2} = \frac{\pi^2}{6t}.
$$

记 $A\coloneqq\pi^2/6$，从而对任意 $t>0$ 均有 $\ln p(n) < nt + A/t$。对 $t$ 求极小（鞍点 $t_n \coloneqq \sqrt{A/n} = \frac{\pi}{\sqrt{6n}}$），代入即得精确初等上界 $\ln p(n) < 2\sqrt{An} = \pi\sqrt{2n/3}$。

**(3) 主弧鞍点与高斯积分前因子**。为进一步捕获多项式前因子，利用 Dedekind $\eta$-函数的模反演律 $\eta(i\tau)=\tau^{-1/2}\eta(i/\tau)$（将 $w=2\pi\tau$ 代入 $\eta(i\tau)=e^{-\pi\tau/12}P(e^{-2\pi\tau})^{-1}$ 得 $P(e^{-w})=\sqrt{\frac{w}{2\pi}}\exp(\frac{A}{w}-\frac{w}{24})P(e^{-4\pi^2/w})$），在 $\operatorname{Re}(1/w)\to+\infty$ 时有精细展开：

$$
P(e^{-w}) = \sqrt{\frac{w}{2\pi}}\exp\!\left(\frac{A}{w} - \frac{w}{24}\right)\bigl(1 + O(e^{-4\pi^2\operatorname{Re}(1/w)})\bigr),
$$

其中 $A=\pi^2/6$。在 Cauchy 积分中取半径 $r_n = e^{-t_n}$（$t_n = \sqrt{A/n}$），令 $z=e^{-w}$ 且 $w = t_n - i\theta$（$|\theta|\le\pi$），于是

$$
p(n) = \frac{1}{2\pi}\int_{-\pi}^{\pi} P(e^{-t_n+i\theta})\,e^{n(t_n-i\theta)}\,\mathrm{d}\theta.
$$

在 $w=t_n-i\theta$ 处将相位 $f(w) \coloneqq \frac{A}{w} + nw$ 按 $\theta$ 展开：由 $f'(t_n) = -A/t_n^2 + n = 0$ 消去一阶项，二阶导数给出 $f''(t_n) = 2A/t_n^3$，故

$$
\frac{A}{t_n - i\theta} + n(t_n - i\theta)
  = 2\sqrt{An} - \frac{A}{t_n^3}\theta^2 + O\!\left(\frac{|\theta|^3}{t_n^4}\right).
$$

有效主弧宽度由二次项尺度 $\theta \asymp t_n^{3/2} \asymp n^{-3/4}$ 决定：取截断角 $\theta_0 = n^{-7/10}$，则二次项满足 $A\theta_0^2/t_n^3 \asymp n^{1/10}\to\infty$，同时三次余项满足 $\theta_0^3/t_n^4 \asymp n^{-1/10}\to 0$。在余弧 $\theta_0\le|\theta|\le\pi$ 上，由 $|1-e^{-j(t_n-i\theta)}|^2=(1-e^{-jt_n})^2+4e^{-jt_n}\sin^2(j\theta/2)$ 记 $u_j\coloneqq\frac{4e^{-jt_n}\sin^2(j\theta/2)}{(1-e^{-jt_n})^2}$，对 $1\le j\le M\coloneqq\lfloor 1/t_n\rfloor$ 连乘取对数得 $\ln\bigl|P(e^{-t_n+i\theta})/P(e^{-t_n})\bigr|\le -\frac{1}{2}\sum_{j=1}^M\ln(1+u_j)$：当 $\theta_0\le|\theta|\le 4\pi t_n$ 时，对 $1\le j\le\lfloor 1/(4t_n)\rfloor$ 有 $j|\theta|/2\le\pi/2$ 与 $u_j\ge\frac{4e^{-1/4}}{\pi^2}\frac{\theta^2}{t_n^2}\ge\frac{4e^{-1/4}}{\pi^2}\frac{\theta_0^2}{t_n^2}\to 0$，由 $\ln(1+u_j)\ge\frac{2e^{-1/4}}{\pi^2}\frac{\theta_0^2}{t_n^2}$ 累加得相对衰减 $\le\exp(-c\,\theta_0^2/t_n^3)=\exp(-c' n^{1/10})$；当 $4\pi t_n<|\theta|\le\pi$ 时，对 $1\le j\le M$ 有 $u_j\ge 4e^{-1}\sin^2(j\theta/2)$ 及 $\ln(1+u_j)\ge\ln(1+4e^{-1})\sin^2(j\theta/2)$，而 $\sin(|\theta|/2)\ge|\theta|/\pi>4t_n$ 给出 $\sum_{j=1}^M\sin^2(j\theta/2)=\frac{M}{2}+\frac{1}{4}-\frac{\sin((M+\frac{1}{2})\theta)}{4\sin(\theta/2)}>\frac{M}{4}$，从而累加得更强的 $\exp(-c''\sqrt{n})$ 级压制。结合 (2) 中 $e^{nt_n}P(e^{-t_n})<e^{2\sqrt{An}}$，可知余弧总贡献较主项呈指数级小量。在主弧 $|\theta|\le\theta_0$ 上，$w\sim t_n$ 且 $e^{-w/24}=1+o(1)$，代入高斯积分 $\int_{-\infty}^{\infty} e^{-A\theta^2/t_n^3}\,\mathrm{d}\theta = \sqrt{\pi t_n^3/A}$ 得

$$
p(n) \sim \frac{1}{2\pi}\sqrt{\frac{t_n}{2\pi}}\cdot\sqrt{\frac{\pi t_n^3}{A}}\cdot e^{2\sqrt{An}}
  = \frac{t_n^2}{2\pi\sqrt{2A}}\,e^{2\sqrt{An}}.
$$

将 $t_n^2 = A/n$ 与 $A=\pi^2/6$ 代入前因子：

$$
\frac{A/n}{2\pi\sqrt{2A}} = \frac{\sqrt{A}}{2\pi\sqrt{2}\,n} = \frac{\pi/\sqrt{6}}{2\pi\sqrt{2}\,n} = \frac{1}{4n\sqrt{3}},
$$

即证 (2.9)。 $\blacksquare$

#### 例 2.16（三类组合标度率的完整对照：代数分支、简单极点与自然边界）

把本章三种机制并置，可清晰看见复平面奇性如何精准分层：

1. **Catalan 数（平方根分支点 $\rho=1/4$）**：记 $u\coloneqq 1-4z$，有 $C(z)=\frac{2(1-u^{1/2})}{1-u} = 2 - 2u^{1/2} + 2u - 2u^{3/2} + 2u^2 + O(u^{5/2})$。对 $n\ge 3$，多项式项 $2+2u+2u^2$ 贡献为零；由定理 2.9 与定理 2.10，$-2u^{1/2}$ 贡献 $\frac{4^n}{\sqrt{\pi}\,n^{3/2}}(1+\frac{3}{8n}+O(n^{-2}))$，$-2u^{3/2}$ 贡献 $-\frac{3}{2n}\cdot\frac{4^n}{\sqrt{\pi}\,n^{3/2}}(1+O(n^{-1}))$，余项 $O(u^{5/2})$ 迁移为 $O(4^n n^{-7/2})$，合并即得二阶展开

$$
C_n = \frac{4^n}{\sqrt{\pi}\,n^{3/2}}\!\left(1 - \frac{9}{8n} + O(n^{-2})\right).
$$
2. **错排数（简单极点 $\rho=1$）**：$\widehat{D}_{\mathrm{der}}(z)=\frac{e^{-z}}{1-z}$ 在全平面仅在 $z=1$ 有留数为 $-e^{-1}$ 的一阶极点，由推论 2.7 得 $[z^n]\widehat{D}_{\mathrm{der}}(z) = e^{-1} + O(R_1^{-n})$ 对任意大 $R_1$ 成立（实际上 $[z^n]\widehat{D}_{\mathrm{der}}(z) - e^{-1} = \frac{(-1)^{n}}{(n+1)!}(1+o(1))$），故对一切 $n\ge 1$ 成立 $D_n = \mathrm{round}(n!/e)$。
3. **整数分拆（自然边界上的主奇点 $\rho=1$）**：由 (2.8) 逐项算得 $p(1)=1, p(2)=2, p(3)=3, p(4)=5, p(5)=7, p(10)=42, p(50)=204\,226$；由于 $p(n)$ 的次阶修正源于主弧前因子中的 $e^{-t_n/24}$ 与二阶项，Hardy–Ramanujan 主项 (2.9) 的相对误差以 $O(n^{-1/2})$ 的缓慢速率收敛（在 $n=50$ 处约 $6.5\%$，到 $n=100$ 处降至约 $4.5\%$）。

## 2.4 数值实验：复平面 Cauchy 围道积分与渐近核验

本节用 Python（NumPy/SciPy）将复平面 Cauchy 系数公式 (2.2) 转化为高精度数值提取器：在半径 $r$ 的圆周上对 $2\pi$-周期解析被积函数 $F(r e^{i\theta})e^{-in\theta}$ 实施等距梯形求积（周期解析函数的梯形律具几何阶收敛精度）。程序对三类代表对象——Catalan 数 $C_n$、错排数 $D_n$ 与整数分拆数 $p(n)$——同时计算：

1. 精确整数值（由闭式或定理 2.15(1) 约数和递推生成）；
2. 复平面 Cauchy 围道数值提取值（分拆数直接取鞍点半径 $r_n=e^{-\pi/\sqrt{6n}}$）；
3. 奇点迁移 / 极点主部 / Hardy–Ramanujan 鞍点渐近公式值及相对误差，并通过 `assert` 核验数值围道精度与理论渐近收敛率。

### Python 复平面 Cauchy 围道提取与迁移/鞍点渐近误差表

```python
import math
import numpy as np
from scipy.special import gamma, gammaln

def cauchy_coeff(func, n, radius, num_pts=1024):
    # 等距圆周梯形律数值计算 Cauchy 围道系数积分
    theta = np.linspace(0.0, 2.0 * np.pi, num_pts,
                        endpoint=False)
    z = radius * np.exp(1j * theta)
    vals = func(z) * np.exp(-1j * n * theta)
    return float(np.real(np.mean(vals)) / (radius ** n))

def exact_partitions(max_n):
    # 定理 2.15 约数和递推: n p(n) = sum sigma(k) p(n-k)
    sigma = [0] * (max_n + 1)
    for d in range(1, max_n + 1):
        for m in range(d, max_n + 1, d):
            sigma[m] += d
    p = [0] * (max_n + 1)
    p[0] = 1
    for n in range(1, max_n + 1):
        p[n] = sum(sigma[k] * p[n - k]
                   for k in range(1, n + 1)) // n
    return p

def main():
    # 1. Catalan 数: 平方根主奇点 rho=1/4
    def cat_f(z):
        return (1.0 - np.sqrt(1.0 - 4.0 * z)) / (2.0 * z)

    g_nh = float(gamma(-0.5))
    print("=== Catalan C(n): Singularity Transfer ===")
    print("  n |   cauchy_err |   asym_err1 |   asym_err2")
    for n in (10, 20, 40):
        exact = math.comb(2 * n, n) // (n + 1)
        est = cauchy_coeff(cat_f, n, 0.23, 1024)
        a1 = (-2.0 * (4.0 ** n) * (n ** -1.5)) / g_nh
        a2 = a1 * (1.0 - 9.0 / (8.0 * n))
        ce = abs(est - exact) / exact
        e1 = abs(a1 - exact) / exact
        e2 = abs(a2 - exact) / exact
        assert ce < 1e-10 and e2 < e1
        print(
            f"{n:3d} | {ce:12.2e} | {e1:11.2e} | {e2:11.2e}"
        )

    # 2. 错排数: 简单极点 rho=1, EGF = exp(-z)/(1-z)
    der_f = lambda z: np.exp(-z) / (1.0 - z)
    print("=== Derangement D(n): Simple Pole ===")
    print("  n |   cauchy_err |    pole_err")
    for n in (10, 20, 30):
        # 精确错排递推 D(n) = (n-1)(D(n-1)+D(n-2))
        d0, d1 = 1, 0
        for k in range(2, n + 1):
            d0, d1 = d1, (k - 1) * (d0 + d1)
        exact = d1
        log_fact = float(gammaln(n + 1))
        coeff = cauchy_coeff(der_f, n, 0.85, 512)
        est = coeff * math.exp(log_fact)
        asy = math.exp(log_fact - 1.0)
        ce = abs(est - exact) / exact
        pe = abs(asy - exact) / exact
        assert ce < 1e-11 and pe < 1e-6
        print(f"{n:3d} | {ce:12.2e} | {pe:11.2e}")

    # 3. 整数分拆 p(n): 鞍点圆周 r = exp(-pi/sqrt(6n))
    p_tbl = exact_partitions(100)
    print("=== Partition p(n): Saddle Point ===")
    print("  n |     exact | cauchy_err |   hr_err")
    prev_hr = 1.0
    for n in (20, 50, 80, 100):
        exact = p_tbl[n]
        r_sad = math.exp(-math.pi / math.sqrt(6.0 * n))
        def part_f(z, lim=n):
            prod = np.ones_like(z, dtype=np.complex128)
            for j in range(1, lim + 1):
                prod /= (1.0 - z ** j)
            return prod
        est = cauchy_coeff(part_f, n, r_sad, 1024)
        hr = (math.exp(math.pi * math.sqrt(2.0 * n / 3.0))
              / (4.0 * n * math.sqrt(3.0)))
        ce = abs(est - exact) / exact
        he = abs(hr - exact) / exact
        assert ce < 1e-12 and he < prev_hr
        prev_hr = he
        print(f"{n:3d} | {exact:9d} | {ce:10.2e} | {he:8.4f}")

if __name__ == "__main__":
    main()
```

**实际运行输出与解读**：

```text
=== Catalan C(n): Singularity Transfer ===
  n |   cauchy_err |   asym_err1 |   asym_err2
 10 |     8.45e-15 |    1.14e-01 |    1.15e-02
 20 |     6.07e-14 |    5.66e-02 |    2.85e-03
 40 |     1.80e-13 |    2.82e-02 |    7.10e-04
=== Derangement D(n): Simple Pole ===
  n |   cauchy_err |    pole_err
 10 |     5.23e-16 |    6.28e-08
 20 |     1.17e-14 |    0.00e+00
 30 |     4.98e-15 |    6.28e-15
=== Partition p(n): Saddle Point ===
  n |     exact | cauchy_err |   hr_err
 20 |       627 |   1.27e-15 |   0.1043
 50 |    204226 |   2.14e-15 |   0.0654
 80 |  15796476 |   4.72e-15 |   0.0513
100 | 190569292 |   6.88e-15 |   0.0457
```

从实测结果可见三层清晰规律：其一，Cauchy 围道梯形积分在三类函数上均达到 $10^{-13}$–$10^{-16}$ 的近机器精度，尤其分拆数沿鞍点圆周 $r_n=e^{-\pi/\sqrt{6n}}$ 积分有效避免了数值溢出与抵消误差，在 $p(100)=190\,569\,292$ 处仍保持近 $15$ 位有效数字；其二，Catalan 数加上二阶修正 $1-\frac{9}{8n}$ 后，当 $n$ 翻倍（$20\to 40$）相对误差按 $1/4$ 缩小（$2.85\times 10^{-3}\to 7.10\times 10^{-4}$），精确印证 $O(n^{-2})$ 余项；其三，错排数单极点主项在 $n=20$ 已达双精度极限，而分拆数主项相对误差随 $n^{-1/2}$ 缓慢递减（$10.43\%\to 4.57\%$）。

> [!NOTE] 多维视角与跨卷贯通：解析组合学在代数、分析与算法中的枢纽地位
> 本章将第 1 章的形式代数与卷三的复分析融为一体，并向全卷后续主题延伸出三条主干接口：
>
> 1. **复分析与微局部接口**：奇点迁移定理把卷三第 7 章的 Cauchy 留数与围道变形系统化为 $\Delta$-域上的“局部展开 $\to$ 全局系数”线性泛函；Hayman 鞍点定理则是复平面上的最速下降法（鞍点法）在正系数生成函数上的自动判准，避免了手工构造下降路径的繁琐。
> 2. **概率极限与大偏差接口**：定义 2.12 中的 $a(r), b(r)$ 本质上是指数倾斜分布 $X_r$ 的均值与方差（鞍点方程 $a(r_n)=n$ 即矩匹配条件）；这与第 4 章的 Chernoff 上界及随机图生成树计数、以及卷七第 1 章的中心极限定理与 Cramér 大偏差原理共享同一套 Saddle-Point / Cramér 倾斜机制。
> 3. **算法平均复杂度接口**：二叉树高度、随机排列轮换数与哈希碰撞深度的平均情形分析，都可先借符号方法写出二元生成函数 $F(z,u)$，再对参数 $u$ 求导并在主奇点处作奇点迁移，从而直接导出期望与方差的渐近常数。

## 本章习题

1. **2.1** **[基础]**  设 $\mathcal{W}$ 为不含相邻两个字符 `1` 的二元字（字母表 $\{\texttt{0},\texttt{1}\}$，按长度计规模）构成的组合类。用符号方法写出 $\mathcal{W}$ 的递归或非递归规格说明及其 OGF $W(z)=\frac{1+z}{1-z-z^2}$，定位全部极点与主奇点 $\rho=\frac{\sqrt{5}-1}{2}$，用推论 2.7 给出 $w_n=[z^n]W(z)$ 的精确闭式与渐近主项，并检验 $n=5$ 的精确值。
2. **2.2** **[基础]**  由满二叉树规格 $\mathcal{B}=\mathcal{E}+\mathcal{Z}\times\mathcal{B}\times\mathcal{B}$ 导出 $C(z)=\frac{1-\sqrt{1-4z}}{2z}$。证明为何不能选取二次方程的另一根 $\frac{1+\sqrt{1-4z}}{2z}$；再利用定理 2.9 推导 Catalan 数的二阶渐近展开 $C_n=\frac{4^n}{\sqrt{\pi}\,n^{3/2}}\bigl(1-\frac{9}{8n}+O(n^{-2})\bigr)$。
3. **2.3** **[进阶]**  分别求出有理函数 $F(z)=\frac{1}{1-z^3}$ 与 $G(z)=\frac{1}{(1-z)^2(1+z)}$ 的收敛半径、全部主奇点及各主奇点处的主部，写出 $[z^n]F(z)$ 与 $[z^n]G(z)$ 的精确公式，并说明为何仅保留正实轴主奇点对 $F(z)$ 完全失效、而对 $G(z)$ 仍使相对误差为 $O(n^{-1})$。
4. **2.4** **[进阶]**  对例 2.3(2) 中带标号有根树的隐式方程 $T(z)=z e^{T(z)}$，作变量代换 $z=u e^{-u}$ 并结合 Cauchy 围道积分证明 $t_n = n![z^n]T(z) = n^{n-1}$（$n\ge 1$）；进一步在临界点 $u=1$（即 $z=e^{-1}$）处展开，证明当 $z\to e^{-1}$ 时成立 $1-T(z)=\sqrt{2(1-ez)}+O(1-ez)$，并验证奇点迁移给出的 $[z^n]T(z)$ 主项与 Stirling 公式完全吻合。
5. **2.5** **[挑战]**  称满足 $\pi^2=\mathrm{id}$ 的 $n$-元置换 $\pi\in S_n$ 为**对合置换**（involution），记其总数为 $I_n$。利用符号转译定理导出对合置换的 EGF 为 $\widehat{I}(z)=\exp(z+z^2/2)$；证明 $\widehat{I}(z)$ 满足定义 2.12 的 Hayman 可容许条件（可取 $\theta_0(r)=r^{-5/6}$）；进而由定理 2.13 与 Stirling 公式推导

$$
I_n \sim \frac{1}{\sqrt{2}}\,n^{n/2}\exp\!\left(-\frac{n}{2} + \sqrt{n} - \frac{1}{4}\right).
$$
6. **2.6** **[编程]**  编写自包含 Python（NumPy/SciPy）程序验证习题 2.5：对 $n\in\{10,20,40,60\}$，用递推 $I_n=I_{n-1}+(n-1)I_{n-2}$ 计算精确对合数，在鞍点圆周 $r_n=(\sqrt{4n+1}-1)/2$ 上用复平面 Cauchy 围道积分提取 $I_n$，并将两者与精确鞍点 Hayman 公式 $I_n^{\mathrm{Hay}}(r_n)$ 及渐近闭式 $I_n^{\mathrm{asy}}$ 逐项对比，打印相对误差表并用 `assert` 检验两种近似的误差阶差异。
