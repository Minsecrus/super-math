# 第 5 章 加性组合、布尔函数 Fourier 分析与性质检测

> [!TIP] 频率视角下的离散结构：从无 3-AP 密度到投票与亚线性检测
> 给定有限阿贝尔群 $G$ 上的函数或子集指示函数，直接观察其在物理空间中的取值往往难以辨认全局规律；一旦转入群特征标张成的频率空间，三类看似迥异的离散难题便共享同一套谱工具：
>
> 1. **加性结构与代数秩的对照**：若子集 $A\subseteq\mathbb{F}_3^n$ 不含非平凡 $3$-项等差数列，其指示函数无法呈伪随机均匀分布，必在某非零频率上积聚大 Fourier 系数，从而沿某个仿射超平面产生密度增量（Roth 定理）；而若改用多项式张量的切片秩，可将 $O(3^n/n)$ 的解析界改进至指数界 $O(2.756^n)$。
> 2. **布尔函数噪声与坐标影响力**：在超立方体 $\{-1,1\}^n$ 上，Walsh–Hadamard 基将坐标翻转概率译为高次频率加权和。Bonami–Beckner 超压缩表明噪声算子能将低阶矩压缩至高阶矩，进而迫使任意非平凡布尔函数都存在影响力不低于 $\Omega(\operatorname{Var}(f)\frac{\ln n}{n})$ 的关键坐标（KKL 定理）。
> 3. **常数查询性质检测与社会选择**：仅凭 $3$ 次随机查询验证 $f(x)f(y)=f(x+y)$，即可将整张长 $2^n$ 的真值表与最近线性特征标的距离控制在拒绝率之内（BLR 测试）；同一噪声稳定性公式 $\operatorname{Stab}_{-1/3}(f)$ 还把三选项 Arrow 不可能定理化为一次逐频率比较。
>
> 本章系统建立有限阿贝尔群与布尔超立方体的离散 Fourier 理论，完整证明上述核心定理与反例，并通过 Rust 与 Python 数值实验验证谱分解、部落函数与性质检测的精确行为。

## 5.1 有限阿贝尔群 Fourier 分析、Roth 定理、Freiman 骨架与 Cap Set 切片秩

离散加性组合以有限阿贝尔群上的调和分析为起点：群的交换性保证全部不可约复表示均为一维特征标（参见卷四第 3 章），且求和均在有限集上执行，消除了连续分析中的收敛性问题。

> [!NOTE] 定义 5.1（有限阿贝尔群的特征标与 Fourier 变换）
> 设 $(G,+)$ 为有限阿贝尔群。群同态 $\chi:G\to{\mathbb{C}}^\times$ 称为 $G$ 的一个**特征标**（character），全体特征标在逐点乘法下构成对偶群 $\widehat{G}$。在函数空间 ${\mathbb{C}}^G$ 上赋予归一化内积与 $L^p$ 范数（$1\le p<\infty$；注：本章复内积对第一变元线性、对第二变元共轭线性，与第 15 章及卷三第 12 章的 Dirac 约定互换槽位）：
>
> $$
> \langle f,g\rangle \coloneqq \mathbb{E}_{x\in G}\bigl[f(x)\overline{g(x)}\bigr]
>   = \frac{1}{|G|}\sum_{x\in G} f(x)\overline{g(x)},
>   \qquad
>   \|f\|_p \coloneqq \bigl(\mathbb{E}_{x\in G}|f(x)|^p\bigr)^{1/p}.
> $$
>
> 对任意 $f\in{\mathbb{C}}^G$，定义其**Fourier 变换** $\widehat{f}:\widehat{G}\to{\mathbb{C}}$ 为
>
> $$
> \widehat{f}(\chi) \coloneqq \langle f,\chi\rangle = \mathbb{E}_{x\in G}\bigl[f(x)\overline{\chi(x)}\bigr], \qquad \chi\in\widehat{G}.
> $$
>
> 当 $G={\mathbb{Z}}/N{\mathbb{Z}}$ 时，$\widehat{G}\cong{\mathbb{Z}}/N{\mathbb{Z}}$ 由 $\chi_k(x)=e^{2\pi i kx/N}$ 参数化；当 $G=\mathbb{F}_p^n$（$p$ 为素数）时，$\widehat{G}\cong\mathbb{F}_p^n$ 由 $\chi_r(x)=\omega^{r\cdot x}$（$\omega=e^{2\pi i/p}$）参数化。

> [!IMPORTANT] 定理 5.2（标准正交基、Parseval 恒等式与卷积定理）
> 设 $G$ 为有限阿贝尔群，$f,g\in{\mathbb{C}}^G$。定义归一化卷积 $(f*g)(x)\coloneqq\mathbb{E}_{y\in G}[f(y)g(x-y)]$。则：
>
> 1. $\widehat{G}$ 构成 ${\mathbb{C}}^G$ 的**标准正交基**，即 $|\widehat{G}|=|G|$ 且 $\langle\chi,\psi\rangle=\mathbf{1}_{\chi=\psi}$。
> 2. **Fourier 反演与 Plancherel / Parseval 恒等式**：
>
> $$
> f(x) = \sum_{\chi\in\widehat{G}} \widehat{f}(\chi)\chi(x),
>     \qquad
>     \langle f,g\rangle = \sum_{\chi\in\widehat{G}} \widehat{f}(\chi)\overline{\widehat{g}(\chi)},
>     \qquad
>     \|f\|_2^2 = \sum_{\chi\in\widehat{G}} |\widehat{f}(\chi)|^2. \tag{5.1}
> $$
> 3. **卷积定理**：对任意 $\chi\in\widehat{G}$，均有 $\widehat{f*g}(\chi)=\widehat{f}(\chi)\widehat{g}(\chi)$。

**证明.** (1) 若 $\chi\in\widehat{G}$ 非平凡（$\chi\not\equiv 1$），任取 $y\in G$ 使 $\chi(y)\neq 1$。平移不变性给出

$$
\chi(y)\sum_{x\in G}\chi(x) = \sum_{x\in G}\chi(x+y) = \sum_{x\in G}\chi(x),
$$

从而 $\sum_{x\in G}\chi(x)=0$。因为 $\chi\overline{\psi}=\chi\psi^{-1}\in\widehat{G}$ 且恒等特征标和为 $|G|$，立得 $\langle\chi,\psi\rangle=\mathbf{1}_{\chi=\psi}$。由有限阿贝尔群结构定理，$G\cong\prod_{j=1}^m {\mathbb{Z}}/N_j{\mathbb{Z}}$，故 $|\widehat{G}|=\prod_{j=1}^m N_j=|G|=\dim_{\mathbb{C}} {\mathbb{C}}^G$，于是 $\widehat{G}$ 为标准正交基。

(2) 在标准正交基 $\widehat{G}$ 下展开 $f$ 立得反演公式；对两展开式作内积并利用正交性即得 Plancherel 恒等式，令 $g=f$ 即为 Parseval 恒等式。

(3) 由定义直接交换求和次序并作代换 $z=x-y$：

$$
\begin{aligned}
\widehat{f*g}(\chi)
  &= \mathbb{E}_{x,y\in G}\bigl[f(y)g(x-y)\overline{\chi(y)}\overline{\chi(x-y)}\bigr] \\
  &= \mathbb{E}_{y\in G}\bigl[f(y)\overline{\chi(y)}\bigr]\cdot\mathbb{E}_{z\in G}\bigl[g(z)\overline{\chi(z)}\bigr]
   = \widehat{f}(\chi)\widehat{g}(\chi).
\end{aligned}
$$ $\blacksquare$

借助卷积与 Parseval 恒等式，集合的加法重合程度与算术级数计数都能直接转译为高次频率和。

> [!NOTE] 定义 5.3（$3$-项等差数列、和集倍增常数与加性能量）
> 设 $G$ 为有限阿贝尔群，$A\subseteq G$ 非空。
>
> 1. 形如 $(x, x+d, x+2d)$（$x,d\in G$）的三元组称为**$3$-项等差数列**（3-AP）；若 $d\neq 0$ 则称为非平凡 $3$-AP。对 $f:G\to{\mathbb{C}}$，记 $3$-AP 计数泛函为 $\Lambda_3(f)\coloneqq\mathbb{E}_{x,d\in G}[f(x)f(x+d)f(x+2d)]$。
> 2. 记和集 $A+A\coloneqq\{a+b:a,b\in A\}$，称 $K\coloneqq|A+A|/|A|$ 为 $A$ 的**倍增常数**（doubling constant）。记 $r_{A+A}(s)\coloneqq|\{(a,b)\in A^2:a+b=s\}|$，定义 $A$ 的**加性能量**（additive energy）为
>
> $$
> E(A,A) \coloneqq \bigl|\{(a_1,a_2,a_3,a_4)\in A^4 : a_1+a_2=a_3+a_4\}\bigr|
>     = \sum_{s\in G} r_{A+A}(s)^2. \tag{5.2}
> $$

由于 $(\mathbf{1}_A*\mathbf{1}_A)(s)=r_{A+A}(s)/|G|$，由定理 5.2 立刻得到加性能量的谱表示与和集下界：

$$
E(A,A) = |G|^3 \sum_{\chi\in\widehat{G}} |\widehat{\mathbf{1}_A}(\chi)|^4,
  \qquad
  E(A,A) \ge \frac{\bigl(\sum_{s\in A+A} r_{A+A}(s)\bigr)^2}{|A+A|}
  = \frac{|A|^4}{|A+A|}, \tag{5.3}
$$

其中右侧由 Cauchy–Schwarz 不等式给出。令 $\alpha=|A|/|G|$。扣除平凡特征标的贡献 $\alpha^4$，再由 Parseval 恒等式可得

$$
\alpha^3(1/K-\alpha)
  \le\sum_{\chi\ne 1}|\widehat{\mathbf{1}_A}(\chi)|^4
  \le\alpha(1-\alpha)\max_{\chi\ne 1}|\widehat{\mathbf{1}_A}(\chi)|^2
  \qquad (0<\alpha<1).
$$

因此当 $K\alpha<1$ 时，这一估计给出了非平凡频率上的正下界。不过，功率谱 $|\widehat{\mathbf{1}_A}(\chi)|^2$ 本身并不总是唯一决定集合（即便在平移与反射等价类意义下亦然）。

#### 例 5.4（${\mathbb{Z}}/12{\mathbb{Z}}$ 上的等谱异构和弦：相位丢失的反例）

在 $G={\mathbb{Z}}/12{\mathbb{Z}}$（十二平均律音高类群）中取两个 $4$-元子集 $A=\{0,1,4,6\}$ 与 $B=\{0,1,3,7\}$。直接统计有序差值 $r_{S-S}(d)=\sum_{x\in{\mathbb{Z}}/12{\mathbb{Z}}}\mathbf{1}_S(x)\mathbf{1}_S(x+d)$ 可见：两者的 $6$ 条无序弦长按圆周短距计恰好各涵盖 $\{1,2,3,4,5,6\}$ 一次，因此 $r_{A-A}(d)=r_{B-B}(d)$ 对全部 $d\in{\mathbb{Z}}/12{\mathbb{Z}}$ 完全相等（$d=0$ 为 $4$，$d=6$ 为 $2$，其余皆为 $1$），其加性能量皆为 $4^2+2^2+10\cdot 1^2=30$。记 $\mathbf{1}_S$ 的未归一化 Fourier 变换为 $F_S(k)\coloneqq12\widehat{\mathbf{1}_S}(k)$，由卷积定理得功率谱

$$
|F_A(k)|^2 = |F_B(k)|^2 = \sum_{d=0}^{11} r_{S-S}(d)\,e^{-2\pi i kd/12}
  = 3 + 12\mathbf{1}_{k=0} + (-1)^k,
$$

满足 Parseval 和 $\sum_{k=0}^{11}|F_S(k)|^2 = 36+12+0 = 48 = 12|S|$。沿圆周依次读出 $A$ 与 $B$ 的相邻间隙，分别得到 $(1,3,2,6)$ 与 $(1,2,4,5)$。平移和反射 $x\mapsto \pm x+t\pmod{12}$ 只能使间隙表循环移位或反向，故无法将 $A$ 变为 $B$。三阶关联计数 $|\{x\in S : x+1,x+3\in S\}|$ 在 $A$ 上为 $0$、在 $B$ 上为 $1$，可见三阶谱（bispectrum）能捕捉二阶功率谱所遗失的相位信息。

下面转向加性组合的核心结果：不含非平凡 $3$-AP 的子集必然稀疏。在有限域模型 $\mathbb{F}_3^n$ 中，密度增量论证的结构最为清晰。

> [!IMPORTANT] 定理 5.5（有限域模型下的 Roth $3$-AP 定理）
> 设 $A\subseteq \mathbb{F}_3^n$（$n\ge 1$）不含非平凡 $3$-项等差数列，即方程 $x+y+z=0$ 在 $A^3$ 中仅有对角解 $x=y=z$。则
>
> $$
> |A| < \frac{7\cdot 3^n}{n}. \tag{5.4}
> $$

**证明.** 记 $\alpha\coloneqq|A|/3^n$。在 $\mathbb{F}_3^n$ 中 $x+2d=x-d$，故 $(x,x+d,x+2d)$ 为 $3$-AP 当且仅当三者之和为 $0$。将 $\mathbf{1}_A$ 按特征标 $\chi_r(x)=\omega^{r\cdot x}$（$\omega=e^{2\pi i/3}$）展开并代入 $\Lambda_3(\mathbf{1}_A)$：

$$
\begin{aligned}
\Lambda_3(\mathbf{1}_A)
  &= \sum_{r_1,r_2,r_3\in\mathbb{F}_3^n} \widehat{\mathbf{1}_A}(r_1)\widehat{\mathbf{1}_A}(r_2)\widehat{\mathbf{1}_A}(r_3)\,
     \mathbb{E}_{x,d}\bigl[\omega^{(r_1+r_2+r_3)\cdot x + (r_2+2r_3)\cdot d}\bigr].
\end{aligned}
$$

由特征标正交性，内层期望非零（等于 $1$）当且仅当 $r_1+r_2+r_3=0$ 且 $r_2+2r_3=0$，在 $\mathbb{F}_3^n$ 中这等价于 $r_1=r_2=r_3$。于是得到精确计数恒等式

$$
\Lambda_3(\mathbf{1}_A) = \sum_{r\in\mathbb{F}_3^n} \widehat{\mathbf{1}_A}(r)^3
  = \alpha^3 + \sum_{r\neq 0} \widehat{\mathbf{1}_A}(r)^3.
$$

**第一步（提取大非零频率）**：因 $A$ 无非平凡 $3$-AP，仅有 $d=0$ 贡献，故 $\Lambda_3(\mathbf{1}_A)=|A|/3^{2n}=\alpha/3^n$。结合 Parseval 恒等式 $\sum_r |\widehat{\mathbf{1}_A}(r)|^2=\mathbb{E}[\mathbf{1}_A^2]=\alpha$，有

$$
\alpha^3 - \frac{\alpha}{3^n}
  = -\sum_{r\neq 0} \widehat{\mathbf{1}_A}(r)^3
  \le \max_{r\neq 0}|\widehat{\mathbf{1}_A}(r)|\sum_{r\neq 0}|\widehat{\mathbf{1}_A}(r)|^2
  \le \alpha\max_{r\neq 0}|\widehat{\mathbf{1}_A}(r)|.
$$

只要 $3^n \ge 2\alpha^{-2}$，左端即不小于 $\alpha^3/2$，从而存在 $r\neq 0$ 使 $|\widehat{\mathbf{1}_A}(r)|\ge \alpha^2/2$。

**第二步（超平面密度增量）**：对上述 $r\neq 0$，将 $\mathbb{F}_3^n$ 划分为 $3$ 个平行仿射超平面 $H_j\coloneqq\{x\in\mathbb{F}_3^n : r\cdot x = j\}$（$j\in\mathbb{F}_3$），记 $A$ 在 $H_j$ 上的相对密度为 $\alpha_j\coloneqq|A\cap H_j|/3^{n-1}$。显然 $\alpha=(\alpha_0+\alpha_1+\alpha_2)/3$，且由 $1+\omega^{-1}+\omega^{-2}=0$ 得

$$
\widehat{\mathbf{1}_A}(r)
  = \frac{1}{3}\sum_{j=0}^2 \alpha_j \omega^{-j}
  = \frac{1}{3}\sum_{j=0}^2 (\alpha_j-\alpha)\omega^{-j}.
$$

由三角不等式以及 $\sum_{j=0}^2(\alpha_j-\alpha)=0$，推出

$$
\frac{3}{2}\alpha^2 \le 3|\widehat{\mathbf{1}_A}(r)|
  \le \sum_{j=0}^2 |\alpha_j-\alpha|
  = \sum_{j=0}^2 \bigl(|\alpha_j-\alpha| + (\alpha_j-\alpha)\bigr).
$$

由鸽笼平均，必存在某个 $j\in\{0,1,2\}$ 满足 $|\alpha_j-\alpha|+(\alpha_j-\alpha)\ge \alpha^2/2$。因为对任意实数 $u$ 有 $|u|+u=2\max(u,0)$，这迫使 $\alpha_j \ge \alpha + \alpha^2/4$。将 $H_j$ 平移为线性子空间 $\mathbb{F}_3^{n-1}$，$3$-AP 的平移不变性保证新子集仍不含非平凡 $3$-AP。

**第三步（迭代终止计数）**：记第 $t$ 步的维数为 $n_t=n-t$、密度为 $\alpha_t$（$\alpha_0=\alpha$）。只要 $3^{n-t}\ge 2\alpha_t^{-2}$，便可执行一步密度增量得 $\alpha_{t+1}\ge \alpha_t(1+\alpha_t/4)$。由于 $\alpha_t\le 1$，倒数严格递减定常步长：

$$
\frac{1}{\alpha_t} - \frac{1}{\alpha_{t+1}}
  \ge \frac{1}{\alpha_t} - \frac{1}{\alpha_t(1+\alpha_t/4)}
  = \frac{1/4}{1+\alpha_t/4} \ge \frac{1}{5}.
$$

累加得 $1\le \alpha_t^{-1}\le \alpha_0^{-1}-t/5$，故迭代必在 $t\le 5/\alpha_0 - 5$ 步内终止（注意当 $n-t=0$ 时 $3^0=1<2\alpha_t^{-2}$ 自动触发终止）。终止时刻满足 $3^{n-t}<2\alpha_t^{-2}\le 2\alpha_0^{-2}$，取对数得

$$
n - t < \log_3(2\alpha_0^{-2}) = \frac{\ln 2 + 2\ln(1/\alpha_0)}{\ln 3} < \frac{2}{\alpha_0},
$$

其中最后一步对一切 $u=1/\alpha_0\ge 1$ 成立（在 $u=1$ 处 $\log_3 2<2$，且函数 $2u-\frac{\ln 2+2\ln u}{\ln 3}$ 的导数 $2-\frac{2}{u\ln 3}>0$）。合并两界得 $n = t + (n-t) < \frac{5}{\alpha_0} + \frac{2}{\alpha_0} = \frac{7}{\alpha_0}$，即 $\alpha_0 < 7/n$。 $\blacksquare$

在整数区间 $[N]$ 中，大非零频率 $\theta\in{\mathbb{R}}/{\mathbb{Z}}$ 无法直接对齐超平面，但可借助 Dirichlet 逼近将特征标 $e^{2\pi i \theta x}$ 近似常值化于长等差子数列上，同样执行密度增量得到经典 Roth 界 $O(N/\log\log N)$。另一条并行的加性组合主线研究逆向结构问题：若 $|A+A|\le K|A|$，集合 $A$ 具有何种加性结构？其基础是 Ruzsa 三角不等式与广义等差数列。

> [!IMPORTANT] 命题 5.6（Ruzsa 三角不等式与 Freiman 逆定理骨架）
> 1. **Ruzsa 三角不等式**：对阿贝尔群中任意有限非空子集 $A,B,C$，成立
>
> $$
> |A|\cdot |B-C| \le |A-B|\cdot |A-C|. \tag{5.5}
> $$
> 2. **Freiman 逆定理骨架**：称形如 $P = \{a_0 + \sum_{j=1}^d a_j x_j : 0\le x_j < L_j\}$ 的集合为 $d$-维**广义等差数列**（GAP），其体积为 $\prod_{j=1}^d L_j$。若有限集 $A\subseteq{\mathbb{Z}}$ 满足倍增界 $|A+A|\le K|A|$，则存在仅依赖 $K$ 的维数 $d(K)$ 与常数 $C(K)$，使得 $A$ 包含于某个维数至多 $d(K)$、体积至多 $C(K)|A|$ 的 GAP 之中。

**证明.** 证明 (1)：对每个差元 $d\in B-C$，任选并固定一对代表 $(b_d,c_d)\in B\times C$ 使 $b_d-c_d=d$。定义映射 $\Phi:A\times(B-C)\to(A-B)\times(A-C)$ 为 $\Phi(a,d)\coloneqq(a-b_d,\, a-c_d)$。给定像 $(u,v)=\Phi(a,d)$，可唯一复原 $d=v-u$，进而唯一确定 $b_d$ 以及 $a=u+b_d$。故 $\Phi$ 为单射，比较两端基数立得 (5.5)。

至于 (2) 的论证骨架，由 Plünnecke–Ruzsa 不等式（由 (5.5) 与图论归纳建立）先控住高阶和差集 $|2A-2A|\le K^4|A|$；再借 Ruzsa 模型引理将 $A$ 局部同构地嵌入大小 $O_K(|A|)$ 的循环群 ${\mathbb{Z}}/N{\mathbb{Z}}$；继而由 Bogolyubov 引理在 Fourier 空间证明 $2A-2A$ 包含由大频率张成的低维 Bohr 集 $\{x : \|\xi_j x/N\|_{{\mathbb{R}}/{\mathbb{Z}}}\le\delta\}$；最后用 Minkowski 几何数论在 Bohr 集内构造出高密度 GAP，并借 Ruzsa 覆盖引理回推至 $A$。 $\blacksquare$

在 $\mathbb{F}_3^n$ 中，无 $3$-AP 子集又称**帽集**（Cap Set）。定理 5.5 仅给出多对数/多项式级节省 $O(3^n/n)$，而多项式切片秩方法则以简洁的代数论证给出了指数级改进。

> [!NOTE] 定义 5.7（三阶张量的切片秩）
> 设 $A$ 为有限非空集合，$\mathbb{F}$ 为域。非零三阶张量 $T:A^3\to\mathbb{F}$ 称为**切片秩为 $1$**，若它可以写成以下三种分解之一：$f(x)g(y,z)$、$f(y)g(x,z)$ 或 $f(z)g(x,y)$。一般张量 $T:A^3\to\mathbb{F}$ 的**切片秩**（slice rank）$\mathrm{srank}(T)$ 定义为将 $T$ 表为若干切片秩为 $1$ 的张量之和所需的最少项数（约定零张量切片秩为 $0$）。

> [!IMPORTANT] 引理 5.8（对角张量的切片秩）
> 设对角张量 $T:A^3\to\mathbb{F}$ 满足 $T(x,y,z)=\mathbf{1}_{x=y=z}$（在域 $\mathbb{F}$ 中取 $0$ 或 $1$）。则 $\mathrm{srank}(T)=|A|$。

**证明.** 上界 $\mathrm{srank}(T)\le |A|$ 由平凡展开 $T(x,y,z)=\sum_{a\in A}\mathbf{1}_{x=a}\cdot\mathbf{1}_{y=z=a}$ 给出。下证下界：设 $T$ 有分解

$$
T(x,y,z) = \sum_{i=1}^{r_1} f_i(x)g_i(y,z) + \sum_{j=1}^{r_2} u_j(y)v_j(x,z) + \sum_{k=1}^{r_3} p_k(z)q_k(x,y).
$$

若 $r_1\ge |A|$ 则 $r_1+r_2+r_3\ge |A|$ 已成立；设 $r_1 < |A|$，考虑正交补子空间

$$
W \coloneqq \Bigl\{h\in\mathbb{F}^A : \sum_{x\in A} h(x)f_i(x)=0,\ \forall\, 1\le i\le r_1\Bigr\},
$$

其维数 $d\coloneqq\dim W \ge |A|-r_1$。取 $W$ 的一组基排成 $d\times |A|$ 矩阵并化为简化行阶梯形（RREF）：$d$ 个主元列恰构成单位阵 $I_d$，因此将全部 $d$ 个行向量相加所得向量 $h\in W$ 在全部 $d$ 个主元列上均取 $1\neq 0$（对任意域 $\mathbb{F}$ 皆成立，无须大域假设），故支撑大小 $|\mathrm{supp}(h)|\ge d\ge |A|-r_1$。沿第一坐标用 $h$ 收缩张量 $T$，定义 $|A|\times |A|$ 矩阵 $M(y,z)\coloneqq\sum_{x\in A} h(x)T(x,y,z)$：

- 由 $T$ 为对角张量，$M(y,z)=h(y)\mathbf{1}_{y=z}$ 是对角阵，故 $\operatorname{rank}(M)=|\mathrm{supp}(h)|\ge |A|-r_1$。
- 另一方面，$h\in W$ 消去了全部 $r_1$ 个第一类切片，留下

$$
M(y,z) = \sum_{j=1}^{r_2} u_j(y)\tilde{v}_j(z) + \sum_{k=1}^{r_3} \tilde{q}_k(y)p_k(z),
$$

  其中 $\tilde{v}_j(z)=\sum_x h(x)v_j(x,z)$、$\tilde{q}_k(y)=\sum_x h(x)q_k(x,y)$。此为 $r_2+r_3$ 个秩至多 $1$ 的矩阵之和，故 $\operatorname{rank}(M)\le r_2+r_3$。

合并两界得 $|A|-r_1\le r_2+r_3$，即 $r_1+r_2+r_3\ge |A|$。 $\blacksquare$

> [!IMPORTANT] 定理 5.9（Cap Set 指数上界（Ellenberg–Gijswijt））
> 设 $A\subseteq\mathbb{F}_3^n$ 不含非平凡 $3$-项等差数列，则
>
> $$
> |A| \le 3\cdot c^n,
>   \qquad
>   c \coloneqq \min_{t\in(0,1)} \frac{1+t+t^2}{t^{2/3}} \approx 2.7551 < 2.756. \tag{5.6}
> $$

**证明.** 在 $\mathbb{F}_3[x_1,\dots,x_n,y_1,\dots,y_n,z_1,\dots,z_n]$ 中构造多项式

$$
P(x,y,z) \coloneqq \prod_{i=1}^{n}\bigl(1 - (x_i+y_i+z_i)^2\bigr).
$$

在 $\mathbb{F}_3$ 中非零元平方恒为 $1$，故 $1-(x_i+y_i+z_i)^2=\mathbf{1}_{x_i+y_i+z_i=0}$，从而对一切 $x,y,z\in\mathbb{F}_3^n$ 均有 $P(x,y,z)=\mathbf{1}_{x+y+z=0}$。因 $A$ 不含非平凡 $3$-AP，$P$ 限制在 $A^3$ 上恰为对角张量 $\mathbf{1}_{x=y=z}$。由引理 5.8，$\mathrm{srank}(P|_{A^3})=|A|$。

另一方面，展开 $P(x,y,z)$：第 $i$ 个因子仅含 $x_i,y_i,z_i$ 且总次数至多 $2$，故展开式中每个单项式 $x^\alpha y^\beta z^\gamma$ 均满足 $\alpha,\beta,\gamma\in\{0,1,2\}^n$ 且总次数 $|\alpha|+|\beta|+|\gamma|\le 2n$（记 $|\alpha|\coloneqq\sum_{i=1}^n \alpha_i$）。由鸽笼原理，每个单项式中必至少有 $|\alpha|,|\beta|,|\gamma|$ 之一不超过 $\lfloor 2n/3\rfloor$。按首个不超过 $\lfloor 2n/3\rfloor$ 的多重指标将全部单项式归并，可将 $P(x,y,z)$ 写为

$$
P(x,y,z) = \sum_{|\alpha|\le 2n/3} x^\alpha G_\alpha(y,z)
           + \sum_{|\beta|\le 2n/3} y^\beta H_\beta(x,z)
           + \sum_{|\gamma|\le 2n/3} z^\gamma K_\gamma(x,y).
$$

记 $M_n\coloneqq|\{\alpha\in\{0,1,2\}^n : |\alpha|\le 2n/3\}|$，上述展开直接给出 $\mathrm{srank}(P|_{A^3})\le 3M_n$，因而 $|A|\le 3M_n$。对任意参数 $t\in(0,1)$，因 $t^{|\alpha|}\ge t^{2n/3}$ 当 $|\alpha|\le 2n/3$，由多项式展开立得 Chernoff 型界：

$$
(1+t+t^2)^n = \sum_{\alpha\in\{0,1,2\}^n} t^{|\alpha|}
  \ge \sum_{|\alpha|\le 2n/3} t^{|\alpha|}
  \ge M_n\, t^{2n/3}
  \implies M_n \le \left(\frac{1+t+t^2}{t^{2/3}}\right)^n.
$$

对 $g(t)=(1+t+t^2)t^{-2/3}$ 求导得驻点满足 $4t^2+t-2=0$，正根为 $t_*=\frac{\sqrt{33}-1}{8}\approx 0.5931$，代入得 $g(t_*)\approx 2.7551 < 2.756$（即便简取 $t=1/2$ 亦已有 $7\cdot 4^{-2/3}<2.778$）。于是 $|A|\le 3 c^n$ 获证。 $\blacksquare$

定理 5.5 借助线性特征标控制了 $3$-AP，但当等差数列长度增至 $k\ge 4$ 时，普通线性 Fourier 变换不再足够：例如在 ${\mathbb{Z}}/N{\mathbb{Z}}$（$N$ 奇素数）上取二次相位函数 $f(x)=e^{2\pi i x^2/N}$，其全部线性 Fourier 系数均满足 $|\widehat{f}(r)|=N^{-1/2}\to 0$（呈“线性伪随机”），但它沿 $4$-AP 满足二次恒等式 $x^2-3(x+d)^2+3(x+2d)^2-(x+3d)^2\equiv 0$，故沿 $4$-AP 的乘积 $f(x)f(x+d)^{-3}f(x+2d)^3f(x+3d)^{-1}$ 恒为 $1$。当 $N>3$ 时，这四个函数各自的线性 Fourier 系数却都只有 $N^{-1/2}$ 的模。为捕捉高次多项式相关性，Gowers 引入了高阶一致范数。

> [!NOTE] 定义 5.10（离散乘法导数与 Gowers 一致范数 $U^k$）
> 设 $G$ 为有限阿贝尔群，$f:G\to{\mathbb{C}}$。对步长 $h\in G$，定义**乘法离散导数** $(\Delta_h f)(x)\coloneqq f(x+h)\overline{f(x)}$。对正整数 $k\ge 1$，定义 $f$ 的 **Gowers $U^k$-一致范数**（Gowers uniformity norm）为
>
> $$
> \|f\|_{U^k}^{2^k}
>   \coloneqq \mathbb{E}_{x,h_1,\dots,h_k\in G}
>   \Bigl[\prod_{\omega\in\{0,1\}^k} \mathcal{C}^{|\omega|} f\bigl(x + \omega\cdot h\bigr)\Bigr]
>   = \mathbb{E}_{h_1,\dots,h_k\in G}\bigl[\mathbb{E}_x[\Delta_{h_1}\cdots\Delta_{h_k} f(x)]\bigr], \tag{5.7}
> $$
>
> 其中 $\mathcal{C}z\coloneqq\overline{z}$ 为复共轭，$|\omega|=\sum_{j=1}^k\omega_j$，$\omega\cdot h=\sum_{j=1}^k \omega_j h_j$。

由定义直接可见递推关系 $\|f\|_{U^{k+1}}^{2^{k+1}}=\mathbb{E}_{h\in G}\|\Delta_h f\|_{U^k}^{2^k}$。展开前两阶：

- $\|f\|_{U^1}=|\mathbb{E}_{x\in G}[f(x)]|$ 仅为半范数；
- 由 (5.3) 与 Parseval 恒等式，

$$
\|f\|_{U^2}^4 = \mathbb{E}_{x,h_1,h_2}\bigl[f(x)\overline{f(x+h_1)}\overline{f(x+h_2)}f(x+h_1+h_2)\bigr]
    = \sum_{\chi\in\widehat{G}} |\widehat{f}(\chi)|^4,
$$

  恰好是控制加性能量与 $3$-AP 的四次 Fourier 范数；
- 反复应用 Cauchy–Schwarz 不等式可得单调链 $\|f\|_{U^1}\le\|f\|_{U^2}\le\|f\|_{U^3}\le\dots$，且对所有 $k\ge 2$，$\|\cdot\|_{U^k}$ 是 ${\mathbb{C}}^G$ 上的真范数。对前述二次相位 $f(x)=e^{2\pi i x^2/N}$，虽有 $\|f\|_{U^2}=N^{-1/4}\to 0$，但其三阶导数恒为 $1$，故 $\|f\|_{U^3}=1$，准确识别了二次结构。

> [!IMPORTANT] 定理 5.11（广义 von Neumann 不等式、Szemerédi 定理与 Green–Tao 定理概览）
> 1. **广义 von Neumann 不等式**：设有限阿贝尔群 $G$ 满足 $\gcd(|G|,(k-1)!)=1$，$f_0,\dots,f_{k-1}:G\to{\mathbb{C}}$ 满足 $\|f_j\|_\infty\le 1$。记 $k$-AP 计数泛函 $\Lambda_k(f_0,\dots,f_{k-1})\coloneqq\mathbb{E}_{x,d\in G}\prod_{j=0}^{k-1} f_j(x+jd)$，则
>
> $$
> \bigl|\Lambda_k(f_0,\dots,f_{k-1})\bigr| \le \min_{0\le j < k} \|f_j\|_{U^{k-1}}. \tag{5.8}
> $$
> 2. **Szemerédi 定理**：对任意整数 $k\ge 3$ 与密度 $\delta>0$，存在 $N_0(k,\delta)$，使得当 $N\ge N_0$ 时，任意满足 $|A|\ge\delta N$ 的子集 $A\subseteq\{1,\dots,N\}$ 必包含非平凡 $k$-项等差数列。
> 3. **Green–Tao 素数等差数列定理**：素数集 $\mathcal{P}\subset{\mathbb{N}}$ 包含任意有限长度 $k$ 的等差数列。

**证明.** 仅给出 (1) 的归约机制与 (2)–(3) 的核心架构。对 (1) 按 $k\ge 2$ 归纳，下面证明右端可取 $\|f_{k-1}\|_{U^{k-1}}$（对一般下标 $f_m$，只需依次换元 $y=x+jd$ 消去全部 $j\neq m$ 的因子，步骤完全对称）。当 $k=2$ 时，$\Lambda_2(f_0,f_1)=\mathbb{E}_x[f_0(x)]\mathbb{E}_y[f_1(y)]$，结论显然。对 $k\ge 3$，将不依赖 $d$ 的 $f_0(x)$ 提至对 $d$ 的期望之外，对 $x$ 施 Cauchy–Schwarz 不等式（结合 $\|f_0\|_\infty\le 1$）消去 $f_0$，并将内层期望平方展开为两个独立步长 $d, d'$；作代换 $d = d' + h_1$（再将 $d'$ 记为 $d$）并令 $y=x+d$，得

$$
\begin{aligned}
|\Lambda_k(f_0,\dots,f_{k-1})|^2
  &\le \mathbb{E}_{x,d,h_1}\Bigl[\prod_{j=1}^{k-1} f_j(x+jd+j h_1)\overline{f_j(x+jd)}\Bigr] \\
  &= \mathbb{E}_{h_1}\bigl[\Lambda_{k-1}(\Delta_{h_1} f_1,\dots,\Delta_{(k-1)h_1} f_{k-1})\bigr].
\end{aligned}
$$

由归纳假设，内层绝对值不超过 $\|\Delta_{(k-1)h_1} f_{k-1}\|_{U^{k-2}}$；再对 $h_1$ 施 Hölder 不等式，并利用 $\gcd(|G|,(k-1)!)=1$ 使 $h_1\mapsto (k-1)h_1$ 为 $G$ 上双射，立得

$$
|\Lambda_k|^2
  \le \Bigl(\mathbb{E}_{h_1}\bigl[\|\Delta_{(k-1)h_1} f_{k-1}\|_{U^{k-2}}^{2^{k-2}}\bigr]\Bigr)^{2^{-(k-2)}}
  = \Bigl(\|f_{k-1}\|_{U^{k-1}}^{2^{k-1}}\Bigr)^{2^{-(k-2)}}
  = \|f_{k-1}\|_{U^{k-1}}^2.
$$

在 (2) 的循环群模型中，记 $A$ 的实际密度为 $\delta$，令 $f\coloneqq \mathbf{1}_A - \delta$，展开 $\Lambda_k(\mathbf{1}_A)-\delta^k$ 为 $2^k-1$ 项含至少一个 $f$ 的 $\Lambda_k$ 之和。由 (5.8) 形成“伪随机—结构”二分法：若 $\|f\|_{U^{k-1}}$ 极小，则 $\Lambda_k(\mathbf{1}_A)\approx\delta^k$ 直接保证大量 $k$-AP；若 $\|f\|_{U^{k-1}}$ 显著大于零，**Gowers 逆定理**（$U^3$ 对应二次相位与局部二次型，一般 $U^{k-1}$ 对应 $(k-2)$-步幂零流形上的 nilsequence）保证 $f$ 与某低复杂度高阶结构相关，从而可在长子等差数列上获得密度增量，有限步迭代终止即证 Szemerédi 定理。

对于 (3)，素数在 $[N]$ 中的密度约 $1/\ln N\to 0$，不能直接套用 Szemerédi 定理。Green 与 Tao 引入满足线性形式与关联条件的伪随机覆盖权（majorant）$\nu:[N]\to{\mathbb{R}}_{\ge 0}$（由 Selberg 筛法加权的 $W$-技巧构造），使得适当归一化的素数权函数受 $\nu$ 控制且均值有正的常数下界，再建立相对 Szemerédi 转移原理（将稠密界从均匀测度转移至伪随机权 $\nu$），即得素数中任意长等差数列的存在性。 $\blacksquare$

## 5.2 布尔超立方体 Walsh–Hadamard 展开、噪声稳定性与 KKL 定理

当阿贝尔群特化为 $G=\mathbb{F}_2^n$ 并用乘法编码将定义域写成超立方体 $\{-1,1\}^n$（令 $0\mapsto +1, 1\mapsto -1$）时，特征标化为多线性单项式，离散导数、噪声算子与超压缩在此交汇。

> [!NOTE] 定义 5.12（Walsh–Hadamard 展开、离散导数与坐标影响力）
> 在均匀概率空间 $\{-1,1\}^n$ 上，对每个子集 $S\subseteq[n]$ 定义**Walsh–Hadamard 特征标** $\chi_S(x)\coloneqq\prod_{i\in S} x_i$（$\chi_\emptyset\equiv 1$）。任意实函数 $f:\{-1,1\}^n\to{\mathbb{R}}$ 唯一展开为 $f(x)=\sum_{S\subseteq[n]}\widehat{f}(S)\chi_S(x)$，其中 $\widehat{f}(S)=\mathbb{E}_x[f(x)\chi_S(x)]$。记第 $k$ 层谱权重为 $W^k[f]\coloneqq\sum_{|S|=k}\widehat{f}(S)^2$。
>
> 1. 第 $i$ 个坐标的**离散导数**（discrete derivative）定义为
>
> $$
> D_i f(x) \coloneqq \frac{f(x^{i\mapsto 1}) - f(x^{i\mapsto -1})}{2}
>     = \sum_{S\ni i} \widehat{f}(S)\chi_{S\setminus\{i\}}(x),
> $$
>
>   其中 $x^{i\mapsto b}$ 表示将 $x$ 的第 $i$ 位固定为 $b\in\{-1,1\}$。
> 2. 第 $i$ 个坐标的**影响力**（influence）与**总影响力**定义为
>
> $$
> \begin{aligned}
>     \operatorname{Inf}_i(f) &\coloneqq \mathbb{E}_{x}\bigl[(D_i f(x))^2\bigr] = \sum_{S\ni i} \widehat{f}(S)^2,\\
>     \operatorname{Inf}(f) &\coloneqq \sum_{i=1}^n \operatorname{Inf}_i(f) = \sum_{S\subseteq[n]} |S|\,\widehat{f}(S)^2.
>   \end{aligned} \tag{5.9}
> $$
>
>   当 $f:\{-1,1\}^n\to\{-1,1\}$ 取布尔值时，$|D_i f(x)|=\mathbf{1}_{f(x)\neq f(x^{\oplus i})}$（$x^{\oplus i}$ 为翻转第 $i$ 位），故 $\operatorname{Inf}_i(f)=\mathbb{P}_x[f(x)\neq f(x^{\oplus i})]$ 恰为翻转第 $i$ 位改变输出结果的概率。

由方差公式 $\operatorname{Var}(f)=\mathbb{E}[f^2]-(\mathbb{E}[f])^2=\sum_{S\neq\emptyset}\widehat{f}(S)^2$ 立即得到离散**Poincaré 不等式**：

$$
\operatorname{Var}(f) = \sum_{S\neq\emptyset} \widehat{f}(S)^2
  \le \sum_{S\neq\emptyset} |S|\,\widehat{f}(S)^2 = \operatorname{Inf}(f), \tag{5.10}
$$

从而必存在某个坐标使 $\operatorname{Inf}_i(f)\ge \operatorname{Var}(f)/n$。下文将借助噪声算子与超压缩，把这个平凡下界改进一个对数因子 $\ln n$。

> [!NOTE] 定义 5.13（噪声算子与噪声稳定性）
> 给定相关系数 $\rho\in[-1,1]$ 与 $x\in\{-1,1\}^n$，记 $y\sim N_\rho(x)$ 表示按各坐标独立生成 $y\in\{-1,1\}^n$，使 $\mathbb{P}[y_i=x_i]=\frac{1+\rho}{2}$、$\mathbb{P}[y_i=-x_i]=\frac{1-\rho}{2}$（故 $\mathbb{E}[y_i\mid x]=\rho x_i$）。定义**Bonami–Beckner 噪声算子** $\mathrm{T}_\rho$ 与**噪声稳定性**为
>
> $$
> \begin{aligned}
>   (\mathrm{T}_\rho f)(x) &\coloneqq \mathbb{E}_{y\sim N_\rho(x)}[f(y)]
>     = \sum_{S\subseteq[n]} \rho^{|S|}\widehat{f}(S)\chi_S(x),\\
>   \operatorname{Stab}_\rho(f) &\coloneqq \langle f,\mathrm{T}_\rho f\rangle
>     = \sum_{S\subseteq[n]} \rho^{|S|}\widehat{f}(S)^2.
> \end{aligned} \tag{5.11}
> $$

噪声算子 $\mathrm{T}_\rho$ 显然在 $L^2(\{-1,1\}^n)$ 上自伴，且满足半群性质 $\mathrm{T}_{\rho_1}\mathrm{T}_{\rho_2}=\mathrm{T}_{\rho_1\rho_2}$；高次频率分量以指数速率 $\rho^{|S|}$ 衰减，因而 $\mathrm{T}_\rho f$ 比 $f$ 更加“平滑”，其高阶 $L^4$ 矩可被原函数的低阶 $L^2$ 矩反过来控制。

> [!IMPORTANT] 定理 5.14（Bonami–Beckner $(2,4)$-与 $(4/3,2)$-超压缩定理）
> 对任意函数 $f:\{-1,1\}^n\to{\mathbb{R}}$ 与满足 $|\rho|\le 1/\sqrt{3}$ 的实数 $\rho$，成立
>
> $$
> \|\mathrm{T}_\rho f\|_4 \le \|f\|_2,
>   \qquad
>   \|\mathrm{T}_\rho f\|_2 \le \|f\|_{4/3}. \tag{5.12}
> $$
>
> 特别地，对 $\rho=1/\sqrt{3}$ 有 $\operatorname{Stab}_{1/3}(f) = \|\mathrm{T}_{1/\sqrt{3}} f\|_2^2 \le \|f\|_{4/3}^2$。

**证明.** 先对维数 $n$ 作归纳证明 $(2,4)$-超压缩 $\|\mathrm{T}_\rho f\|_4\le \|f\|_2$。当 $n=0$ 时 $f$ 为常数，两端均为 $|f|$。设结论对 $n-1$ 成立，将 $n$ 元函数按末位坐标拆解为 $f(x)=g(x')+x_n h(x')$，其中 $x'=(x_1,\dots,x_{n-1})$。由定义，

$$
(\mathrm{T}_\rho f)(x) = (\mathrm{T}_\rho g)(x') + \rho x_n (\mathrm{T}_\rho h)(x'),
  \qquad
  \|f\|_2^2 = \|g\|_2^2 + \|h\|_2^2.
$$

先固定 $x'$ 对 $x_n\in\{-1,1\}$ 取四次方期望（$x_n$ 的奇次项消去）：

$$
\mathbb{E}_{x_n}\bigl[(\mathrm{T}_\rho f)^4\bigr]
  = (\mathrm{T}_\rho g)^4 + 6\rho^2 (\mathrm{T}_\rho g)^2(\mathrm{T}_\rho h)^2 + \rho^4 (\mathrm{T}_\rho h)^4.
$$

再对 $x'$ 取期望，并对交叉项应用 Cauchy–Schwarz 不等式 $\mathbb{E}[u^2 v^2]\le \|u\|_4^2 \|v\|_4^2$：

$$
\|\mathrm{T}_\rho f\|_4^4
  \le \|\mathrm{T}_\rho g\|_4^4 + 6\rho^2 \|\mathrm{T}_\rho g\|_4^2\|\mathrm{T}_\rho h\|_4^2 + \rho^4 \|\mathrm{T}_\rho h\|_4^4.
$$

代入归纳假设 $\|\mathrm{T}_\rho g\|_4\le \|g\|_2$、$\|\mathrm{T}_\rho h\|_4\le \|h\|_2$ 以及条件 $\rho^2\le 1/3$（故 $6\rho^2\le 2$ 且 $\rho^4\le 1/9 < 1$），即得

$$
\|\mathrm{T}_\rho f\|_4^4
  \le \|g\|_2^4 + 2\|g\|_2^2\|h\|_2^2 + \|h\|_2^4
  = \bigl(\|g\|_2^2 + \|h\|_2^2\bigr)^2 = \|f\|_2^4,
$$

开四次方即完成 $(2,4)$-超压缩的归纳证明。

下由对偶性推出 $(4/3,2)$-超压缩。若 $\|\mathrm{T}_\rho f\|_2=0$ 则结论平凡；否则利用 $\mathrm{T}_\rho$ 自伴、Hölder 不等式（共轭指标 $4/3$ 与 $4$ 满足 $\frac{3}{4}+\frac{1}{4}=1$）以及刚证得的 $(2,4)$-超压缩（作用于 $\mathrm{T}_\rho f$）：

$$
\|\mathrm{T}_\rho f\|_2^2
  = \langle \mathrm{T}_\rho f,\mathrm{T}_\rho f\rangle
  = \langle f,\mathrm{T}_\rho(\mathrm{T}_\rho f)\rangle
  \le \|f\|_{4/3}\,\|\mathrm{T}_\rho(\mathrm{T}_\rho f)\|_4
  \le \|f\|_{4/3}\,\|\mathrm{T}_\rho f\|_2.
$$

两端同除以 $\|\mathrm{T}_\rho f\|_2>0$，即得 $\|\mathrm{T}_\rho f\|_2\le \|f\|_{4/3}$。最后注意到 $\operatorname{Stab}_{1/3}(f)=\langle f,\mathrm{T}_{1/3}f\rangle=\|\mathrm{T}_{1/\sqrt{3}} f\|_2^2$。 $\blacksquare$

将 $(4/3,2)$-超压缩施加于每个坐标的离散导数 $D_i f$（其取值落在 $\{-1,0,1\}$ 中，支撑测度恰为 $\operatorname{Inf}_i(f)$），即可简短地证明布尔分析的如下核心定理。

> [!IMPORTANT] 定理 5.15（KKL（Kahn–Kalai–Linial）定理）
> 设 $f:\{-1,1\}^n\to\{-1,1\}$（$n\ge 1$）。
>
> 1. **边等周形式**：若 $f$ 非常值，记归一化总影响力 $\widetilde{I}(f)\coloneqq\operatorname{Inf}(f)/\operatorname{Var}(f)\ge 1$，则
>
> $$
> \max_{1\le i\le n} \operatorname{Inf}_i(f) \ge \frac{9}{\widetilde{I}(f)^2}\,9^{-\widetilde{I}(f)}. \tag{5.13}
> $$
> 2. **最大影响力对数下界**：对一切 $n\ge 1$ 与任意布尔函数 $f:\{-1,1\}^n\to\{-1,1\}$，成立
>
> $$
> \max_{1\le i\le n} \operatorname{Inf}_i(f) \ge \frac{1}{4}\operatorname{Var}(f)\,\frac{\ln n}{n}. \tag{5.14}
> $$

**证明.** (1) 对每个 $i\in[n]$，离散导数 $D_i f(x)\in\{-1,0,1\}$ 满足 $|D_i f(x)|^{4/3}=(D_i f(x))^2$，故

$$
\|D_i f\|_{4/3}^2 = \bigl(\mathbb{E}[|D_i f|^{4/3}]\bigr)^{3/2} = \bigl(\mathbb{E}[(D_i f)^2]\bigr)^{3/2} = \operatorname{Inf}_i(f)^{3/2}.
$$

对 $D_i f=\sum_{S\ni i}\widehat{f}(S)\chi_{S\setminus\{i\}}$ 应用定理 5.14 的 $(4/3,2)$-超压缩（$\rho=1/\sqrt{3}$）：

$$
\sum_{S\ni i} 3^{-(|S|-1)}\widehat{f}(S)^2
  = \|\mathrm{T}_{1/\sqrt{3}} D_i f\|_2^2
  \le \|D_i f\|_{4/3}^2 = \operatorname{Inf}_i(f)^{3/2}.
$$

对 $i=1,\dots,n$ 求和，左端每个非空集合 $S$ 恰被计 $|S|\ge 1$ 次：

$$
\sum_{i=1}^n \operatorname{Inf}_i(f)^{3/2}
  \ge \sum_{S\neq\emptyset} |S|\,3^{-(|S|-1)}\widehat{f}(S)^2
  \ge 3\sum_{S\neq\emptyset} 3^{-|S|}\widehat{f}(S)^2.
$$

因 $f$ 非常值，$\operatorname{Var}(f)=\sum_{S\neq\emptyset}\widehat{f}(S)^2>0$，故 $p_S\coloneqq\widehat{f}(S)^2/\operatorname{Var}(f)$ 构成非空子集上的概率分布，其集合大小的期望恰为 $\sum_{S\neq\emptyset}|S|p_S=\operatorname{Inf}(f)/\operatorname{Var}(f)=\widetilde{I}(f)$。对凸函数 $s\mapsto 3^{-s}$ 应用 Jensen 不等式，得

$$
3\sum_{S\neq\emptyset} 3^{-|S|}\widehat{f}(S)^2
  = 3\operatorname{Var}(f)\sum_{S\neq\emptyset} p_S\,3^{-|S|}
  \ge 3\operatorname{Var}(f)\cdot 3^{-\widetilde{I}(f)}.
$$

另一方面，记 $M\coloneqq\max_{1\le i\le n}\operatorname{Inf}_i(f)$，显然有

$$
\sum_{i=1}^n \operatorname{Inf}_i(f)^{3/2}
  \le M^{1/2}\sum_{i=1}^n \operatorname{Inf}_i(f)
  = M^{1/2}\operatorname{Var}(f)\,\widetilde{I}(f).
$$

联立两界并消去 $\operatorname{Var}(f)>0$，得 $M^{1/2}\widetilde{I}(f)\ge 3\cdot 3^{-\widetilde{I}(f)}$，平方即得 (5.13)。

(2) 若 $f$ 为常值函数或 $n=1$，右端为 $0$，不等式平凡成立。下设 $n\ge 2$ 且 $f$ 非常值，分两种情形：

- 若 $\widetilde{I}(f)\ge \frac{1}{4}\ln n$，则 $\operatorname{Inf}(f)=\operatorname{Var}(f)\widetilde{I}(f)\ge \frac{1}{4}\operatorname{Var}(f)\ln n$，由平均值原理即有 $M\ge \operatorname{Inf}(f)/n\ge \frac{1}{4}\operatorname{Var}(f)\frac{\ln n}{n}$。
- 若 $\widetilde{I}(f) < \frac{1}{4}\ln n$（由 $\widetilde{I}(f)\ge 1$ 可见此时必有 $\ln n > 4$），利用 $t\mapsto \frac{9}{t^2}9^{-t}$ 在 $(0,\infty)$ 上严格递减，代入 (5.13) 得

$$
M \ge \frac{9}{(\frac{1}{4}\ln n)^2}\,9^{-\frac{1}{4}\ln n}
      = \frac{144\, n^{\alpha}}{(\ln n)^3}\cdot \frac{\ln n}{n},
      \qquad \alpha \coloneqq 1 - \frac{\ln 3}{2}.
$$

  因 $e^{1.1}>3$ 故 $\alpha > 1 - 0.55 = 0.45$。令 $u\coloneqq\alpha\ln n>0$，由 Taylor 展开 $e^u > u^3/6$ 得 $\frac{n^\alpha}{(\ln n)^3}=\frac{\alpha^3 e^u}{u^3}>\frac{(0.45)^3}{6}>0.015$，于是 $144\,n^\alpha/(\ln n)^3 > 2.16 > \frac{1}{4}\ge \frac{1}{4}\operatorname{Var}(f)$，(5.14) 亦成立。 $\blacksquare$

KKL 定理的下界在阶数上是否还能继续提高？答案是否定的：下面的部落函数在保持近似平衡（$\operatorname{Var}(f)\approx 1$）的同时，将每个坐标的影响力均匀压低到了 $\Theta(\frac{\ln n}{n})$。

#### 例 5.16（部落函数（Tribes）达到 KKL 下界阶数与典型布尔函数对照）

将 $n=sw$ 名选民划分为 $s$ 个互不相交、各含 $w$ 人的“部落”，约定 $-1$ 表示赞成（真）、$+1$ 表示反对（假），定义**部落函数** $\mathrm{Tribes}_{w,s}:\{-1,1\}^{sw}\to\{-1,1\}$ 为析取范式：当且仅当至少有一个部落全员投 $-1$ 时输出 $-1$。在均匀随机投票下，单个部落全员投 $-1$ 的概率为 $2^{-w}$，故

$$
\mathbb{P}\bigl[\mathrm{Tribes}_{w,s}(x)=+1\bigr] = \bigl(1 - 2^{-w}\bigr)^s.
$$

选取 $s=s_w$ 为使 $(1-2^{-w})^s\ge 1/2$ 的最大整数，则 $s=\ln 2\cdot 2^w - O(1)$，从而 $n=sw = \ln 2\cdot w 2^w - O(w)$，反解得 $w = \log_2 n - \log_2\ln n + o(1)$ 且 $2^w = \frac{n}{\ln n}(1+o(1))$，此时函数几乎无偏（$\operatorname{Var}=1-O((\frac{\ln n}{n})^2)$）。第 $i$ 名选民起关键作用当且仅当其所在部落其余 $w-1$ 人均投 $-1$、且其余 $s-1$ 个部落皆未全员投 $-1$，因而

$$
\operatorname{Inf}_i(\mathrm{Tribes}_{w,s})
  = 2^{-(w-1)}(1-2^{-w})^{s-1}
  = \frac{2}{2^w-1}\,\mathbb{P}[\mathrm{Tribes}_{w,s}=+1]
  = \frac{\ln n}{n}\bigl(1\pm o(1)\bigr).
$$

这表明 (5.14) 中的 $\frac{\ln n}{n}$ 因子对平衡布尔函数而言在常数因子内最优。与另外三类基准函数对比如下：

- **独裁函数** $\mathrm{Dict}_n(x)=x_1$：$\operatorname{Inf}_1=1$，其余为 $0$，$\operatorname{Inf}=1$，$\operatorname{Stab}_\rho=\rho$；
- **多数函数** $\mathrm{Maj}_n(x)=\operatorname{sgn}(\sum_{i=1}^n x_i)$（$n$ 奇）：对称且每坐标影响力为 $2^{-(n-1)}\binom{n-1}{(n-1)/2}\sim\sqrt{\frac{2}{\pi n}}$，总影响力 $\Theta(\sqrt{n})$，远大于部落函数的 $\Theta(\ln n)$；
- **奇偶函数** $\mathrm{Parity}_n(x)=\prod_{i=1}^n x_i$：每坐标影响力均为 $1$，总影响力达极大值 $n$，但噪声稳定性 $\operatorname{Stab}_\rho=\rho^n$ 随维数呈指数衰减。

## 5.3 性质检测、BLR 线性测试、图性质测试与 Arrow 不可能定理

在海量输入场景下，通读整张长为 $2^n$ 的真值表或 $n^2$ 阶邻接矩阵代价不可承受。性质检测理论考察：仅用与输入规模无关（仅依赖容差 $\varepsilon$）的随机查询次数，能否高概率区分“满足性质 $\mathcal{P}$”与“远离 $\mathcal{P}$”两类对象？

> [!NOTE] 定义 5.17（归一化距离与性质检测器）
> 设 $\Omega$ 为有限域上的函数或离散对象空间，$\operatorname{dist}(f,g)\in[0,1]$ 为归一化 Hamming 距离（对布尔函数即 $\mathbb{P}_x[f(x)\neq g(x)]$）。给定性质 $\mathcal{P}\subseteq\Omega$，称 $f\in\Omega$ 距 $\mathcal{P}$ 至少 $\varepsilon$-远（$\varepsilon$-far），若 $\operatorname{dist}(f,\mathcal{P})\coloneqq\min_{g\in\mathcal{P}}\operatorname{dist}(f,g)\ge\varepsilon$。称随机查询算法 $\mathcal{T}$ 为 $\mathcal{P}$ 的**$(q,\varepsilon)$-性质检测器**，若 $\mathcal{T}$ 对输入 $f$ 至多作 $q$ 次黑盒查询，并满足：
>
> 1. **完备性**：若 $f\in\mathcal{P}$，则 $\mathbb{P}[\mathcal{T}^f\text{ 接受}]\ge 2/3$（若恒等于 $1$ 则称单边误差检测器）；
> 2. **可靠性**：若 $\operatorname{dist}(f,\mathcal{P})\ge\varepsilon$，则 $\mathbb{P}[\mathcal{T}^f\text{ 拒绝}]\ge 2/3$。

布尔函数 Fourier 分析最经典的应用，是线性性质（全体群特征标集合 $\mathcal{L}=\{\chi_S : S\subseteq[n]\}$）的单边误差检测器，每轮只需查询 $3$ 次。

> [!IMPORTANT] 定理 5.18（BLR（Blum–Luby–Rubinfeld）线性测试）
> 对黑盒函数 $f:\mathbb{F}_2^n\to\{-1,1\}$，单轮 **BLR 测试**独立均匀抽取 $x,y\in\mathbb{F}_2^n$，查询 $f(x), f(y), f(x+y)$，并在 $f(x)f(y)=f(x+y)$ 时接受、否则拒绝。记单轮拒绝概率为 $\delta\coloneqq\mathbb{P}_{x,y}[f(x)f(y)\neq f(x+y)]$。则：
>
> 1. **精确谱恒等式**：$1 - 2\delta = \mathbb{E}_{x,y}[f(x)f(y)f(x+y)] = \sum_{S\subseteq[n]} \widehat{f}(S)^3$。
> 2. **完备性**：若 $f\in\mathcal{L}$，则 $\delta=0$（测试以概率 $1$ 接受）。
> 3. **可靠性**：存在 $S\subseteq[n]$ 使得 $\operatorname{dist}(f,\chi_S)\le\delta$。因而独立重复 $r=\lceil\varepsilon^{-1}\ln(1/\eta)\rceil$ 轮并全通过才接受，仅需 $3r$ 次查询（与 $n$ 无关）即能以至少 $1-\eta$ 的概率拒绝一切距 $\mathcal{L}$ 至少 $\varepsilon$-远的函数。

**证明.** (1) 由于 $f(x)f(y)f(x+y)\in\{-1,1\}$ 且等于 $1$ 当且仅当测试接受，其期望恰为 $(1-\delta)-\delta=1-2\delta$。将三个因子作 Walsh–Hadamard 展开并利用群同态性质 $\chi_U(x+y)=\chi_U(x)\chi_U(y)$：

$$
\begin{aligned}
\mathbb{E}_{x,y}\bigl[f(x)f(y)f(x+y)\bigr]
  &= \sum_{S,T,U\subseteq[n]} \widehat{f}(S)\widehat{f}(T)\widehat{f}(U)\,
     \mathbb{E}_x\bigl[\chi_S(x)\chi_U(x)\bigr]\,\mathbb{E}_y\bigl[\chi_T(y)\chi_U(y)\bigr] \\
  &= \sum_{S\subseteq[n]} \widehat{f}(S)^3,
\end{aligned}
$$

其中最后一步由特征标标准正交性消去所有非 $S=T=U$ 项。

(2) 若 $f=\chi_S$，对一切 $x,y\in\mathbb{F}_2^n$ 均有 $\chi_S(x)\chi_S(y)=\chi_S(x+y)$，故 $\delta=0$。

(3) 由 Parseval 恒等式 $\sum_S \widehat{f}(S)^2=\mathbb{E}[f^2]=1$，有

$$
1 - 2\delta = \sum_{S\subseteq[n]} \widehat{f}(S)^3
  \le \Bigl(\max_{S\subseteq[n]}\widehat{f}(S)\Bigr)\sum_{S\subseteq[n]} \widehat{f}(S)^2
  = \max_{S\subseteq[n]}\widehat{f}(S).
$$

取达到最大值的 $S^*$。注意到 $f(x)\chi_{S^*}(x)=1-2\cdot\mathbf{1}_{f(x)\neq\chi_{S^*}(x)}$，两边取期望得 $\widehat{f}(S^*)=1-2\operatorname{dist}(f,\chi_{S^*})$。代入上式立得 $1-2\delta\le 1-2\operatorname{dist}(f,\chi_{S^*})$，即 $\operatorname{dist}(f,\chi_{S^*})\le\delta$。若 $\operatorname{dist}(f,\mathcal{L})\ge\varepsilon$，则必有 $\delta\ge\varepsilon$，独立重复 $r$ 轮均误收的概率至多 $(1-\varepsilon)^r\le e^{-\varepsilon r}\le\eta$。 $\blacksquare$

若不仅要检测接近性，还希望在任意指定点 $x$ 处高概率恢复最接近的线性函数值 $\chi_{S^*}(x)$，只需随机抽取 $y\in\mathbb{F}_2^n$ 并输出 $f(y)f(x+y)$：当 $\operatorname{dist}(f,\chi_{S^*})<1/4$ 时，单次自校正误差至多 $2\operatorname{dist}(f,\chi_{S^*})<1/2$，这构成现代概率可检验证明（第 14 章）局部解码的雏形。类似思想推广到稠密图模型后，与第 3 章的正则性理论直接交汇。

> [!IMPORTANT] 命题 5.19（稠密图模型中的无三角形性质检测）
> 在稠密图邻接矩阵查询模型下，称 $n$ 顶点简单图 $G$ 距“无三角形”性质至少 $\varepsilon$-远，若至少须删去 $\varepsilon\binom{n}{2}$ 条边才能消除全部三角形。结合第 3 章的三角形移除引理（对任意 $\varepsilon>0$，存在仅依赖 $\varepsilon$ 的 $\delta(\varepsilon)>0$，使得任何 $\varepsilon$-远于无三角形的图至少含 $\delta(\varepsilon)\binom{n}{3}$ 个三角形），重复抽取 $r=\lceil\delta(\varepsilon)^{-1}\ln 3\rceil$ 组独立均匀的 $3$-顶点子集并查询其 $3$ 条边，一旦发现三角形即拒绝，便构成查询复杂度 $3r=O(\delta(\varepsilon)^{-1})$（与顶点数 $n$ 无关）的单边误差性质检测器。

**证明.** 若 $G$ 无三角形，任何抽样都不可能见三角形，故接受概率恒为 $1$。若 $G$ 距无三角形至少 $\varepsilon$-远，由三角形移除引理，单次均匀抽取无序三元组命中三角形的概率至少为 $\delta(\varepsilon)$，因此 $r$ 次独立重复全部落空的概率至多 $(1-\delta(\varepsilon))^r\le e^{-\delta(\varepsilon)r}\le 1/3$，拒绝概率至少 $2/3$。 $\blacksquare$

值得注意的是，虽然命题 5.19 的查询次数与 $n$ 无关，它对 $\varepsilon$ 的依赖却与 BLR 的 $O(1/\varepsilon)$ 截然不同：利用整数集中 Behrend 构造的高密度无 $3$-AP 子集（大小 $N\exp(-c\sqrt{\ln N})$）可编码出三部图，使每条边仅属唯一三角形却距无三角形 $\varepsilon$-远。对顶点作随机重标号后，单边误差检测器必须实际发现一个三角形才能拒绝。查询 $q$ 条边至多涉及 $2q$ 个顶点，按首次访问次序揭示这些顶点时，它们的原标号相当于均匀无放回抽样。由并界，命中三角形的概率至多为 $\binom{2q}{3}$ 乘以三角形密度。由此得到无三角形单边误差检测器的查询复杂度下界，超越一切 $\operatorname{poly}(1/\varepsilon)$（达 $\varepsilon^{-\Omega(\log(1/\varepsilon))}$）。这一非多项式障碍与第 5.1 节的 $3$-AP 极值问题遥相呼应。

除了线性性与稠密图性质，性质检测的另外两类核心范式分别是布尔函数**单调性检测**（monotonicity testing）与离散概率分布的**亚线性样本检测**（sublinear distribution testing）。

> [!IMPORTANT] 定理 5.20（布尔超立方体单调性边检测器）
> 在偏序布尔超立方体 $\{0,1\}^n$（$x\preceq y\iff \forall i,\, x_i\le y_i$）上，称 $f:\{0,1\}^n\to\{0,1\}$ 为**单调函数**（记全体单调函数族为 $\mathcal{M}$），若 $x\preceq y\Rightarrow f(x)\le f(y)$。称一条方向 $i$ 的有向边 $(x,x^{\oplus i})$（$x_i=0$）为 $f$ 的**违例边**，若 $f(x)=1$ 且 $f(x^{\oplus i})=0$，记全部违例边集合为 $V(f)$。则：
>
> 1. **违例边下界**：对任意布尔函数 $f$，违例边占比满足
>
> $$
> \frac{|V(f)|}{n\,2^{n-1}} \ge \frac{\operatorname{dist}(f,\mathcal{M})}{n}. \tag{5.15}
> $$
> 2. **单边边检测器**：独立均匀抽取 $r=\lceil \frac{n}{\varepsilon}\ln 3\rceil$ 条超立方体边并检查是否违例，即可在 $O(n/\varepsilon)$ 次查询内以单边误差检测单调性。

**证明.** 对每个坐标 $i\in[n]$，定义**坐标排序算子**（switch operator）$S_i$：在每条 $i$-方向边 $(x,x^{\oplus i})$（$x_i=0$）上，若 $f(x)=1$ 且 $f(x^{\oplus i})=0$ 则交换两端取值（置为 $0$ 与 $1$），否则保持不变。记 $V_j(h)$ 为函数 $h$ 沿方向 $j$ 的违例边集合。

**关键性质（$S_i$ 不增加任何其他方向的违例边数）**：任取 $j\neq i$，将超立方体按 $(i,j)$ 二维平面划分为 $2^{n-2}$ 个互不相交的正方形，每个正方形含两条 $i$-边 $(a,b)$（在 $x_j=0$ 侧）与 $(c,d)$（在 $x_j=1$ 侧），$a,b,c,d\in\{0,1\}$。施加 $S_i$ 后两条 $i$-边变为 $(\min(a,b),\max(a,b))$ 与 $(\min(c,d),\max(c,d))$。逐一核对 $\{0,1\}^4$ 可验证恒成立

$$
\mathbf{1}_{\min(a,b)>\min(c,d)} + \mathbf{1}_{\max(a,b)>\max(c,d)}
  \le \mathbf{1}_{a>c} + \mathbf{1}_{b>d}
$$

（事实上，若左端为 $2$ 则必有 $a=b=1$ 且 $c=d=0$，右端亦为 $2$；若左端至少为 $1$，要么 $a=b=1$ 且 $\min(c,d)=0$，要么 $c=d=0$ 且 $\max(a,b)=1$，两种情形下右端均至少为 $1$）。对全部 $2^{n-2}$ 个正方形求和，立得 $|V_j(S_i h)|\le |V_j(h)|$；特别地，已单调的方向（$|V_j(h)|=0$）在 $S_i$ 下仍保持单调。

令 $f_0\coloneqq f$ 并依次定义 $f_i\coloneqq S_i f_{i-1}$（$i=1,\dots,n$）。由归纳，最终函数 $g\coloneqq f_n$ 在全部 $n$ 个方向上皆无违例边，故 $g\in\mathcal{M}$。第 $i$ 步 $S_i$ 至多翻转 $2|V_i(f_{i-1})|$ 个顶点的值，且由上述单调性有 $|V_i(f_{i-1})|\le |V_i(f_{i-2})|\le\dots\le |V_i(f)|$。按 Hamming 距离三角不等式求和：

$$
2^n\,\operatorname{dist}(f,\mathcal{M}) \le 2^n\,\operatorname{dist}(f,g)
  \le \sum_{i=1}^n 2|V_i(f_{i-1})|
  \le 2\sum_{i=1}^n |V_i(f)| = 2|V(f)|.
$$

两端同除以 $n 2^n$ 即得 (5.15)。若 $\operatorname{dist}(f,\mathcal{M})\ge\varepsilon$，单次随机抽边拒绝概率至少为 $\varepsilon/n$，重复 $r=\lceil\frac{n}{\varepsilon}\ln 3\rceil$ 轮误收概率至多 $(1-\varepsilon/n)^r\le 1/3$。 $\blacksquare$

若将单步边测试推广为沿有向随机游走检查跨多层端点对 $(x,y)$（$x\prec y$），借助有向等周不等式（Khot–Minzer–Safra）可将非自适应单调性检测查询复杂度进一步优化至 $\widetilde{O}(\sqrt{n}/\varepsilon^2)$，在多对数因子内匹配已知的 $\Omega(\sqrt{n})$ 非自适应下界。

在分布性质检测中，算法无法按索引查询概率质量函数 $p(x)$，仅能从未知分布 $p$ 上独立抽取样本。借助生日悖论与碰撞计数，区分均匀分布只需远小于论域大小 $n$ 的 $\Theta(\sqrt{n}/\varepsilon^2)$ 样本。

> [!IMPORTANT] 定理 5.21（亚线性分布均匀性与同一性检测（碰撞计数法））
> 设 $p$ 为有限集 $[n]$ 上的未知概率分布，$U_n$ 为 $[n]$ 上的均匀分布，总变差距离为 $\|p-U_n\|_{\mathrm{TV}}\coloneqq\frac{1}{2}\|p-U_n\|_1$。从 $p$ 独立抽取 $m$ 个样本 $X_1,\dots,X_m$，构造经验碰撞率统计量
>
> $$
> \widehat{C} \coloneqq \frac{1}{\binom{m}{2}} \sum_{1\le i<j\le m} \mathbf{1}_{X_i = X_j}, \tag{5.16}
> $$
>
> 并设判别阈值 $\tau\coloneqq \frac{1}{n}+\frac{2\varepsilon^2}{n}$：若 $\widehat{C}\le\tau$ 则输出“均匀”，否则输出“远离均匀”。则存在绝对常数 $C_0$（例如 $C_0=64$），只要样本量满足 $m\ge C_0\frac{\sqrt{n}}{\varepsilon^2}$（$0<\varepsilon\le 1/2$），该检测器即可同时以至少 $2/3$ 的概率接受 $p=U_n$、拒绝一切满足 $\|p-U_n\|_{\mathrm{TV}}\ge\varepsilon$ 的分布。

**证明.** 直接计算期望：对任意 $i<j$，有 $\mathbb{E}[\mathbf{1}_{X_i=X_j}]=\sum_{x=1}^n p_x^2 = \|p\|_2^2$，故 $\mathbb{E}[\widehat{C}]=\|p\|_2^2$。令偏差向量 $\delta\coloneqq p - U_n$（满足 $\sum_x\delta_x=0$），记 $\gamma\coloneqq\|\delta\|_2^2$，则

$$
\|p\|_2^2 = \sum_{x=1}^n \left(\frac{1}{n}+\delta_x\right)^2 = \frac{1}{n} + \gamma.
$$

当 $p=U_n$ 时，$\gamma=0$；当 $\|p-U_n\|_{\mathrm{TV}}\ge\varepsilon$ 时，由 Cauchy–Schwarz 不等式得

$$
\gamma = \|\delta\|_2^2 \ge \frac{\|\delta\|_1^2}{n}
  = \frac{4\|p-U_n\|_{\mathrm{TV}}^2}{n} \ge \frac{4\varepsilon^2}{n}.
$$

下面精确估计方差 $\operatorname{Var}(\widehat{C})$。记 $Z_{ij}\coloneqq\mathbf{1}_{X_i=X_j}$：两下标对 $\{i,j\}$ 与 $\{k,\ell\}$ 不相交时相互独立（协方差为 $0$）；重合时（共 $\binom{m}{2}$ 项）方差为 $\|p\|_2^2(1-\|p\|_2^2)\le \|p\|_2^2$；恰共享 $1$ 个下标时（共 $m(m-1)(m-2)$ 个有序对），协方差为 $\mathbb{E}[Z_{ij}Z_{ik}]-\mathbb{E}[Z_{ij}]\mathbb{E}[Z_{ik}]=\|p\|_3^3 - \|p\|_2^4$。由此得

$$
\operatorname{Var}(\widehat{C})
  \le \frac{1}{\binom{m}{2}}\|p\|_2^2
    + \frac{m(m-1)(m-2)}{\binom{m}{2}^2}\bigl(\|p\|_3^3 - \|p\|_2^4\bigr)
  \le \frac{2}{m(m-1)}\|p\|_2^2 + \frac{4}{m}\bigl(\|p\|_3^3 - \|p\|_2^4\bigr).
$$

将 $p_x=\frac{1}{n}+\delta_x$ 代入三次项展开（利用 $\sum_x\delta_x=0$ 与 $\|\delta\|_3\le\|\delta\|_2=\gamma^{1/2}$）：

$$
\begin{aligned}
\|p\|_3^3 - \|p\|_2^4
  &= \sum_{x=1}^n\left(\frac{1}{n^3}+\frac{3\delta_x}{n^2}+\frac{3\delta_x^2}{n}+\delta_x^3\right)
     - \left(\frac{1}{n}+\gamma\right)^2 \\
  &= \frac{\gamma}{n} + \sum_{x=1}^n\delta_x^3 - \gamma^2
   \le \frac{\gamma}{n} + \gamma^{3/2}.
\end{aligned}
$$

现分两种情形应用 Chebyshev 不等式：

- **情形一（$p=U_n$，$\gamma=0$）**：$\|p\|_3^3-\|p\|_2^4=0$，故 $\operatorname{Var}(\widehat{C})\le \frac{2}{m(m-1)n}$。误拒概率为

$$
\mathbb{P}[\widehat{C}>\tau] \le \frac{\operatorname{Var}(\widehat{C})}{(2\varepsilon^2/n)^2}
    \le \frac{n}{2m(m-1)\varepsilon^4},
$$

  当 $m\ge 16\sqrt{n}/\varepsilon^2$ 时该值严格小于 $1/3$。
- **情形二（$\|p-U_n\|_{\mathrm{TV}}\ge\varepsilon$，故 $\gamma\ge 4\varepsilon^2/n$）**：均值与阈值之差满足 $\mathbb{E}[\widehat{C}]-\tau = \gamma-\frac{2\varepsilon^2}{n}\ge \frac{\gamma}{2}$。代入方差界得

$$
\frac{\operatorname{Var}(\widehat{C})}{(\gamma/2)^2}
    \le \frac{8}{m(m-1)n\gamma^2} + \frac{8}{m(m-1)\gamma}
      + \frac{16}{mn\gamma} + \frac{16}{m\sqrt{\gamma}}.
$$

  将 $\gamma\ge 4\varepsilon^2/n$（以及 $n\ge 1, \varepsilon\le 1/2$）代入四项，依次受控于 $\frac{n}{2m(m-1)\varepsilon^4}$、$\frac{2n}{m(m-1)\varepsilon^2}$、$\frac{4}{m\varepsilon^2}$ 与 $\frac{8\sqrt{n}}{m\varepsilon}$；当 $m\ge 64\sqrt{n}/\varepsilon^2$ 时，四项之和严格小于 $1/3$，故误收概率 $\mathbb{P}[\widehat{C}\le\tau]\le 1/3$。 $\blacksquare$

> **注 5.22（同一性检测归约与 $\Omega(\sqrt{n}/\varepsilon^2)$ 匹配下界）**：
上述 $O(\sqrt{n}/\varepsilon^2)$ 样本界在常数因子内是最优的：取随机配对扰动族 $p_\sigma(2j-1)=\frac{1+2\varepsilon\sigma_j}{n}$、$p_\sigma(2j)=\frac{1-2\varepsilon\sigma_j}{n}$（$\sigma\in\{-1,1\}^{n/2}$ 均匀随机），在单次采样不发生碰撞的桶上混合分布与 $U_n$ 不可区分，利用卷七第 6 章的 Le Cam 混合下界（$\chi^2$ 散度计算）可证任何均匀性检测器至少需要 $\Omega(\sqrt{n}/\varepsilon^2)$ 个样本。此外，对于给定已知参考分布 $q$ 的**同一性检测**（区分 $p=q$ 与 $\|p-q\|_{\mathrm{TV}}\ge\varepsilon$），可通过 Diakonikolas–Kane 扁平化归约为 $L_2$ 同一性检测：将每个元素 $i\in[n]$ 分裂为 $a_i\coloneqq\max(1,\lceil n q_i\rceil)$ 个等权子桶，把来自 $p$ 的样本 $i$ 等概率随机落入其 $a_i$ 个子桶之一，得到扩充域大小 $M=\sum_{i=1}^n a_i\le 2n$ 上的分布 $p',q'$。此变换严格保持总变差距离 $\|p'-q'\|_{\mathrm{TV}}=\|p-q\|_{\mathrm{TV}}$，同时使每个子桶满足 $q'_b\le 1/n$，从而 $\|q'\|_2^2=\sum_i q_i^2/a_i\le 1/n$。尽管分裂后的 $q'$ 一般并非均匀分布，但由 Cauchy–Schwarz 不等式，若 $\|p-q\|_{\mathrm{TV}}\ge\varepsilon$ 则 $\|p'-q'\|_2^2\ge 4\varepsilon^2/M\ge 2\varepsilon^2/n$；借助碰撞统计量与已知向量 $q'$ 直接构造 $\|p'-q'\|_2^2=\|p'\|_2^2-2\langle p',q'\rangle+\|q'\|_2^2$ 的无偏估计，利用 $\|q'\|_2^2\le 1/n$ 作与定理 5.21 相同的方差分析即可在 $O(\sqrt{n}/\varepsilon^2)$ 个样本内完成判别。若改为黑盒归约至均匀性检测，则需按 Goldreich 粒度化方案在常权重均匀混合后对各桶作依赖概率 $q_i$ 的非均匀过滤与舍入，将 $q$ 精确化为均匀分布并使总变差距离按常数因子收缩，同样给出紧致的 $\Theta(\sqrt{n}/\varepsilon^2)$ 样本复杂度。

作为本章的主要应用之一，我们用第 5.2 节的噪声稳定性公式 $\operatorname{Stab}_{-1/3}(f)$ 完整证明社会选择理论中的 Arrow 不可能定理。

> [!IMPORTANT] 定理 5.23（Arrow 不可能定理（Fourier 证法））
> 设有 $n$ 名选民与 $3$ 个候选选项 $\{a,b,c\}$。每名选民独立提交 $\{a,b,c\}$ 上的严格全序，社会选择规则将选民偏好组合映为 $\{a,b,c\}$ 上的一个严格全序，并满足：
>
> 1. **全体一致**（Unanimity）：若全体选民均排 $u\succ v$，则社会必排 $u\succ v$；
> 2. **无关选项独立性**（IIA）：社会对任意两项 $u,v$ 的先后次序，仅取决于每位选民对 $u,v$ 的相对排序。
>
> 则该规则必为**独裁规则**：存在唯一固定选民 $k\in[n]$，使得社会排序恒等于第 $k$ 名选民的个人排序。

**证明.** **第一步（六条两两规则归约为同一奇布尔函数）**：由 IIA，对每对有序相异选项 $(u,v)$ 存在布尔函数 $F_{uv}:2^{[n]}\to\{0,1\}$，使社会排 $u\succ v$ 当且仅当 $F_{uv}(S)=1$（$S$ 为排 $u\succ v$ 的选民集合）。任取 $S\subseteq[n]$ 及 $\{a,b,c\}$ 的任意排列 $(u,v,w)$，构造选民配置：$S$ 中选民皆排 $u\succ v\succ w$，$S^c$ 中选民皆排 $v\succ w\succ u$。此时全体选民均排 $v\succ w$，由全体一致社会必排 $v\succ w$；而支持 $u\succ v$ 与支持 $u\succ w$ 的选民集同为 $S$。若 $F_{uv}(S)=1$，则社会排 $u\succ v$ 且 $v\succ w$，传递性迫使社会排 $u\succ w$，故 $F_{uw}(S)=1$。互换 $v,w$ 得反向蕴含，即 $F_{uv}=F_{uw}$。对称地，令 $S$ 排 $w\succ u\succ v$、$S^c$ 排 $v\succ w\succ u$（全体排 $w\succ u$），传递性推出 $F_{uv}=F_{wv}$。由此六条函数两两连通，全部相等：记为同一函数 $F$。用 $x\in\{-1,1\}^n$ 编码偏好（$x_i=+1$ 表示选民 $i$ 排 $u\succ v$），定义 $f:\{-1,1\}^n\to\{-1,1\}$ 使 $f(x)=2F(\{i:x_i=1\})-1$。因社会排序反对称（$v\succ u$ 当且仅当非 $u\succ v$），有 $F_{vu}(S^c)=1-F_{uv}(S)$，结合 $F_{vu}=F_{uv}=F$ 立得 $f(-x)=-f(x)$（$f$ 为奇函数），且全体一致给出 $f(1,\dots,1)=1$。

**第二步（随机排序与 $\operatorname{Stab}_{-1/3}(f)$ 恒等式）**：令 $n$ 名选民各自独立均匀地从 $6$ 种严格全序中抽取个人排序。记 $(a,b),(b,c),(c,a)$ 的选民偏好向量分别为 $X,Y,Z\in\{-1,1\}^n$。对每个坐标 $i$，三元组 $(X_i,Y_i,Z_i)$ 均匀分布于去掉全同循环 $(1,1,1)$ 与 $(-1,-1,-1)$ 后的 $6$ 个顶点上。直接核对全部 $6$ 种配置可见：$X_i,Y_i,Z_i$ 各自边缘均匀于 $\{-1,1\}$，且 $\mathbb{E}[X_i Y_i]=\frac{2\cdot 1+4\cdot(-1)}{6}=-\frac{1}{3}$。因而对任意 $S,T\subseteq[n]$，坐标独立性给出

$$
\mathbb{E}\bigl[\chi_S(X)\chi_T(Y)\bigr]
  = \begin{cases} (-1/3)^{|S|}, & S=T,\\ 0, & S\neq T. \end{cases}
$$

代入 $f$ 的 Walsh–Hadamard 展开，得 $\mathbb{E}[f(X)f(Y)]=\sum_S (-1/3)^{|S|}\widehat{f}(S)^2=\operatorname{Stab}_{-1/3}(f)$；同理 $\mathbb{E}[f(Y)f(Z)]=\mathbb{E}[f(Z)f(X)]=\operatorname{Stab}_{-1/3}(f)$。

**第三步（无环传递性迫使谱全聚于一次层）**：由于社会输出 $(f(X),f(Y),f(Z))\in\{-1,1\}^3$ 亦必须满足传递性（永不取 $(1,1,1)$ 或 $(-1,-1,-1)$），三个符号必为两同异一，故逐点恒有

$$
f(X)f(Y) + f(Y)f(Z) + f(Z)f(X) \equiv -1.
$$

两端取期望得 $3\operatorname{Stab}_{-1/3}(f)=-1$，即

$$
\sum_{S\subseteq[n]} \left(-\frac{1}{3}\right)^{|S|}\widehat{f}(S)^2 = -\frac{1}{3}. \tag{5.17}
$$

因 $f(-x)=-f(x)$，对所有偶数阶 $S$ 有 $\widehat{f}(S)=\mathbb{E}[f(-x)\chi_S(-x)]=(-1)^{1+|S|}\widehat{f}(S)=-\widehat{f}(S)=0$。对所有奇数 $|S|$，权重 $(-1/3)^{|S|}=-(1/3)^{|S|}$ 在 $|S|=1$ 时等于 $-1/3$，而在 $|S|\ge 3$ 时严格大于 $-1/3$（至少为 $-1/27$）。结合 Parseval 恒等式 $\sum_{|S|\text{ 奇}}\widehat{f}(S)^2=1$，(5.17) 等号成立当且仅当所有 $|S|\ge 3$ 的系数皆为零，即 $f(x)=\sum_{i=1}^n a_i x_i$ 且 $\sum_{i=1}^n a_i^2=1$。最后展开恒等式 $1=f(x)^2=\sum_i a_i^2 + 2\sum_{i<j} a_i a_j x_i x_j$，由特征标线性无关性得 $a_i a_j=0$（$\forall i\neq j$），故仅存唯一非零项 $a_k=\pm 1$；全体一致 $f(1,\dots,1)=1$ 迫使 $a_k=1$，即 $f(x)=x_k$。 $\blacksquare$

#### 例 5.24（定量 Condorcet 悖论与三人多数决循环概率）

将定理 5.23 证明中的三乘积和记作 $R\coloneqq f(X)f(Y)+f(Y)f(Z)+f(Z)f(X)$：当输出无环时 $R=-1$，出现 Condorcet 循环（$a\succ b\succ c\succ a$ 或反向）时 $R=3$。于是 $\mathbb{E}[R]=4\mathbb{P}[\text{循环}]-1$，立得定量公式

$$
\mathbb{P}[\text{Condorcet 循环}] = \frac{1 + 3\operatorname{Stab}_{-1/3}(f)}{4}.
$$

对三人多数决 $\mathrm{Maj}_3(x)=\frac{1}{2}(x_1+x_2+x_3-x_1x_2x_3)$，有 $W^1[\mathrm{Maj}_3]=3/4$、$W^3[\mathrm{Maj}_3]=1/4$，从而 $\operatorname{Stab}_{-1/3}(\mathrm{Maj}_3)=\frac{3}{4}(-\frac{1}{3})+\frac{1}{4}(-\frac{1}{27})=-\frac{7}{27}$，代入得 $\mathbb{P}[\text{循环}]=\frac{1-7/9}{4}=\frac{1}{18}$。直接计数 $6^3=216$ 种选民配置：唯有 $(abc,bca,cab)$ 的 $6$ 种排列与 $(acb,cba,bac)$ 的 $6$ 种排列产生循环，恰为 $12/216=1/18$，与谱公式完全一致。

> [!WARNING] 两类高频结构陷阱：仿射偏移与非平移不变模式
> 1. **混淆线性特征标与仿射布尔函数**：负特征标 $f=-\chi_S$（含 $S=\emptyset$ 时的常值函数 $-1$）对应 $\mathbb{F}_2$ 上的仿射函数。对任意 $x,y$ 均有 $f(x)f(y)=\chi_S(x+y)=-f(x+y)$，故 BLR 线性测试的拒绝概率高达 $\delta=1$，而其所有 $\widehat{f}(S)\le 0$ 恰印证 $1-2\delta=-1=\sum_S \widehat{f}(S)^3$。若欲测试仿射性（允许常数偏置），须改用 $4$-查询测试 $f(x)f(y)f(z)=f(x+y+z)$。
> 2. **在非平移不变模式上套用 Roth 密度增量**：定理 5.5 的超平面归约关键依赖 $3$-AP 方程 $x+y-2z=0$ 系数和为零（平移不变）。若改禁非平移不变模式 $x+y=z$（Schur 三元组），子集 $A=\{x\in\mathbb{F}_3^n : x_1=1\}$ 密度恒达 $1/3$ 却完全不含解，且将 $A\cap H_j$ 平移回原点会破坏无解性。

## 5.4 代码：Rust 原地 FWHT 谱能量、影响力与部落函数 KKL 对比

本节以零外部依赖的 Rust 2021 实现 $O(n 2^n)$ 原地快速 Walsh–Hadamard 变换（`fwht`），在 $n=15$ 维超立方体（$2^{15}=32\,768$ 个点）上统一计算四类代表性布尔函数——独裁函数 $\mathrm{Dict}_{15}$、多数函数 $\mathrm{Maj}_{15}$、部落函数 $\mathrm{Tribes}_{3,5}$ 与奇偶函数 $\mathrm{Parity}_{15}$——的精确 Parseval 能量、低次层权重、最大与总影响力、KKL 理论下界 $\frac{1}{4}\operatorname{Var}(f)\frac{\ln n}{n}$、噪声稳定性 $\operatorname{Stab}_{1/3}(f)$ 以及 BLR 理论接受率 $\frac{1}{2}+\frac{1}{2}\sum_S\widehat{f}(S)^3$；同时核验 $\mathrm{Maj}_3$ 的 Condorcet 循环概率 $1/18$。

### Rust 原地 FWHT 与四类布尔函数谱能量/KKL/BLR 对比

```rust
// 原地快速 Walsh-Hadamard 变换 (除以 2 的 n 次方)
fn fwht(a: &mut [f64]) {
    let (n, mut h) = (a.len(), 1usize);
    while h < n {
        for i in (0..n).step_by(h * 2) {
            for j in i..(i + h) {
                let (u, v) = (a[j], a[j + h]);
                a[j] = u + v;
                a[j + h] = u - v;
            }
        }
        h *= 2;
    }
    let scale = 1.0 / (n as f64);
    for x in a.iter_mut() { *x *= scale; }
}

fn analyze(n: usize, mut v: Vec<f64>) -> [f64; 6] {
    fwht(&mut v);
    let p: f64 = v.iter().map(|c| c * c).sum();
    assert!((p - 1.0).abs() < 1e-11);
    let var = 1.0 - v[0] * v[0];
    let mut inf = vec![0.0f64; n];
    let (mut stab, mut cube) = (0.0f64, 0.0f64);
    for (s, &c) in v.iter().enumerate() {
        let w = c * c;
        let deg = s.count_ones() as i32;
        stab += (1.0f64 / 3.0).powi(deg) * w;
        cube += c * w;
        let mut t = s;
        while t != 0 {
            inf[t.trailing_zeros() as usize] += w;
            t &= t - 1;
        }
    }
    let max_i = inf.iter().copied().fold(0.0, f64::max);
    let tot_i: f64 = inf.iter().sum();
    let kkl = 0.25 * var * (n as f64).ln() / (n as f64);
    assert!(max_i + 1e-12 >= kkl);
    [var, max_i, tot_i, kkl, stab, 0.5 + 0.5 * cube]
}

fn main() {
    let (n, m) = (15usize, 1usize << 15);
    // 约定 bit=1 对应 -1 (真), bit=0 对应 +1 (假)
    let mk = |f: fn(usize) -> bool| -> Vec<f64> {
        let g = |x| if f(x) { -1.0 } else { 1.0 };
        (0..m).map(g).collect()
    };
    let is_tribe = |x: usize| {
        (0..5).any(|t| ((x >> (3 * t)) & 7) == 7)
    };
    let cases: [(&str, Vec<f64>); 4] = [
        ("Dict15  ", mk(|x| x & 1 == 1)),
        ("Maj15   ", mk(|x| x.count_ones() * 2 > 15)),
        ("Tribes  ", mk(is_tribe)),
        ("Parity15", mk(|x| x.count_ones() % 2 == 1)),
    ];
    println!(
        "fn        Var    MaxInf TotInf  KKL_lb Stab1/3 BLR"
    );
    for (name, v) in cases {
        let r = analyze(n, v);
        println!(
            "{} {:.4} {:.4} {:6.3} {:.4}  {:.4}  {:.4}",
            name, r[0], r[1], r[2], r[3], r[4], r[5]
        );
    }

    // 核验 Maj3 在 Arrow 定理中的 Condorcet 循环概率 1/18
    let mut m3: Vec<f64> = (0..8usize)
        .map(|x| if x.count_ones() >= 2 { -1.0 } else { 1.0 })
        .collect();
    fwht(&mut m3);
    let sneg: f64 = m3.iter().enumerate().map(|(s, &c)| {
        let r = (-1.0f64 / 3.0).powi(s.count_ones() as i32);
        r * c * c
    }).sum();
    let p_cyc = (1.0 + 3.0 * sneg) / 4.0;
    assert!((p_cyc - 1.0 / 18.0).abs() < 1e-12);
    println!(
        "Maj3 Stab(-1/3)={:.6}, P(cycle)={:.6}", sneg, p_cyc
    );
}
```

**实际运行输出与解读**：

```text
fn        Var    MaxInf TotInf  KKL_lb Stab1/3 BLR
Dict15   1.0000 1.0000  1.000 0.0451  0.3333  1.0000
Maj15    1.0000 0.2095  3.142 0.0451  0.2240  0.5637
Tribes   0.9993 0.1465  2.198 0.0451  0.1563  0.5079
Parity15 1.0000 1.0000 15.000 0.0451  0.0000  1.0000
Maj3 Stab(-1/3)=-0.259259, P(cycle)=0.055556
```

实测数据全面印证本章定理：在 $n=15$ 维下，$\mathrm{Tribes}_{3,5}$ 保持近乎满方差（$\operatorname{Var}=0.9993$），却将最大影响力压低至 $0.1465=\frac{1}{4}(7/8)^4$（显著低于 $\mathrm{Maj}_{15}$ 的 $\binom{14}{7}/2^{14}=0.2095$），总影响力仅为 $2.198$，达到定理 5.15 的 $\Theta(\frac{\ln n}{n})$ 下界阶数（显式常数 $1/4$ 给出 $0.0451$）；而 $\mathrm{Dict}_{15}$ 与 $\mathrm{Parity}_{15}$ 皆为线性特征标，BLR 接受率精确为 $1.0000$，但 $\mathrm{Parity}_{15}$ 的 $\operatorname{Stab}_{1/3}=3^{-15}\approx 7\times 10^{-8}$ 趋近于零。最后一行对 $\mathrm{Maj}_3$ 算得 $\operatorname{Stab}_{-1/3}=-7/27\approx -0.259259$ 与 Condorcet 循环概率 $1/18\approx 0.055556$，与例 5.24 完全一致。

> [!NOTE] 多维视角与跨卷贯通：从群表示到谱扩张与概率可检验证明
> 本章的有限阿贝尔群 Fourier 分析方法与全书各卷紧密相连：
>
> 1. **分析与代数根基**：定理 5.2 是卷三第 9 章连续 Fourier 变换与卷积定理的有限离散版本，也是卷四第 3 章有限群特征标正交关系在阿贝尔群（一维表示）上的具体化；而 Cap Set 的切片秩论证则提示当解析界遇阻时，有限域上的多线性代数能给出更紧致的指数上界。
> 2. **图谱与随机性接口**：$\{-1,1\}^n$ 上的噪声算子 $\mathrm{T}_\rho$ 本质上是带噪声超立方体 Cayley 图的 Markov 转移算子，第 6 章将把这一特征值视角推广至一般正则图的 Laplacian 谱隙、Cheeger 等周不等式与扩图构造。
> 3. **复杂度与 PCP 接口**：定理 5.18 的常数查询 BLR 线性测试及局部自校正机制，是第 14 章长码测试（Long Code）与 PCP 定理（$\mathsf{NP}=\mathsf{PCP}(O(\log n),O(1))$）的核心构件；而 KKL 与噪声稳定性方法则构成了唯一博弈猜想（UGC）与最优近似硬度分析的标准工具。

## 本章习题

1. **5.1** **[基础]**  设 $f=\mathrm{AND}_n:\{-1,1\}^n\to\{-1,1\}$ 在全 $-1$ 点取 $-1$、其余点均取 $+1$，另设 $g=\mathrm{Parity}_n=\chi_{[n]}$。分别求 $f$ 与 $g$ 的全部 Walsh–Hadamard 系数、总影响力 $\operatorname{Inf}$ 及噪声稳定性 $\operatorname{Stab}_\rho$（$\rho\in[-1,1]$）。
2. **5.2** **[基础]**  证明对任意实函数 $f:\{-1,1\}^n\to{\mathbb{R}}$，离散导数满足 $D_i f(x)=\sum_{S\ni i}\widehat{f}(S)\chi_{S\setminus\{i\}}(x)$ 与 $\operatorname{Inf}_i(f)=\sum_{S\ni i}\widehat{f}(S)^2$；进而证明 Poincaré 不等式 $\operatorname{Var}(f)\le \operatorname{Inf}(f)$ 并刻画等号成立的充要条件。
3. **5.3** **[进阶]**  设 $f:\mathbb{F}_2^n\to\{-1,1\}$，证明对任意 $S\subseteq[n]$ 均有 $\operatorname{dist}(f,\chi_S)=\frac{1-\widehat{f}(S)}{2}$；并证明若 $\operatorname{dist}(f,\mathcal{L})\ge\varepsilon$，则独立执行 $r$ 轮 BLR 测试且全部接受的概率至多 $(1-\varepsilon)^r\le e^{-\varepsilon r}$。
4. **5.4** **[进阶]**  设 $f:\{-1,1\}^n\to{\mathbb{R}}$ 是次数不超过 $k$ 的非零多线性多项式（即 $|S|>k$ 时 $\widehat{f}(S)=0$）。利用定理 5.14 的 $(2,4)$-超压缩证明 **Bonami 引理** $\|f\|_4 \le 3^{k/2}\|f\|_2$，并由此推出其非零支撑测度必满足 $\mathbb{P}_x[f(x)\neq 0]\ge 9^{-k}$。
5. **5.5** **[挑战]**  设 $N\ge 3$ 为奇数，子集 $A\subseteq {\mathbb{Z}}/N{\mathbb{Z}}$ 密度为 $\alpha=|A|/N\in(0,1)$ 且不含非平凡 $3$-项等差数列。证明计数恒等式 $\Lambda_3(\mathbf{1}_A)=\sum_{k=0}^{N-1}\widehat{\mathbf{1}_A}(k)^2\,\widehat{\mathbf{1}_A}(-2k)$，并由此推导出非零频最大 Fourier 系数下界

$$
\max_{1\le k\le N-1} |\widehat{\mathbf{1}_A}(k)| \ge \frac{\alpha^2 - 1/N}{1-\alpha}.
$$
6. **5.6** **[编程]**  编写自包含 Python 程序（固定随机种子），在 $n=6$ 维空间 $\mathbb{F}_2^6$ 上构造四类布尔函数：(a) 线性特征标 $\chi_S$；(b) 将线性特征标的 $64$ 项真值随机翻转 $6$ 项（约 $10\%$）的扰动函数；(c) 二次弯曲函数（Bent 函数）$b(x)=(-1)^{x_0 x_1+x_2 x_3+x_4 x_5}$；(d) 前 $5$ 位多数函数 $\mathrm{Maj}_5$。分别计算其精确 Walsh–Hadamard 谱、最近线性距离 $\min_S\operatorname{dist}(f,\chi_S)$、BLR 理论接受率 $\frac{1}{2}+\frac{1}{2}\sum_S\widehat{f}(S)^3$，并与 $M=20\,000$ 次蒙特卡洛 $3$-查询抽样结果逐项核对。
