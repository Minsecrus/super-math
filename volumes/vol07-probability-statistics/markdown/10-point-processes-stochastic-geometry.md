# 第 10 章 点过程、行列式点过程（DPP）与随机几何

> [!TIP] 空间随机构型：从无记忆散点到排斥超均匀与几何覆盖相变
> 在二维平面半径为 $R$ 的圆盘 $B_R$ 内随机撒布单位面积密度为 $1/\pi$ 的散点（期望点数均为 $R^2$），不同交互机制会导致截然不同的宏观涨落与空间结构。若采用完全无记忆的齐次 Poisson 点过程，各不相交区域点数相互独立，圆盘内点数方差严格等于均值 $\operatorname{Var}(N(B_R)) = R^2 \propto \operatorname{Area}(B_R)$，微观上随机出现明显的团簇与空洞；若改取无限复 Ginibre 行列式点过程（DPP），粒子间呈费米子式短程排斥（对相关函数 $g(r) = 1 - e^{-r^2} \to 0$），内部涨落几乎完全抵消，唯有半径 $O(1)$ 的圆周边界薄层贡献随机性，使点数方差骤降至边界周长阶 $\operatorname{Var}(N(B_R)) \sim R/\sqrt{\pi} \propto |\partial B_R|$，呈现显著的超均匀性；相反，若采用积和式点过程（PPP），粒子呈玻色子式正相关聚束（$g(0)=2$），方差反而高于同强度 Poisson 过程。
>
> 本章将随机变量推广至随机计数测度与空间随机几何对象，沿三条主线展开：
>
> 1. **一般点过程与 Palm 条件理论**：以局部有限计数测度、Laplace 泛函与空隙概率（Rényi 定理）刻画点构型分布，经由 Campbell 公式、Palm 测度与 Slivnyak–Mecke 定理形式化“以典型点为中心观察宇宙”的条件视角，并建立 Poisson 空间上的 Wiener–Itô 混沌与 Malliavin–Stein 正态逼近接口；
> 2. **行列式点过程（DPP）、积和式对偶与超均匀性**：给出 Macchi–Soshnikov 存在唯一性定理与投影混合结构，建立负关联性与超均匀边界方差定律，统一导出有限图均匀生成树（UST）、复 Ginibre 特征值系综与圆周酉群 CUE 三大核心模型，并与积和式点过程形成费米/玻色对偶；
> 3. **随机几何与相变**：衔接计算几何（卷五第 20 章）推导二维 Poisson–Voronoi 典型胞腔的平均边数 $6$、面积与周长，建立 Poisson 超平面过程的 Cauchy–Crofton 积分几何公式，分析布尔模型的 Minkowski 泛函与连续渗流临界阈值，并揭示二维环面随机几何图连通性与孤立点消失的尖锐同阈定律 $\pi r_n^2 n = \ln n$。

## 10.1 一般点过程、Poisson 过程与 Palm 理论

设 $E$ 为局部紧、第二可数 Hausdorff 空间（典型如欧氏空间 ${\mathbb{R}}^d$ 或有限离散集），$\mathcal{B}(E)$ 为其 Borel $\sigma$-代数，$\mathcal{B}_b(E)$ 为所有有界（相对紧）Borel 集族。记 $\mathbf{N}(E)$ 为 $E$ 上所有局部有限计数测度 $\mu = \sum_i \delta_{x_i}$（满足对任意 $B\in\mathcal{B}_b(E)$ 有 $\mu(B)\in{\mathbb{Z}}_{\ge 0}$）构成的集合，赋予由求值映射 $\mu\mapsto\mu(B)$（$B\in\mathcal{B}_b(E)$）生成的 $\sigma$-代数 $\mathcal{N}(E)$。

> [!NOTE] 定义 10.1（点过程、相关函数与 Laplace 泛函）
> 概率空间 $(\Omega,\mathcal{F},{\mathbb{P}})$ 上的可测映射 $\Phi:\Omega\to(\mathbf{N}(E),\mathcal{N}(E))$ 称为 $E$ 上的**点过程**（point process）。若 ${\mathbb{P}}(\forall x\in E,\, \Phi(\{x\})\le 1)=1$，称 $\Phi$ 为**简单点过程**（simple point process），此时可将 $\Phi$ 与其随机支集 $\{x\in E:\Phi(\{x\})=1\}$ 等同。
>
> 1. **强度测度与 $k$-阶相关函数**：称 $\Lambda(B)\coloneqq \mathbb{E}[\Phi(B)]$ 为**强度测度**（intensity measure）。对正整数 $k\ge 1$，定义**$k$-阶阶乘矩测度**（$k$-th factorial moment measure）为
>
> $$
> \alpha^{(k)}(B_1\times\cdots\times B_k)
>     \coloneqq \mathbb{E}\!\left[\sum_{x_1,\dots,x_k\in\Phi}^{\neq}
>       \mathbf{1}_{B_1}(x_1)\cdots \mathbf{1}_{B_k}(x_k)\right], \tag{10.1}
> $$
>
>   其中 $\sum^{\neq}$ 遍历 $\Phi$ 中两两不同的有序 $k$-元组（非简单情形按重数定义阶乘测度 $\Phi^{(k)}$）。若 $\alpha^{(k)}$ 关于参考测度 $\mu^{\otimes k}$ 存在密度 $\rho_k$，称 $\rho_k(x_1,\dots,x_k)$ 为**$k$-阶相关函数**（$k$-point correlation function，亦称联合强度函数）。
> 2. **Laplace 泛函与空隙概率**：对任意非负可测函数 $f:E\to[0,\infty)$，定义 $\Phi$ 的**Laplace 泛函**（Laplace functional）为
>
> $$
> \mathcal{L}_\Phi(f)
>     \coloneqq \mathbb{E}\!\left[\exp\!\left(-\int_E f(x)\,\Phi(\mathrm{d} x)\right)\right]
>     = \mathbb{E}\!\left[\prod_{x\in\Phi} e^{-f(x)}\right]. \tag{10.2}
> $$
>
>   对紧集 $K\subset E$（或有界开集 $U\subset E$），称 $v_\Phi(K)\coloneqq {\mathbb{P}}(\Phi(K)=0)$ 为**空隙概率**（void probability）。

Laplace 泛函完全决定一般点过程的分布：取简单函数 $f=\sum_{j=1}^m t_j\mathbf{1}_{B_j}$（$t_j\ge 0$）即还原全部有限维计数向量 $(\Phi(B_1),\dots,\Phi(B_m))$ 的多元 Laplace 变换。对于简单点过程，更强的结果表明仅凭所有有界区域的空隙概率即可唯一锁定整个分布。

设 $\Lambda$ 为 $E$ 上无原子局部有限测度。若对任意两两不交的 $B_1,\dots,B_m\in\mathcal{B}_b(E)$，计数 $\Phi(B_1),\dots,\Phi(B_m)$ 相互独立且 $\Phi(B_j)\sim\mathrm{Poisson}(\Lambda(B_j))$，称 $\Phi$ 为强度测度为 $\Lambda$ 的**Poisson 点过程**（Poisson point process），记作 $\Phi\sim\mathrm{PPP}(\Lambda)$。

> [!IMPORTANT] 定理 10.2（Poisson Laplace 泛函与 Rényi 空隙概率刻画）
> 1. **Poisson Laplace 泛函**：$\Phi\sim\mathrm{PPP}(\Lambda)$ 当且仅当对一切非负可测函数 $f:E\to[0,\infty)$ 成立
>
> $$
> \mathcal{L}_\Phi(f)
>     = \exp\!\left(-\int_E \bigl(1 - e^{-f(x)}\bigr)\,\Lambda(\mathrm{d} x)\right). \tag{10.3}
> $$
>
>   特别地，$\mathrm{PPP}(\Lambda)$ 的 $k$-阶阶乘矩测度恰为乘积测度 $\alpha^{(k)} = \Lambda^{\otimes k}$。
> 2. **Rényi 唯一性与刻画定理**：设 $\mathcal{U}$ 为由 $E$ 的一个可数相对紧开基（如 ${\mathbb{R}}^d$ 上的中心坐标与边长均为有理数的开立方体）经有限并生成的集族。若 $\Phi_1,\Phi_2$ 均为简单点过程，且对一切 $U\in\mathcal{U}$ 有 ${\mathbb{P}}(\Phi_1(U)=0)={\mathbb{P}}(\Phi_2(U)=0)$，则 $\Phi_1\stackrel{d}{=}\Phi_2$。由此，若简单点过程 $\Phi$ 对一切 $U\in\mathcal{U}$ 满足 ${\mathbb{P}}(\Phi(U)=0)=e^{-\Lambda(U)}$（$\Lambda$ 无原子局部有限），则必有 $\Phi\sim\mathrm{PPP}(\Lambda)$。

**证明.** (1) 若 $\Phi\sim\mathrm{PPP}(\Lambda)$，先对简单非负函数 $f = \sum_{j=1}^m c_j\mathbf{1}_{B_j}$（$B_j\in\mathcal{B}_b(E)$ 两两不交，$c_j\ge 0$）计算：由独立性与 $\mathrm{Poisson}(\lambda)$ 的矩母函数 $\mathbb{E}[e^{-cN}] = \exp(-\lambda(1-e^{-c}))$，得

$$
\mathcal{L}_\Phi(f)
  = \prod_{j=1}^m \mathbb{E}\bigl[e^{-c_j\Phi(B_j)}\bigr]
  = \exp\!\left(-\sum_{j=1}^m (1 - e^{-c_j})\Lambda(B_j)\right),
$$

恰为 (10.3)。对一般非负可测 $f$，取单调递增非负简单函数列 $f_n\uparrow f$，由单调收敛定理与控制收敛定理（$e^{-\int f_n\,\mathrm{d}\Phi}\in[0,1]$）取极限即得 (10.3)。反之，在 (10.3) 中代入 $f=\sum_{j=1}^m t_j\mathbf{1}_{B_j}$（$B_j$ 两两不交）得 $\mathbb{E}[e^{-\sum t_j\Phi(B_j)}] = \prod_{j=1}^m \exp(-\Lambda(B_j)(1-e^{-t_j}))$，由多元 Laplace 变换唯一性即知 $\Phi(B_j)$ 独立且服从 $\mathrm{Poisson}(\Lambda(B_j))$。

(2) 考察事件类 $\mathcal{P} \coloneqq \{\{\mu\in\mathbf{N}(E) : \mu(U)=0\} : U\in\mathcal{U}\}$。因 $U_1,U_2\in\mathcal{U}$ 推出 $U_1\cup U_2\in\mathcal{U}$ 且 $\{\mu(U_1)=0\}\cap\{\mu(U_2)=0\} = \{\mu(U_1\cup U_2)=0\}$，故 $\mathcal{P}$ 为 $\pi$-系。记生成 $\mathcal{U}$ 的可数相对紧开基为 $\mathcal{B}_0$。对任意相对紧开集 $B$ 与整数 $k\ge 1$，在简单点过程支集 $\mathbf{N}_s(E)$ 上，因 $E$ 为 Hausdorff 空间，$\mu(B)\ge k$ 当且仅当存在 $k$ 个两两不交的基元 $V_1,\dots,V_k\in\mathcal{B}_0$ 满足 $V_j\subseteq B$ 且 $\mu(V_j)>0$；由 $\mathcal{B}_0$ 可数，此为可数并事件，故映射 $\mu\mapsto\mu(B)$ 关于 $\sigma(\mathcal{P})$ 可测。进一步，对任意 $W\in\mathcal{U}$，由 $\mu(W)<\infty$ 知所有满足 $\mu\mapsto\mu(A)$ 为 $\sigma(\mathcal{P})$-可测的 $A\in\mathcal{B}(W)$ 构成包含 $W$ 内全体开集的 $\lambda$-系，从而涵盖 $\mathcal{B}(W)$；取递增覆盖 $W_n\uparrow E$ 即知 $\sigma(\mathcal{P})$ 在 $\mathbf{N}_s(E)$ 上与 $\mathcal{N}(E)$ 重合。由 Dynkin $\pi$-$\lambda$ 定理，两简单点过程在 $\mathcal{P}$ 上概率一致即蕴含同分布。若 ${\mathbb{P}}(\Phi(U)=0)=e^{-\Lambda(U)}$，将其与 $\mathrm{PPP}(\Lambda)$ 对比立得 $\Phi\sim\mathrm{PPP}(\Lambda)$。 $\blacksquare$

#### 例 10.3（反例：非简单点过程的空隙概率无法区分重数）

设 $\Phi\sim\mathrm{PPP}(\Lambda)$ 为 ${\mathbb{R}}^d$ 上强度为 $\Lambda$ 的简单 Poisson 点过程，构造双重计数点过程 $\widetilde{\Phi} \coloneqq 2\Phi$（每个随机位置放置两个重合粒子）。对任意集合 $U\subset{\mathbb{R}}^d$，事件 $\{\widetilde{\Phi}(U)=0\}$ 与 $\{\Phi(U)=0\}$ 完全相同，因此 $\widetilde{\Phi}$ 与 $\Phi$ 拥有完全一致的空隙概率 $e^{-\Lambda(U)}$，然而 $\widetilde{\Phi}(B)$ 恒取偶数，绝非 Poisson 点过程。此例说明定理 10.2(2) 中的简单性假设不可或缺。

为精确描述“已知点过程在位置 $x$ 处存在一个点时，其余点构型的条件分布”，需借助 Campbell 测度的分解建立 Palm 理论（对应于单点概率为零的连续空间条件概率的严格化）。

> [!NOTE] 定义 10.4（Campbell 测度与 Palm 分布）
> 设 $\Phi$ 为 $E$ 上具有 $\sigma$-有限强度测度 $\Lambda$ 的点过程。在乘积空间 $(E\times\mathbf{N}(E),\, \mathcal{B}(E)\otimes\mathcal{N}(E))$ 上定义**Campbell 测度**（Campbell measure）
>
> $$
> C_\Phi(B\times A) \coloneqq \mathbb{E}\bigl[\Phi(B)\,\mathbf{1}_A(\Phi)\bigr],
>   \qquad B\in\mathcal{B}(E),\ A\in\mathcal{N}(E).
> $$
>
> 对每个固定的 $A\in\mathcal{N}(E)$，测度 $B\mapsto C_\Phi(B\times A)$ 关于 $\Lambda$ 绝对连续。由 Polish 空间上的正则条件分解，存在 $\Lambda$-几乎处处唯一的 Markov 核 $x\mapsto{\mathbb{P}}_\Phi^x$（称为 $\Phi$ 在 $x$ 处的**Palm 分布**，Palm distribution），使对一切非负可测函数 $h:E\times\mathbf{N}(E)\to[0,\infty)$ 成立**Campbell–Mecke 公式**：
>
> $$
> \mathbb{E}\!\left[\sum_{x\in\Phi} h(x,\Phi)\right]
>   = \int_E \int_{\mathbf{N}(E)} h(x,\mu)\,{\mathbb{P}}_\Phi^x(\mathrm{d}\mu)\,\Lambda(\mathrm{d} x). \tag{10.4}
> $$
>
> 在 ${\mathbb{P}}_\Phi^x$ 下几乎必然满足 $\mu(\{x\})\ge 1$；将构型 $\mu$ 去掉点 $x$ 所得测度 $\mu-\delta_x$ 的分布记作 ${\mathbb{P}}_\Phi^{!,x}$，称为**约化 Palm 分布**（reduced Palm distribution）。若 $E={\mathbb{R}}^d$ 且 $\Phi$ 平稳（强度 $\lambda\in(0,\infty)$），平移不变性使 ${\mathbb{P}}_\Phi^x$ 为 ${\mathbb{P}}_\Phi^0$ 平移 $x$ 后的推前测度，且对任意正测度有界 Borel 集 $W$ 有
>
> $$
> {\mathbb{P}}_\Phi^0(A)
>   = \frac{1}{\lambda |W|}\mathbb{E}\!\left[\sum_{x\in\Phi\cap W}\mathbf{1}_A(\theta_{-x}\Phi)\right],
> $$
>
> 其中 $(\theta_{-x}\mu)(B)\coloneqq \mu(B+x)$，严格刻画“以典型点移至原点后所见的点构型分布”。

当 $h(x,\mu)=f(x)$ 与构型无关时，(10.4) 退化为基本的**Campbell 公式**：$\mathbb{E}[\sum_{x\in\Phi} f(x)] = \int_E f(x)\,\Lambda(\mathrm{d} x)$。Poisson 点过程最核心的解析特征在于：以在 $x$ 处存在点为条件并移除该点后，剩余构型的分布与原始分布完全一致——即绝对无记忆性。

> [!IMPORTANT] 定理 10.5（Slivnyak–Mecke 刻画定理与多元 Mecke 公式）
> 设 $\Phi$ 为 $E$ 上具有 $\sigma$-有限无原子强度测度 $\Lambda$ 的点过程。
>
> 1. **Slivnyak–Mecke 定理**：$\Phi\sim\mathrm{PPP}(\Lambda)$ 当且仅当对一切非负可测函数 $h:E\times\mathbf{N}(E)\to[0,\infty)$ 成立
>
> $$
> \mathbb{E}\!\left[\sum_{x\in\Phi} h(x, \Phi - \delta_x)\right]
>     = \int_E \mathbb{E}\bigl[h(x,\Phi)\bigr]\,\Lambda(\mathrm{d} x), \tag{10.5}
> $$
>
>   等价地，${\mathbb{P}}_\Phi^{!,x} = \operatorname{Law}(\Phi)$（即 ${\mathbb{P}}_\Phi^x = \operatorname{Law}(\Phi+\delta_x)$）对 $\Lambda$-几乎所有 $x\in E$ 成立。
> 2. **多元 Mecke 公式**：若 $\Phi\sim\mathrm{PPP}(\Lambda)$，则对任意 $m\ge 1$ 及非负可测函数 $h:E^m\times\mathbf{N}(E)\to[0,\infty)$，成立
>
> $$
> \mathbb{E}\!\left[\sum_{x_1,\dots,x_m\in\Phi}^{\neq}
>       h\Bigl(x_1,\dots,x_m,\, \Phi - \sum_{i=1}^m\delta_{x_i}\Bigr)\right]
>     = \int_{E^m}\mathbb{E}\bigl[h(x_1,\dots,x_m,\Phi)\bigr]\,\Lambda^{\otimes m}(\mathrm{d} x_1\cdots\mathrm{d} x_m). \tag{10.6}
> $$

**证明.** (1) **必要性**（$\Rightarrow$）：设 $\Phi\sim\mathrm{PPP}(\Lambda)$。先取乘积型测试函数 $h(x,\mu) = g(x)e^{-\int_E f\,\mathrm{d}\mu}$，其中 $f,g\ge 0$ 有界可测且 $\Lambda(\operatorname{supp} g)<\infty$。令 $\widetilde{g}(x)\coloneqq g(x)e^{f(x)}\ge 0$，由定理 10.2(1) 对 $t\ge 0$ 成立

$$
\mathbb{E}\!\left[e^{-\int_E (f + t\widetilde{g})\,\mathrm{d}\Phi}\right]
  = \exp\!\left(-\int_E \bigl(1 - e^{-f(x)-t\widetilde{g}(x)}\bigr)\,\Lambda(\mathrm{d} x)\right).
$$

两侧在 $t=0^+$ 处求右导数并乘以 $-1$（由单调收敛与有界性允许积分与求导交换）：左侧为

$$
\mathbb{E}\!\left[\left(\int_E \widetilde{g}\,\mathrm{d}\Phi\right) e^{-\int_E f\,\mathrm{d}\Phi}\right]
  = \mathbb{E}\!\left[\sum_{x\in\Phi} g(x)e^{f(x)}\cdot e^{-f(x)}e^{-\int_E f\,\mathrm{d}(\Phi-\delta_x)}\right]
  = \mathbb{E}\!\left[\sum_{x\in\Phi} g(x)e^{-\int_E f\,\mathrm{d}(\Phi-\delta_x)}\right];
$$

右侧为 $\mathcal{L}_\Phi(f)\int_E \widetilde{g}(x)e^{-f(x)}\,\Lambda(\mathrm{d} x) = \int_E \mathbb{E}[g(x)e^{-\int_E f\,\mathrm{d}\Phi}]\,\Lambda(\mathrm{d} x)$。因形如 $\mu\mapsto e^{-\int_E f\,\mathrm{d}\mu}$ 的函数族生成 $\mathcal{N}(E)$ 且对乘法封闭，由单调类定理推广至一切非负可测函数 $h$，得 (10.5)。

**充分性**（$\Leftarrow$）：设 (10.5) 成立。任取有界非负可测函数 $f$ 满足 $\Lambda(\operatorname{supp} f)<\infty$，对 $t\ge 0$ 定义 $\phi(t)\coloneqq \mathbb{E}[e^{-t\int_E f\,\mathrm{d}\Phi}]$。利用 (10.5) 作用于 $h(x,\mu)=f(x)e^{-tf(x)}e^{-t\int_E f\,\mathrm{d}\mu}$：

$$
\begin{aligned}
\phi'(t)
  &= -\mathbb{E}\!\left[\sum_{x\in\Phi} f(x)e^{-t f(x)} e^{-t\int_E f\,\mathrm{d}(\Phi-\delta_x)}\right] \\
  &= -\int_E f(x)e^{-t f(x)}\,\mathbb{E}\bigl[e^{-t\int_E f\,\mathrm{d}\Phi}\bigr]\,\Lambda(\mathrm{d} x)
   = -\phi(t)\int_E f(x)e^{-t f(x)}\,\Lambda(\mathrm{d} x).
\end{aligned}
$$

因 $\phi(0)=1$ 且 $\phi(t)>0$，分离变量并在 $[0,1]$ 上积分：

$$
\ln\phi(1)
  = -\int_0^1\!\int_E f(x)e^{-tf(x)}\,\Lambda(\mathrm{d} x)\,\mathrm{d} t
  = -\int_E \bigl(1 - e^{-f(x)}\bigr)\,\Lambda(\mathrm{d} x).
$$

对一般非负可测 $f$，沿递增有限测度子集截断并由单调收敛取极限即得 (10.3)，故 $\Phi\sim\mathrm{PPP}(\Lambda)$。

(2) 对 $m$ 施归纳法：$m=1$ 即 (10.5)。假设对 $m-1$ 成立，将 $m$-重互异求和分解为先选 $x_m\in\Phi$ 再在 $\Phi-\delta_{x_m}$ 中选互异 $(x_1,\dots,x_{m-1})$，先应用 $m=1$ 的 (10.5) 剥离 $x_m$，再应用 $m-1$ 的归纳假设即证 (10.6)。 $\blacksquare$

在随机几何应用中，诸如随机几何图边数、Voronoi 镶嵌总边长或布尔模型覆盖体积等泛函 $F=F(\Phi)$ 并非简单线性求和，而是依赖局域点群的非线性泛函。为建立其定量中心极限定理，需将高斯空间上的 Malliavin 微积分（第 3 章）移植到 Poisson 空间。

> [!IMPORTANT] 命题 10.6（Poisson 空间上的 Wiener–Itô 混沌与 Malliavin–Stein 逼近）
> 设 $\Phi\sim\mathrm{PPP}(\Lambda)$，记补偿测度 $\widehat{\Phi}\coloneqq \Phi-\Lambda$。对可测泛函 $F:\mathbf{N}(E)\to{\mathbb{R}}$，定义**加一差分算子**（add-one cost / Malliavin difference operator）
>
> $$
> D_x F(\Phi) \coloneqq F(\Phi+\delta_x) - F(\Phi),
>   \qquad D_{x,y}^2 F \coloneqq D_x(D_y F).
> $$
>
>
> 1. **混沌分解与 Poincaré 不等式**：任意 $F\in L^2({\mathbb{P}})$ 具有正交 Wiener–Itô 混沌展开 $F = \mathbb{E}[F] + \sum_{n=1}^\infty I_n(f_n)$，其中 $I_n$ 为关于 $\widehat{\Phi}$ 的 $n$ 重随机积分（先在去除重合坐标的简单核上定义，再依均方延拓），对称核由 Stroock 公式 $f_n(x_1,\dots,x_n) = \frac{1}{n!}\mathbb{E}[D^n_{x_1,\dots,x_n} F]$ 唯一确定。若 $F\in\operatorname{dom}(D)$（即 $\mathbb{E}[\int_E (D_x F)^2\,\Lambda(\mathrm{d} x)]<\infty$），则成立 **Poisson Poincaré 不等式**：
>
> $$
> \operatorname{Var}(F)
>     = \sum_{n=1}^\infty n!\,\|f_n\|_{L^2(\Lambda^{\otimes n})}^2
>     \le \sum_{n=1}^\infty n\cdot n!\,\|f_n\|_{L^2(\Lambda^{\otimes n})}^2
>     = \mathbb{E}\!\left[\int_E (D_x F)^2\,\Lambda(\mathrm{d} x)\right].
> $$
> 2. **Malliavin–Stein 正态逼近界**：定义 Ornstein–Uhlenbeck 伪逆算子 $L^{-1}F \coloneqq -\sum_{n=1}^\infty \frac{1}{n} I_n(f_n)$。若 $\mathbb{E}[F]=0$、$\operatorname{Var}(F)=1$ 且 $F\in\operatorname{dom}(D)$，$Z\sim\mathcal{N}(0,1)$，则 $1$-Wasserstein 距离满足
>
> $$
> d_W(F, Z)
>     \le \mathbb{E}\!\left[\left|1 - \langle DF,\, -DL^{-1}F\rangle_{L^2(\Lambda)}\right|\right]
>       + \mathbb{E}\!\left[\int_E (D_x F)^2\, |D_x L^{-1}F|\,\Lambda(\mathrm{d} x)\right]. \tag{10.7}
> $$

**证明要点.** 对 $1$-Lipschitz 测试函数 $h:{\mathbb{R}}\to{\mathbb{R}}$，解 Stein 微分方程 $g'(w) - w g(w) = h(w) - \mathbb{E}[h(Z)]$，其唯一有界解满足 $\|g'\|_\infty\le 1$ 与 $\|g''\|_\infty\le 2$。由 Mecke 公式与 Wiener–Itô 混沌正交性可建立分部积分恒等式 $\mathbb{E}[Fg(F)] = \mathbb{E}[\langle D g(F), -DL^{-1}F\rangle_{L^2(\Lambda)}]$。将差分 $D_x g(F) = g(F+D_x F) - g(F)$ 作二阶 Taylor 展开 $g'(F)D_x F + R_x$（余项满足 $|R_x|\le \frac{1}{2}\|g''\|_\infty (D_x F)^2 \le (D_x F)^2$），代入 $\mathbb{E}[h(F)-h(Z)] = \mathbb{E}[g'(F) - Fg(F)]$ 并对一切 $1$-Lipschitz 函数取上确界即得 (10.7)。对齐次 Poisson 过程，若窗口 $W$ 内未标准化的统计量只依赖固定半径内的点，一、二阶差分的四阶矩一致有界且方差与 $|W|$ 同阶，则可结合 Mehler 表示得到 $O(|W|^{-1/2})$ 的正态逼近界。 $\blacksquare$

## 10.2 行列式点过程（DPP）与超均匀性

与 Poisson 过程“各区域独立无记忆”不同，随机矩阵特征值、费米子基态波函数与均匀生成树呈现出系统性的空间排斥：粒子倾向于彼此推开，从而在大尺度上高度均匀。行列式点过程以线性算子核精确刻画这一排斥机制。

> [!NOTE] 定义 10.7（行列式点过程与对相关函数）
> 设 $(E,\mu)$ 为带 Radon 测度 $\mu$ 的局部紧 Polish 空间。称 $E$ 上的简单点过程 $\Phi$ 为以可测核 $K:E\times E\to{\mathbb{C}}$ 为核的**行列式点过程**（determinantal point process，DPP），若对一切 $k\ge 1$，其 $k$-阶相关函数关于 $\mu^{\otimes k}$ 存在并满足
>
> $$
> \rho_k(x_1,\dots,x_k)
>   = \det\!\bigl(K(x_i, x_j)\bigr)_{i,j=1}^k. \tag{10.8}
> $$
>
> 在有限离散空间 $E=\{1,\dots,N\}$（$\mu$ 为计数测度）上，(10.8) 等价于对任意子集 $A\subseteq E$ 有 ${\mathbb{P}}(A\subseteq\Phi) = \det(K_A)$，其中 $K_A = (K_{ij})_{i,j\in A}$ 为主子阵；特别地，若 $0\preceq K\prec I$，令 $L \coloneqq K(I-K)^{-1}\succeq 0$，则称其为**$L$-系综**（$L$-ensemble），满足精确子集概率公式 ${\mathbb{P}}(\Phi = Y) = \frac{\det(L_Y)}{\det(I+L)}$。对自伴核 $K(y,x)=\overline{K(x,y)}$，定义**对相关函数**（pair correlation function）为
>
> $$
> g(x,y)
>   \coloneqq \frac{\rho_2(x,y)}{\rho_1(x)\rho_1(y)}
>   = 1 - \frac{|K(x,y)|^2}{K(x,x)K(y,y)} \le 1. \tag{10.9}
> $$

式 (10.9) 直观揭示了排斥性：只要 $K$ 连续且 $K(x,x)>0$，就有 $g(x,x)=0$，说明两点在极近距离共现的概率远低于同强度 Poisson 过程（后者恒有 $g\equiv 1$）。并非任意核都能诱导合法点过程；下面的基础定理给出自伴核存在 DPP 的完整谱判据。

> [!IMPORTANT] 定理 10.8（Macchi–Soshnikov 存在唯一性定理与投影混合分解）
> 设 $\mathcal{K}$ 为 $L^2(E,\mu)$ 上的局部迹类自伴积分算子，具核函数 $K(x,y)$（即对任意有界 Borel 集 $B\in\mathcal{B}_b(E)$，截断算子 $\mathcal{K}_B \coloneqq \mathbf{1}_B\mathcal{K}\mathbf{1}_B$ 为迹类）。取与局部谱展开相容的核版本，使 $\int_B K(x,x)\,\mu(\mathrm{d} x)=\operatorname{Tr}(\mathcal{K}_B)$ 对每个这样的 $B$ 成立。
>
> 1. **充要存在性与唯一性**：存在以 $K$ 为核的 DPP $\Phi$ 当且仅当算子谱完全落于 $[0,1]$，即 $0 \preceq \mathcal{K} \preceq I$；且分布由 $K$ 唯一确定。
> 2. **点数分布与投影混合**：对任意有界集 $B\in\mathcal{B}_b(E)$，设 $\mathcal{K}_B$ 的非零特征值为 $\{\lambda_j\}_{j\ge 1}\subseteq (0,1]$，则计点数 $\Phi(B)$ 与独立 Bernoulli 随机变量之和同分布：
>
> $$
> \Phi(B) \stackrel{d}{=} \sum_{j\ge 1} \xi_j,
>     \qquad \xi_j\sim\mathrm{Bernoulli}(\lambda_j)\text{ 相互独立}.
> $$
>
>   在有限情形 $K = \sum_{j=1}^N \lambda_j v_j v_j^*$ 下，$\Phi$ 精确等同于先独立抽取 $\xi_j\sim\mathrm{Bernoulli}(\lambda_j)$，再从随机正交投影核 $P_\xi = \sum_{j=1}^N \xi_j v_j v_j^*$ 对应的投影 DPP 中采样。
> 3. **负关联性**：对任意两两不交的 $A,B\in\mathcal{B}_b(E)$，有 $\operatorname{Cov}(\Phi(A),\Phi(B)) = -\int_A\int_B |K(x,y)|^2\,\mu(\mathrm{d} x)\,\mu(\mathrm{d} y) \le 0$；更一般地，任意分别依赖 $\Phi|_A$ 与 $\Phi|_B$ 的有界单调递增泛函满足负协方差。

**证明.** 以下对有限离散空间 $E=\{1,\dots,N\}$ 给出 (1)–(2) 的完整证明，并说明无穷维推广。

**必要性**：设 $\Phi$ 为以 Hermitian 矩阵 $K\in{\mathbb{C}}^{N\times N}$ 为核的 DPP。对一切 $A\subseteq E$ 有 $\det(K_A) = {\mathbb{P}}(A\subseteq\Phi)\ge 0$，由 Hermitian 矩阵主子式半正定判据立得 $K\succeq 0$。进一步考察补点过程 $\Phi^c \coloneqq E\setminus\Phi$：对任意 $A\subseteq E$，由容斥原理及行列式展开恒等式 $\det(I_A - K_A) = \sum_{B\subseteq A}(-1)^{|B|}\det(K_B)$，有

$$
{\mathbb{P}}(A\subseteq \Phi^c)
  = {\mathbb{P}}(\Phi\cap A = \emptyset)
  = \sum_{B\subseteq A}(-1)^{|B|}{\mathbb{P}}(B\subseteq\Phi)
  = \det\bigl((I-K)_A\bigr) \ge 0.
$$

由此可知 $\Phi^c$ 是核为 $I-K$ 的 DPP，其全部主子式非负，故 $I-K\succeq 0$，即 $0\preceq K\preceq I$。

**充分性与投影混合**：先设 $P = U U^*$ 为秩 $r$ 正交投影阵（$U\in{\mathbb{C}}^{N\times r}$ 满足 $U^* U = I_r$）。在所有大小为 $r$ 的子集 $Y\subseteq E$ 上定义权重 ${\mathbb{P}}(\Phi=Y) \coloneqq \det(P_Y) = |\det(U_Y)|^2 \ge 0$（其中 $U_Y\in{\mathbb{C}}^{r\times r}$ 为 $U$ 按行索引 $Y$ 截取的子阵）。由 Cauchy–Binet 公式，对任意对角阵 $Z=\operatorname{diag}(z_1,\dots,z_N)$：

$$
\begin{aligned}
\sum_{|Y|=r} \det(P_Y)\prod_{i\in Y} z_i
  &= \sum_{|Y|=r} \det(U_Y^* Z_Y U_Y)
   = \det(U^* Z U) \\
  &= \det\bigl(I_r + U^*(Z-I)U\bigr)
   = \det\bigl(I_N + (Z-I)P\bigr),
\end{aligned}
$$

其中末步用到 Sylvester 行列式恒等式 $\det(I_r+AB)=\det(I_N+BA)$。取 $Z=I$ 即证总概率为 $1$。展开 $\det(I_N + (Z-I)P) = \sum_{A\subseteq E}\det(P_A)\prod_{i\in A}(z_i-1)$，并与生成函数展开 $\mathbb{E}[\prod_{i\in\Phi}(1+(z_i-1))] = \sum_{A\subseteq E}{\mathbb{P}}(A\subseteq\Phi)\prod_{i\in A}(z_i-1)$ 逐项比较系数，立得 ${\mathbb{P}}(A\subseteq\Phi) = \det(P_A)$。

对一般 Hermitian 阵 $0\preceq K\preceq I$，作谱分解 $K = V\Lambda V^*$（$\Lambda=\operatorname{diag}(\lambda_1,\dots,\lambda_N)$，$V$ 酉阵）。独立抽取 $\xi_j\sim\mathrm{Bernoulli}(\lambda_j)$，记 $\Xi = \operatorname{diag}(\xi_1,\dots,\xi_N)$，并条件于 $\xi$ 从投影核 $P_\xi = V\Xi V^*$ 采样 $\Phi$。由上述结论与 Sylvester 恒等式，条件生成函数为

$$
\mathbb{E}\!\left[\prod_{i\in\Phi} z_i \,\middle|\, \xi\right]
  = \det\bigl(I_N + (Z-I)V\Xi V^*\bigr)
  = \det\bigl(I_N + \Xi\, V^*(Z-I)V\bigr).
$$

因对角阵 $\Xi$ 在行列式按行展开的每一项中对各独立变量 $\xi_j$ 均为线性，取期望仅将 $\Xi$ 替换为 $\mathbb{E}[\Xi]=\Lambda$，再逆用 Sylvester 恒等式即得一般概率生成函数：

$$
\mathbb{E}\!\left[\prod_{i\in\Phi} z_i\right]
  = \det\bigl(I_N + \Lambda V^*(Z-I)V\bigr)
  = \det\bigl(I_N + (Z-I)K\bigr). \tag{10.10}
$$

比较 $\prod_{i\in A}(z_i-1)$ 系数即证 ${\mathbb{P}}(A\subseteq\Phi)=\det(K_A)$，且同时直接读出 $|\Phi| = \operatorname{rank}(P_\xi) = \sum_{j=1}^N \xi_j$。

对一般局部紧空间 $(E,\mu)$，当 $\mathcal{K}_B$ 为迹类且 $f$ 支撑于 $B$ 时，局部过程的 Laplace 泛函由 Fredholm 行列式 $\mathcal{L}_\Phi(f) = \det\bigl(I - \sqrt{1-e^{-f}}\,\mathcal{K}\sqrt{1-e^{-f}}\bigr)$ 唯一决定，沿递增紧集序列 $B_m\uparrow E$ 利用 Kolmogorov 扩张定理即可由有限秩投影混合构造全局分布。(3) 中协方差公式直接由 $\mathbb{E}[\Phi(A)\Phi(B)] = \int_A\int_B \rho_2(x,y)\,\mu(\mathrm{d} x)\,\mu(\mathrm{d} y)$ 减去 $\mathbb{E}[\Phi(A)]\mathbb{E}[\Phi(B)]$ 得出。 $\blacksquare$

对投影 DPP，区域内部的方差项恰好抵消。剩余涨落由区域内外的关联决定，因而依赖核的空间衰减速度。

> [!IMPORTANT] 命题 10.9（投影 DPP 边界方差公式与超均匀性）
> 设 $\Phi$ 为自伴 DPP，核为 $K$。对任意 $A\in\mathcal{B}_b(E)$，成立方差恒等式
>
> $$
> \operatorname{Var}\bigl(\Phi(A)\bigr)
>   = \int_A K(x,x)\,\mu(\mathrm{d} x)
>     - \int_A\int_A |K(x,y)|^2\,\mu(\mathrm{d} x)\,\mu(\mathrm{d} y). \tag{10.11}
> $$
>
> 特别地，若 $\mathcal{K}$ 为正交投影算子（满足再生性 $\int_E |K(x,y)|^2\,\mu(\mathrm{d} y) = K(x,x)$），则
>
> $$
> \operatorname{Var}\bigl(\Phi(A)\bigr)
>   = \int_A \int_{A^c} |K(x,y)|^2\,\mu(\mathrm{d} x)\,\mu(\mathrm{d} y).
> $$
>
> 在 ${\mathbb{R}}^d$ 上，若平稳点过程满足 $\operatorname{Var}(\Phi(B_R)) / \mathrm{Vol}_d(B_R) \to 0$（$R\to\infty$，若有可积的截断对相关函数，则等价于静态结构因子 $S(k)\to 0$ 当 $k\to 0$），称其具**超均匀性**（hyperuniformity）。对无限二维复 Ginibre 过程（核 $K_\infty(z,w)=\frac{1}{\pi}e^{-(|z|^2+|w|^2)/2 + z\bar{w}}$），圆盘 $B_R=\{|z|\le R\}$ 内点数满足 $\mathbb{E}[\Phi(B_R)]=R^2$ 且
>
> $$
> \operatorname{Var}\bigl(\Phi(B_R)\bigr)
>   \sim \frac{R}{\sqrt{\pi}}
>   \qquad (R\to\infty), \tag{10.12}
> $$
>
> 方差严格按边界周长 $O(R)$ 而非面积 $O(R^2)$ 增长。

**证明.** 由二阶阶乘矩定义，$\mathbb{E}[\Phi(A)(\Phi(A)-1)] = \int_A\int_A \rho_2(x,y)\,\mu(\mathrm{d} x)\,\mu(\mathrm{d} y)$，加上 $\mathbb{E}[\Phi(A)]$ 再减去 $\mathbb{E}[\Phi(A)]^2$ 即得 (10.11)。当 $\mathcal{K}^2=\mathcal{K}$ 时，将首项改写为 $\int_A\int_E |K(x,y)|^2\,\mu(\mathrm{d} y)\,\mu(\mathrm{d} x)$ 并减去 $\int_A\int_A$ 项，立即得到跨界积分 $\int_A\int_{A^c}|K(x,y)|^2\,\mu(\mathrm{d} x)\,\mu(\mathrm{d} y)$。

对无限 Ginibre 核，直接验证 $|K_\infty(z,w)|^2 = \frac{1}{\pi^2}e^{-|z-w|^2}$ 且 $\int_{\mathbb{C}} |K_\infty(z,w)|^2\,\mathrm{d}^2 w = \frac{1}{\pi} = K_\infty(z,z)$，故为正交投影核。一方面，用极坐标沿 $\partial B_R$ 展开跨界积分（仅距离圆周 $O(1)$ 的边界带贡献，切向积分 $\int_{-\infty}^\infty e^{-t^2}\,\mathrm{d} t=\sqrt{\pi}$，法向内外双积分 $\int_0^\infty\int_0^\infty e^{-(u+v)^2}\,\mathrm{d} u\,\mathrm{d} v = \int_0^\infty s e^{-s^2}\,\mathrm{d} s = \frac{1}{2}$）：

$$
\operatorname{Var}\bigl(\Phi(B_R)\bigr)
  \sim \frac{2\pi R}{\pi^2}\cdot \sqrt{\pi}\cdot \frac{1}{2}
  = \frac{R}{\sqrt{\pi}}.
$$

另一方面，正交基函数 $\psi_j(z) = \frac{z^j}{\sqrt{\pi j!}}e^{-|z|^2/2}$（$j\ge 0$）在圆盘 $B_R$ 上依然两两正交，特征值为 $\lambda_j(R) = \int_{|z|\le R}|\psi_j(z)|^2\,\mathrm{d}^2 z = {\mathbb{P}}(\mathrm{Poisson}(R^2)\ge j+1)$。令 $X,Y\stackrel{\text{i.i.d.}}{\sim}\mathrm{Poisson}(R^2)$，则由定理 10.8(2) 可得精确表达式 $\operatorname{Var}(\Phi(B_R)) = \sum_{j=0}^\infty \lambda_j(R)(1-\lambda_j(R)) = \sum_{j=0}^\infty {\mathbb{P}}(Y\le j < X) = \frac{1}{2}\mathbb{E}[|X-Y|]$。因 $(X-Y)/(\sqrt{2}R)\xrightarrow{d}\mathcal{N}(0,1)$ 且 $\mathbb{E}[|\mathcal{N}(0,1)|]=\sqrt{2/\pi}$，亦严格导出 $\operatorname{Var}(\Phi(B_R))\sim \frac{1}{2}\cdot\sqrt{2}R\cdot\sqrt{2/\pi} = R/\sqrt{\pi}$。 $\blacksquare$

由 $n$ 个正交归一函数张成的投影核可直接生成随机矩阵特征值等经典 DPP，其边际相关函数计算依赖下面的基础积分引理。

> [!IMPORTANT] 引理 10.10（Gaudin–Mehta 再生核积分引理）
> 设 $\{\psi_0,\dots,\psi_{n-1}\}$ 为 $L^2(E,\mu)$ 中的标准正交系，令投影核 $K_n(x,y) \coloneqq \sum_{j=0}^{n-1}\psi_j(x)\overline{\psi_j(y)}$。则对任意 $2\le m\le n$ 成立
>
> $$
> \int_E \det\bigl(K_n(x_i,x_j)\bigr)_{i,j=1}^m\,\mu(\mathrm{d} x_m)
>   = (n - m + 1)\det\bigl(K_n(x_i,x_j)\bigr)_{i,j=1}^{m-1}. \tag{10.13}
> $$
>
> 特别地，若 $n$ 个粒子的对称联合概率密度为 $p_n(x_1,\dots,x_n) = \frac{1}{n!}\det(K_n(x_i,x_j))_{i,j=1}^n$，则其构型恰为核为 $K_n$ 的 DPP。

**证明.** 显然 $\int_E K_n(x,x)\,\mu(\mathrm{d} x)=n$ 且满足再生性 $\int_E K_n(x,z)K_n(z,y)\,\mu(\mathrm{d} z)=K_n(x,y)$。按置换 $\sigma\in S_m$ 展开行列式 $\sum_{\sigma\in S_m}\operatorname{sgn}(\sigma)\prod_{i=1}^m K_n(x_i,x_{\sigma(i)})$ 并对 $x_m$ 积分：
(1) 若 $\sigma(m)=m$，则 $\sigma|_{S_{m-1}}$ 符号不变，$K_n(x_m,x_m)$ 积出因子 $n$，合计贡献 $n\det(K_n(x_i,x_j))_{i,j=1}^{m-1}$；
(2) 若 $\sigma(m)=a\neq m$ 且 $\sigma(b)=m$（$b\in\{1,\dots,m-1\}$），在轮换分解中删去 $m$ 得到置换 $\widetilde{\sigma}\in S_{m-1}$（满足 $\widetilde{\sigma}(b)=a$），轮换长度减 $1$ 使符号反号：$\operatorname{sgn}(\sigma)=-\operatorname{sgn}(\widetilde{\sigma})$。对 $x_m$ 积分由再生性把 $K_n(x_b,x_m)K_n(x_m,x_a)$ 收缩为 $K_n(x_b,x_a)$。对每个固定 $\widetilde{\sigma}\in S_{m-1}$ 共有 $m-1$ 种插入位置 $b$，故合计贡献 $-(m-1)\det(K_n(x_i,x_j))_{i,j=1}^{m-1}$。合并两类即得 (10.13)。从 $m=n$ 递推至 $m=k+1$，即得 $\rho_k(x_1,\dots,x_k) = \frac{n!}{(n-k)!}\int_{E^{n-k}} p_n\,\mathrm{d}\mu^{\otimes(n-k)} = \det(K_n(x_i,x_j))_{i,j=1}^k$。 $\blacksquare$

> [!IMPORTANT] 定理 10.11（三大经典 DPP：均匀生成树、Ginibre 系综与圆周酉群 CUE）
> 1. **有限图均匀生成树（UST）**：设 $G=(V,E)$ 为有限连通图，任选每条边定向，记有向关联矩阵为 $B\in{\mathbb{R}}^{|V|\times |E|}$，图拉普拉斯矩阵为 $L=BB^T$。定义转移电流矩阵 $K_{\mathrm{UST}}\coloneqq B^T L^+ B\in{\mathbb{R}}^{|E|\times |E|}$（$L^+$ 为 Moore–Penrose 伪逆，$K_{\mathrm{UST}}$ 为到割空间 $\operatorname{im}(B^T)$ 的正交投影，对角元恰为边有效电阻）。则 $G$ 上均匀随机生成树 $T\subseteq E$ 恰是以 $K_{\mathrm{UST}}$ 为核的投影 DPP。
> 2. **复 Ginibre 特征值系综**：设 $G\in{\mathbb{C}}^{n\times n}$ 元素独立同分布于标准复高斯 $\mathcal{N}_{\mathbb{C}}(0,1)$（密度 $\frac{1}{\pi}e^{-|z|^2}$）。则 $G$ 的 $n$ 个特征值构成 ${\mathbb{C}}$ 上以 Bargmann–Fock 投影核
>
> $$
> K_n^{\mathrm{Gin}}(z,w)
>     = \frac{1}{\pi}e^{-(|z|^2+|w|^2)/2}\sum_{j=0}^{n-1}\frac{(z\bar{w})^j}{j!} \tag{10.14}
> $$
>
>   为核的 DPP。经 $w_j = z_j/\sqrt{n}$ 缩放后，经验谱测度趋于单位圆盘均匀分布（圆盘定律），边缘 $|w|=1+t/\sqrt{n}$ 处归一化密度趋于 $\frac{1}{2\pi}\operatorname{erfc}(\sqrt{2}\,t)$。
> 3. **圆周酉群 CUE 与正交多项式系综**：设 $U\in U(n)$ 服从 Haar 测度，其 $n$ 个特征角 $(\theta_1,\dots,\theta_n)\in[0,2\pi)^n$ 构成以 Dirichlet 核
>
> $$
> K_n^{\mathrm{CUE}}(\theta,\phi)
>     = \frac{1}{2\pi}\sum_{j=0}^{n-1} e^{ij(\theta-\phi)}
>     = \frac{e^{i(n-1)(\theta-\phi)/2}}{2\pi}\cdot
>       \frac{\sin\bigl(n(\theta-\phi)/2\bigr)}{\sin\bigl((\theta-\phi)/2\bigr)} \tag{10.15}
> $$
>
>   为核的 DPP。经微观缩放 $\theta_j = 2\pi x_j/n$ 后，重标度核的极限与正弦核 $K_{\sin}(x,y)=\frac{\sin(\pi(x-y))}{\pi(x-y)}$ 仅差不改变行列式的规范相位因子 $e^{i\pi(x-y)}$，从而点过程收敛至 $K_{\sin}$ 对应的 DPP；更一般地，形如 $p_n(x)\propto \prod_{j<k}(x_j-x_k)^2\prod_j w(x_j)$ 的 $\beta=2$ 随机矩阵（如 GUE）均是以正交多项式 Christoffel–Darboux 核为核的投影 DPP（直连第 11 章）。

**证明.** (1) 删去 $B$ 的任一行得满行秩矩阵 $\widetilde{B}\in{\mathbb{R}}^{(|V|-1)\times |E|}$，易验证 $\operatorname{im}(B^T)=\operatorname{im}(\widetilde{B}^T)$，故正交投影 $K_{\mathrm{UST}} = \widetilde{B}^T(\widetilde{B}\widetilde{B}^T)^{-1}\widetilde{B} = U^T U$，其中 $U \coloneqq (\widetilde{B}\widetilde{B}^T)^{-1/2}\widetilde{B}$ 满足 $U U^T = I_{|V|-1}$。由基尔霍夫矩阵树定理，对任意含 $|V|-1$ 条边的子集 $T\subseteq E$，$\det(\widetilde{B}_{:,T})^2 = \mathbf{1}_{\{T\text{ 为生成树}\}}$，且生成树总数为 $\tau(G) = \det(\widetilde{B}\widetilde{B}^T)$。因此

$$
\det\bigl((K_{\mathrm{UST}})_T\bigr)
  = \det(U_{:,T})^2
  = \frac{\det(\widetilde{B}_{:,T})^2}{\det(\widetilde{B}\widetilde{B}^T)}
  = \frac{\mathbf{1}_{\{T\text{ 为生成树}\}}}{\tau(G)},
$$

对照定理 10.8 证明中的投影 DPP 构造公式即证 UST 是以 $K_{\mathrm{UST}}$ 为核的投影 DPP。

(2) 经复 Schur 分解 $G=U(\operatorname{diag}(z)+T)U^*$ 并积分出严格上三角矩阵 $T$ 后，特征值联合密度为 $p_n(z)\propto \prod_{j<k}|z_j-z_k|^2\prod_{j=1}^n e^{-|z_j|^2}$。取 $L^2({\mathbb{C}},\mathrm{d}^2 z)$ 标准正交系 $\psi_j(z) = \frac{z^j}{\sqrt{\pi j!}}e^{-|z|^2/2}$（$j=0,\dots,n-1$），利用 Vandermonde 行列式可得 $p_n(z) = \frac{1}{n!}\det(K_n^{\mathrm{Gin}}(z_j,z_k))_{j,k=1}^n$（详见习题 10.3），再由引理 10.10 即得 DPP 结构。边缘剖面直接由 $\frac{1}{n}\cdot n K_n^{\mathrm{Gin}}(\sqrt{n}w,\sqrt{n}w) = \frac{1}{\pi}{\mathbb{P}}(\mathrm{Poisson}(n|w|^2)<n)$ 结合中心极限定理在 $|w|=1+t/\sqrt{n}$ 处化为 $\frac{1}{\pi}\Phi(-2t) = \frac{1}{2\pi}\operatorname{erfc}(\sqrt{2}\,t)$。

(3) 由 Weyl 积分公式，$U(n)$ 特征角联合密度为 $p_n(\theta) = \frac{1}{(2\pi)^n n!}\prod_{j<k}|e^{i\theta_j}-e^{i\theta_k}|^2$。取 $[0,2\pi)$ 上标准正交 Fourier 基 $\psi_j(\theta) = \frac{1}{\sqrt{2\pi}}e^{ij\theta}$（$0\le j\le n-1$），同样由 Vandermonde 恒等式与引理 10.10 即得核 (10.15)。令 $u=x-y$，重标度核为 $e^{i\pi(1-1/n)u}\sin(\pi u)/(n\sin(\pi u/n))$，在紧集上一致收敛至 $e^{i\pi u}K_{\sin}(x,y)$。对一般权函数 $w(x)$ 上的正交多项式 $\{p_j\}_{j=0}^{n-1}$，因 $\det(x_k^{j-1})$ 与 $\det(p_{j-1}(x_k))$ 仅差常数倍，同样推出 $K_n(x,y) = \sqrt{w(x)w(y)}\sum_{j=0}^{n-1} p_j(x)p_j(y)$。 $\blacksquare$

#### 例 10.12（积和式点过程（PPP）与玻色聚束正相关）

将行列式 $\det(A) = \sum_{\sigma}\operatorname{sgn}(\sigma)\prod_i A_{i,\sigma(i)}$ 改为去符号的**积和式**（permanent）$\operatorname{per}(A)\coloneqq \sum_{\sigma\in S_k}\prod_{i=1}^k A_{i,\sigma(i)}$，可得与 DPP 完全对偶的**积和式点过程**（permanental point process）：其 $k$-阶相关函数为 $\rho_k(x_1,\dots,x_k) = \operatorname{per}(K(x_i,x_j))_{i,j=1}^k$。与 Macchi–Soshnikov 定理形成鲜明对比，积和式点过程可由局部迹类正半定核 $K$ 构造，无需上界 $K\preceq I$：取协方差为 $\mathbb{E}[Z(x)\overline{Z(y)}]=K(x,y)$ 的圆对称中心复高斯随机场 $Z(x)$，以随机强度 $|Z(x)|^2\mu(\mathrm{d} x)$ 构造 Cox 过程 $\Phi$，由复高斯 Wick 定理立得

$$
\rho_k(x_1,\dots,x_k)
  = \mathbb{E}\!\left[\prod_{i=1}^k |Z(x_i)|^2\right]
  = \sum_{\sigma\in S_k}\prod_{i=1}^k \mathbb{E}\bigl[Z(x_i)\overline{Z(x_{\sigma(i)})}\bigr]
  = \operatorname{per}\bigl(K(x_i,x_j)\bigr)_{i,j=1}^k.
$$

此时对相关函数满足 $g(x,y) = 1 + \frac{|K(x,y)|^2}{K(x,x)K(y,y)} \ge 1$，特别地 $g(x,x)=2$，体现量子光学中的玻色子聚束效应；相应区域计数呈超分散性 $\operatorname{Var}(\Phi(A)) = \int_A K(x,x)\,\mathrm{d}\mu + \int_A\int_A |K(x,y)|^2\,\mathrm{d}\mu\,\mathrm{d}\mu \ge \mathbb{E}[\Phi(A)]$。费米排斥（DPP）、无记忆（Poisson）与玻色聚束（PPP）构成了空间相关结构的正负零三极。

> [!WARNING] DPP 核谱界误区与超均匀性在独立稀疏化下的脆弱性
> 在构造与应用 DPP 时须谨防两类典型错误：(1) **遗漏上界条件 $K\preceq I$**：有限集上任意半正定核 $K\succeq 0$ 可定义积和式点过程或高斯过程协方差，却未必定义合法 DPP——一旦 $K$ 存在特征值 $\lambda>1$，则补过程核 $I-K$ 失去半正定性，无法避免负概率，例如通过 $K=L(I+L)^{-1}$ 变换（$L$-系综）可将任意 $L\succeq 0$ 映射至 $[0,1]$ 谱区间；(2) **误以为超均匀性对随机丢失鲁棒**：若对二维超均匀 Ginibre 过程 $\Phi$ 的每个点独立以概率 $p\in(0,1)$ 保留（独立 $p$-稀疏化 $\Phi_p$），由全方差公式立得
>
> $$
> \operatorname{Var}\bigl(\Phi_p(B_R)\bigr)
>   = p^2\operatorname{Var}\bigl(\Phi(B_R)\bigr) + p(1-p)\mathbb{E}\bigl[\Phi(B_R)\bigr]
>   = O(R) + p(1-p)R^2
>   = \Theta(R^2).
> $$
>
> 哪怕仅随机丢失 $1\%$ 的采样点，独立二项噪声也会立即把 $O(R)$ 的边界方差标度彻底破坏回 $O(R^2)$ 的 Poisson 体积标度。

## 10.3 随机几何：镶嵌、布尔模型与随机几何图

将点过程赋予几何邻域、超平面分割或邻近连边，便进入随机几何领域。本节以 Mecke 公式与积分几何工具统一处理三类基础模型：Poisson–Voronoi 镶嵌、Poisson 超平面过程、布尔模型与随机几何图。

设 $\Phi\sim\mathrm{PPP}(\lambda\,\mathrm{d} x)$ 为 ${\mathbb{R}}^d$ 上强度 $\lambda>0$ 的齐次 Poisson 点过程。对每个核点 $x\in\Phi$，其**Voronoi 胞腔**（Voronoi cell）定义为

$$
C(x,\Phi)
  \coloneqq \bigl\{y\in{\mathbb{R}}^d : \|y-x\|_2 \le \|y-x'\|_2,\ \forall x'\in\Phi\bigr\},
$$

全体胞腔构成**Poisson–Voronoi 镶嵌**（Poisson–Voronoi tessellation），其对偶图为**Delaunay 三角剖分**（当且仅当两核点共享 $(d-1)$-维面时连边；计算几何算法参见卷五第 20 章）。由 Slivnyak–Mecke 定理，在 Palm 分布 ${\mathbb{P}}_\Phi^0 = \operatorname{Law}(\Phi+\delta_0)$ 下，原点处核点的胞腔 $C_0 \coloneqq C(0, \Phi+\delta_0)$ 严格定义为**典型 Voronoi 胞腔**（typical Voronoi cell）。

> [!IMPORTANT] 定理 10.13（二维 Poisson–Voronoi 典型胞腔均值特征）
> 设 $\Phi$ 为 ${\mathbb{R}}^2$ 上强度 $\lambda>0$ 的齐次 Poisson 点过程，$C_0$ 为典型 Voronoi 胞腔。则几乎必然每个 Voronoi 顶点度数均为 $3$（对偶 Delaunay 镶嵌由三角形组成），且顶点强度 $\lambda_V$、边强度 $\lambda_E$ 以及 $C_0$ 的面积、边数（顶点数）$N_0$ 与周长满足精确均值公式：
>
> $$
> \lambda_V = 2\lambda,\quad
>   \lambda_E = 3\lambda,\quad
>   \mathbb{E}[\operatorname{Area}(C_0)] = \frac{1}{\lambda},\quad
>   \mathbb{E}[N_0] = 6,\quad
>   \mathbb{E}[\operatorname{Per}(C_0)] = \frac{4}{\sqrt{\lambda}}. \tag{10.16}
> $$

**证明.** 在 ${\mathbb{R}}^2$ 上，齐次 Poisson 点集几乎必然无三点共线且无四点共圆，故每个 Voronoi 顶点恰为某唯一 Delaunay 三角形外心，其 Voronoi 度数为 $3$。

**面积**：取单位正方形 $W=[0,1]^2$。因几乎每个 $y\in W$ 属于唯一胞腔 $C(x,\Phi)$，由 Slivnyak–Mecke 公式 (10.5) 与平稳性：

$$
\begin{aligned}
1 = \mathbb{E}\!\left[\sum_{x\in\Phi}\int_W \mathbf{1}_{C(x,\Phi)}(y)\,\mathrm{d} y\right]
    &= \lambda \int_{{\mathbb{R}}^2}\int_W {\mathbb{P}}\bigl(y-x\in C_0\bigr)\,\mathrm{d} y\,\mathrm{d} x \\
    &= \lambda \int_W\!\int_{{\mathbb{R}}^2}{\mathbb{P}}(u\in C_0)\,\mathrm{d} u\,\mathrm{d} y
     = \lambda\,\mathbb{E}[\operatorname{Area}(C_0)],
\end{aligned}
$$

故 $\mathbb{E}[\operatorname{Area}(C_0)]=1/\lambda$。

**边数与顶点/边强度**：由每个顶点关联 $3$ 条半边、每条边有 $2$ 个端点，在窗口 $W_L=[-L,L]^2$ 上经 Mecke 双重计数得 $3\lambda_V = 2\lambda_E$。对 $W_L$ 内的有限平面 Voronoi 图应用 Euler 公式 $V_L - E_L + F_L = 2$，除以面积 $4L^2$ 并取期望令 $L\to\infty$（因胞腔直径具高斯型尾衰减，与边界 $\partial W_L$ 相交的胞腔、边与顶点数期望均为 $O(L)$，除 $L^2$ 后趋于 $0$，详见习题 10.4），即得平稳密度 Euler 关系 $\lambda_V - \lambda_E + \lambda = 0$。联立 $3\lambda_V=2\lambda_E$ 解得 $\lambda_V = 2\lambda$、$\lambda_E = 3\lambda$。再因每条 Voronoi 边被 $2$ 个胞腔共享，双重计数边-胞腔关联即得 $\lambda\,\mathbb{E}[N_0] = 2\lambda_E = 6\lambda$，故 $\mathbb{E}[N_0]=6$。

**周长**：每条 Voronoi 边位于两核点 $x_1,x_2\in\Phi$ 的中垂线 $L(x_1,x_2)$ 上，其上一点 $y$ 属于该边当且仅当开圆盘 $B(y,\|y-x_1\|_2)$ 不含 $\Phi\setminus\{x_1,x_2\}$ 的任何点。由二元 Mecke 公式 (10.6)（除以 $2$ 去除无序对重复计数），单位面积内总边长密度 $L_A$ 满足

$$
L_A
  = \frac{\lambda^2}{2}\int_{{\mathbb{R}}^2}\int_{L(0,x)}
    {\mathbb{P}}\bigl(\Phi(B(y,\|y\|_2))=0\bigr)\,\mathcal{H}^1(\mathrm{d} y)\,\mathrm{d} x.
$$

令 $\|x\|_2 = 2r$（极坐标面积元 $\mathrm{d} x = 2\pi(2r)\,\mathrm{d}(2r) = 8\pi r\,\mathrm{d} r$），沿中垂线以距中点 $x/2$ 的有向距离 $t\in{\mathbb{R}}$ 参数化 $y$，则 $\|y\|_2^2 = r^2 + t^2$ 且空盘概率为 $e^{-\lambda\pi(r^2+t^2)}$。于是

$$
L_A
  = 4\pi\lambda^2 \left(\int_0^\infty r e^{-\lambda\pi r^2}\,\mathrm{d} r\right)
    \left(\int_{-\infty}^\infty e^{-\lambda\pi t^2}\,\mathrm{d} t\right)
  = 4\pi\lambda^2 \cdot \frac{1}{2\lambda\pi} \cdot \frac{1}{\sqrt{\lambda}}
  = 2\sqrt{\lambda}.
$$

每条边被两胞腔共享，故典型胞腔平均周长为 $\mathbb{E}[\operatorname{Per}(C_0)] = 2L_A/\lambda = 4/\sqrt{\lambda}$。 $\blacksquare$

若将点过程移至超平面参数空间，便得到与经典积分几何直接对接的 Poisson 超平面过程。在 ${\mathbb{R}}^d$ 中，几乎每个超平面（除与 $e_d$ 平行者外）可由法向 $u\in S_+^{d-1}$（开上半单位球面 $\{u\in S^{d-1}:u_d>0\}$，赋归一化均匀概率测度 $\widetilde{\sigma}_{d-1}$）与有向距离 $p\in{\mathbb{R}}$ 唯一表示为 $H(p,u)\coloneqq \{x\in{\mathbb{R}}^d : \langle x,u\rangle = p\}$。称 ${\mathbb{R}}\times S_+^{d-1}$ 上强度测度为 $\Lambda(\mathrm{d} p\,\mathrm{d} u) = \gamma\,\mathrm{d} p\,\widetilde{\sigma}_{d-1}(\mathrm{d} u)$（$\gamma>0$）的 Poisson 点过程 $\mathcal{H}$ 为平稳各向同性**Poisson 超平面过程**（Poisson hyperplane process），其单位体积内超平面总 $(d-1)$-维面积的期望为 $\gamma$。

> [!IMPORTANT] 命题 10.14（Poisson 超平面相交公式、Cauchy–Crofton 公式与 Buffon 投针）
> 设 $\mathcal{H}$ 为 ${\mathbb{R}}^d$ 上强度 $\gamma>0$ 的平稳各向同性 Poisson 超平面过程，$\kappa_m \coloneqq \pi^{m/2}/\Gamma(m/2+1)$ 为 $m$ 维单位球体积。
>
> 1. **凸体平均宽度公式**：对任意紧凸体 $K\subset{\mathbb{R}}^d$，记支撑函数 $h_K(u)\coloneqq \sup_{x\in K}\langle x,u\rangle$ 及平均宽度 $\bar{b}(K)\coloneqq \int_{S^{d-1}}(h_K(u)+h_K(-u))\,\sigma_{d-1}(\mathrm{d} u)$（$\sigma_{d-1}$ 为 $S^{d-1}$ 上的归一化均匀概率测度），则穿过 $K$ 的超平面数服从 $\mathrm{Poisson}(\gamma\bar{b}(K))$。
> 2. **Cauchy–Crofton 公式**：对任意可求长曲线 $C\subset{\mathbb{R}}^d$（弧长 $\ell(C)$），期望交点数满足
>
> $$
> \mathbb{E}\!\left[\sum_{H\in\mathcal{H}} \#(C\cap H)\right]
>     = \frac{2\gamma\,\kappa_{d-1}}{d\,\kappa_d}\,\ell(C). \tag{10.17}
> $$
>
>   在平面 $d=2$ 中，$\frac{2\kappa_1}{2\kappa_2} = \frac{2}{\pi}$，即期望交点数为 $\frac{2\gamma}{\pi}\ell(C)$；当将随机直线换为间距 $D$ 的平行线族（线长度密度 $\gamma=1/D$）并随机投掷长度 $\ell\le D$ 的细针时，立得 **Buffon 投针概率** ${\mathbb{P}}(\text{相交}) = \frac{2\ell}{\pi D}$。

**证明.** (1) 对固定 $u\in S_+^{d-1}$，超平面 $H(p,u)$ 与紧凸体 $K$ 相交当且仅当 $p\in[-h_K(-u),\, h_K(u)]$，区间长度为 $b(K,u)=h_K(u)+h_K(-u)$。由 Poisson 点过程定义，命中集 $\{H:H\cap K\neq\emptyset\}$ 的点数服从 Poisson 分布，其参数为 $\gamma\int_{S_+^{d-1}} b(K,u)\,\widetilde{\sigma}_{d-1}(\mathrm{d} u) = \gamma\bar{b}(K)$。

(2) 先对长度 $L$ 的线段 $S=[0, Le_1]$ 计算：其宽度 $b(S,u)=L|u_1|$。由于单位球面 $S^{d-1}$ 面积为 $d\kappa_d$，而上半球面在超平面 $u_1=0$ 上投影的面积元缩放因子恰为 $u_1$、投影区域为单位 $(d-1)$-维球 $B_1^{d-1}$（体积 $\kappa_{d-1}$），故 $\int_{S^{d-1}}|u_1|\,\sigma_{d-1}(\mathrm{d} u) = \frac{2\kappa_{d-1}}{d\kappa_d}$，代入 (1) 即证线段情形的 (10.17)。由期望线性性，(10.17) 对任意折线成立；再对一般可求长曲线以内接折线逼近并应用单调收敛定理（几乎所有超平面仅横截有限次相交）即得一般公式。Buffon 情形中因 $\ell\le D$ 细针至多与一条平行线相交，交点数为 $\{0,1\}$ 指示变量，其概率恰等于期望交点数 $\frac{2\ell}{\pi D}$。 $\blacksquare$

另一大类基本随机几何对象是将独立随机颗粒附着在 Poisson 核点上形成的并集覆盖模型。设 $\Phi=\sum_i\delta_{x_i}\sim\mathrm{PPP}(\lambda\,\mathrm{d} x)$ 为 ${\mathbb{R}}^d$ 上齐次 Poisson 点过程，随机颗粒 $K_i$ 独立同分布且独立于 $\Phi$。设典型颗粒 $K_0$ 为分布旋转不变的紧凸体，满足 $\mathbb{E}[\mathrm{Vol}_d(K_0\oplus B_1^d)]<\infty$，使有界窗口几乎必然只与有限个颗粒相交。所得随机闭集

$$
Z \coloneqq \bigcup_{x_i\in\Phi} (x_i + K_i)
$$

称为**布尔模型**（Boolean model，或称胚-粒模型）。记紧凸体 $K\subset{\mathbb{R}}^d$ 的**Steiner 公式**为 $\mathrm{Vol}_d(K\oplus B_r^d) = \sum_{j=0}^d \kappa_{d-j} V_j(K)\,r^{d-j}$，其系数 $V_0(K),\dots,V_d(K)$ 称为**内蕴体积**（intrinsic volumes，与 Minkowski 泛函成固定比例；其中 $V_0=\chi$ 为 Euler 示性数，$V_d=\mathrm{Vol}_d$，$V_{d-1}=\frac{1}{2}\mathcal{H}^{d-1}(\partial K)$）。

> [!IMPORTANT] 定理 10.15（布尔模型的容量泛函、Minkowski 泛函密度与连续渗流相变）
> 1. **容量泛函与体积分数**：对任意紧测试集 $C\subset{\mathbb{R}}^d$，布尔模型 $Z$ 的**容量泛函**（capacity functional）为
>
> $$
> T_Z(C)
>     \coloneqq {\mathbb{P}}(Z\cap C\neq\emptyset)
>     = 1 - \exp\!\Bigl(-\lambda\,\mathbb{E}\bigl[\mathrm{Vol}_d\bigl(C\oplus(-K_0)\bigr)\bigr]\Bigr), \tag{10.18}
> $$
>
>   其中 $A\oplus B\coloneqq\{a+b:a\in A,b\in B\}$ 为 Minkowski 和。特别地，体积分数为 $p_Z \coloneqq {\mathbb{P}}(0\in Z) = 1 - e^{-\lambda\mathbb{E}[\mathrm{Vol}_d(K_0)]}$；取 $C=B_r^d$ 得球面接触分布 ${\mathbb{P}}(Z\cap B_r^d=\emptyset) = \exp\!\bigl(-\lambda\sum_{j=0}^d\kappa_{d-j}\mathbb{E}[V_j(K_0)]\,r^{d-j}\bigr)$。
> 2. **二维 Minkowski 密度公式**：设 $d=2$ 且颗粒各向同性，记 $\bar{A}\coloneqq\mathbb{E}[\operatorname{Area}(K_0)]$、$\bar{U}\coloneqq\mathbb{E}[\operatorname{Per}(K_0)]$，则 $Z$ 的比面积 $A_A$、比边界长度 $L_A$ 与比 Euler 示性数 $\chi_A$ 满足
>
> $$
> A_A = 1 - e^{-\lambda\bar{A}},\qquad
>     L_A = \lambda\bar{U} e^{-\lambda\bar{A}},\qquad
>     \chi_A = \left(\lambda - \frac{\lambda^2\bar{U}^2}{4\pi}\right)e^{-\lambda\bar{A}}. \tag{10.19}
> $$
> 3. **连续渗流临界阈值**：当 $d\ge 2$ 且 $K_0 = B_1^d$ 为确定性单位球时，记 $\theta(\lambda)\coloneqq {\mathbb{P}}(0\text{ 属于 }Z\cup B_1^d\text{ 的无穷连通分量})$。存在非平凡临界强度 $\lambda_c(d)\in(0,\infty)$ 使 $\lambda<\lambda_c(d)$ 时 $\theta(\lambda)=0$ 且原点连通至距离 $n$ 的概率指数衰减；$\lambda>\lambda_c(d)$ 时 $\theta(\lambda)>0$ 且几乎必然存在唯一无穷连通分量。

**证明.** (1) 将 $(x_i,K_i)$ 视为乘积空间上的独立标记 Poisson 点过程，强度测度为 $\lambda\,\mathrm{d} x\,\otimes\,\operatorname{Law}(K_0)$。事件 $\{Z\cap C=\emptyset\}$ 等价于区域 $\{(x,K) : (x+K)\cap C\neq\emptyset\} = \{(x,K): x\in C\oplus(-K)\}$ 内无任何标记点。由 Poisson 空隙概率立得 ${\mathbb{P}}(Z\cap C=\emptyset) = \exp(-\lambda\mathbb{E}[\mathrm{Vol}_d(C\oplus(-K_0))])$，即 (10.18)；代入 $C=\{0\}$ 与 Steiner 公式即得体积分数与球面接触分布。

(2) 比面积即 $p_Z=1-e^{-\lambda\bar{A}}$。对边界长度，颗粒 $x_i+K_i$ 边界上某点属于 $\partial Z$ 当且仅当它不被其余颗粒覆盖（由 Slivnyak–Mecke 概率为 $e^{-\lambda\bar{A}}$），由 Campbell 公式得 $L_A=\lambda\bar{U}e^{-\lambda\bar{A}}$。对 $\chi_A$，沿竖直方向 $e_2$ 应用 Morse 极值计数：每个独立暴露的颗粒最低点贡献 $+1$（密度 $\lambda e^{-\lambda\bar{A}}$），而两颗粒边界相交形成向上凹陷的暴露下角点使下水平集两分量合并、贡献 $-1$。两颗粒外法向角可写为 $\theta_1=\frac{3\pi}{2}-u$、$\theta_2=\frac{3\pi}{2}+v$（$u,v>0$ 且 $u+v<\pi$，确保空隙楔角完全朝下），横截 Jacobian 为 $\sin(\theta_2-\theta_1)=\sin(u+v)$，由各向同性平均 $(2\pi)^{-2}\iint_{u,v>0,\,u+v<\pi}\sin(u+v)\,\mathrm{d} u\,\mathrm{d} v = \frac{1}{4\pi}$，乘以 $\lambda^2\bar{U}^2$ 与暴露概率 $e^{-\lambda\bar{A}}$ 即得 $\chi_A$。

(3) 证明 $0<\lambda_c(d)<\infty$。下界：两单位球相交当且仅当球心距 $\le 2$，故从原点球出发逐层探索相交球簇时，每步新增球数被独立 $\mathrm{Poisson}(\lambda\,\mathrm{Vol}_d(B_2^d))$ 随机控制。当 $\lambda\le (2^d\kappa_d)^{-1}$ 时对应 Galton–Watson 分枝过程亚临界/临界（第 8 章），几乎必然灭绝，从而 $\lambda_c(d)\ge (2^d\kappa_d)^{-1}>0$。上界：将 ${\mathbb{R}}^d$ 剖分为边长 $s = \frac{2}{\sqrt{d+3}}$ 的格网立方体 $Q_z = z + [0,s)^d$（$z\in s{\mathbb{Z}}^d$）。任意两个相邻立方体内的两点最大距离恰为 $\sqrt{(2s)^2+(d-1)s^2} = 2$，故其单位球必相交。令格点 $z$“开放”当且仅当 $\Phi(Q_z)\ge 1$，各格点独立开放概率 $p(\lambda)=1-e^{-\lambda s^d}$。当 $\lambda$ 充分大时 $p(\lambda)$ 超过 ${\mathbb{Z}}^d$ 位点渗流临界概率 $p_c^{\mathrm{site}}({\mathbb{Z}}^d)<1$（如二维 Peierls 围道论证可证 $p_c^{\mathrm{site}}({\mathbb{Z}}^2)<1$，详见第 12 章），从而导出 $Z$ 中的无穷连通分量，故 $\lambda_c(d)<\infty$。次临界相的指数衰减可借助网格逼近上的 OSSS 随机化决策树不等式证得（详见第 12 章），超临界唯一性由 Burton–Keane 遍历论证保证。 $\blacksquare$

布尔模型刻画无限空间中常数尺度半径下的巨分量渗流相变；若将 $n$ 个点投放到二维单位环面 ${\mathbb{T}}^2=[0,1)^2$（赋环面欧氏距离 $d_{{\mathbb{T}}^2}$）上，并让连边半径 $r_n\to 0$ 以实现*全图连通*，则须将平均度数从常数阶提升至对数阶 $\ln n$，呈现与 Erdős–Rényi 随机图平行的尖锐双指数阈值。

> [!IMPORTANT] 定理 10.16（二维环面随机几何图连通尖锐阈值）
> 设 $\mathcal{X}_n=\{X_1,\dots,X_n\}$ 为二维单位环面 ${\mathbb{T}}^2$ 上独立均匀分布的随机点集，**随机几何图**（random geometric graph，RGG）$G(\mathcal{X}_n, r_n)$ 在 $d_{{\mathbb{T}}^2}(X_i,X_j)\le r_n$ 时连边。对任意固定实数 $c\in{\mathbb{R}}$，取半径满足
>
> $$
> \pi r_n^2 = \frac{\ln n + c}{n}. \tag{10.20}
> $$
>
> 记 $I_n$ 为 $G(\mathcal{X}_n, r_n)$ 中的孤立点数，则当 $n\to\infty$ 时 $I_n\xrightarrow{d}\mathrm{Poisson}(e^{-c})$，且孤立点消失与全图连通具有相同尖锐阈值：
>
> $$
> \lim_{n\to\infty}{\mathbb{P}}\bigl(G(\mathcal{X}_n, r_n)\text{ 连通}\bigr)
>   = \lim_{n\to\infty}{\mathbb{P}}(I_n = 0)
>   = \exp(-e^{-c}).
> $$

**证明要点.** 完整证明见习题 10.5，其逻辑由三大步骤构成：(1) **孤立点 Poisson 极限**：计算 $I_n$ 的 $k$-阶阶乘矩 $\mathbb{E}[(I_n)_k]$，两两间距 $>2r_n$ 的分离 $k$-元组贡献 $e^{-kc}$，而凡含间距 $\in(r_n,2r_n]$ 点对的团簇，因双圆盘并集面积至少为 $(1+\delta)\pi r_n^2$（$\delta = \frac{1}{3}+\frac{\sqrt{3}}{2\pi}>0.608$），在空洞概率与近邻体积双重压缩下以 $O(n^{-\delta}(\ln n)^k)\to 0$ 消失；(2) **排除小直径非孤立分量**（$|C|\ge 2$ 且 $\operatorname{diam}(C)\le 40r_n$）：取达成直径的两端点 $x_a,x_b$ 与极值顶点，当 $d\le r_n/2$ 时由双圆盘外缘带给 $O(1/\ln n)$ 界，当 $d\in(r_n/2,40r_n]$ 时利用左右半圆与极值顶点的额外空缺面积 $(1+\eta)\pi r_n^2$ 得 $O(n^{-\eta}(\ln n)^2)\to 0$；(3) **排除大直径分离分量**：以边长 $a_n\le r_n/7$ 的网格剖分 ${\mathbb{T}}^2$，任意两个直径 $>40r_n$ 的分离分量间必存在至少含 $190$ 格的 $8$-连通空格围道，Peierls 计数和给出 $O(n^{1-190/(49\pi)})\to 0$。 $\blacksquare$

#### 例 10.17（无线传感器网络的渗流半径与全图连通半径对比）

考虑在单位面积区域 ${\mathbb{T}}^2$ 内随机部署 $n=10^4$ 个通信半径相同的无线传感器。估计巨分量开始出现的尺度时，由二维单位圆盘布尔模型临界约化面积密度 $\pi\lambda_c(2)\approx 1.128$（即 $\lambda_c(2)\approx 0.359$；覆盖圆盘半径取 $r/2$ 时，对应连边度数阈值 $\pi r^2 n = 4\pi\lambda_c(2)\approx 4.512$），得到 $r_{\mathrm{perc}}\approx \sqrt{4.512/(\pi\cdot 10^4)}\approx 0.0120$，平均度数约 $4.51$。然而若要求*全网连通无孤立节点*（成功率 $95\%$，对应 $\exp(-e^{-c})=0.95\implies c\approx 2.97$），定理 10.16 给出 $\pi r_{\mathrm{conn}}^2 n = \ln(10^4) + 2.97 \approx 12.18$，需 $r_{\mathrm{conn}}\approx 0.0197$——发射覆盖面积须扩大至渗流阈值的 $2.7$ 倍，且该倍率随 $n$ 按 $\Theta(\ln n)$ 持续增长。

## 10.4 数值实验：精确 DPP 采样、超均匀标度与 Voronoi 几何

本节以纯 Python（NumPy 与 SciPy，固定随机种子）实现三合一空间点过程与随机几何数值验证：

1. **HKPV 精确有限 DPP 采样**：在 $14\times 14$ 二维环面格点上构造低通 Fourier 投影核（秩 $r=49$，密度 $\rho=1/4$），实现 Hough–Krishnapur–Peres–Virág（HKPV）谱分解 + 逐步 Gram–Schmidt 条件化采样算法，检验点总数恒等于 $49$、近邻对相关函数 $g(1)$ 严格匹配理论排斥值，且子区域计数方差远低于同密度独立二项采样；
2. **复 Ginibre vs Poisson 的 Ripley $K$-函数与超均匀标度**：对 $n=80$ 复 Ginibre 矩阵做 $160$ 次采样，在体域内对比 Ripley $K$-函数 $K(r) = \pi(r^2-1+e^{-r^2})$ 与 Poisson 的 $\pi r^2$，并在半径 $R\in[1.5, 5.5]$ 上拟合方差幂律斜率，直接印证 $\operatorname{Var}(N(B_R))\sim R/\sqrt{\pi}\propto R$ 对照 Poisson 的 $R^2$；
3. **二维环面 Poisson–Voronoi 镶嵌**：通过 $3\times 3$ 周期镜像拼接与 `scipy.spatial.Voronoi` 精确计算环面上所有胞腔的边数直方图、面积均值与周长均值，验证定理 10.13 的平均边数 $6$ 与周长公式 $4/\sqrt{\lambda}$。

### HKPV 精确 DPP 采样、Ginibre 超均匀标度与 2D 环面 Voronoi 验证

```python
import numpy as np
from scipy.spatial import Voronoi

rng = np.random.default_rng(10)

def sample_dpp_eig(evals, evecs, rng):
    # HKPV 两阶段采样: Bernoulli 选基 + 逐步条件化正交投影
    keep = rng.random(len(evals)) < evals
    V = evecs[:, keep].copy()
    r = V.shape[1]
    chosen = np.empty(r, dtype=int)
    for k in range(r):
        p = np.maximum(np.sum(np.abs(V) ** 2, axis=1), 0.0)
        p /= p.sum()
        idx = int(rng.choice(len(p), p=p))
        chosen[k] = idx
        e = V[idx] / np.linalg.norm(V[idx])
        V -= np.outer(V @ e.conj(), e)
    return chosen

# 1. 二维 $14\times 14$ 网格低通 Fourier 投影 DPP (秩 49)
m = 14
N_g = m * m
gx, gy = np.meshgrid(np.arange(m), np.arange(m), indexing='ij')
coords = np.column_stack([gx.ravel(), gy.ravel()])
freqs = np.array([(a, b) for a in range(-3, 4)
                  for b in range(-3, 4)])
U_f = np.exp(2j * np.pi * (coords @ freqs.T) / m) / m
K_g = (U_f @ U_f.conj().T).real
K_g = 0.5 * (K_g + K_g.T)
ev_g, evec_g = np.linalg.eigh(K_g)
assert np.all(ev_g >= -1e-10) and np.all(ev_g <= 1.0 + 1e-10)
ev_g = np.clip(ev_g, 0.0, 1.0)
rank_g = int(np.sum(ev_g > 0.5))
assert rank_g == 49

trials_g = 240
box = (coords[:, 0] < 7) & (coords[:, 1] < 7)
cnt_dpp, cnt_bin = np.empty(trials_g), np.empty(trials_g)
nn_hits = 0
for t in range(trials_g):
    pts = sample_dpp_eig(ev_g, evec_g, rng)
    assert len(pts) == rank_g
    ind = np.zeros(N_g, dtype=bool)
    ind[pts] = True
    cnt_dpp[t] = ind[box].sum()
    cnt_bin[t] = rng.binomial(int(box.sum()), rank_g / N_g)
    mat = ind.reshape(m, m)
    nn_hits += int(np.sum(mat & np.roll(mat, 1, axis=0)))

rho_g = rank_g / N_g
g1_emp = (nn_hits / (trials_g * N_g)) / (rho_g ** 2)
g1_th = 1.0 - (K_g[0, 1] / rho_g) ** 2
vd_g, vb_g = float(np.var(cnt_dpp)), float(np.var(cnt_bin))
assert abs(g1_emp - g1_th) < 0.05 and vd_g < 0.5 * vb_g
print(f"GridDPP r={rank_g}: g(1)={g1_emp:.3f} (th={g1_th:.3f}) "
      f"var={vd_g:.2f} vs bin={vb_g:.2f}")

# 2. Ginibre vs Poisson: Ripley $K$-函数与超均匀方差标度
n_g, tr_g = 80, 160
radii = np.array([1.5, 2.5, 3.5, 4.5, 5.5])
gin_c = np.zeros((tr_g, len(radii)))
poi_c = np.zeros((tr_g, len(radii)))
r_k = np.array([0.5, 1.0, 1.5, 2.0])
Kg_acc, Kp_acc = np.zeros(len(r_k)), np.zeros(len(r_k))
nc_g, nc_p = 0, 0
for t in range(tr_g):
    A = rng.normal(size=(n_g, n_g))
    B = rng.normal(size=(n_g, n_g))
    z = np.linalg.eigvals((A + 1j * B) / np.sqrt(2.0))
    rz = np.abs(z)
    gin_c[t] = [np.sum(rz <= R) for R in radii]
    np_v = rng.poisson(n_g)
    rp = np.sqrt(n_g * rng.random(np_v))
    w = rp * np.exp(2j * np.pi * rng.random(np_v))
    poi_c[t] = [np.sum(rp <= R) for R in radii]
    cg = z[rz <= 4.0]
    if len(cg) > 0:
        dg = np.abs(cg[:, None] - z[None, :])
        nc_g += len(cg)
        for j, rr in enumerate(r_k):
            Kg_acc[j] += np.sum((dg > 0.0) & (dg <= rr))
    cp = w[rp <= 4.0]
    if len(cp) > 0:
        dp = np.abs(cp[:, None] - w[None, :])
        nc_p += len(cp)
        for j, rr in enumerate(r_k):
            Kp_acc[j] += np.sum((dp > 0.0) & (dp <= rr))

Kg_e = Kg_acc / (nc_g / np.pi)
Kp_e = Kp_acc / (nc_p / np.pi)
Kg_t = np.pi * (r_k ** 2 - 1.0 + np.exp(-(r_k ** 2)))
Kp_t = np.pi * (r_k ** 2)
vg, vp = np.var(gin_c, axis=0), np.var(poi_c, axis=0)
sg = float(np.polyfit(np.log(radii), np.log(vg), 1)[0])
sp = float(np.polyfit(np.log(radii), np.log(vp), 1)[0])
assert np.max(np.abs(Kg_e - Kg_t)) < 0.35
assert np.max(np.abs(Kp_e - Kp_t)) < 0.45
assert 0.75 < sg < 1.25 and 1.65 < sp < 2.35
print("Ripley K(r):")
for rr, kg, kt, kp, pt in zip(r_k, Kg_e, Kg_t, Kp_e, Kp_t):
    print(f"  r={rr:.1f}: Gin={kg:.2f} (th={kt:.2f}) "
          f"Poi={kp:.2f} (th={pt:.2f})")
print(f"Var slope: Gin={sg:.2f} (th=1.00) "
      f"Poi={sp:.2f} (th=2.00)")
for R, g_v, p_v in zip(radii, vg, vp):
    print(f"  R={R:.1f}: VarGin={g_v:.2f} "
          f"(th={R/np.sqrt(np.pi):.2f}) "
          f"VarPoi={p_v:.2f} (th={R**2:.2f})")

# 3. 二维单位环面 Poisson-Voronoi 镶嵌边数与周长验证
n_v = rng.poisson(400.0)
pts0 = rng.random((n_v, 2))
sh = np.array([(dx, dy) for dx in (-1, 0, 1)
               for dy in (-1, 0, 1)], dtype=float)
vor = Voronoi(np.vstack([pts0 + s for s in sh]))
off = 4 * n_v
ec = np.empty(n_v, dtype=int)
per, ar = np.empty(n_v), np.empty(n_v)
for i in range(n_v):
    reg = vor.regions[vor.point_region[off + i]]
    assert len(reg) >= 3 and -1 not in reg
    v = vor.vertices[reg]
    c = v.mean(axis=0)
    ang = np.arctan2(v[:, 1] - c[1], v[:, 0] - c[0])
    v = v[np.argsort(ang)]
    ec[i] = len(reg)
    nv = np.roll(v, -1, axis=0)
    per[i] = np.sum(np.linalg.norm(nv - v, axis=1))
    ar[i] = 0.5 * abs(np.sum(v[:, 0] * nv[:, 1]
                             - nv[:, 0] * v[:, 1]))

me, mp, ma = float(ec.mean()), float(per.mean()), float(ar.mean())
th_p = 4.0 / np.sqrt(n_v)
assert abs(me - 6.0) < 1e-12 and abs(ma - 1.0 / n_v) < 1e-12
assert abs(mp - th_p) / th_p < 0.05
hist = {k: int(np.sum(ec == k)) for k in range(3, 10)}
print(f"Voronoi n={n_v}: edges={me:.4f} "
      f"perim={mp:.4f} (th={th_p:.4f})")
print(f"  hist(3..9)={hist}")
```

**实际运行输出与解读**：

```text
GridDPP r=49: g(1)=0.586 (th=0.588) var=2.50 vs bin=8.24
Ripley K(r):
  r=0.5: Gin=0.10 (th=0.09) Poi=0.93 (th=0.79)
  r=1.0: Gin=1.13 (th=1.16) Poi=3.25 (th=3.14)
  r=1.5: Gin=4.28 (th=4.26) Poi=7.04 (th=7.07)
  r=2.0: Gin=9.47 (th=9.48) Poi=12.47 (th=12.57)
Var slope: Gin=0.98 (th=1.00) Poi=1.95 (th=2.00)
  R=1.5: VarGin=0.89 (th=0.85) VarPoi=2.56 (th=2.25)
  R=2.5: VarGin=1.37 (th=1.41) VarPoi=7.12 (th=6.25)
  R=3.5: VarGin=1.69 (th=1.97) VarPoi=14.13 (th=12.25)
  R=4.5: VarGin=2.52 (th=2.54) VarPoi=21.50 (th=20.25)
  R=5.5: VarGin=3.29 (th=3.10) VarPoi=32.75 (th=30.25)
Voronoi n=379: edges=6.0000 perim=0.2071 (th=0.2055)
  hist(3..9)={3: 1, 4: 44, 5: 98, 6: 117, 7: 70, 8: 29, 9: 19}
```

三项数值实验精确复现了本章全部核心结构：(1) HKPV 算法生成的秩-$49$ 网格投影 DPP 在 $240$ 次采样中点数恒定为 $49$，经验近邻对相关函数 $g(1)=0.586$ 紧贴理论值 $0.588$，且 $7\times 7$ 子块方差仅为 $2.50$（不足同密度独立二项方差 $8.24$ 的三分之一）；(2) 复 Ginibre 特征值在 $r=0.5$ 处的 Ripley $K$-函数仅为 $0.10$（理论值 $0.09$），远小于 Poisson 的 $0.93$（体现强烈短程排斥），且对数方差拟合斜率分别为 $0.98$（超均匀边界律 $O(R)$）与 $1.95$（Poisson 面积律 $O(R^2)$），各半径处方差值紧贴 $R/\sqrt{\pi}$；(3) 二维环面上的 Poisson–Voronoi 镶嵌因无边界效应使 Euler 公式代数精确成立，平均边数恒为 $6.0000$（众数位于 $5$ 与 $6$ 边形），经验平均周长 $0.2071$ 与 Mecke 理论值 $4/\sqrt{379}\approx 0.2055$ 偏差不足 $0.8\%$。

> [!NOTE] 多维视角与跨卷贯通：点构型、谱排斥与随机几何
> 本章建立的点过程与随机几何理论在全书数学结构中承担着核心枢纽作用：
>
> 1. **计算几何、图论与电网络接口**：Poisson–Voronoi 与 Delaunay 对偶直接衔接卷五第 20 章的凸包与计算几何算法；均匀生成树（UST）的转移电流投影核 $K=B^T L^+ B$ 将基尔霍夫矩阵树定理、图拉普拉斯有效电阻与行列式点过程融为一体。
> 2. **随机矩阵、渗流与共形概率接口**：Ginibre 系综、CUE 正弦核与正交多项式 Christoffel–Darboux 核直连本卷第 11 章的 Tracy–Widom 边缘普适性与自由概率；布尔模型连续渗流与 OSSS 尖锐相变原理直接衔接本卷第 12 章的格点渗流与 Fortuin–Kasteleyn 随机簇模型；而二维库仑排斥粒子系综的对数势涨落通向第 13 章的二维高斯自由场（GFF）。
> 3. **统计实验设计与机器学习采样接口**：有限 DPP 的 $L$-系综作为兼顾质量与多样性的子集采样工具，广泛应用于核矩阵 Nyström 低秩逼近、主动学习与本卷第 16 章的最优实验设计；超均匀点集则在准蒙特卡洛数值积分中可将方差收敛阶从 $O(N^{-1})$ 加速至 $O(N^{-1-1/d})$。

## 本章习题

1. **10.1** **[基础]**  设 $\Phi$ 为 ${\mathbb{R}}^2$ 上强度 $\lambda>0$ 的齐次 Poisson 点过程。利用 Slivnyak–Mecke 定理 10.5，求典型点到其最近邻点的欧氏距离 $D_1 \coloneqq \min_{x\in\Phi\setminus\{0\}}\|x\|_2$（在 Palm 分布 ${\mathbb{P}}_\Phi^0$ 下）的分布函数与概率密度（Rayleigh 分布），并计算其精确期望 $\mathbb{E}^0[D_1]$ 与方差 $\operatorname{Var}^0(D_1)$。
2. **10.2** **[基础]**  设 $\Phi$ 为有限集 $E=\{1,\dots,N\}$ 上以 Hermitian 矩阵 $K$（$0\preceq K\preceq I$）为核的行列式点过程。(a) 直接由一阶、二阶相关函数（或生成函数 (10.10)）推导总点数 $|\Phi|$ 的精确期望 $\mathbb{E}[|\Phi|]=\operatorname{Tr}(K)$ 与方差 $\operatorname{Var}(|\Phi|)=\operatorname{Tr}(K(I-K))$；(b) 由此严格证明：若 $K$ 为正交投影矩阵（特征值全为 $0$ 或 $1$），则 $|\Phi|=\operatorname{rank}(K)$ 几乎必然恒成立。
3. **10.3** **[进阶]**  已知 $n$-维复 Ginibre 矩阵（元素独立同分布于 $\mathcal{N}_{\mathbb{C}}(0,1)$）的特征值对称联合概率密度为 $p_n(z_1,\dots,z_n) = \frac{1}{Z_n}\prod_{1\le j<k\le n}|z_j-z_k|^2\prod_{j=1}^n e^{-|z_j|^2}$。利用标准正交函数系 $\psi_j(z)=\frac{z^j}{\sqrt{\pi j!}}e^{-|z|^2/2}$（$j=0,\dots,n-1$）、Vandermonde 行列式以及引理 10.10，求归一化常数 $Z_n$ 并严格证明该特征值点过程恰是以 Bargmann–Fock 核 (10.14) 为核的 DPP。
4. **10.4** **[进阶]**  结合平面图 Euler 公式（$V-E+F=2$）与 Mecke 双重计数，补全定理 10.13 中二维齐次 Poisson–Voronoi 典型胞腔平均边数 $\mathbb{E}[N_0]=6$ 的严格证明，具体包括：(a) 给出窗口 $W_L=[-L,L]^2$ 上相交边界 $\partial W_L$ 的胞腔数期望为 $O(L)$ 的控制界；(b) 由此严格推出 $\lambda_V-\lambda_E+\lambda=0$、$\lambda_V=2\lambda$、$\lambda_E=3\lambda$ 及 $\mathbb{E}[N_0]=6$。
5. **10.5** **[挑战]**  完整证明定理 10.16：设 $\mathcal{X}_n$ 为二维单位环面 ${\mathbb{T}}^2$ 上 $n$ 个独立均匀点，$\pi r_n^2 = (\ln n + c)/n$（$c\in{\mathbb{R}}$ 固定）。(a) 用阶乘矩法证明孤立点数 $I_n\xrightarrow{d}\mathrm{Poisson}(e^{-c})$；(b) 证明以趋于 $1$ 的概率，不存在直径 $\le 40r_n$ 的非孤立分量，且直径 $>40r_n$ 的分量至多一个，证明 ${\mathbb{P}}(G(\mathcal{X}_n,r_n)\text{ 连通}) \to \exp(-e^{-c})$。
6. **10.6** **[编程]**  编写自包含 Python 程序，对 $n=100$ 的复 Ginibre 矩阵（按 $1/\sqrt{n}$ 缩放至单位圆盘）作蒙特卡洛抽样，并在 $[-1.25,1.25]^2$ 的 $100\times 100$ 网格上计算截断 Bargmann–Fock 核的一点归一化密度 $\frac{1}{n}\widetilde{\rho}_n(w)$：验证 (a) 内部圆盘定律均匀密度 $1/\pi$ 与网格总质量归一化；(b) 圆盘边缘 $|w|\approx 1$ 处经验径向密度与互补误差函数剖面 $\frac{1}{2\pi}\operatorname{erfc}(\sqrt{2n}(r-1))$ 的吻合度并输出字符密度剖面图；(c) 微观标度下对相关函数 $g(s)$ 与 $1-e^{-s^2}$ 的近零排斥特征。
