# 第 19 章 代数统计、图模型 Markov 性质与奇异学习理论

> [!TIP] 用交换代数、环面理想与奇点消解刻画统计模型
> 经典参数统计推断（第 5 章）依托两条隐含假设：参数空间局部同胚于欧氏开集，且真值处 Fisher 信息阵严格正定。一旦进入高维列联表、条件独立图模型、隐变量混合、低秩矩阵分解与神经网络，这些前提可能失效。许多离散模型可用多项式方程与不等式刻画，其参数空间可出现奇点；连续参数对称性与节点退化也可能导致 Fisher 信息阵奇异，经典极大似然渐近正态性与 AIC/BIC 复杂度惩罚不再成立。
>
> 本章将第 5–6 章、第 15 章的概率统计主线与卷四第 9、17 章的交换代数及计算代数几何工具汇合，循三条轴线展开：
>
> 1. **离散指数族、环面簇与 Markov 基**：将对数线性模型识别为设计矩阵 $A$ 生成的环面簇，以凸对偶证明 Birch 极大似然存在唯一性定理，刻画最大似然度（ML degree），并完整证明连接离散条件采样与交换代数的 Diaconis–Sturmfels 基本定理；
> 2. **图模型条件独立性与潜变量可识别性**：以 Möbius 反演证明无向图 Hammersley–Clifford 定理，借条件独立理想的准素分解揭示隐含约束与奇异点集，建立高斯精度阵零结构、潜变量消元理想、系统发育压平秩不变量与 Kruskal 张量唯一性；
> 3. **奇异学习理论（SLT）**：引入状态 Zeta 函数，借助 Hironaka 奇点消解将 Kullback–Leibler（KL）散度与先验局部法正交叉化，导出实对数正则阈值（RLCT $\lambda$）与多重数 $m$ 的精确单项式公式、Watanabe 自由能与泛化误差渐近律，以及无须预先求得 $\lambda$ 的 WAIC 与 WBIC 信息准则。

## 19.1 离散指数族、环面簇与 Markov 基

从代数几何视角审视，许多统计模型可视为正则指数族参数空间中的半代数子集。回顾第 5 章，设 $\{P_\eta : \eta\in N\}$ 为定义在自然参数开集 $N\subseteq{\mathbb{R}}^k$ 上的正则指数族，充分统计量为 $T(X)$，对数配分函数为 $\varphi(\eta)$，均值参数化映射为 $\zeta(\eta) = \nabla\varphi(\eta) = \mathbb{E}_\eta[T(X)]$。称 ${\mathbb{R}}^k$ 中有限个由多项式等式 $h=0$ 与严格不等式 $f>0$ 截出的集合的有限并为**半代数集**（semi-algebraic set）；若存在开集 $\bar{N}\subseteq{\mathbb{R}}^k$、微分同胚 $g:N\to\bar{N}$ 与半代数集 $V\subseteq{\mathbb{R}}^k$ 使子模型参数空间满足 $M = g^{-1}(V\cap\bar{N})$，称 $\{P_\eta : \eta\in M\}$ 为**代数指数族**（algebraic exponential family）。由实代数几何中的 Tarski–Seidenberg 定理，半代数集在有理映射下的像仍为半代数集，故绝大多数多项式或有理参数化的离散与高斯模型（包括潜变量边缘模型）均自动落入该框架。

在离散有限状态空间 $[m] \coloneqq \{1,\dots,m\}$ 上，开概率单纯形 $\Delta_{m-1}^\circ \coloneqq \{p\in{\mathbb{R}}_{>0}^m : \sum_{j=1}^m p_j = 1\}$ 构成正则多项分布族的均值参数空间。对数线性模型正是其中的环面子簇。

> [!NOTE] 定义 19.1（环面统计模型、环面理想与边缘多面体）
> 设非负整数设计矩阵 $A = (a_1,\dots,a_m)\in{\mathbb{Z}}_{\ge 0}^{d\times m}$ 的行空间包含全一向量 $\mathbf{1}_m^T$（即存在 $c\in{\mathbb{R}}^d$ 使 $c^T A = \mathbf{1}_m^T$）。记 $\xi^{a_j} \coloneqq \prod_{i=1}^d \xi_i^{a_{ij}}$，定义由 $A$ 诱导的**环面统计模型**（toric statistical model，即离散对数线性模型）为
>
> $$
> \begin{aligned}
> \mathcal{M}_A &\coloneqq \Bigl\{ p\in\Delta_{m-1}^\circ : \exists\,\theta\in{\mathbb{R}}^d,\; p_j = \frac{\exp\langle\theta, a_j\rangle}{\sum_{k=1}^m \exp\langle\theta, a_k\rangle} \Bigr\}  \\
>   &= \Bigl\{ p\in\Delta_{m-1}^\circ : \exists\,\xi\in{\mathbb{R}}_{>0}^d,\; p_j = \frac{\xi^{a_j}}{\sum_{k=1}^m \xi^{a_k}} \Bigr\}.
> \end{aligned} \tag{19.1}
> $$
>
> 在域 ${\mathbb{K}}$（取 ${\mathbb{R}}$ 或 ${\mathbb{C}}$）上考虑环同态 $\phi_A:{\mathbb{K}}[p_1,\dots,p_m]\to{\mathbb{K}}[t_1^{\pm 1},\dots,t_d^{\pm 1}]$，$\phi_A(p_j) \coloneqq t^{a_j}$。其核称为**环面理想**（toric ideal）：
>
> $$
> I_A \coloneqq \ker(\phi_A) = \bigl\langle p^{u^+} - p^{u^-} : u\in\ker_{\mathbb{Z}}(A) \bigr\rangle, \tag{19.2}
> $$
>
> 其中 $u = u^+ - u^-$ 为整数核向量 $u\in\ker_{\mathbb{Z}}(A) \coloneqq \{u\in{\mathbb{Z}}^m : Au = 0\}$ 的正负部唯一分解（$u^+, u^-\in{\mathbb{Z}}_{\ge 0}^m$ 且 $\operatorname{supp}(u^+)\cap\operatorname{supp}(u^-)=\emptyset$）。称 $I_A$ 定义的仿射代数簇 $X_A \coloneqq V(I_A)$ 为**环面簇**（toric variety），称 $A$ 的列向量凸包
>
> $$
> P_A \coloneqq \mathrm{conv}\{a_1,\dots,a_m\} \subseteq {\mathbb{R}}^d
> $$
>
> 为**边缘多面体**（marginal polytope）。

条件 $\mathbf{1}_m^T\in\mathrm{row}(A)$ 保证对任意 $u\in\ker_{\mathbb{Z}}(A)$ 均有 $\sum_{j=1}^m u_j = c^T A u = 0$，即 $\sum_j u_j^+ = \sum_j u_j^-$，因此 $I_A$ 是齐次二项式理想；同时 $p\in\mathcal{M}_A$ 当且仅当 $p\in X_A\cap\Delta_{m-1}^\circ$，而其欧氏闭包 $\overline{\mathcal{M}}_A = X_A\cap\Delta_{m-1}$ 将边界零概率分布纳入统一描述。

给定独立同分布观测频数向量（列联表）$u\in{\mathbb{Z}}_{\ge 0}^m$，样本量 $N \coloneqq \sum_{j=1}^m u_j > 0$，经验频率 $\bar{u} \coloneqq u / N \in \Delta_{m-1}$，对数线性模型 (19.1) 的充分统计量为 $t = Au$（归一化充分统计量 $\bar{t} \coloneqq A\bar{u}\in P_A$）。极大似然估计的存在唯一性完全由 $\bar{t}$ 在多面体 $P_A$ 中的几何位置决定。

> [!IMPORTANT] 定理 19.2（Birch 定理）
> 设 $A\in{\mathbb{Z}}_{\ge 0}^{d\times m}$ 满足 $\mathbf{1}_m^T\in\mathrm{row}(A)$，经验频率 $\bar{u}\in\Delta_{m-1}$，充分统计量 $\bar{t} = A\bar{u}\in P_A$。则：
>
> 1. 开模型 $\mathcal{M}_A$ 上对数似然 $\ell(p) \coloneqq \sum_{j=1}^m \bar{u}_j \log p_j$ 存在极大似然估计（MLE）$\widehat{p}\in\mathcal{M}_A$，当且仅当 $\bar{t}$ 落入边缘多面体 $P_A$ 的相对内部 $\mathrm{relint}(P_A)$；若存在，则 $\widehat{p}$ 唯一，且是 $\mathcal{M}_A$ 中满足矩匹配方程
>
> $$
> A\widehat{p} = A\bar{u} = \bar{t} \tag{19.3}
> $$
>
>   的唯一分布。
> 2. 在扩展闭包 $\overline{\mathcal{M}}_A = X_A\cap\Delta_{m-1}$ 上，MLE 恒唯一存在并满足 (19.3)；其支集 $\{j\in[m] : \widehat{p}_j > 0\}$ 恰好是包含 $\bar{t}$ 于相对内部的 $P_A$ 的唯一极小面 $F$ 所对应的列指标集。

**证明.** (1) 在自然参数 $\theta\in{\mathbb{R}}^d$ 下，记对数配分函数 $\psi(\theta) \coloneqq \log\sum_{j=1}^m e^{\langle\theta, a_j\rangle}$ 与概率向量 $p(\theta)_j \coloneqq e^{\langle\theta,a_j\rangle - \psi(\theta)}$，则平均对数似然为 $\widetilde{\ell}(\theta) = \langle\theta, \bar{t}\rangle - \psi(\theta)$。直接求导得（与第 5 章指数族凸对偶一致）

$$
\nabla\widetilde{\ell}(\theta) = \bar{t} - A p(\theta), \qquad
  -\nabla^2\widetilde{\ell}(\theta) = A\bigl(\operatorname{diag}(p(\theta)) - p(\theta)p(\theta)^T\bigr)A^T \succeq 0.
$$

对任意 $v\in{\mathbb{R}}^d$，$v^T(-\nabla^2\widetilde{\ell}(\theta))v = \operatorname{Var}_{p(\theta)}(\langle v, a_J\rangle) = 0$ 当且仅当 $A^T v \in {\mathbb{R}}\mathbf{1}_m$。记子空间 $L \coloneqq \{v\in{\mathbb{R}}^d : A^T v\in{\mathbb{R}}\mathbf{1}_m\}$，由于沿 $L$ 平移 $\theta$ 仅给 $\langle\theta, a_j\rangle$ 加上公共常数而不改变 $p(\theta)$ 与 $\widetilde{\ell}(\theta)$，将 $\widetilde{\ell}$ 限制于正交补 $L^\perp$ 上便得严格凹函数。因此任意临界点 $A p(\widehat{\theta}) = \bar{t}$ 必对应唯一全局极大值点 $\widehat{p} = p(\widehat{\theta})\in\mathcal{M}_A$。

下证存在性与 $\bar{t}\in\mathrm{relint}(P_A)$ 的等价性。必要性显然：若存在 $\widehat{p}\in\Delta_{m-1}^\circ$ 满足 $A\widehat{p}=\bar{t}$，则 $\bar{t} = \sum_{j=1}^m \widehat{p}_j a_j$ 为全正权重凸组合，必属 $\mathrm{relint}(P_A)$。反之，设 $\bar{t}\in\mathrm{relint}(P_A)$，存在 $\lambda\in\Delta_{m-1}^\circ$ 使 $\bar{t} = \sum_{j=1}^m \lambda_j a_j$。对任意非零方向 $v\in L^\perp$，由 $A^T v\notin{\mathbb{R}}\mathbf{1}_m$ 知 $\langle v, a_j\rangle$ 不全相等；若对一切 $j$ 均有 $\langle v, a_j\rangle \le \langle v, \bar{t}\rangle$，则 $\sum_{j=1}^m \lambda_j(\langle v,\bar{t}\rangle - \langle v,a_j\rangle) = 0$ 与 $\lambda_j>0$ 迫使所有 $\langle v,a_j\rangle$ 相等，矛盾。故 $M(v) \coloneqq \max_j\langle v,a_j\rangle - \langle v,\bar{t}\rangle > 0$。由连续性与单位球面紧性，$m_0 \coloneqq \inf_{v\in L^\perp, \|v\|_2=1} M(v) > 0$。于是对一切 $\theta\in L^\perp$ 有

$$
\widetilde{\ell}(\theta)
  \le \langle\theta, \bar{t}\rangle - \max_{1\le j\le m}\langle\theta, a_j\rangle
  \le -m_0 \|\theta\|_2 \xrightarrow{\|\theta\|_2\to\infty} -\infty.
$$

连续强制严格凹函数 $\widetilde{\ell}|_{L^\perp}$ 必在 $L^\perp$ 内部达到唯一极大值 $\widehat{\theta}$，即证 (1)。

(2) 设 $F$ 为 $P_A$ 中唯一满足 $\bar{t}\in\mathrm{relint}(F)$ 的面，存在支撑超平面法向量 $w\in{\mathbb{R}}^d$ 使 $a_j\in F \iff \langle w,a_j\rangle = \alpha \coloneqq \max_k\langle w,a_k\rangle$。由 $\langle w, A\bar{u}\rangle = \langle w, \bar{t}\rangle = \alpha$ 与 $\sum_{j=1}^m \bar{u}_j(\alpha - \langle w, a_j\rangle) = 0$，必有 $\bar{u}_j = 0$ 对一切 $a_j\notin F$ 成立。将 (1) 应用于面子矩阵 $A_F$，得唯一支集为 $F$ 的分布 $\widehat{p}\in\mathcal{M}_{A_F}$ 满足 $A\widehat{p}=\bar{t}$（令 $\theta_n = \widehat\theta + n w$ 取极限 $n\to\infty$ 即见 $\widehat{p}\in\overline{\mathcal{M}}_A$）。对任意 $p\in\mathcal{M}_A$，因 $\log p_j$ 为 $a_j$ 的仿射函数且 $A\bar{u}=A\widehat{p}$、$\mathbf{1}_m^T\bar{u}=\mathbf{1}_m^T\widehat{p}=1$，有 $\ell(p)=\sum_j \widehat{p}_j\log p_j$，同理 $\ell(\widehat{p})=\sum_{a_j\in F}\widehat{p}_j\log\widehat{p}_j$，故 $\ell(\widehat{p}) - \ell(p) = \mathrm{KL}(\widehat{p}\,\|\,p) \ge 0$。对闭包中任意满足 $\ell(p)>-\infty$ 的 $p\in\overline{\mathcal{M}}_A$ 取 $p^{(n)}\in\mathcal{M}_A$ 使 $p^{(n)}\to p$，取极限立得 $\ell(\widehat{p}) - \ell(p) = \mathrm{KL}(\widehat{p}\,\|\,p) \ge 0$，当且仅当 $p = \widehat{p}$ 时取等，即证 $\widehat{p}$ 为 $\overline{\mathcal{M}}_A$ 上唯一 MLE。 $\blacksquare$

> **注 19.3（最大似然度（ML Degree）与代数似然方程）**：
Birch 定理给出的是实单纯形内的唯一正实解，但若改以代数方程求解（对一般代数指数族，当重参数化 $g^{-1}$ 具有有理偏导且 $\zeta\circ g^{-1}$ 为有理映射时，似然临界方程经去分母与饱和化去边界超面后化为多项式方程组），其在复射影簇的光滑部分 $X_{\mathrm{reg}}\setminus\{p_1\cdots p_m(\sum_j p_j)=0\}$ 上对一般数据 $u\in{\mathbb{C}}^m$ 的复临界点总数称为模型的**最大似然度**（maximum likelihood degree，记作 $\mathrm{MLdeg}$）。$\mathrm{MLdeg}=1$ 当且仅当 MLE 可表为数据的有理显式公式（如可分解图模型）；一旦 $\mathrm{MLdeg} > 1$，便不存在通式有理解，例如 $2\times 2\times 2$ 无三阶交互模型的 $\mathrm{MLdeg}=3$，而四变量单因子高斯分析模型 $\Sigma = \operatorname{diag}(\omega) + \lambda\lambda^T$（或等价精度阵形式 $\Sigma^{-1} = \operatorname{diag}(\tilde{\omega}) - \tilde{\lambda}\tilde{\lambda}^T$）的参数似然方程经饱和化后存在 $57$ 个孤立复临界解（$28$ 对符号对称解与 $1$ 个零载荷解，这里计数的是参数解），在部分样本协方差阵下全部内部临界点均为鞍点，全局 MLE 被推至 $\omega_i = 0$ 的边界（Heywood 退化情形）。

除点估计外，离散列联表精确拟合优度检验（广义 Fisher 精确检验）要求在给定观测充分统计量 $b = Au$ 的条件下，从条件超几何分布

$$
P(U = u \mid AU = b) \propto \prod_{j=1}^m \frac{1}{u_j!}
$$

中抽样。核心代数难题在于如何构造一组有限整数移动，使 Metropolis–Hastings 随机游走在任意固定边缘和的非负列联表集合上不可约连通。

> [!NOTE] 定义 19.4（列联表纤维与 Markov 基）
> 对 $A\in{\mathbb{Z}}_{\ge 0}^{d\times m}$（$\mathbf{1}_m^T\in\mathrm{row}(A)$）与任意 $b\in{\mathbb{Z}}_{\ge 0}^d$，定义对应充分统计量 $b$ 的**列联表纤维**（fiber）为有限非负整数格点集
>
> $$
> \mathcal{F}_A(b) \coloneqq \bigl\{ u\in{\mathbb{Z}}_{\ge 0}^m : A u = b \bigr\}.
> $$
>
> 称有限整数向量集 $\mathcal{B} = \{v^{(1)},\dots,v^{(r)}\}\subset\ker_{\mathbb{Z}}(A)$ 为 $A$ 的一个**Markov 基**（Markov basis），如果对*每一个*非空纤维 $\mathcal{F}_A(b)$，以 $\mathcal{F}_A(b)$ 为顶点集、以 $\{\{u, u'\} : u - u'\in\pm\mathcal{B}\}$ 为边集的无向图 $G_{\mathcal{B}}(b)$ 均为连通图。

> [!IMPORTANT] 定理 19.5（Diaconis–Sturmfels 基本定理）
> 设 $A\in{\mathbb{Z}}_{\ge 0}^{d\times m}$ 满足 $\mathbf{1}_m^T\in\mathrm{row}(A)$。有限整数移动集 $\mathcal{B} = \{v^{(1)},\dots,v^{(r)}\}\subset\ker_{\mathbb{Z}}(A)$ 为 $A$ 的 Markov 基，当且仅当对应的二项式集合 $\bigl\{p^{v^{(i)+}} - p^{v^{(i)-}} : i = 1,\dots,r\bigr\}$ 在多项式环 ${\mathbb{K}}[p_1,\dots,p_m]$ 中生成环面理想 $I_A$。

**证明.** 记 $J_{\mathcal{B}} \coloneqq \bigl\langle p^{v^{(i)+}} - p^{v^{(i)-}} : i=1,\dots,r \bigr\rangle \subseteq I_A$。

($\Longleftarrow$) 设 $J_{\mathcal{B}} = I_A$。任取非空纤维 $\mathcal{F}_A(b)$ 中两个列联表 $u, w\in\mathcal{F}_A(b)$。因 $A(u - w) = 0$，有 $\phi_A(p^u - p^w) = t^{Au} - t^{Aw} = 0$，故 $p^u - p^w \in I_A = J_{\mathcal{B}}$。将生成表示中的多项式系数按单项式完全展开，得有限和

$$
p^u - p^w = \sum_{s=1}^L c_s\, p^{\alpha_s}\bigl(p^{v^{(i_s)+}} - p^{v^{(i_s)-}}\bigr),
$$

其中 $c_s\in{\mathbb{K}}\setminus\{0\}$，$\alpha_s\in{\mathbb{Z}}_{\ge 0}^m$。不妨设右端展开仅保留满足 $A(\alpha_s + v^{(i_s)+}) = b$ 的项（按 $A$-分次投影，因 $A v^{(i_s)}=0$，每个括号内两单项式具相同 $A$-分次）。构造辅助无向图 $H$：顶点为右端出现的所有指数向量 $\beta\in\mathcal{F}_A(b)$（并入 $u, w$），对每个 $s=1,\dots,L$ 在 $\alpha_s + v^{(i_s)+}$ 与 $\alpha_s + v^{(i_s)-}$ 之间连边。因为 $\alpha_s, v^{(i_s)\pm}\in{\mathbb{Z}}_{\ge 0}^m$，每条边两端皆属 $\mathcal{F}_A(b)$ 且差为 $\pm v^{(i_s)}\in\pm\mathcal{B}$，故 $H$ 是 $G_{\mathcal{B}}(b)$ 的子图。

设 $C_u$ 为 $H$ 中包含 $u$ 的连通分支，按 $C_u$ 截断上述多项式恒等式：只保留指数落于 $C_u$ 的单项式。在右端，每个 $s$ 的两个单项式 $\alpha_s + v^{(i_s)\pm}$ 由边相连，故要么同时落入 $C_u$，要么同时在 $C_u$ 之外；由此截断后的右端多项式在 $p = (1,\dots,1)$ 处取值恒为 $0$。若 $w\notin C_u$，则截断后的左端仅为 $p^u$，在 $p = (1,\dots,1)$ 处取值为 $1\neq 0$，矛盾。故 $w\in C_u$，即 $u$ 与 $w$ 在 $G_{\mathcal{B}}(b)$ 中连通。

($\Longrightarrow$) 设 $\mathcal{B}$ 为 Markov 基。先证 $I_A$ 作为 ${\mathbb{K}}$-向量空间由所有满足 $Au = Aw$ 的二项式 $p^u - p^w$ 张成：对任意 $f = \sum_\beta c_\beta p^\beta\in I_A = \ker\phi_A$，按 $b = A\beta$ 归类有 $0 = \phi_A(f) = \sum_b \bigl(\sum_{A\beta = b} c_\beta\bigr) t^b$，故对每个 $b$ 均有 $\sum_{A\beta = b} c_\beta = 0$；对每个非空项选定基点 $\beta_b\in\mathcal{F}_A(b)$，立即写得 $f = \sum_b \sum_{A\beta=b} c_\beta(p^\beta - p^{\beta_b})$。

现任取二项式 $p^u - p^w \in I_A$（$Au = Aw = b$）。由 $G_{\mathcal{B}}(b)$ 连通，存在 $\mathcal{F}_A(b)$ 中的路径 $u = u^{(0)}, u^{(1)},\dots,u^{(L)} = w$，每步满足 $u^{(k)} - u^{(k-1)} = \epsilon_k v^{(i_k)}$（$\epsilon_k\in\{\pm 1\}$）。当 $\epsilon_k = +1$ 时，由于 $v^{(i_k)+}$ 与 $v^{(i_k)-}$ 支集不相交且 $u^{(k-1)}, u^{(k)}\in{\mathbb{Z}}_{\ge 0}^m$，逐分量取 $\alpha_k \coloneqq \min(u^{(k-1)}, u^{(k)})\in{\mathbb{Z}}_{\ge 0}^m$，精确有 $u^{(k-1)} = \alpha_k + v^{(i_k)-}$ 且 $u^{(k)} = \alpha_k + v^{(i_k)+}$，于是

$$
p^{u^{(k)}} - p^{u^{(k-1)}} = p^{\alpha_k}\bigl(p^{v^{(i_k)+}} - p^{v^{(i_k)-}}\bigr) \in J_{\mathcal{B}};
$$

$\epsilon_k = -1$ 时同理差一负号仍属 $J_{\mathcal{B}}$。沿路径裂项求和得 $p^u - p^w = -\sum_{k=1}^L (p^{u^{(k)}} - p^{u^{(k-1)}}) \in J_{\mathcal{B}}$，证毕。 $\blacksquare$

依据 Hilbert 基定理（卷四第 9 章），环面理想 $I_A$ 必有限生成，从而任意离散对数线性模型均存在有限 Markov 基，且可借助卷四第 17 章的 Gröbner 基消元算法（在 ${\mathbb{K}}[t_1,\dots,t_d,p_1,\dots,p_m]$ 中消去辅助变元 $t$）自动求出。

> **注 19.6（整数核格基与 Markov 基的本质区别）**：
仅找到 $\ker_{\mathbb{Z}}(A)$ 的一组 ${\mathbb{Z}}$-格基并不足以保证纤维连通。例如三次有理正规曲线对应的 $2\times 4$ 矩阵 $A = \bigl(\begin{smallmatrix}1&1&1&1\\0&1&2&3\end{smallmatrix}\bigr)$，其整数核 $\ker_{\mathbb{Z}}(A)$ 由 $v_1=(1,-2,1,0)$ 与 $v_2=(0,1,-2,1)$ 生成；然而在纤维 $b=(2,3)^T$ 中仅含两张表 $(1,0,0,1)$ 与 $(0,1,1,0)$，任一表加上 $\pm v_1, \pm v_2$ 均产生负分量。代数根源在于格基仅在 Laurent 环 ${\mathbb{K}}[p^{\pm 1}]$ 中生成理想（如 $p_2(p_0 p_3 - p_1 p_2) = p_3(p_0 p_2 - p_1^2) + p_1(p_1 p_3 - p_2^2)$ 须除以单项式 $p_2$），而禁止负频数要求理想生成必须在多项式环 ${\mathbb{K}}[p]$ 内完成，因而必须补入 $v_1+v_2=(1,-1,-1,1)$ 对应的二次二项式 $p_0 p_3 - p_1 p_2$。

#### 例 19.7（$2\times 2\times 2$ 无三阶交互列联表、ML 度与 Birch 边界失效）

考察三元二值随机向量 $(X,Y,Z)\in\{0,1\}^3$ 的无三阶交互对数线性模型：充分统计量为全部 $12$ 个二维边缘和 $u_{ij+}, u_{i+k}, u_{+jk}$，对应矩阵 $A\in\{0,1\}^{12\times 8}$ 的秩为 $7$，故 $\dim_{\mathbb{Z}}\ker_{\mathbb{Z}}(A) = 1$，由奇偶交替移动 $v^*_{ijk} = (-1)^{i+j+k}$ 张成。

1. **环面理想与 Markov 基**：单个 $4$ 阶二项式

$$
I_A = \bigl\langle p_{000}p_{011}p_{101}p_{110} - p_{001}p_{010}p_{100}p_{111} \bigr\rangle
$$

  生成 $I_A$。任何单切片平面 $2\times 2$ 移动（如 $k=0$ 层的 $p_{000}p_{110}-p_{010}p_{100}$）都会破坏 $u_{ij+}$ 边缘和，故无法在纤维内行走；唯有 $4$ 阶循环移动 $\pm v^*$ 连通一切纤维。
2. **最大似然度 $\mathrm{MLdeg} = 3$**：固定全部二维边缘和后，$p_{ijk}$ 仅余一维自由度 $p_{ijk} = \bar{u}_{ijk} + (-1)^{i+j+k} x$，代入 $I_A$ 的四次方程时首项 $x^4$ 精确抵消，余下首项系数为 $\sum_{i,j,k}\bar{u}_{ijk} = 1$ 的三次方程，故 $\mathrm{MLdeg} = 3$，MLE 无有理封闭解。
3. **全正边缘和下的 Birch 边界失效**：取列联表 $u_{000}=u_{111}=0$、其余 $6$ 格全为 $1$（总样本量 $N=6$）。尽管全部 $12$ 个二维边缘和均严格为正（取值 $1$ 或 $2$），但对任意 $p\in\Delta_7$ 恒有线性恒等式

$$
(p_{00+}+p_{0+0}+p_{+00}) + (p_{11+}+p_{1+1}+p_{+11}) - 1 = 2p_{000} + 2p_{111} \ge 0. \tag{19.4}
$$

  代入该表（$\bar{u}=u/6$）得左端为 $0$，迫使所有满足 $Ap=\bar{t}$ 的分布 $p\in\Delta_7$ 必满足 $p_{000}=p_{111}=0$。因此 $\bar{t}=A\bar{u}$ 落于 $P_A$ 的边界超面，由定理 19.2 知开模型 $\mathcal{M}_A$ 中不存在 MLE。

## 19.2 图模型条件独立性与潜变量可识别性

图模型以图结构编码随机向量 $X = (X_1,\dots,X_p)$ 的条件独立性。将条件独立陈述翻译为多项式方程，即可借助准素分解、消元理想与张量代数刻画模型的完整几何与可识别性边界。

> [!NOTE] 定义 19.8（图模型 Markov 性质与条件独立理想）
> 设有限状态空间 $\mathcal{X} = \prod_{v\in V}\mathcal{X}_v$（$|\mathcal{X}_v|=m_v$，$V=\{1,\dots,p\}$）。
>
> 1. **无向图 Markov 性质与团因子分解**：对无向图 $G=(V,E)$，称联合分布 $p$ 满足**全局 Markov 性质**（global Markov property），若对任意两两不相交子集 $A,B,C\subseteq V$，只要 $C$ 在 $G$ 中分离 $A$ 与 $B$，便有 $X_A\perp\!\!\!\perp X_B \mid X_C$；若对每条非边 $\{u,v\}\notin E$ 均有 $X_u\perp\!\!\!\perp X_v \mid X_{V\setminus\{u,v\}}$，称满足**成对 Markov 性质**。记 $\mathcal{C}(G)$ 为 $G$ 的全体极大团集合，若存在非负势函数 $\psi_C:\mathcal{X}_C\to{\mathbb{R}}_{\ge 0}$ 使 $p(x) = \prod_{C\in\mathcal{C}(G)} \psi_C(x_C)$，称 $p$ 允许**团因子分解**（Gibbs 分解）。
> 2. **有向无环图（DAG）Markov 性质**：对 DAG $G=(V,E)$（衔接第 15 章因果图），若 $p$ 按父节点集合 $\mathrm{pa}(v)$ 递归分解为 $p(x) = \prod_{v\in V} p(x_v\mid x_{\mathrm{pa}(v)})$，则其等价于**DAG 局部 Markov 性质**（每节点在给定父节点下独立于所有非后代节点）与基于 $d$-分离的**DAG 全局 Markov 性质**。
> 3. **条件独立理想**：在多项式环 ${\mathbb{R}}[p_{i_1,\dots,i_p}]$ 中，每条条件独立陈述 $X_A\perp\!\!\!\perp X_B\mid X_C$（记 $D \coloneqq V\setminus(A\cup B\cup C)$）等价于对每个固定 $i_C$，边缘化矩阵 $\bigl(p_{i_A, i_B, i_C, +}\bigr)_{i_A, i_B}$ 的秩至多为 $1$，即所有 $2\times 2$ 子式为零。集合 $\mathcal{C}$ 中全部条件独立陈述所对应的 $2\times 2$ 子式生成的理想 $I_{\mathcal{C}}\subseteq{\mathbb{R}}[p]$ 称为**条件独立理想**（conditional independence ideal）。

> [!IMPORTANT] 定理 19.9（Hammersley–Clifford 定理）
> 设无向图 $G=(V,E)$ 上的离散联合分布 $p$ 严格为正（对一切 $x\in\mathcal{X}$ 有 $p(x)>0$）。则以下三者等价：
> (1) $p$ 满足 $G$ 的全局 Markov 性质；
> (2) $p$ 满足 $G$ 的成对 Markov 性质；
> (3) $p$ 允许正团因子分解 $p(x) = \prod_{C\in\mathcal{C}(G)} \psi_C(x_C)$（等价于 $p$ 属于由 $G$ 的极大团生成的环面模型 $\mathcal{M}_{A_G}$）。

**证明.** $(3)\Rightarrow(1)$：设 $C$ 在 $G$ 中分离 $A$ 与 $B$，将 $V\setminus C$ 划分为无跨边连接的两部分 $A'\sqcup B'$（$A\subseteq A', B\subseteq B'$）。由于团中任意两顶点皆相邻，每个极大团 $K\in\mathcal{C}(G)$ 必完全落于 $A'\cup C$ 或 $B'\cup C$ 之中。按所属区域合并因子即得 $p(x) = f(x_{A'}, x_C)\,g(x_{B'}, x_C)$，从而 $X_{A'}\perp\!\!\!\perp X_{B'}\mid X_C$，边缘化立得 $X_A\perp\!\!\!\perp X_B\mid X_C$。

$(1)\Rightarrow(2)$：若 $\{u,v\}\notin E$，则 $V\setminus\{u,v\}$ 显然分离 $\{u\}$ 与 $\{v\}$，直接得成对 Markov 性质。

$(2)\Rightarrow(3)$：固定参考状态 $x^* = (x_v^*)_{v\in V}\in\mathcal{X}$。对任意子集 $S\subseteq V$，定义拼合状态 $x_S$ 满足 $(x_S)_v = x_v$（$v\in S$）且 $(x_S)_v = x_v^*$（$v\notin S$）。因 $p>0$，可定义对数势函数 $H(x) \coloneqq \log\frac{p(x)}{p(x^*)}$ 及其在 Boolean 格 $2^V$ 上的 Möbius 变换：

$$
\phi_S(x) \coloneqq \sum_{T\subseteq S} (-1)^{|S\setminus T|} H(x_T), \qquad S\subseteq V.
$$

显然 $\phi_S(x)$ 仅依赖 $x$ 在 $S$ 上的分量，且由 Möbius 反演精确成立 $H(x) = \sum_{S\subseteq V} \phi_S(x)$。下证若 $S$ 不是 $G$ 的团，则 $\phi_S(x) \equiv 0$。取非边 $\{u,v\}\notin E$（$u,v\in S$）并令 $W \coloneqq S\setminus\{u,v\}$。将 $T\subseteq S$ 按 $R = T\cap W$ 四个一组配对：

$$
\phi_S(x) = \sum_{R\subseteq W} (-1)^{|W\setminus R|}
  \log\frac{p(x_{R\cup\{u,v\}})\, p(x_R)}{p(x_{R\cup\{u\}})\, p(x_{R\cup\{v\}})}.
$$

对固定 $R\subseteq W$，上述四个状态在 $V\setminus\{u,v\}$ 上取相同的拼合配置 $y \coloneqq (x_R)_{V\setminus\{u,v\}}$。由成对 Markov 性质 $X_u\perp\!\!\!\perp X_v \mid X_{V\setminus\{u,v\}}$ 及严格正性，条件分布 $p(x_u\mid x_v, y)$ 与 $x_v$ 无关，故

$$
\frac{p(x_{R\cup\{u,v\}})}{p(x_{R\cup\{v\}})}
  = \frac{p(x_u\mid x_v, y)}{p(x_u^*\mid x_v, y)}
  = \frac{p(x_u\mid x_v^*, y)}{p(x_u^*\mid x_v^*, y)}
  = \frac{p(x_{R\cup\{u\}})}{p(x_R)}.
$$

于是每一项对数均为 $0$，即 $\phi_S(x) \equiv 0$。将剩余所有团对应的 $\exp(\phi_S(x))$ 各自归入一个包含 $S$ 的极大团 $C\in\mathcal{C}(G)$（并将常数 $p(x^*)$ 吸收进任一团因子），即得正团因子分解。 $\blacksquare$

若放弃严格正性条件 $p>0$，Hammersley–Clifford 定理不再成立，此时条件独立理想 $I_{\mathcal{C}}$ 的**准素分解**（primary decomposition，卷四第 9 章）不仅分离出主图模型分支与边界退化分支，还能揭示纯概率推理容易忽略的非直觉隐含约束与模型奇异点。

> [!IMPORTANT] 命题 19.10（高斯图模型的偏相关与逆协方差阵零结构）
> 设 $X = (X_1,\dots,X_p)^T\sim\mathcal{N}_p(\mu,\Sigma)$ 且协方差阵 $\Sigma\succ 0$，记精度矩阵（逆协方差阵）$\Theta \coloneqq \Sigma^{-1} = (\theta_{ij})$。则：
>
> 1. 对任意不同节点 $i,j\in V$，成对条件独立 $X_i\perp\!\!\!\perp X_j\mid X_{V\setminus\{i,j\}}$ 当且仅当 $\theta_{ij} = 0$，且全条件偏相关系数满足
>
> $$
> \rho_{ij\cdot V\setminus\{i,j\}} = -\frac{\theta_{ij}}{\sqrt{\theta_{ii}\theta_{jj}}}. \tag{19.5}
> $$
>
>   由此，高斯无向图模型恰对应精度锥 $\mathbb{S}_{++}^p$ 与线性子空间 $\{\Theta : \theta_{ij}=0\;\forall\{i,j\}\notin E\}$ 之交。
> 2. 对任意两两不相交子集 $A,B,C\subseteq V$，有
>
> $$
> X_A\perp\!\!\!\perp X_B\mid X_C
>     \iff \operatorname{rank}\bigl(\Sigma_{A\cup C,\, B\cup C}\bigr) = |C|
>     \iff \det\Sigma_{\{a\}\cup C,\, \{b\}\cup C} = 0,\quad \forall a\in A, b\in B.
> $$

**证明.** (1) 不妨设 $\mu=0$ 且 $i=1, j=2$，记 $R = \{3,\dots,p\}$。将 $\Theta$ 按 $\{1,2\}$ 与 $R$ 分块，联合密度正比于 $\exp(-\frac{1}{2}x^T\Theta x)$，故给定 $X_R = x_R$ 时 $(X_1,X_2)^T$ 的条件密度关于 $(x_1,x_2)$ 的二次项恰为 $-\frac{1}{2}(x_1,x_2)\Theta_{\{1,2\},\{1,2\}}(x_1,x_2)^T$。因此条件协方差阵为

$$
\Sigma_{\{1,2\}\mid R}
  = \Theta_{\{1,2\},\{1,2\}}^{-1}
  = \frac{1}{\theta_{11}\theta_{22}-\theta_{12}^2}
    \begin{pmatrix} \theta_{22} & -\theta_{12} \\ -\theta_{12} & \theta_{11} \end{pmatrix}.
$$

高斯分布中条件独立等价于条件协方差为零，立得 $X_1\perp\!\!\!\perp X_2\mid X_R \iff \theta_{12}=0$，且偏相关系数为 $\frac{-\theta_{12}}{\sqrt{\theta_{22}\theta_{11}}}$，证得 (19.5)。

(2) 由高斯条件分布的 Schur 补公式，$\operatorname{Cov}(X_A, X_B\mid X_C) = \Sigma_{A,B} - \Sigma_{A,C}\Sigma_{C,C}^{-1}\Sigma_{C,B}$。借助分块矩阵初等行变换，

$$
\begin{pmatrix} I_{|A|} & -\Sigma_{A,C}\Sigma_{C,C}^{-1} \\ 0 & I_{|C|} \end{pmatrix}
  \begin{pmatrix} \Sigma_{A,B} & \Sigma_{A,C} \\ \Sigma_{C,B} & \Sigma_{C,C} \end{pmatrix}
  = \begin{pmatrix} \operatorname{Cov}(X_A,X_B\mid X_C) & 0 \\ \Sigma_{C,B} & \Sigma_{C,C} \end{pmatrix}.
$$

因 $\Sigma_{C,C}\succ 0$ 满秩（秩为 $|C|$），左端矩阵 $\Sigma_{A\cup C,\,B\cup C}$ 的秩等于 $|C| + \operatorname{rank}\operatorname{Cov}(X_A,X_B\mid X_C)$，故条件协方差为零当且仅当该块秩为 $|C|$，亦即所有含主子阵 $\Sigma_{C,C}$ 的 $(|C|+1)$ 阶子式 $\det\Sigma_{\{a\}\cup C,\,\{b\}\cup C}$ 全为零。 $\blacksquare$

#### 例 19.11（条件独立理想的准素分解、隐含约束与奇异似然比）

设三元高斯向量 $(X_1,X_2,X_3)\sim\mathcal{N}_3(\mu,\Sigma)$ 同时满足边缘独立 $X_1\perp\!\!\!\perp X_2$ 与条件独立 $X_1\perp\!\!\!\perp X_2\mid X_3$。由命题 19.10(2)，条件独立理想在 ${\mathbb{R}}[\sigma_{ij}]$ 中为

$$
I_{\mathrm{CI}} = \bigl\langle \sigma_{12},\; \sigma_{12}\sigma_{33} - \sigma_{13}\sigma_{23} \bigr\rangle
  = \bigl\langle \sigma_{12},\; \sigma_{13}\sigma_{23} \bigr\rangle
  = \langle \sigma_{12}, \sigma_{13}\rangle \cap \langle \sigma_{12}, \sigma_{23}\rangle.
$$

准素分解立刻揭示出隐含逻辑约束：上述两条件合取等价于 $X_1\perp\!\!\!\perp(X_2,X_3)$ 或 $X_2\perp\!\!\!\perp(X_1,X_3)$（对二值离散 $X_3$ 同样成立）。模型簇分裂为两片光滑分支 $V_1 = V(\sigma_{12},\sigma_{13})$ 与 $V_2 = V(\sigma_{12},\sigma_{23})$ 之并，其交集 $V_{\mathrm{sing}} = V_1\cap V_2 = V(\sigma_{12},\sigma_{13},\sigma_{23})$（三变量完全独立）为模型**奇异点集**。在光滑点处，似然比检验统计量渐近服从标准 $\chi^2_2$ 分布；但在奇异点集 $V_{\mathrm{sing}}$ 处，局部切锥为两片切平面之并，似然比统计量退化为非标准分布 $W_{12} + \min(W_{13}, W_{23})$（其中 $W_{12}, W_{13}, W_{23}\stackrel{\mathrm{i.i.d.}}{\sim}\chi^2_1$）。类似地，对一般离散 DAG 的局部 Markov 理想 $I_{\mathrm{local}(G)}$ 作准素分解，会得到一个与递归因子分解对应的主素理想分支，以及若干位于单纯形边界的额外准素分支。

在含未观测潜变量 $H$ 的混合模型、隐 Markov 模型（HMM）与系统发育树模型中，观测变量 $O$ 的边缘分布由对 $H$ 求和（或取子协方差阵）得到。交换代数通过**消元理想**（elimination ideal）与张量压平系统刻画观测分布的不变量与参数可识别性。

> [!IMPORTANT] 命题 19.12（潜变量消元理想与系统发育压平秩不变量）
> 1. **消元理想**：设离散向量 $(X_O, X_H)$ 的完整模型不变量理想为 $I\subseteq{\mathbb{R}}[p_{x_O, x_H}]$，引入观测概率变元 $q_{x_O}$ 并构造理想 $J \coloneqq I + \bigl\langle q_{x_O} - \sum_{x_H} p_{x_O, x_H} \bigr\rangle$，则消元理想 $J\cap{\mathbb{R}}[q_{x_O}]$ 给出边缘观测模型的全体多项式不变量（可用卷四第 17 章 Gröbner 基计算；高斯情形直接取 $I\cap{\mathbb{R}}[\mu_O,\Sigma_{OO}]$）。
> 2. **系统发育树压平秩定理（Allman–Rhodes）**：设 $T$ 为带叶子集合 $L$ 的系统发育树，所有内部节点对应取值于 $[k]$ 的隐藏 Markov 状态，沿有向边按转移矩阵演化。对 $T$ 的任意内部边 $e$ 诱导的叶子二划分 $L = A\sqcup B$，将观测联合概率张量 $P\in{\mathbb{R}}^{\prod_{v\in L} m_v}$ 按 $A$ 指标为行、$B$ 指标为列展开成**压平矩阵**（flattening matrix）$\mathrm{Flat}_{A\mid B}(P)$，则必有
>
> $$
> \operatorname{rank}\bigl(\mathrm{Flat}_{A\mid B}(P)\bigr) \le k, \tag{19.6}
> $$
>
>   即 $\mathrm{Flat}_{A\mid B}(P)$ 的全部 $(k+1)\times(k+1)$ 子式均为该树拓扑的**系统发育不变量**（phylogenetic invariants）。

**证明.** (1) 为代数几何中多项式映射闭像（Zariski 闭包）对应消元理想的标准结论。
(2) 取内部边 $e$ 的任一端点（必为内部节点），记其隐藏状态为 $H_e\in[k]$，其边缘分布为 $\pi_s = {\mathbb{P}}(H_e = s)$。由树的无环结构，$H_e$ 在 $T$ 中分离叶子子集 $A$ 与 $B$，从而 $X_A\perp\!\!\!\perp X_B\mid H_e$。按全概率公式展开：

$$
P(x_A, x_B) = \sum_{s=1}^k \pi_s\, P(x_A\mid H_e = s)\, P(x_B\mid H_e = s).
$$

将上式改写为矩阵形式，即 $\mathrm{Flat}_{A\mid B}(P) = \sum_{s=1}^k \pi_s\, u_s v_s^T$，其中 $u_s = (P(x_A\mid H_e=s))_{x_A}$、$v_s = (P(x_B\mid H_e=s))_{x_B}$。至多 $k$ 个秩-$1$ 矩阵之和的秩不超过 $k$，立得 (19.6)。 $\blacksquare$

#### 例 19.13（潜变量边缘化的非平凡半代数不等式约束）

设离散三元组 $(X_1,X_2,X_3)$ 满足 $X_1\perp\!\!\!\perp X_2\mid X_3$（$m_1=m_2=4, m_3=3$），边缘化潜变量 $X_3$ 后，观测矩阵 $P=(p_{ij})\in{\mathbb{R}}_{\ge 0}^{4\times 4}$ 在归一化超平面 $\sum p_{ij}=1$ 上的消元理想由单个 $4\times 4$ 行列式 $\det(P)=0$ 生成（即 $\operatorname{rank}(P)\le 3$）。但仅满足 $P\ge 0$、$\sum p_{ij}=1$ 与 $\det(P)=0$ 并不足以保证 $P$ 落入边缘模型。取充分小 $\varepsilon > 0$ 与循环对称概率矩阵

$$
P_\varepsilon \coloneqq \frac{1}{8(1+\varepsilon)}
  \begin{pmatrix}
    1 & 1 & \varepsilon & \varepsilon \\
    \varepsilon & 1 & 1 & \varepsilon \\
    \varepsilon & \varepsilon & 1 & 1 \\
    1 & \varepsilon & \varepsilon & 1
  \end{pmatrix}.
$$

直接验证得 $\operatorname{rank}(P_\varepsilon) = 3$（行和交错相消），但其**非负秩**（nonnegative rank，即最少非负秩-$1$ 矩阵之和）严格等于 $4$。事实上，$P_0$ 的四个对角元不能由少于四个非负秩-$1$ 项覆盖，因为任意两个对角元之间至少有一个对应的交叉元为零。非负秩至多为 $3$ 的概率矩阵构成闭集，它是混合权重及三对概率向量所在紧单纯形之积的连续像。因此充分小的正 $\varepsilon$ 仍有同样结论。因此，潜变量模型的完整刻画不仅需要消元理想的多项式等式，往往还包含高度非平凡的半代数不等式约束。

二元观测模型 $P = M^{(1)}\operatorname{diag}(\pi)(M^{(2)})^T$ 通常不可识别。令 $U=M^{(1)}\operatorname{diag}(\pi)$、$V=M^{(2)}$，则 $UV^T=(UR)(VR^{-T})^T$。若原因子严格为正，取充分接近单位阵的可逆阵 $R$，新因子仍为正，逐列归一化后可将列和的乘积吸收入混合权重。引入第三个条件独立的观测视图后，在一定秩条件下可恢复参数的可识别性。

> [!IMPORTANT] 定理 19.14（Kruskal 张量唯一分解定理与潜变量可识别性）
> 对矩阵 $M\in{\mathbb{R}}^{m\times r}$，定义其**Kruskal 秩**（Kruskal rank）$k_M$ 为最大整数 $k$，使 $M$ 的任意 $k$ 列线性无关。设三阶张量（衔接卷十第 4 章张量 CP 分解）
>
> $$
> \mathcal{T} = \sum_{s=1}^r a_s \otimes b_s \otimes c_s \in {\mathbb{R}}^{m_1\times m_2\times m_3},
> $$
>
> 其因子矩阵为 $A=(a_1,\dots,a_r)$、$B=(b_1,\dots,b_r)$、$C=(c_1,\dots,c_r)$。若满足
>
> $$
> k_A + k_B + k_C \ge 2r + 2, \tag{19.7}
> $$
>
> 则该秩-$r$ 分解**本质唯一**：任何另一组同秩因子 $(\tilde{A},\tilde{B},\tilde{C})$ 必满足 $\tilde{A}=A\Pi\Lambda_1$、$\tilde{B}=B\Pi\Lambda_2$、$\tilde{C}=C\Pi\Lambda_3$，其中 $\Pi$ 为置换阵，$\Lambda_1\Lambda_2\Lambda_3 = I_r$ 为对角缩放阵。
>
> 特别地，对具 $r$ 个隐藏状态的星形离散潜变量模型 $X_1\leftarrow H\rightarrow X_2,\, H\rightarrow X_3$（联合概率张量 $P = \sum_{s=1}^r \pi_s\,\mu_s^{(1)}\otimes\mu_s^{(2)}\otimes\mu_s^{(3)}$，$\pi_s>0$），只要三个条件发射矩阵满足 $k_{M^{(1)}} + k_{M^{(2)}} + k_{M^{(3)}} \ge 2r + 2$（如当 $r\ge 2$ 且三阵均列满秩时 $3r\ge 2r+2$），因每列概率和为 $1$ 固定了缩放自由度，故混合权重 $\pi$ 与发射矩阵 $(M^{(1)},M^{(2)},M^{(3)})$ 在隐藏状态标签置换意义下**全局可识别**。

**证明要点.** 沿第三模用 $w$ 缩并，得 $\mathcal T(w)=A\operatorname{diag}(C^Tw)B^T$。记 $s$ 和 $\tilde s$ 分别为 $C^Tw$ 和 $\tilde C^Tw$ 的非零分量数，令 $l=r-k_C+1$。由 (19.7) 有 $\min(k_A,k_B)\ge l+1$，$k_A+k_B\ge r+l+1$。在非零分量上用 Sylvester 秩不等式，得到

$$
\tilde s\ge\operatorname{rank}\mathcal T(w)\ge\min(s,k_A)+\min(s,k_B)-s\ge\min(s,l+1).
$$

故 $\tilde s\le l$ 时必有 $s\le\tilde s$。特别地 $\ker\tilde C^T\subseteq\ker C^T$，所以 $r-\operatorname{rank}\tilde C+1\le l$。由 Kruskal 置换引理，$\tilde C$ 与 $C$ 仅差列置换及缩放。对其他两模同理。

还须说明三者的置换一致。将第三模的列先对齐。任取大小为 $l$ 的指标集 $S$，可令 $w$ 恰好正交于 $S$ 外的 $k_C-1$ 列，因为其余每列都不属于这些列的张成空间。此时 $\mathcal T(w)$ 的列空间和行空间分别由 $A$ 和 $B$ 在 $S$ 中的列张成。由于 $k_A,k_B\ge l+1$，两个空间均不含相应矩阵的其他列，因此前两模的置换必须保持每个这样的 $S$，只能为恒等置换。再利用这两组列的线性无关性逐项比较系数，便知每项的三个缩放因子乘积为 $1$。在潜变量模型中，将条件概率向量归一化即可确定混合权重。 $\blacksquare$

## 19.3 奇异学习理论与实对数正则阈值

前两节揭示，带潜变量、低秩结构或条件独立约束的统计模型天然形成带有自交、尖点与高阶退化方向的代数簇。在经典正则统计推断（第 5 章）中，设数据 $X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim} q$，模型族 $\{p(x\mid w) : w\in W\subseteq{\mathbb{R}}^d\}$ 满足可识别性（真参数 $w_0$ 唯一）、内点性与 Fisher 信息阵正定性 $I(w_0)\succ 0$，则 KL 散度在 $w_0$ 处具非退化二次型展开 $K(w) \coloneqq \mathrm{KL}(q \,\|\, p(\cdot\mid w)) = \frac{1}{2}(w-w_0)^T I(w_0)(w-w_0) + o(\|w-w_0\|^2)$。此时 Laplace 近似给出经典自由能（负对数边缘似然）渐近式 $F_n = n S_n + \frac{d}{2}\log n + O_{{\mathbb{P}}}(1)$（BIC 依据）与期望贝叶斯泛化误差 $\mathbb{E}[G_n] = \frac{d}{2n} + o(1/n)$（AIC 依据）。

然而在混合模型（分量权重归零或两分量重合）、低秩矩阵分解 $M = UV^T$（连续群对称与降秩退化）以及神经网络（隐节点置换/缩放对称与失活节点）中，真参数零集

$$
W_0 \coloneqq \bigl\{ w\in W : K(w) = 0 \bigr\}
$$

可能含有奇点或正维分支，真参数处可能出现 $\det I(w_0) = 0$。单纯的有限标签置换并不必然导致这种退化。在信息阵奇异时， Cramér–Rao 下界失去意义，后验不再渐近正态，经典 $\frac{d}{2}$ 维数计数彻底失效。Watanabe 奇异学习理论（Singular Learning Theory, SLT）以代数几何中的奇点消解取代局部二次展开，用双有理不变量精确刻画奇异模型的贝叶斯自由能与泛化误差。

> [!NOTE] 定义 19.15（状态 Zeta 函数与实对数正则阈值（RLCT））
> 设紧半解析参数域 $W\subset{\mathbb{R}}^d$ 为其内部的闭包，在 $W$ 上赋予非负实解析先验密度 $\varphi(w)$（$\int_W \varphi(w)\,\mathrm{d} w = 1$），KL 散度 $K(w) = \int q(x)\log\frac{q(x)}{p(x\mid w)}\,\mathrm{d} x \ge 0$ 在 $W$ 的邻域上非负且实解析，$K$ 与先验密度在每个连通分支上都不恒为零，且模型可实现（$W_0 = \{w\in W : K(w)=0\}\neq\emptyset$）。对复变量 $\operatorname{Re}(z) > 0$，定义模型的**状态 Zeta 函数**（state zeta function）为
>
> $$
> \zeta(z) \coloneqq \int_W K(w)^z \,\varphi(w)\,\mathrm{d} w. \tag{19.8}
> $$
>
> 如定理 19.16 所示，$\zeta(z)$ 可解析延拓为全复平面 ${\mathbb{C}}$ 上的亚纯函数，且全部极点均为负有理数。设 $-\lambda$ 为 $\zeta(z)$ 的**最大极点**（最靠近原点的负实极点），$m\in{\mathbb{Z}}_{\ge 1}$ 为其极点阶数，称 $\lambda > 0$ 为该统计模型与先验的**实对数正则阈值**（Real Log Canonical Threshold, RLCT，亦称学习系数），称 $m$ 为其**多重数**（multiplicity）。

定义状态体积函数 $V(t) \coloneqq \int_{K(w) < t} \varphi(w)\,\mathrm{d} w$（$t > 0$），则 $\zeta(z) = \int_0^\infty t^z\,\mathrm{d} V(t)$ 为 $V$ 的 Mellin 变换。由 Tauber 型反演，极点 $(-\lambda, m)$ 精确控制了 $W_0$ 邻域内的低损参数体积标度：当 $t\to 0^+$ 时，存在常数 $c>0$ 使 $V(t) \sim c\, t^\lambda (\log(1/t))^{m-1}$。

> [!IMPORTANT] 定理 19.16（Hironaka 奇点消解与 RLCT 单项式公式）
> 在定义 19.15 的假设下，由 Hironaka 实解析奇点消解定理，存在光滑实解析流形 $\mathcal{M}$ 与真（proper）实解析映射 $g:\mathcal M\to U$，其中 $U$ 为 $W$ 的一个开邻域，$g$ 由有限次沿光滑中心的吹胀复合而成，同时消解 $K$、先验和边界的局部定义函数。去掉零测的例外集合后，$g$ 为解析微分同胚。在 $g^{-1}(W_0)$ 附近可选取局部坐标图卡 $U_\alpha\subset\mathcal{M}$（局部坐标 $u=(u_1,\dots,u_d)$），使积分域局部为若干坐标卦限之并，且同时成立**法正交叉单项式标准形**（normal crossing form）：
>
> $$
> K(g(u)) = u_1^{2k_1}\cdots u_d^{2k_d}, \qquad
>   \varphi(g(u))\,|\det g'(u)| = b_\alpha(u)\,|u_1^{h_1}\cdots u_d^{h_d}|, \tag{19.9}
> $$
>
> 其中 $k_j, h_j\in{\mathbb{Z}}_{\ge 0}$，$b_\alpha(u)>0$ 为 $U_\alpha$ 上的严格正实解析函数。由此，$\zeta(z)$ 可亚纯延拓至全 ${\mathbb{C}}$，其 RLCT 与多重数精确由如下极小值公式给出：
>
> $$
> \lambda = \min_{\alpha}\min_{j : k_j > 0} \frac{h_j + 1}{2k_j}, \qquad
>   m = \max_{\alpha}\#\Bigl\{ j : k_j > 0,\; \frac{h_j + 1}{2k_j} = \lambda \Bigr\}. \tag{19.10}
> $$
>
> 特别地，若存在内点 $w_0\in W_0\cap\mathrm{int}(W)$ 使 $\varphi(w_0)>0$，则恒有 $\lambda \le \frac{d}{2}$（正则非退化模型恰好取等 $\lambda = \frac{d}{2}, m = 1$）。

**证明.** 在 $g^{-1}(W_0)$ 附近选取有限个中心落在积分域内部闭包中的图卡 $\{U_\alpha\}$（每片经重标同胚于立方体 $[-\varepsilon,\varepsilon]^d$ 且满足 (19.9)）及在相应中心为正的从属光滑单位分解 $\{\rho_\alpha\}$，记 $\tilde{b}_\alpha(u) \coloneqq \rho_\alpha(u)b_\alpha(u)\ge 0$。作变量代换 $w = g(u)$，远离零集的部分为整函数。将积分域分卦限反射至正卦限，其余部分为如下局部积分之和

$$
\zeta_\alpha(z) = \int_{[0,\varepsilon]^d} \left(\prod_{j=1}^d |u_j|^{2k_j z + h_j}\right)\tilde{b}_\alpha(u)\,\mathrm{d} u.
$$

记 $\lambda_\alpha \coloneqq \min_{k_j>0}\frac{h_j+1}{2k_j}$、$J_\alpha \coloneqq \{j : k_j > 0,\; \frac{h_j+1}{2k_j} = \lambda_\alpha\}$ 与 $m_\alpha \coloneqq |J_\alpha|$。对每个 $k_j > 0$ 的因子 $|u_j|^{2k_j z + h_j}$ 反复分部积分，即可将 $\zeta_\alpha(z)$ 亚纯延拓至全 ${\mathbb{C}}$。沿临界坐标 $u_{J_\alpha} = 0$ 展开 $\tilde{b}_\alpha(u)$：关于 $j\in J_\alpha$ 的任一高阶项都会消除该坐标极点或将其严格移至 $-\lambda_\alpha$ 左侧，而对其余坐标（$k_j=0$ 或 $\frac{h_j+1}{2k_j}>\lambda_\alpha$），$|u_j|^{2k_j z + h_j}$ 在 $z = -\lambda_\alpha$ 附近解析可积。主项沿 $J_\alpha$ 坐标分离变量计算得

$$
\int_{0}^{\varepsilon} |u_j|^{2k_j z + h_j}\,\mathrm{d} u_j
  = \frac{\varepsilon^{2k_j z + h_j + 1}}{2k_j z + h_j + 1}, \qquad j\in J_\alpha,
$$

从而 $\zeta_\alpha(z)$ 的最右极点为 $-\lambda_\alpha$、阶数为 $m_\alpha$，且领导留数 $(z+\lambda_\alpha)^{m_\alpha}\zeta_\alpha(z)\big|_{z=-\lambda_\alpha}$ 正比于非负函数 $\tilde{b}_\alpha|_{u_{J_\alpha}=0}$ 在其余坐标上的加权积分。由于全部图卡的领导系数非负且在取到全局极小 $\lambda = \min_\alpha\lambda_\alpha$ 与最大阶数 $m$ 的图卡上严格为正，求和 $\sum_\alpha \zeta_\alpha(z)$ 在最大极点 $-\lambda$ 处的留数不会正负抵消，即证 (19.10)。

对正则上界 $\lambda\le d/2$：因 $K\ge 0$ 且 $K(w_0)=0$，必有 $\nabla K(w_0)=0$，故在 $w_0$ 某邻域 $B_\delta(w_0)$ 内存在常数 $C>0$ 使 $K(w) \le C\|w-w_0\|_2^2$ 且 $\varphi(w)\ge c_0 > 0$。于是对充分小 $t>0$，$V(t) \ge \int_{\|w-w_0\|_2 < \sqrt{t/C}} c_0\,\mathrm{d} w = c_1 t^{d/2}$。若假设 $\lambda > d/2$，则 Mellin 积分 $\zeta(z) = \int_0^\infty t^z\,\mathrm{d} V(t)$ 在 $z = -d/2$ 处收敛，但分部积分显示 $\int_0^\eta t^{-d/2}\,\mathrm{d} V(t) \ge \frac{d}{2}\int_0^\eta t^{-d/2-1}V(t)\,\mathrm{d} t \ge \frac{d c_1}{2}\int_0^\eta t^{-1}\,\mathrm{d} t = +\infty$，矛盾。故必有 $\lambda \le d/2$。正则情形下 $K(w)=\|w\|^2$ 经原点一次球面吹胀（$w = r\theta$，Jacobian $r^{d-1}$）即化为 $k_1=1, h_1=d-1$，立得 $\lambda = \frac{(d-1)+1}{2} = \frac{d}{2}$ 与 $m=1$。 $\blacksquare$

#### 例 19.17（双线性低秩模型与尖点奇点的 RLCT）

1. **标量双线性模型**：设 $K(a,b) = (ab)^2$，紧域 $W=[-1,1]^2$（$d=2$）上取均匀先验 $\varphi\equiv\frac{1}{4}$。此处 $K$ 已呈法正交叉形，指数 $k_1=k_2=1, h_1=h_2=0$。公式 (19.10) 直接给出 $\lambda = \min(\frac{1}{2}, \frac{1}{2}) = \frac{1}{2} < \frac{d}{2}=1$，且两坐标同时取极小，故多重数 $m=2$。直接验证体积函数得 $V(t) = \sqrt{t}(1 - \frac{1}{2}\log t) \sim \frac{1}{2}t^{1/2}\log(1/t)$，与 $t^\lambda(\log(1/t))^{m-1}$ 完全吻合。
2. **非对称秩-$1$ 矩阵分解**：设 $u\in{\mathbb{R}}^2, v\in{\mathbb{R}}^3$（参数维数 $d=5$，正则值 $d/2 = 2.5$），$K(u,v) = \|uv^T\|_F^2 = \|u\|_2^2\|v\|_2^2$。分别作球面吹胀 $u=r_1\theta_1$（$h_1=1$）、$v=r_2\theta_2$（$h_2=2$），得 $K = r_1^2 r_2^2$（$k_1=k_2=1$），故 $\lambda = \min(\frac{1+1}{2}, \frac{2+1}{2}) = 1 < 2.5$ 且多重数 $m = 1$（无 $\log\log n$ 二阶修正）。
3. **尖点奇点**：二维模型 $K(x,y) = (x^2 - y^3)^2$（$d=2$，正则值 $1$）在原点形成不可约尖点；经显式三次吹胀（习题 19.4）可得 $\lambda = \frac{5}{12}, m = 1$，奇点体积膨胀使学习系数跌至正则值的一半以下。

将奇点消解引入经验对数似然过程，即得奇异学习理论的核心定理。给定样本 $X_{1:n}\stackrel{\mathrm{i.i.d.}}{\sim} q$ 与逆温度 $\beta > 0$，定义广义后验分布、自由能、贝叶斯预测分布与泛化/训练误差如下：

$$
\begin{aligned}
p_\beta(w\mid X_{1:n}) &\coloneqq \frac{1}{Z_n(\beta)}\varphi(w)\prod_{i=1}^n p(X_i\mid w)^\beta, \quad
  F_n(\beta) \coloneqq -\log Z_n(\beta), \\
  p^*(x\mid X_{1:n}) &\coloneqq \mathbb{E}_{w\mid X_{1:n}}^{(1)}\bigl[p(x\mid w)\bigr], \quad
  G_n \coloneqq \mathrm{KL}\bigl(q \,\|\, p^*(\cdot\mid X_{1:n})\bigr),
\end{aligned}
$$

以及经验熵 $S_n \coloneqq -\frac{1}{n}\sum_{i=1}^n\log q(X_i)$（其期望 $S \coloneqq \mathbb{E}[S_n]$）与贝叶斯训练误差 $T_n \coloneqq \frac{1}{n}\sum_{i=1}^n \log\frac{q(X_i)}{p^*(X_i\mid X_{1:n})}$。

> [!IMPORTANT] 定理 19.18（Watanabe 奇异学习主定理）
> 在可实现奇异模型与标准解析正则条件（包括对数似然比关于参数的 $L^s(q)$ 值解析性，$s\ge 6$，以及 $W_0$ 附近 $\mathbb{E}_q[(\log(q/p_w))^2]\le C K(w)$）下，设状态 Zeta 函数的 RLCT 为 $\lambda$、多重数为 $m$。则当 $n\to\infty$ 时：
>
> 1. **自由能渐近展开**：对任意固定逆温度 $\beta > 0$，
>
> $$
> F_n(\beta) = \beta n S_n + \lambda\log n - (m - 1)\log\log n + O_{{\mathbb{P}}}(1). \tag{19.11}
> $$
> 2. **泛化误差与训练误差渐近律（$\beta=1$）**：存在仅由奇点局部高斯过程决定的**奇异涨落**（singular fluctuation）$\nu > 0$（正则情形满足 $\nu = \lambda = d/2$），使得
>
> $$
> \mathbb{E}[G_n] = \frac{\lambda}{n} + o\!\left(\frac{1}{n}\right), \qquad
>     \mathbb{E}[T_n] = \frac{\lambda - 2\nu}{n} + o\!\left(\frac{1}{n}\right). \tag{19.12}
> $$

**证明要点.** 核心分三步：(1) 记经验 KL 散度 $K_n(w) \coloneqq \frac{1}{n}\sum_{i=1}^n \log\frac{q(X_i)}{p(X_i\mid w)}$，则 $Z_n(\beta) = e^{-\beta n S_n}\int_W e^{-\beta n K_n(w)}\varphi(w)\,\mathrm{d} w$。将 $K_n(w) = K(w) - \frac{1}{\sqrt{n}}\xi_n(w)$ 拉回至 Hironaka 消解流形 $\mathcal{M}$：因为在 $W_0$ 上 $K(w)=0$ 蕴含 $p(\cdot\mid w) = q$ 几乎处处成立，故对数似然比 $\log\frac{q(x)}{p(x\mid g(u))}$ 在 $K(g(u)) = u^{2k} = 0$ 上恒零，在标准条件下恰可提公因式 $u^k$，即写为 $u^k a(x, u)$。于是局部图卡内经验对数似然比化为

$$
n K_n(g(u)) = n u^{2k} - \sqrt{n}\,u^k\,\tilde{\xi}_n(u),
$$

其中经验过程 $\tilde{\xi}_n(u) \coloneqq \frac{1}{\sqrt{n}}\sum_{i=1}^n \bigl(\mathbb{E}[a(X,u)] - a(X_i,u)\bigr)$ 依分布弱收敛至 $\mathcal{M}$ 上的连续高斯过程 $\xi(u)$（第 6 章 Donsker 经验过程定理）。

(2) 分卦限积分，将 $u^k$ 的符号吸收到 $\tilde{\xi}_n$ 中。令标度变量 $t = n u^{2k}$，则 $\beta n K_n(g(u)) = \beta(t - \sqrt{t}\,\tilde{\xi}_n(u))$。对状态密度 $\int \delta(t - u^{2k})|u|^h \tilde{b}(u)\,\mathrm{d} u \sim C t^{\lambda - 1}(\log(1/t))^{m-1}$ 作渐近积分，配分函数析出主阶因子 $n^{-\lambda}(\log n)^{m-1}$ 与收敛到严格正且有限的随机变量（依分布）的积分系数，取负对数立得 (19.11)（注意主项系数 $\lambda\log n$ 对固定 $\beta>0$ 不变）。

(3) 对泛化误差，由贝叶斯预测密度的望远镜恒等式 $p^*(X_{n+1}\mid X_{1:n}) = \frac{Z_{n+1}(1)}{Z_n(1)}$，取期望立得精确关系

$$
\mathbb{E}[G_n] = \mathbb{E}\bigl[-\log p^*(X_{n+1}\mid X_{1:n})\bigr] - S
  = \mathbb{E}\bigl[F_{n+1}(1) - F_n(1)\bigr] - S.
$$

要确定 $1/n$ 项，还需要控制余项，单凭 (19.11) 中的 $O_{\mathbb{P}}(1)$ 不能直接作差。这里调用 Watanabe 的学习状态方程（2010 年关于贝叶斯交叉验证与 WAIC 渐近等价的论文，引理 3）。若以逆温度 $\beta$ 的后验定义预测误差 $G_n^{(\beta)},T_n^{(\beta)}$，则

$$
\lim_{n\to\infty} n\mathbb{E}[G_n^{(\beta)}]=\frac{\lambda-\nu(\beta)}{\beta}+\nu(\beta),
 \qquad
 \lim_{n\to\infty} n\mathbb{E}[T_n^{(\beta)}]=\frac{\lambda-\nu(\beta)}{\beta}-\nu(\beta).
$$

其中 $\nu(\beta)$ 是训练样本对数似然逐项后验方差之和的期望极限乘以 $\beta/2$。取 $\beta=1$、$\nu=\nu(1)$ 即得 (19.12)。 $\blacksquare$

在真参数为内点、先验密度在该处为正时，由于 $\lambda \le d/2$，定理 19.18 表明奇异模型的贝叶斯泛化误差往往远小于正则模型所预测的 $\frac{d}{2n}$：参数冗余与高维奇点反而在积分后验中扮演了隐式奥卡姆剃刀的角色。实际应用中对深层神经网络解析计算 Hironaka 消解几乎不可行，但如下两条信息准则完全无须预先知晓 $\lambda$ 即可从后验样本直接估计泛化误差与自由能。

> [!IMPORTANT] 命题 19.19（无须先知 $\lambda$ 的奇异信息准则：WAIC 与 WBIC）
> 记经验负对数似然 $L_n(w) \coloneqq -\frac{1}{n}\sum_{i=1}^n \log p(X_i\mid w)$。
>
> 1. **广泛适用信息准则（WAIC）**：在标准后验（$\beta=1$）下定义泛函方差 $V_n \coloneqq \sum_{i=1}^n \operatorname{Var}_{w\mid X_{1:n}}^{(1)}\bigl(\log p(X_i\mid w)\bigr)$ 与
>
> $$
> \mathrm{WAIC}_n \coloneqq -\frac{1}{n}\sum_{i=1}^n \log \mathbb{E}_{w\mid X_{1:n}}^{(1)}\bigl[p(X_i\mid w)\bigr] + \frac{1}{n} V_n. \tag{19.13}
> $$
>
>   在定理 19.18 条件下，$\mathbb{E}[V_n] = 2\nu + o(1)$ 恰好抵消训练误差 $\mathbb{E}[T_n]$ 与泛化误差 $\mathbb{E}[G_n]$ 之间的 $\frac{2\nu}{n}$ 偏差，从而 $\mathbb{E}[\mathrm{WAIC}_n] = S + \mathbb{E}[G_n] + o(1/n)$，且 $\mathrm{WAIC}_n$ 渐近等价于留一交叉验证误差。
> 2. **广泛适用贝叶斯信息准则（WBIC）**：选取特殊逆温度 $\beta_n \coloneqq \frac{1}{\log n}$，定义
>
> $$
> \mathrm{WBIC}_n \coloneqq \mathbb{E}_{w\mid X_{1:n}}^{(\beta_n)}\bigl[n L_n(w)\bigr]. \tag{19.14}
> $$
>
>   则在奇异与正则模型上统一成立渐近近似
>
> $$
> \mathrm{WBIC}_n = n S_n + \lambda\log n + O_{{\mathbb{P}}}(\sqrt{\log n})
>     = F_n(1) + O_{{\mathbb{P}}}(\sqrt{\log n}).
> $$
>
>   更一般地，对 $\beta=c/\log n$（$c>0$ 固定） 成立 $\mathbb{E}_{w\mid X_{1:n}}^{(\beta)}[n L_n(w)] = n L_n(w_0) + \frac{\lambda}{\beta} + O_{{\mathbb{P}}}(\beta^{-1/2})$，由此沿多个逆温度 $\beta$ 对后验平均负对数似然关于 $1/\beta$ 作线性回归，其斜率即给出 RLCT $\lambda$ 的局部 MCMC 数值估计量 $\widehat{\lambda}$。

**WBIC 渐近律的简明推导.** 由自由能定义得 $\partial_\beta F_n(\beta)=\mathbb{E}_w^{(\beta)}[nL_n(w)]$。为估计右端，需直接展开后验积分的分子与分母，固定温度下的有界余项并不能逐项求导。取 $\beta=c/\log n$，令 $t=n\beta u^{2k}$，则指数中的经验扰动为 $O_{\mathbb{P}}(\sqrt{\beta t})$。由 Watanabe 的 WBIC 渐近定理（2013，定理 4），在上述解析条件下所得比值满足

$$
\beta\,\mathbb{E}_w^{(\beta)}[n K_n(w)]
 =\frac{\int_0^\infty t^\lambda e^{-t}\,\mathrm{d} t}
 {\int_0^\infty t^{\lambda-1}e^{-t}\,\mathrm{d} t}+O_{\mathbb{P}}(\sqrt\beta)
 =\lambda+O_{\mathbb{P}}(\sqrt\beta).
$$

因 $L_n=S_n+K_n$，取 $c=1$ 即得所述展开。 $\blacksquare$

> [!WARNING] 奇异模型上的 AIC/BIC 过惩罚与点估计坍缩陷阱
> 在混合模型、低秩分解与神经网络中直接套用经典 $\mathrm{BIC} = n L_n(\widehat{w}_{\mathrm{MLE}}) + \frac{d}{2}\log n$ 或 $\mathrm{AIC} = n L_n(\widehat{w}_{\mathrm{MLE}}) + d$ 存在两重根本隐患：(1) 因奇异模型常有 $\lambda \ll d/2$，按参数维数一半 $\frac{d}{2}$ 施加复杂度惩罚会系统性低估有效模型证据，导致模型选择偏向过度欠拟合的简单结构；(2) 高斯混合模型与因子分析的似然函数在参数空间边界处可能发散至 $+\infty$ 或退化为 Heywood 边界，令点估计 $\widehat{w}_{\mathrm{MLE}}$ 坍缩至病态奇点，而忽略了奇点邻域的先验体积权重 $V(t)\sim t^\lambda(\log(1/t))^{m-1}$。全贝叶斯积分与 WAIC/WBIC 自动将参数空间的局域几何体积纳入权衡，从而稳健地刻画非正则模型复杂度。

## 19.4 数值实验：环面纤维连通性与奇异自由能标度

本节编写自包含 Python 程序（调用 SymPy、NumPy 与 NetworkX）分两部分验证本章核心代数与奇异学习结论：

1. **$2\times 2\times 2$ 环面理想与纤维连通性**：构造无三阶交互设计矩阵 $A\in\{0,1\}^{12\times 8}$，调用 SymPy Gröbner 基消元求出环面理想 $I_A$ 的精确生成元；在全 $2$ 边缘和纤维 $\mathcal{F}_A(2\mathbf{1}_{12})$ 上验证单切片平面移动因违背二维边缘和而导致全图分裂为 $3$ 个孤立点，补入 $4$ 阶循环 Markov 基后单连通；同时核验例 19.7 的 Birch 边界表虽满足 $\min(Au)=1$ 却纤维仅含单点。
2. **尖点奇点与低秩双线性模型的 RLCT 数值验证**：对尖点奇点 $K(x,y)=(x^2-y^3)^2$（$\lambda=5/12\approx 0.4167$，$d/2=1$）与非对称秩-$1$ 双线性模型 $K(u,v)=\|uv^T\|_F^2$（$u\in{\mathbb{R}}^2,v\in{\mathbb{R}}^3$，$\lambda=1.0$，$d/2=2.5$），在多组逆温度 $\tau$ 下实施并行局部 Metropolis MCMC，由热力学积分 $F(\tau)-F(\tau_0)=\int_{\tau_0}^\tau \mathbb{E}_{\pi_s}[K]\,\mathrm{d} s$ 拟合 $F(\tau)$ 对 $\log\tau$ 的斜率，精确印证定理 19.16 与命题 19.19。

### 环面理想 Gröbner 基、纤维连通性与奇异模型 RLCT 估算

```python
import itertools
import numpy as np
import sympy as sp
import networkx as nx

# 1. 2x2x2 无三阶交互列联表的环面理想与纤维连通性
cells = [
    (i, j, k)
    for i in range(2) for j in range(2) for k in range(2)
]
rows = []
for i in range(2):
    for j in range(2):
        rows.append([int(c[0] == i and c[1] == j) for c in cells])
for i in range(2):
    for k in range(2):
        rows.append([int(c[0] == i and c[2] == k) for c in cells])
for j in range(2):
    for k in range(2):
        rows.append([int(c[1] == j and c[2] == k) for c in cells])
A = np.array(rows, dtype=int)

p_vars = sp.symbols('p000 p001 p010 p011 p100 p101 p110 p111')
t_vars = sp.symbols('t0:12')
gens = [
    p_vars[idx] - sp.prod(
        t_vars[r] ** int(A[r, idx]) for r in range(12)
    )
    for idx in range(8)
]
gb = sp.groebner(gens, *t_vars, *p_vars, order='lex')
toric_gens = [
    g for g in gb if not (g.free_symbols & set(t_vars))
]
assert len(toric_gens) == 1
print('Toric ideal I_A:', toric_gens[0])

# 单切片平面 2x2 移动 vs 4 阶循环 Markov 基移动
planar_moves = [
    np.array([1, 0, -1, 0, -1, 0, 1, 0]),
    np.array([0, 1, 0, -1, 0, -1, 0, 1]),
]
cycle4_move = np.array([1, -1, -1, 1, -1, 1, 1, -1])
assert not np.all(A @ planar_moves[0] == 0)
assert np.all(A @ cycle4_move == 0)

def enum_fiber(b_vec, cap):
    out = []
    for u in itertools.product(range(cap + 1), repeat=8):
        if np.all(A @ np.array(u, dtype=int) == b_vec):
            out.append(u)
    return out

def count_components(fiber, moves):
    G = nx.Graph()
    G.add_nodes_from(fiber)
    fset = set(fiber)
    for u in fiber:
        ua = np.array(u, dtype=int)
        for mv in moves:
            for sgn in (1, -1):
                v = tuple((ua + sgn * mv).tolist())
                if v in fset:
                    G.add_edge(u, v)
    return nx.number_connected_components(G)

fib = enum_fiber(np.full(12, 2, dtype=int), 2)
c_pl = count_components(fib, planar_moves)
c_mk = count_components(fib, [cycle4_move])
assert len(fib) == 3 and c_pl == 3 and c_mk == 1
print(f'Fiber(b=2): |F|={len(fib)}, '
      f'planar_cc={c_pl}, markov_cc={c_mk}')

u_bdry = np.array([0, 1, 1, 1, 1, 1, 1, 0], dtype=int)
b_bdry = A @ u_bdry
fib_bdry = enum_fiber(b_bdry, 2)
assert b_bdry.min() >= 1 and len(fib_bdry) == 1
print(f'Birch bdry: min(Au)={b_bdry.min()}, |F|={len(fib_bdry)}')

# 2. 奇异模型 RLCT 的局部 MCMC 逆温度积分估算
rng = np.random.default_rng(19)

def thermo_rlct(K_fn, d, taus, bounds, chains=96,
                steps=1500, burn=450):
    ek = np.zeros(len(taus))
    W = rng.uniform(-0.2, 0.2, size=(chains, d))
    for i, tau in enumerate(taus):
        K_cur = K_fn(W)
        s_lo, s_hi = 0.9 / (tau ** 0.30), 0.9 / (tau ** 0.18)
        acc_k = []
        for s in range(steps):
            sig = s_lo if (s % 2 == 0) else s_hi
            prop = W + rng.normal(0.0, sig, size=(chains, d))
            ok = np.all(np.abs(prop) <= bounds, axis=1)
            K_prop = K_fn(prop)
            u = np.log(rng.uniform(size=chains))
            hit = ok & (u < -tau * (K_prop - K_cur))
            W[hit], K_cur[hit] = prop[hit], K_prop[hit]
            if s >= burn:
                acc_k.append(float(K_cur.mean()))
        ek[i] = float(np.mean(acc_k))
    F_rel = np.zeros(len(taus))
    for i in range(1, len(taus)):
        w_avg = 0.5 * (
            taus[i - 1] * ek[i - 1] + taus[i] * ek[i]
        )
        F_rel[i] = F_rel[i - 1] + w_avg * np.log(
            taus[i] / taus[i - 1]
        )
    slope, _ = np.polyfit(np.log(taus), F_rel, 1)
    return float(slope)

taus = np.geomspace(500.0, 50000.0, 7)
lam_cusp = thermo_rlct(
    lambda W: (W[:, 0] ** 2 - W[:, 1] ** 3) ** 2,
    2, taus, np.array([4.0, 2.5]),
)
lam_lr = thermo_rlct(
    lambda W: np.sum(W[:, :2] ** 2, axis=1)
              * np.sum(W[:, 2:] ** 2, axis=1),
    5, taus, np.full(5, 2.0),
)
assert abs(lam_cusp - 5.0 / 12.0) < 0.04
assert abs(lam_lr - 1.0) < 0.08
print(f'Cusp RLCT:    est={lam_cusp:.4f} '
      f'(exact={5 / 12:.4f}, d/2=1.00)')
print(f'LowRank RLCT: est={lam_lr:.4f} '
      f'(exact=1.0000, d/2=2.50)')
```

**实际运行输出与解读**：

```text
Toric ideal I_A: p000*p011*p101*p110 - p001*p010*p100*p111
Fiber(b=2): |F|=3, planar_cc=3, markov_cc=1
Birch bdry: min(Au)=1, |F|=1
Cusp RLCT:    est=0.3989 (exact=0.4167, d/2=1.00)
LowRank RLCT: est=1.0211 (exact=1.0000, d/2=2.50)
```

输出从代数与几何两方面直接印证本章理论：(1) SymPy 消元精确求出 $2\times 2\times 2$ 无三阶交互模型的单生成元四次环面理想；在全 $2$ 边缘和纤维（含 $3$ 张列联表）上，单切片平面移动产生 $3$ 个孤立连通分量，加入 $4$ 阶循环基后降为单连通分量，且 Birch 边界表虽全部二维边缘和均不小于 $1$，其纤维仍锁定为单点；(2) 热力学积分自由能斜率对尖点奇点给出 $\widehat{\lambda}=0.3989$（贴合精确值 $\frac{5}{12}\approx 0.4167$，远小于正则值 $1.00$；微量负偏源于有限截断箱上子主极点 $-1/2$ 贡献的 $\tau^{-1/12}$ 慢衰减边界修正），对 $2\times 3$ 秩-$1$ 双线性模型给出 $\widehat{\lambda}=1.0211$（高度吻合精确值 $1.0000$，远小于正则半维数 $2.50$）。

> [!NOTE] 多维视角与跨卷贯通：交换代数、图结构与深度学习奇异几何
> 本章作为全卷收束，将概率统计、交换代数与计算理论三条主线贯通于同一几何视野：
>
> 1. **交换代数与组合几何接口**：环面理想、准素分解与消元理想直接调用卷四第 9 章（局部化与准素分解）与卷四第 17 章（Gröbner 基与计算代数几何）；Birch 定理把第 5 章指数族的 Legendre–Bregman 凸对偶（卷十第 11 章）推广为边缘多面体面格上的边界极大似然分类。
> 2. **因果推断与高阶张量接口**：无向图 Hammersley–Clifford 定理与 DAG 条件独立理想直接衔接第 15 章结构因果模型与 $d$-分离；Kruskal 张量唯一性（衔接卷十第 4 章张量低秩分解）打破了矩阵因子分解的旋转不可识别瓶颈，成为潜变量谱估计与系统发育树重构的核心基石。
> 3. **统计学习与深度学习接口**：Watanabe 奇异学习理论回应了第 6 章经典一致收敛与维数计数在过参数化模型上的局限，以 Hironaka 奇点消解与 RLCT 解释为何深层网络在大量冗余权重下仍具低有效复杂度，并为卷十第 15 章局部 MCMC 采样与卷十第 17 章深度学习相变及发展可解释性提供严密的贝叶斯几何语言。

## 本章习题

1. **19.1** **[基础]**  对 $2\times 2$ 独立列联表模型（行和与列和构成充分统计量，对应 $4\times 4$ 设计矩阵 $A$），写出矩阵 $A$ 与环同态 $\phi_A:{\mathbb{K}}[p_{11},p_{12},p_{21},p_{22}]\to{\mathbb{K}}[r_1,r_2,c_1,c_2]$，严格证明其环面理想恰由单个 $2\times 2$ 行列式生成：$I_A = \langle p_{11}p_{22}-p_{12}p_{21}\rangle$，并指出其极小 Markov 基与最大似然度 $\mathrm{MLdeg}$。
2. **19.2** **[基础]**  设三元随机向量 $(X,Y,Z)^T\sim\mathcal{N}_3(0,\Sigma)$，其中协方差阵 $\Sigma\succ 0$，逆协方差阵 $\Theta \coloneqq \Sigma^{-1}$。直接利用分块矩阵逆与 $(X,Y)$ 给定 $Z$ 的 $2\times 2$ 条件协方差阵，证明 $X\perp\!\!\!\perp Y\mid Z \iff \Theta_{12} = 0 \iff \sigma_{12}\sigma_{33}-\sigma_{13}\sigma_{23} = 0$，并导出偏相关系数公式 $\rho_{XY\cdot Z} = -\Theta_{12}/\sqrt{\Theta_{11}\Theta_{22}}$。
3. **19.3** **[进阶]**  考察 $2\times 2\times 2$ 无三阶交互列联表设计矩阵 $A\in\{0,1\}^{12\times 8}$：(a) 确定边缘多面体 $P_A\subset{\mathbb{R}}^{12}$ 的仿射维数、全部 $8$ 个顶点及唯一仿射电路关系，并说明其 $16$ 个维面（facets）如何由删除奇偶两侧各一顶点得到；(b) 构造列联表 $u$ 使 $u_{000}=u_{111}=0$ 而其余 $6$ 格均为 $1$，验证全部 $12$ 个二维边缘和严格为正，再利用恒等式 (19.4) 与 Birch 定理严格证明开模型 $\mathcal{M}_A$ 上 MLE 不存在，并求扩展闭包 $\overline{\mathcal{M}}_A$ 上的精确 MLE。
4. **19.4** **[进阶]**  对二维尖点奇点模型 $K(x,y) = (x^2 - y^3)^2$（紧域 $W = [-1,1]^2$ 上取均匀先验 $\varphi\equiv\frac{1}{4}$），通过显式构造三步吹胀序列将 $K(g(u))$ 与 Jacobian 行列式 $|\det g'(u)|$ 在全部覆盖图卡上同时化为法正交叉单项式形式，用公式 (19.10) 严格算出 $\lambda = \frac{5}{12}$ 与多重数 $m = 1$，并与二维正则值 $\frac{d}{2}=1$ 对照说明奇点对泛化误差阶的影响。
5. **19.5** **[挑战]**  设非负整数矩阵 $A\in{\mathbb{Z}}_{\ge 0}^{d\times m}$ 满足 $\mathbf{1}_m^T\in\mathrm{row}(A)$：(a) 完整证明 Diaconis–Sturmfels 定理的两个方向——有限移动集 $\mathcal{B}\subset\ker_{\mathbb{Z}}(A)$ 连通一切非空纤维 $\mathcal{F}_A(b)$ 当且仅当对应二项式集合在多项式环 ${\mathbb{K}}[p_1,\dots,p_m]$ 中生成环面理想 $I_A$；(b) 对矩阵 $A = \bigl(\begin{smallmatrix}1&1&1&1\\0&1&2&3\end{smallmatrix}\bigr)$，验证 $v_1=(1,-2,1,0), v_2=(0,1,-2,1)$ 生成整数核格 $\ker_{\mathbb{Z}}(A)$ 却无法连通纤维 $\mathcal{F}_A((2,3)^T)$，并明确指出 $I_A$ 的完整生成元及格基仅在 Laurent 环 ${\mathbb{K}}[p^{\pm 1}]$ 中生成理想的代数原因。
6. **19.6** **[编程]**  编写自包含 Python（NumPy）程序，在真实零参数点 $w_0=0$ 处生成高斯回归样本 $y_i\stackrel{\mathrm{i.i.d.}}{\sim}\mathcal{N}(0,\sigma^2)$（$x_i\sim\mathcal{N}(0,1)$），考察 1 隐层 $H=3$ 节点小神经网络 $f(x;w) = \sum_{j=1}^H a_j\sigma(b_j x)$（参数维数 $d=2H=6$，分别测试 $\tanh$ 与 $\mathrm{ReLU}$ 激活函数）及同维数 $d=6$ 的正交基正则线性模型：以临界逆温度 $\beta_n = 1/\log n$ 附近的多组逆温度运行局部 MCMC，参考命题 19.19 的 WBIC 斜率回归估计有效学习系数 $\widehat{\lambda}$，比较有限样本下的估计结果，观察正则线性模型满足 $\widehat{\lambda}\approx d/2 = 3$，而两类神经网络的 $\widehat{\lambda}$ 均严格小于 $d/2$。
