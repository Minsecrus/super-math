# 第 8 章 量子散射理论：波算子、S-矩阵与半经典渐近

> [!TIP] 以自由动力学与相互作用演化的渐近比较刻画散射截面、共振与半经典极限
> 第 7 章在 Hilbert 空间无界自伴算子框架下确立了量子哈密顿量的自伴性与本质谱结构。在粒子从无穷远入射、经局域势场相互作用后再逃逸至无穷远的散射过程中，核心数学问题是将相互作用酉群 $e^{-itH}$ 与自由酉群 $e^{-itH_0}$ 作大时间渐近比较。这一研究沿三条主线展开：(1) 时变散射理论借 M\o ller 波算子 $\Omega_\pm$ 建立相互作用连续谱与自由动力学的酉等价，通过 RAGE 定理把点谱与连续谱刻画为束缚态与逃逸态，并依托 Cook 判准（及长程库仑势的 Dollard 修正）、Kato–Birman 迹类微扰、Enss 几何相空间分离、Mourre 正交换子估计与多通道 $N$-体分解确立渐近完备性；(2) 定态散射理论将散射算子 $S = \Omega_+^*\Omega_-$ 约化为能量壳上的 $S$-矩阵，通过 Lippmann–Schwinger 积分方程、Born 近似、光学定理与中心势分波 Jost 函数解析延拓，将复极点处的 Breit–Wigner 散射共振（衔接卷三第 21 章）与零能相移计数束缚态的 Levinson 定理统一起来；(3) 在半经典极限 $\hbar \to 0$ 下，Weyl 量子化与 Egorov 定理（衔接卷三第 18 章）把量子 Heisenberg 演化还原为经典 Hamilton 流，Weyl 谱计数律、Bohr–Sommerfeld–Maslov 量子化、Gutzwiller 周期轨道迹公式与量子遍历性定理（衔接卷六第 11、13 章双曲曲面谱论）共同刻画可积与混沌经典动力学在高频量子特征态上的精细印记。

## 8.1 波算子、渐近完备性与 RAGE 定理

在本节与第 8.2 节中，若无特别说明，取无量纲单位 $\hbar = 2m = 1$，使 ${\mathbb{R}}^d$ 上的自由 Schrödinger 算子写作 $H_0 \coloneqq -\Delta$（定义域 $H^2({\mathbb{R}}^d)$），相互作用算子写作 $H \coloneqq H_0 + V$。记任意自伴算子 $A$ 的谱分解为 ${\mathcal{H}} = {\mathcal{H}}_{\mathrm{pp}}(A) \oplus {\mathcal{H}}_{\mathrm{ac}}(A) \oplus {\mathcal{H}}_{\mathrm{sc}}(A)$，连续子空间 ${\mathcal{H}}_{\mathrm{c}}(A) \coloneqq {\mathcal{H}}_{\mathrm{ac}}(A) \oplus {\mathcal{H}}_{\mathrm{sc}}(A)$，对应正交投影分别记作 $P_{\mathrm{pp}}(A)$、$P_{\mathrm{ac}}(A)$、$P_{\mathrm{sc}}(A)$ 与 $P_{\mathrm{c}}(A)$。

> [!NOTE] 定义 8.1（M\o ller 波算子、交织关系与渐近完备性）
> 设 $H_0, H$ 是可分 Hilbert 空间 ${\mathcal{H}}$ 上的自伴算子。若对一切 $\psi \in {\mathcal{H}}$，强极限
>
> $$
> \Omega_\pm(H, H_0)\psi \coloneqq \operatorname*{s-lim}_{t\to\pm\infty} e^{itH} e^{-itH_0} P_{\mathrm{ac}}(H_0)\psi \tag{8.1}
> $$
>
> 均存在，则称 $\Omega_\pm \coloneqq \Omega_\pm(H, H_0)$ 为算子对 $(H, H_0)$ 的**M\o ller 波算子**（M\o ller wave operators）。此时：
>
> 1. $\Omega_\pm$ 是初空间为 ${\mathcal{H}}_{\mathrm{ac}}(H_0)$ 的部分等距算子（$\Omega_\pm^*\Omega_\pm = P_{\mathrm{ac}}(H_0)$），且 $\operatorname{Ran}\Omega_\pm$ 为闭子空间；
> 2. $\Omega_\pm$ 满足**交织关系**（intertwining relation）：对任意 $s \in {\mathbb{R}}$ 与有界 Borel 函数 $f$，
>
> $$
> e^{-isH}\Omega_\pm = \Omega_\pm e^{-isH_0}, \qquad f(H)\Omega_\pm = \Omega_\pm f(H_0), \tag{8.2}
> $$
>
>   故在定义域上 $H\Omega_\pm = \Omega_\pm H_0$，且自动有 $\operatorname{Ran}\Omega_\pm \subseteq {\mathcal{H}}_{\mathrm{ac}}(H)$；
> 3. 若 $\operatorname{Ran}\Omega_+ = \operatorname{Ran}\Omega_- = {\mathcal{H}}_{\mathrm{ac}}(H)$，称 $\Omega_\pm$ **完备**（complete）；若进一步满足
>
> $$
> \operatorname{Ran}\Omega_+ = \operatorname{Ran}\Omega_- = {\mathcal{H}}_{\mathrm{c}}(H) \quad \bigl(\text{从而 } {\mathcal{H}}_{\mathrm{sc}}(H) = \{0\}\bigr), \tag{8.3}
> $$
>
>   则称 $(H, H_0)$ 满足**渐近完备性**（asymptotic completeness）。

对 $\psi_\pm\in{\mathcal{H}}_{\mathrm{ac}}(H_0)$，由酉群性质，等式 $\psi = \Omega_\pm\psi_\pm$ 等价于 $\lim_{t\to\pm\infty}\|e^{-itH}\psi - e^{-itH_0}\psi_\pm\| = 0$，即初态 $\psi$ 在遥远过去（$t\to-\infty$，对应 $\Omega_-$）或遥远未来（$t\to+\infty$，对应 $\Omega_+$）渐近逼近自由演化态。物理文献亦常采用相反下标约定 $\widetilde{\Omega}_\pm \coloneqq \operatorname*{s-lim}_{t\to\mp\infty} e^{itH}e^{-itH_0}P_{\mathrm{ac}}(H_0)$（即 $\widetilde{\Omega}_\pm = \Omega_\mp$）；本章采用式 (8.1) 与卷三第 21 章保持一致，使从入射态到出射态的散射算子直接写作 $S = \Omega_+^*\Omega_-$。

在讨论特定势函数的波算子之前，需先从纯谱论角度阐明“束缚态”与“逃逸态”的动力学对应，这就是 Ruelle–Amrein–Georgescu–Enss 定理。

> [!IMPORTANT] 定理 8.2（RAGE 定理）
> 设 $H$ 为 ${\mathcal{H}}$ 上的自伴算子，$\{K_n\}_{n=1}^\infty$ 为一列有界算子，满足每个 $K_n$ 均是 $H$-相对紧的（即 $K_n(H-i)^{-1}$ 为紧算子），且 $K_n \xrightarrow{\mathrm{s}} I$（强收敛至恒等算子）。则：
>
> $$
> \begin{align*}
> \psi \in {\mathcal{H}}_{\mathrm{c}}(H)
>   &\iff \lim_{T\to\infty}\frac{1}{T}\int_0^T \|K_n e^{-itH}\psi\|^2\,\mathrm{d} t = 0
>    \quad (\forall n\ge 1), \tag{8.4} \\
>   \psi \in {\mathcal{H}}_{\mathrm{pp}}(H)
>   &\iff \lim_{n\to\infty}\sup_{t\in{\mathbb{R}}}\bigl\|(I - K_n) e^{-itH}\psi\bigr\| = 0. \tag{8.5}
> \end{align*}
> $$
>
> 特别地，对 $L^2({\mathbb{R}}^d)$ 上的 Schrödinger 算子 $H = -\Delta + V$（$V$ 相对 $-\Delta$ 有界且相对界小于 $1$），取球截断 $K_n \coloneqq \mathbf{1}_{|x|\le n}$ 即表明：点谱子空间 ${\mathcal{H}}_{\mathrm{pp}}(H)$ 恰是始终一致滞留在有界空间球内的束缚态集合，而连续谱子空间 ${\mathcal{H}}_{\mathrm{c}}(H)$ 恰是留在任意有界球内的时间平均概率趋零的逃逸态集合。

**证明.** 先建立有限复 Borel 测度 $\mu$ 的**Wiener 定理**：由 Fubini 与控制收敛定理，对 $\widehat{\mu}(t) \coloneqq \int_{\mathbb{R}} e^{-it\lambda}\,\mathrm{d}\mu(\lambda)$ 有

$$
\begin{aligned}
\frac{1}{T}\int_0^T |\widehat{\mu}(t)|^2\,\mathrm{d} t
  &= \iint_{{\mathbb{R}}^2}\Bigl(\frac{1}{T}\int_0^T e^{-it(\lambda-\eta)}\,\mathrm{d} t\Bigr)\mathrm{d}\mu(\lambda)\,\mathrm{d}\overline{\mu}(\eta)
   \xrightarrow{T\to\infty} \sum_{\lambda\in{\mathbb{R}}} |\mu(\{\lambda\})|^2.
\end{aligned}
$$

对任意 $\phi\in{\mathcal{H}}$ 与 $\psi\in{\mathcal{H}}_{\mathrm{c}}(H)$，谱测度 $\mu_{\phi,\psi}(\cdot) = \langle\phi, E_H(\cdot)\psi\rangle$ 无纯点，故 $\lim_{T\to\infty}\frac{1}{T}\int_0^T |\langle\phi, e^{-itH}\psi\rangle|^2\,\mathrm{d} t = 0$。对任意紧算子 $C$，取有限秩逼近 $F_m = \sum_{j=1}^{N_m}\langle\phi_j,\cdot\rangle\eta_j$（$\|C - F_m\|\to 0$），逐项得 $\frac{1}{T}\int_0^T \|C e^{-itH}\psi\|^2\,\mathrm{d} t \to 0$。对 $H$-相对紧算子 $K_n$，若 $\psi\in\operatorname{Dom}(H)\cap{\mathcal{H}}_{\mathrm{c}}(H)$，写作 $K_n e^{-itH}\psi = \bigl(K_n(H-i)^{-1}\bigr) e^{-itH}(H-i)\psi$ 即立得式 (8.4) 的正向，再由稠密性与 $K_n$ 有界性延拓至全 ${\mathcal{H}}_{\mathrm{c}}(H)$。

再证式 (8.5) 正向：设 $\psi\in{\mathcal{H}}_{\mathrm{pp}}(H)$ 按标准正交特征基展开为 $\psi = \sum_{j=1}^\infty c_j \varphi_j$（$H\varphi_j = \lambda_j\varphi_j$），则 $e^{-itH}\psi = \sum_j c_j e^{-it\lambda_j}\varphi_j$。由一致有界性原理 $\sup_n \|K_n\| \le M < \infty$。对任意 $\varepsilon > 0$，先取 $N$ 使 $\sum_{j>N}|c_j|^2 < \varepsilon^2/(2(1+M))^2$；再由 $K_n\xrightarrow{\mathrm{s}} I$ 取 $n_0$ 使 $n\ge n_0$ 时 $\sum_{j=1}^N |c_j|\|(I-K_n)\varphi_j\| < \varepsilon/2$，从而对一切 $t\in{\mathbb{R}}$ 与 $n\ge n_0$ 有 $\|(I-K_n)e^{-itH}\psi\| < \varepsilon$。

最后证反向：任取 $\psi = \psi_{\mathrm{pp}} + \psi_{\mathrm{c}}$。若 $\psi\notin{\mathcal{H}}_{\mathrm{c}}(H)$ 则 $\psi_{\mathrm{pp}}\neq 0$；由式 (8.5)，取足够大 $n$ 使 $\sup_t \|(I-K_n)e^{-itH}\psi_{\mathrm{pp}}\| \le \frac{1}{2}\|\psi_{\mathrm{pp}}\|$，从而 $\|K_n e^{-itH}\psi_{\mathrm{pp}}\| \ge \frac{1}{2}\|\psi_{\mathrm{pp}}\|$，结合 $K_n e^{-itH}\psi_{\mathrm{c}}$ 均方趋零，由三角不等式得

$$
\liminf_{T\to\infty}\bigl(\frac{1}{T}\int_0^T \|K_n e^{-itH}\psi\|^2\,\mathrm{d} t\bigr)^{1/2} \ge \frac{1}{2}\|\psi_{\mathrm{pp}}\| > 0.
$$

反之若 $\psi\notin{\mathcal{H}}_{\mathrm{pp}}(H)$ 则 $\psi_{\mathrm{c}}\neq 0$；对任意 $n$，

$$
\sup_{t\in{\mathbb{R}}}\|(I-K_n)e^{-itH}\psi_{\mathrm{c}}\|
  \ge \limsup_{T\to\infty}\frac{1}{T}\int_0^T \|(I-K_n)e^{-itH}\psi_{\mathrm{c}}\|\,\mathrm{d} t
  \ge \|\psi_{\mathrm{c}}\| - \lim_{T\to\infty}\frac{1}{T}\int_0^T \|K_n e^{-itH}\psi_{\mathrm{c}}\|\,\mathrm{d} t = \|\psi_{\mathrm{c}}\|,
$$

结合 $\|(I-K_n)e^{-itH}\psi_{\mathrm{pp}}\|\to 0$ 即知 $\limsup_{n\to\infty}\sup_t\|(I-K_n)e^{-itH}\psi\| \ge \|\psi_{\mathrm{c}}\| > 0$。 $\blacksquare$

接下来给出判定波算子存在性的基本工具及其在短程势与长程库仑势之间的临界分野。

> [!IMPORTANT] 定理 8.3（Cook 存在性判准与长程库仑势 Dollard 修正波算子）
> 设 $H_0 = -\Delta$ 与 $H = H_0 + V$ 为 $L^2({\mathbb{R}}^d)$ 上的自伴算子。
>
> 1. **Cook 判准**：若存在 $L^2({\mathbb{R}}^d)$ 的稠密子集 $\mathcal{D} \subset \operatorname{Dom}(H_0)$ 及 $t_0 \ge 0$，使对每个 $\phi \in \mathcal{D}$ 与 $|t|\ge t_0$ 有 $e^{-itH_0}\phi\in\operatorname{Dom}(H)$ 且
>
> $$
> \int_{t_0}^{\infty} \|V e^{-itH_0}\phi\|_{L^2}\,\mathrm{d} t < \infty
>     \quad \Bigl(\text{对应 } \int_{-\infty}^{-t_0}\|V e^{-itH_0}\phi\|_{L^2}\,\mathrm{d} t < \infty\Bigr), \tag{8.6}
> $$
>
>   则 $\Omega_+$（对应 $\Omega_-$）存在，且 $\|(\Omega_\pm - I)\phi\| \le \int_0^\infty \|V e^{\mp isH_0}\phi\|\,\mathrm{d} s$（当 $t_0=0$ 时）。特别地，对任意**短程势**（short-range potential）$|V(x)| \le C(1+|x|)^{-1-\varepsilon}$（$\varepsilon > 0$）或三维 $V \in L^2({\mathbb{R}}^3)$，波算子 $\Omega_\pm$ 在全空间上存在。
> 2. **长程库仑势与 Dollard 修正**：对三维库仑势 $V(x) = \gamma/|x|$（$\gamma\in{\mathbb{R}}\setminus\{0\}$），衰减率为临界 $r^{-1}$，经典 M\o ller 波算子 $\Omega_\pm$ **不存在**。定义含对数相位修正的**Dollard 自由演化**
>
> $$
> U_{\mathrm{D}}(t) \coloneqq \exp\!\left(-itH_0 - i\,\frac{\gamma\,\operatorname{sgn}(t)}{2\sqrt{H_0}}\ln(4|t|H_0)\right), \qquad t\neq 0, \tag{8.7}
> $$
>
>   则**Dollard 修正波算子** $\Omega_\pm^{\mathrm{D}} \coloneqq \operatorname*{s-lim}_{t\to\pm\infty} e^{itH} U_{\mathrm{D}}(t)$ 在 $L^2({\mathbb{R}}^3)$ 上存在、满足交织关系 $H\Omega_\pm^{\mathrm{D}} = \Omega_\pm^{\mathrm{D}} H_0$，且渐近完备（$\operatorname{Ran}\Omega_\pm^{\mathrm{D}} = {\mathcal{H}}_{\mathrm{c}}(H) = {\mathcal{H}}_{\mathrm{ac}}(H)$）。

**证明（修正波算子的完备性引用 Dollard 定理）.** (1) 令 $W(t) \coloneqq e^{itH}e^{-itH_0}$。对 $\phi\in\mathcal{D}$，强导数 $\frac{\mathrm{d}}{\mathrm{d} t}W(t)\phi = i e^{itH}V e^{-itH_0}\phi$ 在 $[t_0,\infty)$ 上 Bochner 可积；由 $e^{itH}$ 酉性，

$$
\|W(t_2)\phi - W(t_1)\phi\| \le \int_{t_1}^{t_2}\|V e^{-isH_0}\phi\|\,\mathrm{d} s \xrightarrow{t_1,t_2\to\infty} 0.
$$

因 $\|W(t)\| = 1$ 一致有界且 $\mathcal{D}$ 稠密，$W(t)$ 全空间强收敛。对 $V\in L^2({\mathbb{R}}^3)$，取 $\mathcal{D} = {\mathcal{S}}({\mathbb{R}}^3)$ 与色散界 $\|e^{-itH_0}\phi\|_{L^\infty} \le (4\pi|t|)^{-3/2}\|\phi\|_{L^1}$ 立得 $\|V e^{-itH_0}\phi\|_{L^2} = O(|t|^{-3/2})\in L^1([1,\infty))$。对一般短程势 $|V(x)| \le C(1+|x|)^{-1-\varepsilon}$，取 $\mathcal{D} = \{\phi\in{\mathcal{S}}({\mathbb{R}}^d) : 0\notin\operatorname{supp}\widehat{\phi}\}$；若 $\operatorname{supp}\widehat{\phi}\subset\{a \le |\xi| \le b\}$（$a>0$），非驻相估计在禁区 $|x| < a|t|$ 给出 $|(e^{-itH_0}\phi)(x)| \le C_N(1+|x|+|t|)^{-N}$，外区 $|x|\ge a|t|$ 上 $|V(x)| \le C(1+a|t|)^{-1-\varepsilon}$，合并得 $\|V e^{-itH_0}\phi\|_{L^2} = O(|t|^{-1-\varepsilon}) \in L^1([1,\infty))$。

(2) 当 $V(x)=\gamma/|x|$ 时，沿自由轨迹 $x(t) \approx 2pt$（群速度 $v = \nabla_p(p^2) = 2p$），势能积分 $\int^t \frac{\gamma}{2|p||s|}\,\mathrm{d} s = \frac{\gamma\,\operatorname{sgn}(t)}{2|p|}\ln|t|$ 发散，使未修正演化持久相位漂移。引入式 (8.7) 后，在动量表象（$H_0 = |p|^2$）求导得

$$
\frac{\mathrm{d}}{\mathrm{d} t}\bigl(e^{itH} U_{\mathrm{D}}(t)\phi\bigr)
  = i e^{itH}\left(\frac{\gamma}{|x|} - \frac{\gamma}{2|p||t|}\right) U_{\mathrm{D}}(t)\phi.
$$

对 $\phi\in{\mathcal{S}}({\mathbb{R}}^3)$ 且 $0\notin\operatorname{supp}\widehat{\phi}$，波包集中在 $|x - 2pt| \lesssim |t|^{1/2}$，差项带来额外衰减，使 $\bigl\|\bigl(\gamma/|x| - \gamma/(2|p||t|)\bigr) U_{\mathrm{D}}(t)\phi\bigr\|_{L^2} = O(|t|^{-3/2}\ln|t|) \in L^1([1,\infty))$，故 $\Omega_\pm^{\mathrm{D}}$ 存在。又因 $\ln(4|t+s|H_0) - \ln(4|t|H_0) = O(|t|^{-1})\to 0$，立得交织关系 $e^{-isH}\Omega_\pm^{\mathrm{D}} = \Omega_\pm^{\mathrm{D}} e^{-isH_0}$。若普通波算子也存在，则对任意 $\psi,\phi$，$\langle\Omega_\pm^{\mathrm D}\psi,\Omega_\pm\phi\rangle$ 等于 $\langle U_{\mathrm D}(t)\psi,e^{-itH_0}\phi\rangle$ 的极限。后者在动量表象中以 $1/|p|$ 为径向变量，由 Riemann–Lebesgue 引理趋零。由修正波算子完备性，普通波算子的值域既包含于 ${\mathcal{H}}_{\mathrm{ac}}(H)$ 又与之正交，这与其等距性矛盾。 $\blacksquare$

波算子存在仅保证 $\operatorname{Ran}\Omega_\pm \subseteq {\mathcal{H}}_{\mathrm{ac}}(H)$；证明反向包含（渐近完备性）与排除奇异连续谱则困难得多。经典路径有二：一是基于微扰迹类的 Kato–Birman 纯算子论路线，二是 Enss 面向短程 Schrödinger 算子的几何相空间分离法。

> [!IMPORTANT] 定理 8.4（Kato–Birman 迹类散射与 Enss 几何渐近完备性）
> 1. **Kato–Birman 迹类定理**：设 $H_0, H$ 为自伴算子，若对某 $z\in\rho(H)\cap\rho(H_0)$ 有预解式差 $(H-z)^{-1} - (H_0-z)^{-1} \in \mathcal{S}_1({\mathcal{H}})$（迹类算子），则波算子 $\Omega_\pm(H, H_0)$ 存在且完备，即 $\operatorname{Ran}\Omega_\pm = {\mathcal{H}}_{\mathrm{ac}}(H)$。
> 2. **Enss 短程渐近完备性定理**：设 $H = H_0 + V$ 定义于 $L^2({\mathbb{R}}^d)$，实值势 $V$ 相对 $H_0$ 有界（相对界小于 $1$）且满足**Enss 短程条件**
>
> $$
> \int_0^\infty \bigl\|V(H_0+1)^{-1}\mathbf{1}_{|x|\ge r}\bigr\|\,\mathrm{d} r < \infty \tag{8.8}
> $$
>
>   （特别地，任意 $|V(x)| \le C(1+|x|)^{-1-\varepsilon}$ 均满足）。则 $\sigma_{\mathrm{sc}}(H) = \emptyset$，$\sigma_{\mathrm{ac}}(H) = \sigma_{\mathrm{ess}}(H) = [0,\infty)$，一切非零特征值重数有限且不在 $(0,\infty)$ 聚点，并且波算子 $\Omega_\pm$ 存在且渐近完备：$\operatorname{Ran}\Omega_+ = \operatorname{Ran}\Omega_- = {\mathcal{H}}_{\mathrm{c}}(H) = {\mathcal{H}}_{\mathrm{ac}}(H)$。

**Enss 几何法核心证明.** (1) 为 Kato–Rosenblum 定理经不变性原理移至预解式的标准推论（其紧附的 Birman–Krein 谱移公式亦见卷三第 21 章）。下面完整勾勒 (2) 的 Enss 几何相空间分离证明。

**第一步：伸缩生成元与入射/出射分解。**引入伸缩酉群 $(U(s)\psi)(x) \coloneqq e^{-ds/2}\psi(e^{-s}x)$ 的自伴生成元 $D \coloneqq \frac{1}{2}(x\cdot p + p\cdot x)$（$p = -i\nabla$），它在自由演化下控制半径平方变化率：$\frac{\mathrm{d}}{\mathrm{d} t}\langle\psi(t), |x|^2\psi(t)\rangle = 4\langle\psi(t), D\psi(t)\rangle$。借极坐标下的酉 Mellin 变换 $(\mathcal{M}\psi)(\lambda,\omega) \coloneqq (2\pi)^{-1/2}\int_0^\infty r^{-i\lambda + d/2 - 1}\psi(r\omega)\,\mathrm{d} r$，算子 $D$ 对角化为乘子 $\lambda$，故 $\sigma(D)=\sigma_{\mathrm{ac}}(D)={\mathbb{R}}$。定义出射与入射投影 $P_+ \coloneqq P_D((0,\infty))$、$P_- \coloneqq P_D((-\infty,0))$，满足 $P_+ + P_- = I$。

**第二步：Perry 非驻相衰减与紧性引理。**设 $f\in C_c^\infty((a^2, b^2))$（$0 < a < b$）。在 Mellin–Fourier 表象中，$e^{-itH_0}f(H_0)P_\pm$ 的相位函数在 $|x| < 2a|t|$（$\pm t \ge 0$）上导数一致远离零（出射态随 $t\to+\infty$ 沿径向以不低于 $2a$ 的速度远离原点，入射态随 $t\to-\infty$ 亦然）。重复分部积分得**Perry 估计**：对任意 $N\in{\mathbb{N}}$ 存在 $C_N$ 使

$$
\bigl\|\mathbf{1}_{|x|<2a|t|} e^{-itH_0} f(H_0) P_\pm\bigr\| \le C_N (1 + |t|)^{-N}, \qquad \pm t \ge 0. \tag{8.9}
$$

由此立得推论：$P_\mp f(H_0) e^{-itH_0} \xrightarrow{\mathrm{s}} 0$（$t\to\pm\infty$）。由式 (8.8) 与 Cook 判准可证 $\Omega_\pm$ 全空间存在；进一步将 $R_H(z)(\Omega_\pm - I)f(H_0)P_\pm = i\int_0^{\pm\infty} e^{isH} R_H(z) V e^{-isH_0} f(H_0) P_\pm\,\mathrm{d} s$ 按 $|x| < 2a|s|$ 与 $|x|\ge 2a|s|$ 拆分，配合式 (8.9)、式 (8.8) 及 $R_H(z)V R_{H_0}(z)$ 的紧性，先得左端为紧算子。再用交织关系，将 $f(\lambda)$ 换作 $(\lambda-z)f(\lambda)$，并用预解式差紧及连续函数演算，得到**核心紧性**：

$$
(\Omega_\pm - I) f(H_0) P_\pm \quad \text{与} \quad f(H) - f(H_0) \quad \text{均为紧算子。} \tag{8.10}
$$

**第三步：排除奇异连续谱与确立渐近完备性。**对任意 $0 < a < b$，选 $f\in C_c^\infty((0,\infty))$ 在 $[a,b]$ 上恒为 $1$。因 $\operatorname{Ran}\Omega_\pm \subseteq {\mathcal{H}}_{\mathrm{ac}}(H)$，投影 $P \coloneqq P_{\mathrm{sc}}(H) E_H((a,b))$ 满足 $P\Omega_\pm = 0$，于是 $P f(H_0) = P(I - \Omega_+) f(H_0) P_+ + P(I - \Omega_-) f(H_0) P_-$ 由式 (8.10) 为紧算子；结合 $f(H) - f(H_0)$ 紧，故 $P = P f(H)$ 是紧正交投影（必有限秩），而奇异连续子空间不含非零有限维约化子空间，故 $P = 0$，即 $\sigma_{\mathrm{sc}}(H) = \emptyset$（将 $P_{\mathrm{sc}}$ 换作 $P_{\mathrm{pp}}$ 同样说明 $[a,b]$ 内特征值总重数有限）。

最后设 $\psi\in{\mathcal{H}}_{\mathrm{c}}(H)\cap(\operatorname{Ran}\Omega_\pm)^\perp$ 满足 $\psi = f(H)\psi$，记 $\psi(t) \coloneqq e^{-itH}\psi$。因 $\psi\in{\mathcal{H}}_{\mathrm{ac}}(H)$，由 Riemann–Lebesgue 引理知 $\psi(t)\rightharpoonup 0$（$t\to\pm\infty$）。令 $\phi_\pm(t) \coloneqq f(H_0)P_\pm\psi(t)$，结合紧算子将弱收敛映为强收敛与式 (8.10)，当 $t\to\pm\infty$ 时有 $\|\psi(t) - \phi_+(t) - \phi_-(t)\| = \|(f(H)-f(H_0))\psi(t)\| \to 0$ 且 $\|(\Omega_\pm - I)\phi_\pm(t)\| \to 0$。由 $(\operatorname{Ran}\Omega_\pm)^\perp$ 在 $e^{-itH}$ 下不变（$\psi(t)\perp\Omega_\pm\phi_\pm(t)$）得

$$
\begin{aligned}
\|\psi\|^2
  &= \lim_{t\to\pm\infty}\langle\psi(t), \phi_+(t) + \phi_-(t)\rangle
   = \lim_{t\to\pm\infty}\langle\psi(t), \Omega_+\phi_+(t) + \Omega_-\phi_-(t)\rangle \\
  &= \lim_{t\to\pm\infty}\langle\psi(t), \Omega_\mp\phi_\mp(t)\rangle
   = \lim_{t\to\pm\infty}\bigl\langle P_\mp f(H_0)^* e^{-itH_0}\Omega_\mp^*\psi,\, \psi(t)\bigr\rangle = 0,
\end{aligned}
$$

末步用到交织关系与 Perry 推论 $P_\mp f(H_0)^* e^{-itH_0} \xrightarrow{\mathrm{s}} 0$（$t\to\pm\infty$）。故 $\psi = 0$，即 $\operatorname{Ran}\Omega_\pm = {\mathcal{H}}_{\mathrm{c}}(H) = {\mathcal{H}}_{\mathrm{ac}}(H)$。 $\blacksquare$

当势场扩展至包含多体相互作用的分子或原子体系时，粒子在渐近时间可分裂为多个彼此远离的束缚团簇（多通道散射）。排除奇异连续谱并构建相空间传播估计的现代统一引擎是 Mourre 正交换子理论。

> [!IMPORTANT] 命题 8.5（Mourre 正交换子估计与多通道 $N$-体散射）
> 1. **Mourre 估计与极限吸收原理**：设 $H, A$ 为自伴算子，$H$ 相对共轭算子 $A$ 具 $C^2(A)$ 正则性。若在开区间 $I\subset{\mathbb{R}}$ 上存在常数 $\alpha > 0$ 与紧算子 $K$，使得在形式意义下成立**Mourre 正交换子估计**（Mourre positive commutator estimate）
>
> $$
> E_H(I)\, i[H, A]\, E_H(I) \ge \alpha\, E_H(I) + K, \tag{8.11}
> $$
>
>   则：(a) $H$ 在 $I$ 内仅有有限多个重数有限的特征值；(b) 对任意闭子区间 $J \subset I \setminus \sigma_{\mathrm{pp}}(H)$ 与 $s > \frac{1}{2}$，**极限吸收原理**（limiting absorption principle）成立：
>
> $$
> \sup_{\lambda\in J,\, \varepsilon > 0}
>     \bigl\|(A^2 + I)^{-s/2} (H - \lambda \mp i\varepsilon)^{-1} (A^2 + I)^{-s/2}\bigr\| < \infty,
> $$
>
>   从而 $\sigma_{\mathrm{sc}}(H) \cap I = \emptyset$。例如对光滑紧支势 $H = -\Delta + V$ 取 $A = D$，则 $i[H,D]=2H-2V-x\cdot\nabla V$。后两项在谱截断后为紧算子，从而在任意紧区间 $I \subset (0,\infty)$ 上验证式 (8.11)。
> 2. **多通道 $N$-体散射与 Sigal–Soffer 渐近完备性**：考虑去除质心运动后的 $N$-体哈密顿量 $H = -\Delta_X + \sum_{1\le i<j\le N} V_{ij}(x_i - x_j)$（短程对势）。对粒子集 $\{1,\dots,N\}$ 的每一团簇划分 $a = \{C_1,\dots,C_k\}$（$k \ge 2$），拆出团簇间相互作用 $I_a \coloneqq \sum_{(i,j)\not\subset a} V_{ij}$ 与团簇哈密顿量 $H_a \coloneqq H - I_a = H^a \otimes I + I \otimes T_a$（$H^a$ 为内部哈密顿量，$T_a$ 为团簇间相对动能）。**散射通道**（scattering channel）$\alpha = (a, \eta_\alpha)$ 由划分 $a$ 及 $H^a$ 的点谱子空间中一组固定标准正交特征基的元素 $\eta_\alpha$（阈值 $E_\alpha \in \sigma_{\mathrm{pp}}(H^a)$，对应第 7 章 HVZ 阈值集 $\mathcal{T}$）确定，投影 $P_\alpha \coloneqq |\eta_\alpha\rangle\langle\eta_\alpha|\otimes I$。通道波算子 $\Omega_\alpha^\pm \coloneqq \operatorname*{s-lim}_{t\to\pm\infty} e^{itH} e^{-itH_a} P_\alpha$ 均存在且不同通道值域两两正交。借非阈值能量上的归纳 $N$-体 Mourre 估计与相空间传播观测量，Sigal–Soffer 证明了短程 $N$-体系统的**多通道渐近完备性**：
>
> $$
> \bigoplus_{\alpha} \operatorname{Ran}\Omega_\alpha^+ = \bigoplus_{\alpha} \operatorname{Ran}\Omega_\alpha^- = {\mathcal{H}}_{\mathrm{c}}(H) = {\mathcal{H}}_{\mathrm{pp}}(H)^\perp. \tag{8.12}
> $$

式 (8.11) 排除点谱聚点的证明极其简练：若 $H\varphi_n = \lambda_n\varphi_n$ 为 $I$ 内一列标准正交特征函数（故 $\varphi_n\rightharpoonup 0$），则由维里恒等式 $\langle\varphi_n, i[H, A]\varphi_n\rangle = 0$ 代入式 (8.11)，得 $0 \ge \alpha + \langle\varphi_n, K\varphi_n\rangle \to \alpha > 0$，矛盾立见。

## 8.2 S-矩阵、分波展开、Jost 函数与 Levinson 定理

当波算子 $\Omega_\pm$ 完备时，散射过程将遥远过去的自由入射态 $\psi_-$ 映为遥远未来的自由出射态 $\psi_+ = \Omega_+^*\Omega_-\psi_-$。为联系实验可测的微分截面、分波相移与复能量共振极点，需将时变算子转译为定态积分方程与解析函数理论。

> [!IMPORTANT] 命题 8.6（散射算子幺正性、Lippmann–Schwinger 方程与光学定理）
> 设三维短程势 $V\in L^1({\mathbb{R}}^3)\cap L^2({\mathbb{R}}^3)$ 在无穷远满足 $|V(x)|\le C(1+|x|)^{-3-\varepsilon}$，且波算子完备，定义**散射算子**（scattering operator）$S \coloneqq \Omega_+^*\Omega_-$。则：
>
> 1. $S$ 为 $L^2({\mathbb{R}}^3)$ 上的酉算子且与 $H_0$ 对易（$S H_0 = H_0 S$），故在能量–方向直积分分解 $L^2({\mathbb{R}}^3) \cong \int_0^\infty L^2(\mathbb{S}^2)\,\mathrm{d} E$ 中纤维化为能量壳上的酉**$S$-矩阵**（$S$-matrix）$S(E)\in\mathcal{U}(L^2(\mathbb{S}^2))$（$E = k^2 > 0$）。
> 2. 对入射波矢 $k\in{\mathbb{R}}^3$（$|k| = \sqrt{E}$），外行散射广义特征态 $\psi_k^+$ 满足**Lippmann–Schwinger 积分方程**：
>
> $$
> \psi_k^+(x) = e^{ik\cdot x} - \frac{1}{4\pi}\int_{{\mathbb{R}}^3}\frac{e^{i|k||x-y|}}{|x-y|} V(y)\psi_k^+(y)\,\mathrm{d} y, \tag{8.13}
> $$
>
>   在远场 $|x|\to\infty$（$\hat{x} \coloneqq x/|x|$，$k' \coloneqq |k|\hat{x}$）满足渐近式 $\psi_k^+(x) = e^{ik\cdot x} + f(k', k)\frac{e^{i|k||x|}}{|x|} + o(|x|^{-1})$，其中**散射振幅**（scattering amplitude）为
>
> $$
> f(k', k) \coloneqq -\frac{1}{4\pi}\int_{{\mathbb{R}}^3} e^{-ik'\cdot y} V(y)\psi_k^+(y)\,\mathrm{d} y, \tag{8.14}
> $$
>
>   微分截面为 $\frac{\mathrm{d}\sigma}{\mathrm{d}\Omega}(\hat{x}) = |f(|k|\hat{x}, k)|^2$，总截面为 $\sigma_{\mathrm{tot}}(k) \coloneqq \int_{\mathbb{S}^2}|f(|k|\omega, k)|^2\,\mathrm{d}\omega$。将式 (8.13) 迭代展开即得 Born 级数，首项为**一阶 Born 近似**：
>
> $$
> f_{\mathrm{Born}}(k', k) = -\frac{1}{4\pi}\widehat{V}(k' - k) \coloneqq -\frac{1}{4\pi}\int_{{\mathbb{R}}^3} e^{-i(k'-k)\cdot y} V(y)\,\mathrm{d} y. \tag{8.15}
> $$
> 3. $S$-矩阵核与散射振幅满足 $S(E;\omega',\omega) = \delta(\omega'-\omega) + \frac{i|k|}{2\pi}f(|k|\omega', |k|\omega)$，由幺正性 $S(E)^*S(E)=I$（等价于定态概率流守恒）立得**光学定理**（optical theorem）：
>
> $$
> \sigma_{\mathrm{tot}}(k) = \int_{\mathbb{S}^2} |f(|k|\omega, k)|^2\,\mathrm{d}\omega = \frac{4\pi}{|k|}\operatorname{Im} f(k, k). \tag{8.16}
> $$

**证明.** (1) 因 $\Omega_\pm$ 皆以 $L^2({\mathbb{R}}^3)$ 为初空间且具有共同值域 ${\mathcal{H}}_{\mathrm{ac}}(H)$，有 $\Omega_\pm\Omega_\pm^* = P_{\mathrm{ac}}(H)$ 与 $\Omega_\pm^*\Omega_\pm = I$，于是 $S^*S = \Omega_-^*\Omega_+\Omega_+^*\Omega_- = \Omega_-^* P_{\mathrm{ac}}(H)\Omega_- = I$，同理 $SS^* = I$；由式 (8.2) 知 $e^{-itH_0}S = S e^{-itH_0}$，故 $S$ 与 $H_0$ 对易并在 $H_0$ 谱表象中逐能量纤维化。

(2) 自由预解式 $(H_0 - E - i0)^{-1}$ 的三维核为 $\frac{e^{i|k||x-y|}}{4\pi|x-y|}$，故式 (8.13) 等价于 $(-\Delta - k^2)\psi_k^+ = -V\psi_k^+$ 且散射部分满足 Sommerfeld 外行辐射条件。当 $|x|\to\infty$ 时，$|x-y| = |x| - \hat{x}\cdot y + O(|x|^{-1})$，代入式 (8.13) 即得远场渐近式与式 (8.14)。

(3) 下面给出式 (8.16) 的两种等价证法。(a) **算子幺正性证法**。记球面算子

$$
(F(E)g)(\omega') \coloneqq \int_{\mathbb{S}^2} f(|k|\omega',|k|\omega)g(\omega)\,\mathrm{d}\omega,
$$

则 $S(E) = I + \frac{i|k|}{2\pi}F(E)$。展开 $S(E)^*S(E) = I$ 得 $\frac{1}{2i}(F(E) - F(E)^*) = \frac{|k|}{4\pi} F(E)^* F(E)$，取积分核对角元 $\omega' = \omega = \hat{k}$ 即得式 (8.16)。(b) **概率流守恒证法**：由 $V, |k|^2 \in {\mathbb{R}}$，定态概率流 $j[\psi_k^+] \coloneqq 2\operatorname{Im}(\overline{\psi_k^+}\nabla\psi_k^+)$ 无散。对半径 $R\to\infty$ 的球 $B_R$ 用 Gauss 散度定理得 $\int_{\partial B_R}\operatorname{Im}(\overline{\psi_k^+}\partial_r\psi_k^+)\,\mathrm{d} S = 0$。代入远场展开后，纯入射项积分为零，纯散射项给出 $|k|\sigma_{\mathrm{tot}}(k)$；交叉项以 $u \coloneqq \hat{k}\cdot\omega\in[-1,1]$ 分部积分，背向端点 $u=-1$ 产生的 $e^{\pm 2i|k|R}$ 项互为共轭而虚部精确抵消，仅余前向端点 $u=1$ 贡献 $-4\pi\operatorname{Im} f(k,k)$，同样得到式 (8.16)。 $\blacksquare$

#### 例 8.7（三维 Yukawa 势的一阶 Born 近似）

考虑屏蔽库仑（Yukawa）中心势 $V(r) = g e^{-\mu r}/r$（$g\in{\mathbb{R}},\,\mu > 0$）。记动量转移 $q \coloneqq |k' - k| = 2k\sin(\theta/2)$（$k = |k|$），经球坐标积分得 $\widehat{V}(q) = \frac{4\pi g}{q^2 + \mu^2}$，于是式 (8.15) 给出

$$
f_{\mathrm{Born}}(\theta) = -\frac{g}{4k^2\sin^2(\theta/2) + \mu^2}, \qquad
  \sigma_{\mathrm{tot}}^{\mathrm{Born}}(k) = \frac{4\pi g^2}{\mu^2(4k^2 + \mu^2)}.
$$

令 $\mu\to 0^+$，微分截面 $|f_{\mathrm{Born}}(\theta)|^2 \to \frac{g^2}{16 k^4\sin^4(\theta/2)}$ 恰重现 Rutherford 散射公式（但总截面随 $\mu^{-2}$ 发散）。投影到 $\ell=0$ 分波得 $s$-波 Born 相移（高频 $k\to\infty$ 趋于精确相移）：

$$
\delta_0^{\mathrm{Born}}(k) = -\frac{1}{k}\int_0^\infty V(r)\sin^2(kr)\,\mathrm{d} r = -\frac{g}{4k}\ln\!\left(1 + \frac{4k^2}{\mu^2}\right). \tag{8.17}
$$

对一般球对称短程势 $V(x) = V(r)$，角动量守恒将三维散射问题完全解耦为一族半直线径向常微分方程，其复波数解析结构由 Jost 函数精确掌控。

> [!NOTE] 定义 8.8（径向分波展开、Jost 解与 Jost 函数）
> 设中心势 $V(r)$ 在 $(0,\infty)$ 上实值且满足 Bargmann 条件 $\int_0^\infty r|V(r)|\,\mathrm{d} r < \infty$。按球谐函数 $Y_{\ell m}$ 分解 $L^2({\mathbb{R}}^3) \cong \bigoplus_{\ell,m} L^2({\mathbb{R}}_+,\mathrm{d} r)$，径向波函数 $u(r) = r R_\ell(r)$ 满足**约化径向方程**：
>
> $$
> -\frac{\mathrm{d}^2 u}{\mathrm{d} r^2} + \Bigl(\frac{\ell(\ell+1)}{r^2} + V(r)\Bigr) u = k^2 u, \qquad r > 0. \tag{8.18}
> $$
>
>
> 1. **正则解** $\varphi_\ell(k, r)$ 为式 (8.18) 满足 $\lim_{r\to 0^+} (2\ell+1)!!\,r^{-\ell-1}\varphi_\ell(k,r) = 1$ 的唯一解（$\ell=0$ 时 $\varphi_0(k,0)=0,\,\varphi_0'(k,0)=1$），关于 $k\in{\mathbb{C}}$ 为偶整函数。
> 2. **Jost 解** $f_\ell(k, r)$（$\operatorname{Im} k \ge 0,\, k\neq 0$）满足外行渐近 $\lim_{r\to\infty} e^{-ikr} f_\ell(k,r) = 1$；对 $\ell=0$ 满足 Volterra 方程 $f_0(k, r) = e^{ikr} + \frac{1}{k}\int_r^\infty \sin\bigl(k(r'-r)\bigr) V(r') f_0(k, r')\,\mathrm{d} r'$。
> 3. 定义**Jost 函数**（Jost function）为归一化 Wronskian
>
> $$
> f_\ell(k) \coloneqq (-ik)^\ell\, W\bigl(f_\ell(k,\cdot),\, \varphi_\ell(k,\cdot)\bigr)
>     \quad \bigl(\ell=0 \text{ 时 } f_0(k) = f_0(k,0)\bigr). \tag{8.19}
> $$
>
>   在实轴 $k > 0$ 上由实势对称性 $f_\ell(-k) = \overline{f_\ell(k)}$，写作 $f_\ell(k) = |f_\ell(k)|e^{-i\delta_\ell(k)}$ 唯一确定连续**分波相移**（partial-wave phase shift）$\delta_\ell(k)$（$\delta_\ell(\infty) = 0$）。此时远场渐近与分波 $S$-矩阵为
>
> $$
> \varphi_\ell(k,r) \sim \frac{|f_\ell(k)|}{k^{\ell+1}}\sin\!\Bigl(kr - \frac{\ell\pi}{2} + \delta_\ell(k)\Bigr), \qquad
>     S_\ell(k) = e^{2i\delta_\ell(k)} = \frac{f_\ell(-k)}{f_\ell(k)}, \tag{8.20}
> $$
>
>   若势在无穷远还满足命题 8.6 的衰减条件，则散射振幅与总截面展开为 $f(\theta) = \sum_{\ell=0}^\infty (2\ell+1)\frac{e^{2i\delta_\ell(k)}-1}{2ik} P_\ell(\cos\theta)$ 与 $\sigma_{\mathrm{tot}}(k) = \frac{4\pi}{k^2}\sum_{\ell=0}^\infty (2\ell+1)\sin^2\delta_\ell(k)$。

Jost 函数在复波数平面上的零点完整编码了束缚态、散射共振与相移总变化量，构成了连接谱论与复分析的典范桥梁。

> [!IMPORTANT] 定理 8.9（Jost 函数解析结构、Breit–Wigner 共振与 Levinson 定理）
> 在定义 8.8 的 Bargmann 条件下（且 $\int_0^\infty r^2|V(r)|\,\mathrm{d} r < \infty$ 以控制零能极限）：
>
> 1. **物理上半平面与束缚态**：$f_\ell(k)$ 在 ${\mathbb{C}}_+ \coloneqq \{\operatorname{Im} k > 0\}$ 全纯、连续延拓至 $\overline{{\mathbb{C}}_+}$，且 $|k|\to\infty$（$\operatorname{Im} k \ge 0$）时 $f_\ell(k) \to 1$。其在 ${\mathbb{C}}_+$ 内的零点恰为有限个正虚轴单零点 $k_j = i\kappa_j$（$\kappa_j > 0,\,j=1,\dots,n_\ell$），与 $\ell$ 通道离散束缚态特征值 $E_j = -\kappa_j^2$ 一一对应。
> 2. **非物理下半平面与 Breit–Wigner 共振**：若 $V$ 紧支或指数衰减 $|V(r)|\le C e^{-\alpha r}$，则 $f_\ell(k)$ 全纯延拓至下半平面（${\mathbb{C}}$ 或 $\operatorname{Im} k > -\alpha/2$），$S_\ell(k) = f_\ell(-k)/f_\ell(k)$ 在延拓域内 $\operatorname{Im} k < 0$ 的极点（$f_\ell(k_0)=0$）恰对应卷三第 21 章的散射共振。若孤立单极点 $k_0 = k_r - i\gamma$（$k_r>0,\,\gamma>0$ 很小）紧邻实轴，则复能量 $E_0 = k_0^2 \eqqcolon E_r - i\Gamma/2$（$\Gamma = 4k_r\gamma$）附近具**Breit–Wigner 形式**：
>
> $$
> S_\ell(E) \approx e^{2i\delta_{\mathrm{bg}}}\,\frac{E - E_r - i\Gamma/2}{E - E_r + i\Gamma/2}, \qquad
>     \sigma_\ell^{\mathrm{res}}(E) \approx \frac{4\pi(2\ell+1)}{k^2}\frac{(\Gamma/2)^2}{(E - E_r)^2 + (\Gamma/2)^2}. \tag{8.21}
> $$
> 3. **Levinson 定理**：记 $n_\ell$ 为 $\ell$ 通道束缚态个数。若 $f_\ell(0) \neq 0$（无零能共振或零能束缚态），则
>
> $$
> \delta_\ell(0) - \delta_\ell(\infty) = \pi n_\ell. \tag{8.22}
> $$
>
>   若 $\ell = 0$ 且出现零能半束缚态（$f_0(0)=0$，一阶零点），则右端修正为 $\pi(n_0 + \frac{1}{2})$。

**证明.** (1) 对 Volterra 方程作 Picard 迭代，由 $\int_0^\infty r|V(r)|\,\mathrm{d} r < \infty$ 知级数在 $\overline{{\mathbb{C}}_+}$ 一致绝对收敛，故 $f_\ell(k)$ 在 ${\mathbb{C}}_+$ 全纯且 $|k|\to\infty$ 趋于 $1$。若 $k_0\in{\mathbb{C}}_+$ 使 $f_\ell(k_0)=0$，则 $\varphi_\ell(k_0, r) = c_0 f_\ell(k_0, r) \in L^2({\mathbb{R}}_+)$ 同时满足原点正则条件与无穷远指数衰减，故 $E_0 = k_0^2$ 为自伴算子 $H_\ell$ 的负特征值，即 $k_0 = i\kappa_0$（$\kappa_0 > 0$）。对式 (8.18) 关于 $k$ 求导并与原方程作 Wronskian 积分，算得 $\dot{f}_\ell(i\kappa_0) = -2i\kappa_0^{\ell+1} c_0^{-1} \int_0^\infty \varphi_\ell(i\kappa_0, r)^2\,\mathrm{d} r \neq 0$，故所有束缚态零点均严格简单且总数有限。

(2) 在单零点 $k_0 = k_r - i\gamma$ 附近展开 $f_\ell(k) \approx c(k - k_0)$，由 Schwarz 对称 $f_\ell(-k) = \overline{f_\ell(\bar{k})}$ 得 $f_\ell(-k) \approx \bar{c}(k - k_r - i\gamma)$。令 $e^{2i\delta_{\mathrm{bg}}} \coloneqq \bar{c}/c$ 并代入 $k - k_r \approx (E - E_r)/(2k_r)$ 即得式 (8.21)，其中 $\sigma_\ell^{\mathrm{res}}$ 只计共振项，若背景相移不可忽略，完整截面还含干涉项。共振项的半高全宽在冻结 $k^{-2}$ 因子时为 $\Gamma = -2\operatorname{Im} E_0$。

(3) 先设 $f_\ell(0)\neq 0$。沿 ${\mathbb{C}}_+$ 内实轴 $[-R, R]$ 与上半圆弧 $C_R = \{Re^{i\theta} : \theta\in[0,\pi]\}$ 组成的正向闭围道 $\Gamma_R$ 用辐角原理：

$$
2\pi i\, n_\ell = \oint_{\Gamma_R}\frac{f_\ell'(k)}{f_\ell(k)}\,\mathrm{d} k
  = \int_{-R}^{R}\frac{f_\ell'(k)}{f_\ell(k)}\,\mathrm{d} k + \int_{C_R}\frac{f_\ell'(k)}{f_\ell(k)}\,\mathrm{d} k.
$$

因 $|k|\to\infty$ 时 $f_\ell(k)\to 1$，圆弧积分趋零；实轴上由 $f_\ell(-k) = \overline{f_\ell(k)}$ 知 $|f_\ell(-k)| = |f_\ell(k)|$ 且 $\arg f_\ell(-k) = -\arg f_\ell(k) = \delta_\ell(k)$（取 $\delta_\ell(\infty)=0$），故

$$
2\pi i\, n_\ell = i\bigl[\arg f_\ell(k)\bigr]_{-\infty}^{+\infty}
  = 2i\bigl(\arg f_\ell(+\infty) - \arg f_\ell(0^+)\bigr)
  = 2i\bigl(\delta_\ell(0) - \delta_\ell(\infty)\bigr),
$$

即式 (8.22)。若 $\ell=0$ 且 $f_0(0)=0$，在原点用顺时针上半小圆弧 $c_\varepsilon$ 绕过一阶零点 $f_0(k) = c_1 k + o(k)$（$c_1\neq 0$），小圆弧贡献 $-\pi i$，立即得到 $\delta_0(0) - \delta_0(\infty) = \pi(n_0 + \frac{1}{2})$。 $\blacksquare$

#### 例 8.10（径向 $s$-波方势阱与高势垒共振）

对吸引方势阱 $V(r) = -V_0\mathbf{1}_{[0,a]}(r)$（$V_0, a > 0$，$q \coloneqq \sqrt{k^2+V_0}$），在 $r=a$ 处以正则解 $\varphi_0(k,r) = \frac{\sin(qr)}{q}$（$r\le a$）与 Jost 解 $f_0(k,r) = e^{ikr}$（$r\ge a$）求 Wronskian，立得精确 Jost 函数：

$$
f_0(k) = e^{ika}\Bigl(\cos(qa) - \frac{ik}{q}\sin(qa)\Bigr).
$$

当 $\sqrt{V_0}a$ 递增穿越半整数倍 $\pi$（$(m+\frac{1}{2})\pi$）时，一个位于下半平面的虚态零点穿过原点进入正虚轴 ${\mathbb{C}}_+$ 成为新束缚态，同时 $\delta_0(0)$ 恰好经 $\pi(m+\frac{1}{2})$ 跃升至 $\pi(m+1)$，直观展现 Levinson 定理。若改考虑双势垒结构（第 8.4 节），内阱准束缚能级在复平面上表现为紧贴实轴下方的高品质 Breit–Wigner 极点 $k_0 = k_r - i\gamma$，其透射峰在 $E_r \approx k_r^2$ 处达全透射 $1$，半高全宽在 $\gamma \ll k_r$ 时趋于 $4k_r\gamma$。

## 8.3 半经典量子化、周期轨道迹与量子遍历性

现在显式恢复普朗克常数 $\hbar > 0$，考察半经典极限 $\hbar \to 0$ 下量子算子 $H_\hbar \coloneqq -\hbar^2\Delta + V(x)$（或紧黎曼流形 $(M, g)$ 上的半经典 Laplacian $-\hbar^2\Delta_g$）的动力学、特征值渐近与高频特征函数分布。

> [!NOTE] 定义 8.11（半经典 Weyl 量子化与 Moyal 复合）
> 承接卷三第 18 章记号，设经典相空间符号 $a \in S(1)$（在 ${\mathbb{R}}^{2d}$ 上所有阶导数一致有界）。定义其**半经典 Weyl 量子化**（semiclassical Weyl quantization）算子 $\mathrm{Op}_\hbar^{\mathrm{W}}(a) : {\mathcal{S}}({\mathbb{R}}^d) \to {\mathcal{S}}({\mathbb{R}}^d)$ 为
>
> $$
> \bigl(\mathrm{Op}_\hbar^{\mathrm{W}}(a) u\bigr)(x)
>   \coloneqq \frac{1}{(2\pi\hbar)^d}\int_{{\mathbb{R}}^{2d}}
>   e^{\frac{i}{\hbar}(x-y)\cdot\xi}\,a\!\left(\frac{x+y}{2}, \xi\right) u(y)\,\mathrm{d} y\,\mathrm{d}\xi. \tag{8.23}
> $$
>
> 实值符号给出形式自伴算子，由 Calderón–Vaillancourt 定理（卷三第 18 章）满足 $\|\mathrm{Op}_\hbar^{\mathrm{W}}(a)\|_{L^2\to L^2} \le C\sum_{|\alpha|\le M_d}\|\partial^\alpha a\|_\infty$。Weyl 复合 $\mathrm{Op}_\hbar^{\mathrm{W}}(a)\mathrm{Op}_\hbar^{\mathrm{W}}(b) = \mathrm{Op}_\hbar^{\mathrm{W}}(a\sharp_\hbar b)$ 的对称性消去交换子的 $O(\hbar)$ 次主项，使标准 Poisson 括号 $\{a,b\} \coloneqq \nabla_x a\cdot\nabla_\xi b - \nabla_\xi a\cdot\nabla_x b$ 满足高阶对应：
>
> $$
> \frac{1}{i\hbar}\bigl[\mathrm{Op}_\hbar^{\mathrm{W}}(a),\, \mathrm{Op}_\hbar^{\mathrm{W}}(b)\bigr]
>   = \mathrm{Op}_\hbar^{\mathrm{W}}\bigl(\{a, b\}\bigr) + O_{L^2\to L^2}(\hbar^2). \tag{8.24}
> $$

利用式 (8.24)，可在有限时间内将量子 Heisenberg 演化精确还原为经典 Hamilton 流的拉回。

> [!IMPORTANT] 定理 8.12（半经典 Egorov 定理）
> 设实值经典哈密顿量 $h(x,\xi) = |\xi|^2 + V(x)$（$V\in C^\infty({\mathbb{R}}^d)$ 对 $|\alpha|\ge 2$ 满足 $|\partial^\alpha V(x)| \le C_\alpha$），生成完备经典 Hamilton 流 $\Phi^t : T^*{\mathbb{R}}^d \to T^*{\mathbb{R}}^d$，记 $H_\hbar \coloneqq \mathrm{Op}_\hbar^{\mathrm{W}}(h)$。对任意 $a \in C_c^\infty({\mathbb{R}}^{2d})$ 与固定 $T > 0$，存在与 $\hbar$ 无关的 $C_T > 0$，使对一切 $|t| \le T$ 与 $\hbar \in (0, 1]$ 成立
>
> $$
> \Bigl\|e^{\frac{it}{\hbar}H_\hbar}\,\mathrm{Op}_\hbar^{\mathrm{W}}(a)\,e^{-\frac{it}{\hbar}H_\hbar}
>   - \mathrm{Op}_\hbar^{\mathrm{W}}\bigl(a \circ \Phi^t\bigr)\Bigr\|_{L^2\to L^2} \le C_T \hbar^2. \tag{8.25}
> $$
>
> 在紧黎曼流形上取 $h(x,\xi) = |\xi|_g^2$，相应的估计以余项 $O(\hbar)$ 成立。

**证明.** 固定 $t\in[-T, T]$，对 $s\in[0, t]$ 定义插值算子 $B(s) \coloneqq e^{\frac{is}{\hbar}H_\hbar}\,\mathrm{Op}_\hbar^{\mathrm{W}}(a_{t-s})\,e^{-\frac{is}{\hbar}H_\hbar}$，其中 $a_{t-s} \coloneqq a\circ\Phi^{t-s}$ 满足 Liouville 方程 $\partial_s a_{t-s} = -\{a_{t-s}, h\}$。求导得

$$
B'(s) = e^{\frac{is}{\hbar}H_\hbar}\Bigl(\frac{i}{\hbar}\bigl[H_\hbar, \mathrm{Op}_\hbar^{\mathrm{W}}(a_{t-s})\bigr]
  - \mathrm{Op}_\hbar^{\mathrm{W}}\bigl(\{a_{t-s}, h\}\bigr)\Bigr) e^{-\frac{is}{\hbar}H_\hbar}.
$$

因 $\frac{i}{\hbar}[H_\hbar, A] = \frac{1}{i\hbar}[A, H_\hbar]$，由式 (8.24) 与 Calderón–Vaillancourt 定理得 $\sup_{|s|\le T}\|B'(s)\|_{L^2\to L^2} \le C'_T\hbar^2$。对 $s$ 从 $0$ 积至 $t$ 即得 $\|B(t) - B(0)\|_{L^2\to L^2} \le C'_T |t|\hbar^2$，证毕。若流 $\Phi^t$ 具最大正 Lyapunov 指数 $\lambda_{\max} > 0$，则 $a\circ\Phi^t$ 高阶导数按 $e^{k\lambda_{\max}|t|}$ 增长，这类估计通常能保证误差维持 $o(1)$ 的时间尺度称为**Ehrenfest 时间**（Ehrenfest time）$t_E \sim c\lambda_{\max}^{-1}\ln(1/\hbar)$。 $\blacksquare$

由量子算子的相空间局域化进一步导出宏观谱密度律，并在完全可积系统中精确给出半经典能级量子化条件。

> [!IMPORTANT] 定理 8.13（Weyl 谱计数律与 Bohr–Sommerfeld–Maslov 量子化）
> 1. **Weyl 谱计数律**：设 $H_\hbar = -\hbar^2\Delta + V(x)$ 具光滑约束势 $V(x)\to+\infty$（$|x|\to\infty$），离散特征值为 $E_1(\hbar) \le E_2(\hbar) \le \cdots$。若 $E\in{\mathbb{R}}$ 为 $h(x,\xi) = |\xi|^2 + V(x)$ 的非临界值，则计数函数 $N_\hbar(E) \coloneqq \#\{j : E_j(\hbar) \le E\}$ 满足
>
> $$
> N_\hbar(E) = \frac{1}{(2\pi\hbar)^d}\operatorname{Vol}\bigl(\{(x,\xi)\in{\mathbb{R}}^{2d} : |\xi|^2 + V(x) \le E\}\bigr) + O(\hbar^{1-d}). \tag{8.26}
> $$
>
>   类似地，设有界光滑平面台球域 $\Omega\subset{\mathbb{R}}^2$ 的周期台球轨道在相空间中测度为零，则对其上的 Dirichlet（或 Neumann）Laplacian $-\Delta u = \lambda u$，有 $N(\lambda) = \frac{|\Omega|}{4\pi}\lambda \mp \frac{|\partial\Omega|}{4\pi}\sqrt{\lambda} + o(\sqrt{\lambda})$（$\lambda\to\infty$）。
> 2. **Bohr–Sommerfeld–Maslov 量子化**：若经典系统在能量面附近完全可积（第 1 章 Liouville–Arnold 环面 $\Lambda_I\subset T^*{\mathbb{R}}^d$），沿基本闭回路 $\gamma_1,\dots,\gamma_d$ 定义经典作用量 $I_j \coloneqq \frac{1}{2\pi}\oint_{\gamma_j}\xi\cdot\mathrm{d} x$。则支撑于 $\Lambda_I$ 上的半经典 Lagrangian（WKB）拟模特征值满足
>
> $$
> I_j = \hbar\Bigl(n_j + \frac{\mu_j}{4}\Bigr) + O(\hbar^2), \qquad n_j \in {\mathbb{Z}},\quad j=1,\dots,d, \tag{8.27}
> $$
>
>   其中整数 $\mu_j$ 为回路 $\gamma_j$ 的**Maslov 指标**（Maslov index），记录环面投影至构型空间时穿越焦散面的带符号次数。

**证明概要与一维转向点 Maslov 指标推导.** (1) 主项由**Dirichlet–Neumann 夹逼法**导出：将 $\{V(x) \le E\}$ 划分为边长 $\delta(\hbar)$（$\hbar\ll\delta\ll 1$）的小立方体 $\{Q_\alpha\}$，记 $V_\alpha^- \coloneqq \min_{Q_\alpha} V$、$V_\alpha^+ \coloneqq \max_{Q_\alpha} V$。由变分极小–极大原理得 $\sum_\alpha N_{\hbar, Q_\alpha}^{\mathrm{Dir}}(E - V_\alpha^+) \le N_\hbar(E) \le \sum_\alpha N_{\hbar, Q_\alpha}^{\mathrm{Neu}}(E - V_\alpha^-)$。在立方体上 $-\hbar^2\Delta$ 特征值为 $\frac{\pi^2\hbar^2}{\delta^2}|k|^2$，格点计数给出每盒贡献 $\frac{\omega_d}{(2\pi\hbar)^d}\delta^d(E - V_\alpha^\pm)_+^{d/2} + O((\delta/\hbar)^{d-1})$（$\omega_d$ 为单位球体积）。求和并取最优尺度 $\delta$ 即得主项 $(2\pi\hbar)^{-d}\operatorname{Vol}\{h\le E\}$；更锐利的 $O(\hbar^{1-d})$ 余项借波群 $\operatorname{Tr}(\rho(t)e^{-itH_\hbar/\hbar})$ 在 $t=0$ 的稳相奇性与 Tauberian 定理建立。

(2) 对一维单阱 $H_\hbar = -\hbar^2\frac{\mathrm{d}^2}{\mathrm{d} x^2} + V(x)$，设允许区间 $[x_-, x_+]$ 两端为简单转向点（$V(x_\pm)=E,\, V'(x_\pm)\neq 0$）。在内部 WKB 近似给出 $u(x) \sim p(x)^{-1/2}\cos\bigl(\frac{1}{\hbar}\int_{x_-}^x p(s)\,\mathrm{d} s - \theta_-\bigr)$（$p(x) = \sqrt{E - V(x)}$）。在 $x_-$ 附近线性化 $V(x) - E \approx -F(x - x_-)$（$F>0$）化为 Airy 方程，禁区指数衰减迫使解为 $\mathrm{Ai}\bigl(-(F/\hbar^2)^{1/3}(x-x_-)\bigr)$，其在允许区渐近相位固定为 $\theta_- = \frac{\pi}{4}$；右转向点同理 $\theta_+ = \frac{\pi}{4}$。两处波函数平滑匹配要求 $\frac{1}{\hbar}\int_{x_-}^{x_+} p(x)\,\mathrm{d} x - \frac{\pi}{2} = n\pi$，即 $\frac{1}{2\pi}\oint p\,\mathrm{d} x = \hbar(n + \frac{2}{4})$，得双光滑转向点 Maslov 指标 $\mu = 2$（双硬壁 Dirichlet 边界每壁附带相移 $-\pi$，对应 $\mu = 4$）。 $\blacksquare$

当经典系统非可积而呈现双曲混沌时，不再存在填充相空间的不变环面，此时量子谱密度的涨落不再由环面作用量决定，而由经典孤立周期轨道的总和支配。

> [!IMPORTANT] 命题 8.14（Gutzwiller 周期轨道迹公式）
> 设具有光滑约束势的半经典哈密顿量 $H_\hbar = -\hbar^2\Delta + V(x)$（或紧流形上的 $-\hbar^2\Delta_g$）在紧致正则能量面 $h^{-1}(E)$ 附近的经典流 $\Phi^t$ 仅含孤立非退化（例如双曲）周期轨道。将能级密度 $d(E) \coloneqq \sum_j \delta(E - E_j(\hbar))$ 拆为 Weyl 平滑主项 $\bar{d}(E) \coloneqq \frac{\mathrm{d}}{\mathrm{d} E}\bigl[(2\pi\hbar)^{-d}\operatorname{Vol}\{h\le E\}\bigr]$ 与振荡余项 $d_{\mathrm{osc}}(E)$。取实偶光滑截断 $\chi\in C_c^\infty({\mathbb{R}}\setminus\{0\})$，将能量局域化后的谱密度在时间 Fourier 表象中乘以 $\chi(t)$，所得振荡部分记为 $d_{\mathrm{osc},\chi}(E)$。其半经典主项由**Gutzwiller 迹公式**（Gutzwiller trace formula）给出：
>
> $$
> d_{\mathrm{osc},\chi}(E)
>   = \frac{1}{\pi\hbar}\sum_{\gamma\text{ 本原}}\sum_{r=1}^{\infty}
>   \frac{\chi(rT_\gamma) T_\gamma}{\sqrt{\bigl|\det(M_\gamma^r - I)\bigr|}}
>   \cos\!\left(\frac{r S_\gamma(E)}{\hbar} - \frac{\pi}{2} \nu_{\gamma^r}\right) + O(1), \tag{8.28}
> $$
>
> 其中外层对所有经典本原周期轨道 $\gamma$ 求和，$r\ge 1$ 为重复遍历次数，$S_\gamma(E) \coloneqq \oint_\gamma \xi\cdot\mathrm{d} x$ 为约化作用量，$T_\gamma \coloneqq \frac{\partial S_\gamma}{\partial E}$ 为本原周期，$M_\gamma \in \mathrm{Sp}(2(d-1),{\mathbb{R}})$ 为横截面上线性化的 Poincaré 回归映射，$\nu_{\gamma^r} \in {\mathbb{Z}}$ 为第 $r$ 次遍历的 Maslov 指标。

**驻相启发推导与精确化注记.** 取在 $E$ 附近恒为 $1$ 的光滑紧支能量截断 $\eta$，将截断后的振荡部分表达为传播子核 $K_\hbar(x,y;t) \coloneqq (\eta(H_\hbar)e^{-\frac{i}{\hbar}t H_\hbar})(x,y)$ 的空间对角积分 $d_{\mathrm{osc},\chi}(E) = \frac{1}{2\pi\hbar}\int_{-\infty}^{+\infty} \chi(t)e^{\frac{i}{\hbar}Et}\bigl(\int_{{\mathbb{R}}^d} K_\hbar(x, x; t)\,\mathrm{d} x\bigr)\mathrm{d} t$。在 $\hbar\to 0$ 下代入 Van Vleck–Gutzwiller 半经典传播子

$$
K_\hbar(x, y; t)
  \sim \frac{1}{(2\pi i\hbar)^{d/2}}\sum_{\text{经典轨线}}
  \left|\det\!\Bigl(-\frac{\partial^2 R}{\partial x\partial y}\Bigr)\right|^{1/2}
  \exp\!\left(\frac{i}{\hbar} R(x,y;t) - i\frac{\pi}{2}\mu\right),
$$

其中 $R(x,y;t) \coloneqq \int_0^t L(q,\dot{q})\,\mathrm{d} s$ 为 Hamilton 主函数。先对空间变量 $x$ 作驻相积分：驻相条件 $(\partial_x R + \partial_y R)|_{y=x} = p_{\mathrm{fin}} - p_{\mathrm{ini}} = 0$ 挑选出初末位置与动量均重合的**周期轨道**；再对时间 $t$ 作驻相积分，条件 $E + \partial_t R = E - H = 0$ 经 Legendre 变换将作用量转为约化作用量 $S(E) = R + Et$，并将沿轨线积分的周期因子 $T_\gamma$ 与横向 $2(d-1)$ 维高斯 Hessian 行列式合并为稳定性因子 $|\det(M_\gamma^r - I)|^{-1/2}$。截断 $\chi$ 排除了 $t=0$ 的 Weyl 项，$t=\pm r T_\gamma$ 成对驻相点合成余弦项，即得式 (8.28)。在常负曲率 $-1$ 紧双曲曲面上，周期轨道对应闭测地线。以 $\sqrt{\lambda_j-1/4}$ 为谱参数的 Selberg 迹公式给出了相应的精确谱几何恒等式（卷六第 13 章）。 $\blacksquare$

若经典测地流不仅是混沌的，更是遍历的，则 Egorov 定理与局部 Weyl 律共同迫使几乎全部高频特征函数在相空间中按 Liouville 测度均匀分布。

> [!IMPORTANT] 定理 8.15（Šnirel'man–Zelditch–Colin de Verdière 量子遍历性定理）
> 设 $(M, g)$ 为无边紧黎曼流形，其单位余球丛 $S^*M$ 上的测地流 $\Phi^t$ 关于归一化 Liouville 测度 $\mathrm{d}\mu_L$ 具有**遍历性**（ergodicity）。设 $\{u_j\}_{j=1}^\infty$ 为 $-\Delta_g u_j = \lambda_j u_j$（$0 = \lambda_0 < \lambda_1 \le \lambda_2 \le \cdots$）的任意标准正交特征基。则存在密度为 $1$ 的指标子列 $J \subset {\mathbb{N}}$（即 $\lim_{N\to\infty}\frac{\#(J\cap\{1,\dots,N\})}{N} = 1$），使得对一切零阶拟微分算子 $A = \mathrm{Op}(a)$（特别地，对一切连续乘子 $a\in C(M)$）均有
>
> $$
> \lim_{\substack{j\to\infty \\ j\in J}} \langle u_j,\, A u_j \rangle
>   = \int_{S^*M} a\,\mathrm{d}\mu_L. \tag{8.29}
> $$
>
> 特别地，沿着子列 $J$，概率密度 $|u_j(x)|^2\,\mathrm{d}\mathrm{vol}_g$ 弱星收敛至 $M$ 上的均匀体积测度 $\frac{\mathrm{d}\mathrm{vol}_g}{\mathrm{Vol}(M)}$。

**证明.** 减去常数 $\bar{a} \coloneqq \int_{S^*M} a\,\mathrm{d}\mu_L$，不妨设 $\int_{S^*M} a\,\mathrm{d}\mu_L = 0$。令 $P \coloneqq \sqrt{-\Delta_g}$（特征值 $\mu_j \coloneqq \sqrt{\lambda_j}$，主符号 $|\xi|_g$ 生成单位速度测地流 $\Phi^t$），对任意 $T > 0$ 定义量子时间平均 $\langle A \rangle_T \coloneqq \frac{1}{T}\int_0^T e^{itP} A e^{-itP}\,\mathrm{d} t$。由 $e^{-itP} u_j = e^{-it\mu_j} u_j$ 得 $\langle u_j, A u_j \rangle = \langle u_j, \langle A \rangle_T u_j \rangle$，应用 Cauchy–Schwarz 不等式有 $|\langle u_j, A u_j \rangle|^2 \le \langle u_j,\, \langle A \rangle_T^* \langle A \rangle_T u_j \rangle$。对 $\mu_j \le \Lambda$ 求和并除以计数 $N(\Lambda) \coloneqq \#\{j : \mu_j \le \Lambda\}$：

$$
V_A(\Lambda) \coloneqq \frac{1}{N(\Lambda)}\sum_{\mu_j \le \Lambda} |\langle u_j, A u_j \rangle|^2
  \le \frac{1}{N(\Lambda)}\sum_{\mu_j \le \Lambda} \langle u_j,\, \langle A \rangle_T^* \langle A \rangle_T u_j \rangle.
$$

由 Egorov 定理（定理 8.12），对固定 $T > 0$，$\langle A \rangle_T^* \langle A \rangle_T$ 是主符号为 $|\langle a \rangle_T|^2$（$\langle a \rangle_T \coloneqq \frac{1}{T}\int_0^T a\circ\Phi^t\,\mathrm{d} t$）的零阶拟微分算子；再由**局部 Weyl 律**（$\lim_{\Lambda\to\infty}\frac{1}{N(\Lambda)}\sum_{\mu_j\le\Lambda}\langle u_j, \mathrm{Op}(b) u_j\rangle = \int_{S^*M} b\,\mathrm{d}\mu_L$），取 $\Lambda\to\infty$ 得 $\limsup_{\Lambda\to\infty} V_A(\Lambda) \le \int_{S^*M} |\langle a \rangle_T|^2\,\mathrm{d}\mu_L$。因测地流 $\Phi^t$ 遍历且 $a$ 均值为零，由 von Neumann 均值遍历定理知右端在 $T\to\infty$ 时趋零，故**量子方差趋零**：$\lim_{\Lambda\to\infty} V_A(\Lambda) = 0$。

由此对单个符号 $a$，由 Markov 不等式得密度 $1$ 子列 $J(a)$ 使 $\langle u_j, A u_j \rangle \to 0$。在 $C^\infty(S^*M)$ 中取可数稠密族 $\{a_m\}_{m=1}^\infty$，对 $\{J(a_m)\}$ 作对角抽取即得公共密度 $1$ 子列 $J$，再由零阶算子范数界逼近即证式 (8.29) 对一切 $A$ 成立。 $\blacksquare$

上述结论同样适用于平面遍历台球（如 Bunimovich 体育场）。需着重区分**量子遍历性**（QE，容许密度 $0$ 的非均匀例外子列）与 Rudnick–Sarnak 提出的**量子唯一遍历性**（quantum unique ergodicity, QUE，断言负曲率闭流形上*不存在*任何密度 $0$ 例外子列，一切特征函数均等分布）。在算术双曲曲面上，Lindenstrauss 结合遍历论测度刚性对 Hecke–Maass 尖点波证明了算术 QUE，其中非紧情形的质量逃逸由 Soundararajan 排除（衔接卷六第 11、13 章自守谱论与 $L$-函数次凸性）；反之，Hassell 证明了对几乎所有长宽比，Bunimovich 体育场台球都存在密度 $0$ 的例外子列。

#### 例 8.16（可积圆形台球与混沌 Bunimovich 体育场台球的特征态对比）

考虑二维 Dirichlet Laplacian $-\Delta u = \lambda u$ 在两类经典台球域上的高频特征态：

1. **圆形台球**（完全可积）：角动量守恒使特征函数分离变量为 $J_m(j_{m,n} r) e^{im\theta}$。当 $m$ 接近根 $j_{m,n}$ 时，特征态形成高度局域在边界圆环 $r\in[m/j_{m,n}, 1]$ 内的**回音壁模**（whispering-gallery modes），完全违背空间均匀分布，且 $m$ 和 $-m$ 给出同一能级。分析间距统计时必须先处理这种简并。
2. **Bunimovich 体育场台球**（由边长 $2L\times 2R$ 矩形两端拼接半径 $R$ 半圆构成，测地流遍历且混杂）：依据定理 8.15，典型高频特征态在全域近均匀铺开、空间区域权重聚集在经典面积比附近，分离对称性后，相邻能级的统计通常预期呈现随机矩阵 GOE 排斥；然而中央矩形上下直边之间的中性垂直往返轨道族（**弹跳球轨道**，bouncing-ball orbits）及低周期不稳定周期轨道附近仍会孕育出幅值异常增强的**量子疤痕**（quantum scarring）例外特征态。

## 8.4 数值实验：双势垒散射共振与台球量子遍历性

为直观验证第 8.2–8.3 节的复平面共振极点与量子遍历性理论，构建两项自包含数值实验：(1) 对一维对称双矩形势垒 $V(x) = V_0\mathbf{1}_{[-a-b,-a]\cup[a,a+b]}(x)$（$V_0=25,\,a=1.0,\,b=0.6$），将每段常势区间的 $(u,u')$ 传递矩阵 $M_j(k) = \begin{pmatrix}\cos(q_j L_j) & q_j^{-1}\sin(q_j L_j)\\ -q_j\sin(q_j L_j) & \cos(q_j L_j)\end{pmatrix}$（$q_j = \sqrt{k^2 - V_j}$）相乘并变换至行波基底，得幅值传递矩阵 $M_{\mathrm{amp}}(k)$；由透射振幅 $t(k) = 1/M_{\mathrm{amp},22}(k)$，在下半复平面求根 $M_{\mathrm{amp},22}(k_0)=0$ 定位复能量极点 $E_0 = k_0^2 = E_r - i\Gamma_{\mathrm{pole}}/2$，并与实能量透射峰 $|t(\sqrt{E})|^2$ 的直接半高全宽（FWHM）逐一比对；(2) 采用稀疏五点有限差分与反迭代特征求解器，在四分之一奇–奇对称域上分别计算圆形台球与 Bunimovich 体育场台球的高频 Dirichlet 特征态，定量对比可积回音壁强局域、遍历台球均值等分布以及弹跳球疤痕异常态。

### Python（NumPy / SciPy）：双势垒复极点与台球量子遍历性对比

```python
import numpy as np
from scipy.optimize import brentq, root
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import eigsh

# (1) 1D 对称双势垒传递矩阵：复共振极点 vs 实能量透射峰 Breit-Wigner 宽度
V0, a, b = 25.0, 1.0, 0.6

def seg_M(k, V, L):
    q = np.sqrt(k * k - V + 0j)
    c, s = np.cos(q * L), np.sin(q * L)
    return np.array([[c, s / q], [-q * s, c]], dtype=np.complex128)

def amp_M(k):
    M = seg_M(k, V0, b) @ seg_M(k, 0.0, 2.0 * a) @ seg_M(k, V0, b)
    P = np.array([[1.0, 1.0], [1j * k, -1j * k]], dtype=np.complex128)
    Pi = 0.5 * np.array([[1.0, -1j / k], [1.0, 1j / k]], dtype=np.complex128)
    return Pi @ M @ P

def trans_prob(E):
    return float(1.0 / (abs(amp_M(np.sqrt(E))[1, 1]) ** 2))

# 检验流守恒幺正性 $|t|^2 + |r|^2 = 1$
for kv in (1.5, 3.5, 6.0):
    Ma = amp_M(kv)
    T = 1.0 / (abs(Ma[1, 1]) ** 2)
    R = abs(Ma[1, 0] / Ma[1, 1]) ** 2
    assert abs(T + R - 1.0) < 1e-12

# 定位前两个势阱共振复极点并对照 Breit-Wigner 半高全宽
for k_guess, win in ((1.305, 0.05), (2.594, 0.15)):
    def pole_eq(xy):
        val = amp_M(xy[0] + 1j * xy[1])[1, 1]
        return [val.real, val.imag]
    sol = root(pole_eq, [k_guess, -0.01])
    assert sol.success
    k0 = sol.x[0] + 1j * sol.x[1]
    E0 = k0 * k0
    Er, G_pole = E0.real, -2.0 * E0.imag
    T_pk = trans_prob(Er)
    El = brentq(lambda E: trans_prob(E) - 0.5 * T_pk, Er - win, Er)
    Eh = brentq(lambda E: trans_prob(E) - 0.5 * T_pk, Er, Er + win)
    fwhm = Eh - El
    assert k0.imag < 0.0 and T_pk > 0.999
    assert abs(fwhm - G_pole) / G_pole < 1e-3

# (2) 2D 圆形台球（可积）vs Bunimovich 体育场台球（遍历 + 弹跳球疤痕）
def billiard_modes(mask_fn, xmax, ymax, h, sigma, n_eig):
    xs, ys = np.arange(h, xmax, h), np.arange(h, ymax, h)
    idx = -np.ones((len(xs), len(ys)), dtype=int)
    pts = []
    for i, x in enumerate(xs):
        for j, y in enumerate(ys):
            if mask_fn(x, y):
                idx[i, j] = len(pts)
                pts.append((x, y))
    N, inv_h2 = len(pts), 1.0 / (h * h)
    A = lil_matrix((N, N), dtype=np.float64)
    for i in range(len(xs)):
        for j in range(len(ys)):
            r = idx[i, j]
            if r < 0:
                continue
            A[r, r] = 4.0 * inv_h2
            for di, dj in ((-1, 0), (1, 0), (0, -1), (0, 1)):
                ni, nj = i + di, j + dj
                if 0 <= ni < len(xs) and 0 <= nj < len(ys) and idx[ni, nj] >= 0:
                    A[r, idx[ni, nj]] = -inv_h2
    v0 = np.ones(N, dtype=np.float64)
    vals, vecs = eigsh(A.tocsc(), k=n_eig, sigma=sigma, which="LM", v0=v0)
    o = np.argsort(vals)
    return vals[o], vecs[:, o], np.array(pts)

_, vf_d, pts_d = billiard_modes(
    lambda x, y: x * x + y * y < 1.0, 1.0, 1.0, 0.02, 220.0, 35
)
r_d = np.hypot(pts_d[:, 0], pts_d[:, 1])
outer_d = np.sum(vf_d[r_d > 0.7] ** 2, axis=0)

_, vf_s, pts_s = billiard_modes(
    lambda x, y: (x <= 1.0 and y < 1.0)
    or (x > 1.0 and (x - 1.0) ** 2 + y * y < 1.0),
    2.0, 1.0, 0.03, 180.0, 40,
)
in_rect = pts_s[:, 0] <= 1.0
rect_frac = float(np.mean(in_rect))
rect_w = np.sum(vf_s[in_rect] ** 2, axis=0)

# 圆形台球外环权重剧烈波动且含回音壁模；体育场均值贴合面积比但存在弹跳球疤痕
assert outer_d.max() > 0.95 and outer_d.std() > 0.20
assert abs(rect_w.mean() - rect_frac) < 0.02 and rect_w.std() < 0.13
assert rect_w.max() > 0.85
```

在参数 $V_0=25,\,a=1.0,\,b=0.6$ 下，前两个透射共振位于 $E_r \approx 1.7039$（$\Gamma_{\mathrm{pole}} \approx 0.003366$，与直接半高全宽相对误差 $< 10^{-5}$）与 $E_r \approx 6.7276$（$\Gamma_{\mathrm{pole}} \approx 0.03925$，相对误差 $\approx 1.3\times 10^{-4}$）。在二维台球对比中，圆形台球外环（$r>0.7$，网格点占比 $0.514$）特征态权重标准差达 $0.237$ 且最高达 $0.976$（典型回音壁局域），而体育场台球直边矩形区（网格点占比 $0.561$）权重均值 $0.558$ 高度贴合 Liouville 均分、标准差降至 $0.103$，同时最高权重达 $0.898$ 的孤立弹跳球疤痕态清晰浮现。

> [!WARNING] 量子散射与半经典渐近中的三类典型误区
> 1. **将长程库仑势套用经典 M\o ller 波算子与普通相移**：衰减指数恰为临界 $-1$ 导致对数相位滑移，经典强极限 $\Omega_\pm$ 不存在，且普通分波渐近相位混入发散项 $-\frac{\gamma}{2k}\ln(2kr)$，必须改用 Dollard 修正波算子或以库仑波函数作参考提取短程附加相移。
> 2. **误以为一阶 Born 近似总满足精确光学定理或适用于低能共振区**：对实值短程势，一阶前向振幅 $f_{\mathrm{Born}}(k,k) = -\frac{1}{4\pi}\widehat{V}(0)$ 为实数。若一阶振幅在能量壳上不恒为零，由它算出的总截面为正，须由二阶前向振幅的虚部与之匹配（习题 8.3）。此外，当势阱存在束缚态或近零能共振时，低能 Born 级数可能发散。
> 3. **混淆量子遍历性（QE）与量子唯一遍历性（QUE），或超逾 Ehrenfest 时间外推 Egorov 定理**：QE 仅断言密度为 $1$ 的特征态子列等分布，体育场台球中的弹跳球疤痕例外子列并不违背 QE；而在正 Lyapunov 指数的混沌系统中，Egorov 近似的标准误差界通常随时间指数增长，因而一般只保证近似在对数尺度的 Ehrenfest 时间 $t_E \sim \lambda_{\max}^{-1}\ln(1/\hbar)$ 内成立。

> [!NOTE] 散射谱论、共振与半经典渐近的多维结构图谱
> ![矢量示意图](./figures/tikz-3490cbfd0e.svg)
>
> 本章在全书体系中起承上启下的枢纽作用：(1) 时变散射与 Mourre 正交换子理论直接建立在第 7 章自伴性、Kato–Rellich 与 HVZ 本质谱定理之上，而 Jost 函数与紧支势预解式亚纯延拓共同深化卷三第 21 章短程散射共振分析；(2) 半经典 Weyl 量子化与 Egorov 演算是卷三第 18 章微局部分析在量子动力学中的核心落点，并将第 1 章经典可积环面与混沌 Hamilton 流转译为可检验的量子谱结构；(3) Gutzwiller 周期轨道迹公式在常负曲率双曲曲面上与精确的 Selberg 迹公式相呼应，与量子唯一遍历性（QUE）一道接入卷六第 11、13 章自守形式谱论与 $L$-函数解析数论前沿。

## 本章习题

1. **8.1** **[基础]**  考虑半直线 $[0,\infty)$ 上带 Dirichlet 边界条件 $u(0)=0$ 的一维（即三维径向 $s$-波）吸引方势阱 $V(r) = -V_0\mathbf{1}_{[0,a]}(r)$（$V_0, a > 0$），对应算子 $-\frac{\mathrm{d}^2}{\mathrm{d} r^2} + V(r)$。求精确 Jost 函数 $f_0(k)$、散射矩阵 $S_0(k) = f_0(-k)/f_0(k)$ 与相移 $\delta_0(k)$ 的显式表达式；确定 $S_0(k)$ 在物理上半平面 $\operatorname{Im} k > 0$ 的全部极点（束缚态）所满足的超越方程，并直接验证 Levinson 定理 $\delta_0(0) - \delta_0(\infty) = \pi n_0$ 以及临界情形 $\sqrt{V_0}a = (m + \frac{1}{2})\pi$（$m\in{\mathbb{N}}_0$）的半整数修正 $\pi(n_0 + \frac{1}{2})$。
2. **8.2** **[基础]**  设 $H_0 = -\Delta$ 作用于 $L^2({\mathbb{R}}^3)$，势函数 $V\in L^2_{\mathrm{loc}}({\mathbb{R}}^3)$ 在远场具有库仑尾 $V(x) = \gamma/|x|$（$|x|\ge R_0,\,\gamma\neq 0$）。选取高斯初态 $\phi(x) = e^{-|x|^2/2} \in {\mathcal{S}}({\mathbb{R}}^3)$，显式求出自由演化 $(e^{-itH_0}\phi)(x)$ 并精确计算 $\||\cdot|^{-1} e^{-itH_0}\phi\|_{L^2({\mathbb{R}}^3)}$，由此验证 Cook 积分 $\int_1^\infty \|V e^{-itH_0}\phi\|_{L^2}\,\mathrm{d} t$ 呈对数发散；进一步说明一般幂律衰减尾 $V(r) \sim \gamma r^{-\alpha}$ 使 Cook 判准成立的临界衰减指数为何恰为 $\alpha > 1$。
3. **8.3** **[进阶]**  记入射波矢为 $p$，波数为 $k=|p|>0$。从能量壳上 $S$-矩阵 $S(E) = I + \frac{ik}{2\pi}F(E)$ 的幺正性出发，推导广义光学定理与标准光学定理 $\sigma_{\mathrm{tot}}(p) = \frac{4\pi}{k}\operatorname{Im} f(p,p)$。设势为 $gV$，其中 $g\in{\mathbb{R}}$，$V$ 为实值短程势，满足命题 8.6 的条件。验证一阶 Born 前向振幅 $f^{(1)}(p,p)$ 为实数，并说明当 $g\ne 0$ 且 $\widehat V$ 在动量转移集合 $\{k\omega-p:\omega\in\mathbb S^2\}$ 上不恒为零时，单用一阶近似无法满足精确光学定理。再将 Lippmann–Schwinger 方程迭代至振幅的 $g^2$ 项，借 Sokhotski–Plemelj 公式证明微扰幺正恒等式 $\operatorname{Im} f^{(2)}(p,p) = \frac{k}{4\pi}\int_{\mathbb{S}^2}|f^{(1)}(k\omega,p)|^2\,\mathrm{d}\omega$。
4. **8.4** **[进阶]**  设 $H = -\Delta + V$ 为 $L^2({\mathbb{R}}^d)$ 上的自伴 Schrödinger 算子，实值势 $V$ 相对 $-\Delta$ 有界且相对界小于 $1$。先证明对任意有限半径 $R > 0$，球特征函数乘子 $\chi_R \coloneqq \mathbf{1}_{|x|\le R}$ 满足 $\chi_R(H - i)^{-1}$ 为紧算子；再利用 RAGE 定理证明对一切 $\psi \in {\mathcal{H}}_{\mathrm{c}}(H)$ 有 $\lim_{T\to\infty}\frac{1}{T}\int_0^T \|\chi_R e^{-itH}\psi\|_{L^2}^2\,\mathrm{d} t = 0$，并进一步说明当 $\psi \in {\mathcal{H}}_{\mathrm{ac}}(H)$ 时，借助 Riemann–Lebesgue 引理可得更强的逐点逃逸极限 $\lim_{|t|\to\infty}\|\chi_R e^{-itH}\psi\|_{L^2} = 0$。
5. **8.5** **[挑战]**  考虑半直线 $r \ge 0$ 上具紧支势（$\operatorname{supp} V \subset [0,a]$）与 $u(0)=0$ 的一维量子散射，$H = -\frac{\hbar^2}{2m}\frac{\mathrm{d}^2}{\mathrm{d} r^2} + V(r)$，$E = \frac{\hbar^2 k^2}{2m}$，$S(E) = e^{2i\delta(E)}$。在势区外 $r\ge a$ 构造集中在 $k_0 > 0$（$E_0 = \frac{\hbar^2 k_0^2}{2m}$）附近的窄带波包 $\psi(r,t) = \int_0^\infty A(k)\bigl(e^{-ikr} - e^{2i\delta(E)}e^{ikr}\bigr)e^{-iEt/\hbar}\,\mathrm{d} k$：(1) 由入射与出射波包的驻相条件推导**Eisenbud–Wigner 散射时间延迟公式** $\tau(E_0) = 2\hbar\delta'(E_0) = -i\hbar\,S(E_0)^* S'(E_0)$；(2) 忽略背景相移的变化，计算孤立 Breit–Wigner 共振峰处的最大时间延迟 $\tau(E_r) = 4\hbar/\Gamma$；(3) 利用径向方程关于 $k$ 求导后的 Wronskian 恒等式，证明 Wigner 因果下界 $\tau(E) \ge -(2a + k^{-1})/v$（其中群速度 $v = \hbar k/m$）。
6. **8.6** **[编程]**  编写自包含 Python（NumPy/SciPy）程序，在单位 $\hbar = 2m = 1$ 下对三维 Yukawa 势 $V(r) = g e^{-\mu r}/r$（取 $g = -1.5,\,\mu = 1.0$）数值求解 $\ell = 0$ 精确相移 $\delta_0(k)$（在波数 $k \in \{0.5, 1.0, 2.0, 5.0, 10.0, 20.0\}$ 处），并同时用 Calogero 变相方程 $\delta'(r) = -\frac{V(r)}{k}\sin^2(kr + \delta(r))$（$\delta(0)=0$）与直接径向 Schrödinger 方程积分交叉验证数值一致性（偏差 $< 10^{-6}$）。将精确相移与例 8.7 的一阶 Born 闭式相移 $\delta_0^{\mathrm{Born}}(k) = -\frac{g}{4k}\ln(1 + 4k^2/\mu^2)$ 对比，以断言验证低能偏差显著（$k=0.5$ 时相对误差 $> 10\%$）而高频精度单调提升且在 $k=20$ 时相对误差低于 $1\%$。
