# 第 7 章 严格量子力学公理、Weyl 关系与 Kato–Rellich 微扰理论

> [!TIP] 在 Hilbert 空间无界自伴算子谱框架下严格建立量子动力学
> 经典力学在辛流形上以光滑函数刻画可观测量（卷八第 1 章），量子力学则将其替换为可分复 Hilbert 空间 ${\mathcal{H}}$ 上的无界自伴算子。这一跨越带来的核心数学困难在于定义域：正则位置与动量算子 $X, P$ 不可能同时有界，乘积与交换子 $[X, P] = i\hbar I$ 仅在稠密子空间上良定义，而对称算子与自伴算子之间的鸿沟直接决定时间演化酉群 $e^{-itH/\hbar}$ 是否存在且唯一。
>
> 本章承接卷三第 12 章的无界自伴算子谱定理与 Stone 单参数酉群定理，沿四条主线建立严格量子力学的算子论基石：(1) 以密度算子、POVM 广义测量与 Gleason 定理夯实量子公理，并用 Weyl 酉关系取代无穷小对易关系，完整证明有限自由度下的 Stone–von Neumann 唯一性定理；(2) 建立 Kato–Rellich 与 KLMN 微扰定理，严格证明三维氢原子及多电子分子库仑哈密顿量的本质自伴性与下有界性，并借 Weyl 判准、极小–极大原理、CLR 束缚态上界与 HVZ 定理刻画多体谱结构；(3) 区分收敛的 Kato 解析微扰与发散的四次非谐振子微扰，引入 Watson–Nevanlinna 意义下的 Borel 重求和，并在绝热演化中导出 Berry 曲率与 Chern 数；(4) 通过 Lie–Trotter–Kato 乘积公式将虚时间热半群 $e^{-tH}$ 严格改写为 Wiener 测度上的 Feynman–Kac 路径积分，进而证明 Mehler 热核与基态严格正性。

## 7.1 量子公理、CCR/Weyl 关系与 Stone–von Neumann 定理

设 ${\mathcal{H}}$ 为可分复 Hilbert 空间，内积 $\langle \cdot, \cdot\rangle$ 对第一变量共轭线性、对第二变量线性。记 $\mathcal{B}({\mathcal{H}})$ 为有界线性算子代数，$\mathcal{S}_1({\mathcal{H}})$ 为迹类算子理想。由卷三第 12 章谱定理，每个自伴算子 $A$ 唯一对应 $\mathcal{B}({\mathbb{R}})$ 上的投影值测度（PVM）$E_A$，满足 $A = \int_{\mathbb{R}} \lambda\,\mathrm{d} E_A(\lambda)$。

> [!NOTE] 定义 7.1（量子态、POVM 广义测量与 Gleason 定理）
> 严格量子力学的运动学与统计公理由下列对象构成：
>
> 1. **态与密度算子**：系统的**量子态**（quantum state）为正迹类算子 $\rho \in \mathcal{S}_1({\mathcal{H}})$，满足 $\rho \ge 0$ 且 $\operatorname{Tr}(\rho) = 1$。全体态构成凸集，其极端点恰为秩一正交投影 $\rho = \ket{\psi}\bra{\psi}$（$\|\psi\|=1$），称为**纯态**（pure state）；一般凸组合 $\rho = \sum_k p_k \ket{\psi_k}\bra{\psi_k}$ 称为**混合态**（mixed state）。
> 2. **可观测量与 Born 规则**：锐测量可观测量由自伴算子 $A$ 表示；在态 $\rho$ 下测量 $A$ 结果落入 Borel 集 $\Delta \subseteq {\mathbb{R}}$ 的概率为 ${\mathbb{P}}_\rho(A \in \Delta) \coloneqq \operatorname{Tr}(\rho E_A(\Delta))$，一阶绝对矩有限时，期望为 $\langle A\rangle_\rho \coloneqq \int_{\mathbb{R}} \lambda\,\mathrm{d}\operatorname{Tr}(\rho E_A(\lambda))$。
> 3. **POVM 广义测量**：设 $(S, \Sigma)$ 为可测结果空间，映射 $F : \Sigma \to \mathcal{B}({\mathcal{H}})$ 若满足 $F(B) \ge 0$、$F(\emptyset)=0$、$F(S)=I$ 且对两两不交集列 $\{B_k\}$ 在强算子拓扑下有 $F(\bigsqcup_k B_k) = \sum_k F(B_k)$，则称 $F$ 为**正算子值测度**（positive operator-valued measure，**POVM**），统计律为 ${\mathbb{P}}_\rho(B) = \operatorname{Tr}(\rho F(B))$。由 Naimark 扩张定理，任意 POVM 均可实现为扩大空间 ${\mathcal{H}} \otimes {\mathcal{H}}_{\mathrm{anc}}$ 上投影值测度的约化。
> 4. **动力演化**：孤立系统时间演化由自伴哈密顿算子 $H$ 生成的强连续单参数酉群 $U(t) = e^{-itH/\hbar}$ 驱动，纯态满足 $\psi(t) = U(t)\psi(0)$，混合态满足 von Neumann 方程 $\rho(t) = U(t)\rho(0)U(t)^*$。
>
> 记 $\mathcal{P}({\mathcal{H}})$ 为 ${\mathcal{H}}$ 上全体正交投影之集。**Gleason 定理**断言：当 $\dim{\mathcal{H}} \ge 3$ 时，任意满足 $\mu(I)=1$ 且对两两正交投影列 $\{P_k\}$ 满足 $\mu(\sum_k P_k) = \sum_k \mu(P_k)$ 的量子概率测度 $\mu : \mathcal{P}({\mathcal{H}}) \to [0,1]$，必由唯一密度算子 $\rho$ 按 $\mu(P) = \operatorname{Tr}(\rho P)$ 给出。

Gleason 定理表明在 $\dim{\mathcal{H}} \ge 3$ 时，Born 规则并非外加假设，而是投影格上可数可加性的唯一推论（$\dim{\mathcal{H}} = 2$ 时则存在反例）。非对易可观测量的测量涨落受下列精确下界约束。

> [!IMPORTANT] 命题 7.2（Robertson–Schrödinger 不确定性原理）
> 设 $A, B$ 为 ${\mathcal{H}}$ 上的对称算子，$\psi \in \operatorname{dom}(AB)\cap\operatorname{dom}(BA)$ 为单位向量。记期望 $\langle A\rangle_\psi \coloneqq \langle \psi, A\psi\rangle$、标准差 $\Delta_\psi A \coloneqq \|(A - \langle A\rangle_\psi I)\psi\|$ 及对称协方差 $\operatorname{Cov}_\psi(A, B) \coloneqq \frac{1}{2}\langle \psi, (AB + BA)\psi\rangle - \langle A\rangle_\psi\langle B\rangle_\psi$。则成立**Robertson–Schrödinger 不确定性不等式**：
>
> $$
> (\Delta_\psi A)^2 (\Delta_\psi B)^2
>   \ge \bigl(\operatorname{Cov}_\psi(A, B)\bigr)^2 + \frac{1}{4}\bigl|\langle \psi, [A, B]\psi\rangle\bigr|^2. \tag{7.1}
> $$
>
> 舍去非负协方差项即得 Heisenberg–Robertson 不等式 $\Delta_\psi A\,\Delta_\psi B \ge \frac{1}{2}|\langle \psi, [A,B]\psi\rangle|$。

**证明.** 令中心化对称算子 $\widetilde{A} \coloneqq A - \langle A\rangle_\psi I$ 与 $\widetilde{B} \coloneqq B - \langle B\rangle_\psi I$，则 $\Delta_\psi A = \|\widetilde{A}\psi\|$、$\Delta_\psi B = \|\widetilde{B}\psi\|$ 且 $[\widetilde{A}, \widetilde{B}] = [A, B]$。由 Cauchy–Schwarz 不等式，

$$
(\Delta_\psi A)^2(\Delta_\psi B)^2
  \ge \bigl|\langle \widetilde{A}\psi, \widetilde{B}\psi\rangle\bigr|^2
  = \bigl(\operatorname{Re}\langle \widetilde{A}\psi, \widetilde{B}\psi\rangle\bigr)^2
  + \bigl(\operatorname{Im}\langle \widetilde{A}\psi, \widetilde{B}\psi\rangle\bigr)^2.
$$

利用对称性与 $\psi \in \operatorname{dom}(AB)\cap\operatorname{dom}(BA)$，得 $\langle \widetilde{A}\psi, \widetilde{B}\psi\rangle = \langle \psi, \widetilde{A}\widetilde{B}\psi\rangle$ 与 $\overline{\langle \widetilde{A}\psi, \widetilde{B}\psi\rangle} = \langle \psi, \widetilde{B}\widetilde{A}\psi\rangle$。取实部与虚部即得 $\operatorname{Re}\langle\widetilde{A}\psi,\widetilde{B}\psi\rangle = \operatorname{Cov}_\psi(A, B)$、$\operatorname{Im}\langle\widetilde{A}\psi,\widetilde{B}\psi\rangle = \frac{1}{2i}\langle\psi, [A, B]\psi\rangle$，代回前式证毕 (7.1)。 $\blacksquare$

在 $d$ 维空间中，位置算子 $(X_j\psi)(x) = x_j\psi(x)$ 与动量算子 $(P_j\psi)(x) = -i\hbar\partial_{x_j}\psi(x)$ 在 Schwartz 空间 ${\mathcal{S}}({\mathbb{R}}^d)$ 上满足**正则对易关系**（CCR）$[X_j, P_k] = i\hbar\delta_{jk} I$。这一关系不存在任何有界算子实现：若 $A, B \in \mathcal{B}({\mathcal{H}})$ 满足 $[A, B] = i\hbar I$（$\hbar > 0$），则归纳法给出 $[A, B^n] = i\hbar n B^{n-1}$，从而 $n\hbar\|B^{n-1}\| \le 2\|A\|\|B\|\|B^{n-1}\|$，无论 $B$ 是否幂零均导出矛盾（Wielandt–Wintner 障碍，详见习题 7.1）。另一方面，仅要求无界自伴算子在某稠密不变子空间上满足 $[X,P]=i\hbar I$ 仍不足以排除定义域病理（如带支切面的非等价自伴对）。为此，需将 CCR 指数化为有界酉群的代数关系：设 $U, V : {\mathbb{R}}^d \to \mathcal{U}({\mathcal{H}})$ 为可分 Hilbert 空间 ${\mathcal{H}} \neq \{0\}$ 上的强连续酉群表示（$U(a+a')=U(a)U(a')$、$V(b+b')=V(b)V(b')$），称其满足**Weyl 关系**（Weyl relations），若对一切 $a, b \in {\mathbb{R}}^d$ 有

$$
U(a)V(b) = e^{-i\hbar a\cdot b}\,V(b)U(a). \tag{7.2}
$$

在 ${\mathcal{H}}_{\mathrm{Sch}} \coloneqq L^2({\mathbb{R}}^d)$ 上，由

$$
\bigl(U_{\mathrm{Sch}}(a)\psi\bigr)(x) \coloneqq e^{ia\cdot x}\psi(x),
  \qquad
  \bigl(V_{\mathrm{Sch}}(b)\psi\bigr)(x) \coloneqq \psi(x + \hbar b) \tag{7.3}
$$

给出的标准实现称为**Schrödinger 表示**（Schrödinger representation），其 Stone 自伴生成元 $X, P$ 满足 $U(a)=e^{ia\cdot X}$、$V(b)=e^{ib\cdot P}$。

> [!IMPORTANT] 定理 7.3（Stone–von Neumann 唯一性定理）
> 设 $({\mathcal{H}}, U, V)$ 是 $d < \infty$ 自由度 Weyl 关系 (7.2) 在可分 Hilbert 空间 ${\mathcal{H}} \neq \{0\}$ 上的强连续酉表示。则存在至多可数指标集 $J$ 与闭不变正交直和分解 ${\mathcal{H}} = \bigoplus_{\alpha\in J} {\mathcal{H}}_\alpha$，使得每个子表示 $({\mathcal{H}}_\alpha, U|_{{\mathcal{H}}_\alpha}, V|_{{\mathcal{H}}_\alpha})$ 均酉等价于 Schrödinger 表示 (7.3)。特别地，不可约正则表示在酉等价意义下唯一。

**证明.** 经缩放 $b \mapsto b/\hbar$ 可不失一般性设 $\hbar = 1$。定义对称化的**Weyl 算子** $W(a, b) \coloneqq e^{\frac{i}{2}a\cdot b}\,U(a)V(b)$。由 (7.2) 直接验得 $W(a,b)^* = W(-a,-b)$ 与 Heisenberg 投射乘法律

$$
W(a,b)W(a',b') = e^{\frac{i}{2}(a'\cdot b - a\cdot b')}\,W(a+a', b+b'). \tag{7.4}
$$

对每个向量取 ${\mathcal{H}}$ 值 Bochner 积分，定义高斯平均算子

$$
P_0 \coloneqq (2\pi)^{-d}\int_{{\mathbb{R}}^{2d}} e^{-\frac{1}{4}(|a|^2+|b|^2)}\,W(a,b)\,\mathrm{d} a\,\mathrm{d} b \in \mathcal{B}({\mathcal{H}}).
$$

第一步验证 $P_0^* = P_0$ 且对一切 $(u,v)\in{\mathbb{R}}^{2d}$ 成立核心恒等式

$$
P_0 W(u,v) P_0 = e^{-\frac{1}{4}(|u|^2+|v|^2)} P_0. \tag{7.5}
$$

变量替换 $(a,b)\mapsto(-a,-b)$ 立得 $P_0^* = P_0$。展开 $P_0 W(u,v) P_0$，应用 (7.4) 并代换 $s = a+u+a'$、$t = b+v+b'$（记 $p \coloneqq s-u$、$q \coloneqq t-v$），相位化为 $\frac{i}{2}[(p+2u)\cdot b - (q+2v)\cdot a + p\cdot v - u\cdot q]$（其中 $a\cdot b$ 交叉项相消）。再平移 $a = \frac{p}{2} + \tilde{a}$、$b = \frac{q}{2} + \tilde{b}$，常数相位恒为零，关于 $(\tilde{a},\tilde{b})$ 的高斯积分给出

$$
\begin{aligned}
&(2\pi)^{-2d}\int_{{\mathbb{R}}^{2d}}
  e^{-\frac{1}{2}(|\tilde{a}|^2+|\tilde{b}|^2) - \frac{i}{2}(q+2v)\cdot\tilde{a} + \frac{i}{2}(p+2u)\cdot\tilde{b}}
  \,\mathrm{d}\tilde{a}\,\mathrm{d}\tilde{b} \\
  &\qquad = (2\pi)^{-d}\exp\!\Bigl(-\frac{1}{8}|p+2u|^2 - \frac{1}{8}|q+2v|^2\Bigr).
\end{aligned}
$$

加上原实指数 $-\frac{1}{8}(|p|^2+|q|^2)$ 并利用平行四边形恒等式 $|s-u|^2 + |s+u|^2 = 2|s|^2 + 2|u|^2$，总指数化为 $-\frac{1}{4}(|s|^2+|t|^2) - \frac{1}{4}(|u|^2+|v|^2)$，即证 (7.5)。取 $(u,v)=(0,0)$ 知 $P_0^2 = P_0$，故 $P_0$ 为正交投影。

第二步证明 $P_0 \neq 0$。若 $P_0 = 0$，则由 (7.4) 对任意 $(x,y)\in{\mathbb{R}}^{2d}$ 有

$$
0 = W(x,y)P_0 W(-x,-y)
  = (2\pi)^{-d}\int_{{\mathbb{R}}^{2d}} e^{i(a\cdot y - b\cdot x)} e^{-\frac{1}{4}(|a|^2+|b|^2)} W(a,b)\,\mathrm{d} a\,\mathrm{d} b.
$$

对任意 $\phi,\psi\in{\mathcal{H}}$ 取内积，可见 $L^1({\mathbb{R}}^{2d})$ 函数 $e^{-\frac{1}{4}(|a|^2+|b|^2)}\langle\phi, W(a,b)\psi\rangle$ 的 Fourier 变换恒为零。由 Fourier 唯一性与强连续性知 $\langle\phi, W(a,b)\psi\rangle \equiv 0$，取 $(0,0)$ 导出 ${\mathcal{H}}=\{0\}$，矛盾。

第三步构造酉等价。取 $\operatorname{Ran}(P_0)$ 的标准正交基 $\{e_\alpha\}_{\alpha\in J}$，令闭不变子空间 ${\mathcal{H}}_\alpha \coloneqq \overline{\mathrm{span}}\{W(a,b)e_\alpha : a,b\in{\mathbb{R}}^d\}$。由 (7.4) 与 (7.5)，

$$
\begin{aligned}
\langle W(a,b)e_\alpha, W(a',b')e_\beta\rangle
  &= e^{\frac{i}{2}(a\cdot b' - a'\cdot b)}\langle e_\alpha, P_0 W(a'-a, b'-b)P_0 e_\beta\rangle \\
  &= e^{\frac{i}{2}(a\cdot b' - a'\cdot b)} e^{-\frac{1}{4}(|a'-a|^2+|b'-b|^2)}\delta_{\alpha\beta},
\end{aligned}
$$

故 $\alpha\neq\beta$ 时 ${\mathcal{H}}_\alpha \perp {\mathcal{H}}_\beta$。在 Schrödinger 表示 (7.3) 中取高斯真空 $\varphi_0(x) \coloneqq \pi^{-d/4}e^{-|x|^2/2}$，直接积分得 $\langle\varphi_0, W_{\mathrm{Sch}}(a,b)\varphi_0\rangle = e^{-\frac{1}{4}(|a|^2+|b|^2)}$，从而内积矩阵元完全一致。于是 $T_\alpha : W(a,b)e_\alpha \mapsto W_{\mathrm{Sch}}(a,b)\varphi_0$ 扩张为等距交织算子；若 $\eta \perp W_{\mathrm{Sch}}(a,b)\varphi_0$ 对一切 $(a,b)$ 成立，则 $\int e^{ia\cdot x}\overline{\eta(x)}\varphi_0(x+b)\,\mathrm{d} x \equiv 0$ 迫使 $\eta = 0$，故 $T_\alpha : {\mathcal{H}}_\alpha \to L^2({\mathbb{R}}^d)$ 为酉算子。最后，正交补 ${\mathcal{H}}' \coloneqq (\bigoplus_{\alpha\in J}{\mathcal{H}}_\alpha)^\perp$ 是 $P_0|_{{\mathcal{H}}'}=0$ 的闭不变子空间，重施第二步即知 ${\mathcal{H}}'=\{0\}$，证毕。 $\blacksquare$

> **注 7.4（无限自由度失效与 Haag 定理伏笔）**：
定理 7.3 依赖有限维相空间 ${\mathbb{R}}^{2d}$ 上的平移不变 Lebesgue 测度 $\mathrm{d} a\,\mathrm{d} b$ 与非退化高斯投影 $P_0$。在无限自由度量子场论中（$d=\infty$），不存在无限维 Lebesgue 测度，无限体积下不同质量的自由场真空高斯测度可彼此奇异，从而存在无穷多个彼此酉不等价的不可约 Weyl 表示——这正是第 13 章公理化量子场论中 Haag 定理的算子代数根源。

#### 例 7.5（有限区间与圆周上的动量算子：边界拓扑对 Weyl 关系的制约）

在 $L^2([0,1])$ 上，对称算子 $P_0 = -i\frac{\mathrm{d}}{\mathrm{d} x}$（$\operatorname{dom}(P_0) = C_c^\infty(0,1)$）亏指数为 $(1,1)$，存在相位参数 $\theta\in[0,2\pi)$ 标记的自伴扩张族 $P_\theta$（边界条件 $\psi(1) = e^{i\theta}\psi(0)$）。尽管 $P_\theta$ 与有界乘子 $X$ 在 $C_c^\infty(0,1)$ 上满足 $[X, P_\theta]=i I$，但对一般 $a\in{\mathbb{R}}$，$e^{iax}$ 不保持边界条件，故 $U(a)=e^{iaX}$ 与平移群 $V_\theta(b)$ 不满足实轴 Weyl 关系 (7.2)，仅当 $a\in 2\pi{\mathbb{Z}}$（对应圆周 $\mathbb{S}^1$ 上单值乘子 $e^{2\pi i n x}$）时才恢复离散 Weyl 关系 $U(2\pi n)V_\theta(b) = e^{-2\pi i n b}V_\theta(b)U(2\pi n)$。

## 7.2 Schrödinger 算子自伴性、KLMN 与 HVZ 本质谱

量子哈密顿量常写作自由动能 $H_0 = -\Delta$ 与势能 $V$ 之和。由于二者皆为无界算子，必须借助微扰准则确立其自伴性、半有界性与谱分解。

> [!IMPORTANT] 定理 7.6（Kato–Rellich 相对有界微扰定理）
> 设 $A$ 为 ${\mathcal{H}}$ 上的自伴（或本质自伴）算子，$B$ 为对称算子且满足**相对 $A$-有界性**（$A$-boundedness）：$\operatorname{dom}(A) \subseteq \operatorname{dom}(B)$，且存在常数 $a \in [0, 1)$ 与 $b \ge 0$ 使
>
> $$
> \|B\psi\| \le a\|A\psi\| + b\|\psi\|, \qquad \forall \psi \in \operatorname{dom}(A). \tag{7.6}
> $$
>
> 所有可行 $a$ 的下确界称为 $B$ 的**相对 $A$-界**（$A$-bound）；若相对界为 $0$，称 $B$ 相对 $A$ 无穷小有界。则 $A + B$ 在 $\operatorname{dom}(A+B) = \operatorname{dom}(A)$ 上自伴（相应地，本质自伴，且 $A$ 的任一核心亦为 $A+B$ 的核心）。若进一步 $A \ge \gamma I$（$\gamma\in{\mathbb{R}}$），则 $A + B$ 亦下有界，满足
>
> $$
> A + B \ge \left(\gamma - \max\!\left\{a|\gamma| + b,\ \frac{b}{1-a}\right\}\right) I. \tag{7.7}
> $$

**证明.** 由 (7.6) 知 $A$ 的图范数控制 $B$ 与 $A+B$ 的图范数，故不妨设 $A$ 自伴。记预解式 $R_A(z) \coloneqq (A - z)^{-1}$。对任意 $\lambda > 0$ 与 $\phi \in {\mathcal{H}}$，由谱定理有 $\|A R_A(\pm i\lambda)\| \le 1$ 及 $\|R_A(\pm i\lambda)\| \le \lambda^{-1}$，代入 (7.6) 得 $\|B R_A(\pm i\lambda)\| \le a + b/\lambda$。因 $a < 1$，取 $\lambda > \frac{b}{1-a}$ 使 $\|B R_A(\pm i\lambda)\| < 1$，由 Neumann 级数知 $I + B R_A(\pm i\lambda)$ 在 ${\mathcal{H}}$ 上可逆满射。恒等式 $A + B \mp i\lambda = (I + B R_A(\pm i\lambda))(A \mp i\lambda)$ 立证 $\operatorname{Ran}(A+B\pm i\lambda) = {\mathcal{H}}$（从而 $A+B$ 自伴），且将 $A$ 的核心映为稠密像。若 $A \ge \gamma I$，对 $-\lambda < \gamma$ 由谱定理得

$$
\|B R_A(-\lambda)\|
  \le a\max\!\left\{1, \frac{|\gamma|}{\lambda+\gamma}\right\} + \frac{b}{\lambda+\gamma}.
$$

当 $\lambda + \gamma > \max\bigl\{a|\gamma|+b,\, \frac{b}{1-a}\bigr\}$ 时右端严格小于 $1$，故 $-\lambda \in \rho(A+B)$，即证下界 (7.7)。 $\blacksquare$

当势能奇性过强导致 $\operatorname{dom}(A) \not\subseteq \operatorname{dom}(V)$ 时，可改在能量二次型层面实施微扰。

> [!IMPORTANT] 定理 7.7（KLMN 二次型定理）
> 设 $A \ge \gamma I$ 为下有界自伴算子，其关联闭二次型为 $q_A(\psi, \phi) \coloneqq \langle (A-\gamma)^{1/2}\psi, (A-\gamma)^{1/2}\phi\rangle + \gamma\langle\psi,\phi\rangle$，形式域为 $\mathcal{Q}(A) = \operatorname{dom}(|A|^{1/2})$。设 $\beta$ 是 $\mathcal{Q}(A)\times\mathcal{Q}(A)$ 上的对称半双线性型，且存在 $a \in [0, 1)$ 与 $b \ge 0$ 满足**相对形式有界性**（form-boundedness）：
>
> $$
> |\beta(\psi, \psi)|
>   \le a\,\bigl\|(A-\gamma)^{1/2}\psi\bigr\|^2 + b\|\psi\|^2,
>   \qquad \forall \psi \in \mathcal{Q}(A). \tag{7.8}
> $$
>
> 则和形式 $q \coloneqq q_A + \beta$ 在 $\mathcal{Q}(A)$ 上闭且下有界（$q(\psi,\psi) \ge (\gamma - b)\|\psi\|^2$），从而存在唯一自伴算子 $C$（记作形式和 $A \dot{+} B$），使得 $\mathcal{Q}(C) = \mathcal{Q}(A)$、$C \ge (\gamma - b)I$ 且 $\langle\psi, C\phi\rangle = q(\psi, \phi)$ 对一切 $\psi\in\mathcal{Q}(A),\,\phi\in\operatorname{dom}(C)$ 成立。

**证明.** 令 $\widetilde{q}_A(\psi) \coloneqq \|(A-\gamma)^{1/2}\psi\|^2 \ge 0$。由 (7.8) 得

$$
(1-a)\widetilde{q}_A(\psi) - b\|\psi\|^2
  \le \widetilde{q}_A(\psi) + \beta(\psi, \psi)
  \le (1+a)\widetilde{q}_A(\psi) + b\|\psi\|^2.
$$

于是 $q(\psi,\psi) = \gamma\|\psi\|^2 + \widetilde{q}_A(\psi) + \beta(\psi,\psi) \ge (\gamma - b)\|\psi\|^2$；且取 $M \coloneqq b + 1 - \gamma$ 后，$q(\psi,\psi) + M\|\psi\|^2$ 与 $\widetilde{q}_A(\psi) + \|\psi\|^2$ 在 $\mathcal{Q}(A)$ 上诱导等价的完备 Hilbert 范数，故 $q$ 闭且下有界。应用闭半有界二次型的第一表示定理（Friedrichs 对应）即唯一确定自伴算子 $C \ge (\gamma - b)I$。 $\blacksquare$

> [!IMPORTANT] 定理 7.8（库仑势无穷小相对有界性与多电子分子哈密顿量自伴性）
> 1. 当 $d \le 3$ 时，任意实值势 $V \in L^2({\mathbb{R}}^d) + L^\infty({\mathbb{R}}^d)$ 相对 $H_0 = -\Delta$（$\operatorname{dom}(H_0)=H^2({\mathbb{R}}^d)$）的相对界为 $0$。特别地，$-Z/|x| \in L^2({\mathbb{R}}^3) + L^\infty({\mathbb{R}}^3)$，故氢原子哈密顿量 $-\Delta - Z/|x|$ 在 $H^2({\mathbb{R}}^3)$ 上自伴、下有界且以 $C_c^\infty({\mathbb{R}}^3)$ 为核心。
> 2. Born–Oppenheimer 近似下 $M$ 个固定原子核（位置 $R_\alpha\in{\mathbb{R}}^3$、电荷 $Z_\alpha > 0$）与 $N$ 个电子的多电子分子哈密顿量
>
> $$
> H^{(N)}
>     \coloneqq \sum_{j=1}^N \left(-\Delta_{x_j} - \sum_{\alpha=1}^M \frac{Z_\alpha}{|x_j - R_\alpha|}\right)
>     + \sum_{1\le j < k \le N} \frac{1}{|x_j - x_k|} \tag{7.9}
> $$
>
>   在 $H^2({\mathbb{R}}^{3N})$ 上自伴、下有界，且 $C_c^\infty({\mathbb{R}}^{3N})$ 为其本质自伴核心。

**证明.** 对 (1)，设 $\psi \in H^2({\mathbb{R}}^d)$（$d \le 3$）。对任意 $\mu > 0$，$(|\xi|^2 + \mu^2)^{-1} \in L^2({\mathbb{R}}^d)$；由 Fourier 逆变换、Cauchy–Schwarz 不等式与 Plancherel 定理得

$$
\begin{aligned}
\|\psi\|_\infty
  &\le (2\pi)^{-d/2}\|(|\xi|^2+\mu^2)^{-1}\|_2\,\|(|\xi|^2+\mu^2)\widehat{\psi}\|_2 \\
  &\le c_d\,\mu^{\frac{d}{2}-2}\|-\Delta\psi\|_2 + c_d\,\mu^{\frac{d}{2}}\|\psi\|_2,
\end{aligned}
$$

其中 $c_d \coloneqq (2\pi)^{-d/2}\|(|\eta|^2+1)^{-1}\|_2 < \infty$。拆解 $V = V_2 + V_\infty$（$V_2\in L^2,\,V_\infty\in L^\infty$），有 $\|V\psi\|_2 \le \|V_2\|_2\|\psi\|_\infty + \|V_\infty\|_\infty\|\psi\|_2$；因 $\frac{d}{2}-2 \le -\frac{1}{2} < 0$，令 $\mu\to\infty$ 可使 $\|-\Delta\psi\|_2$ 系数任意小。而 $-Z/|x| = (-Z/|x|)\chi_{|x|\le 1} + (-Z/|x|)\chi_{|x|>1} \in L^2({\mathbb{R}}^3)+L^\infty({\mathbb{R}}^3)$（因 $\int_{|x|\le 1}|x|^{-2}\,\mathrm{d} x = 4\pi < \infty$）。

对 (2)，记 $H_0^{(N)} \coloneqq -\sum_{j=1}^N \Delta_{x_j}$。对每一核吸引项 $V(x_j - R_\alpha)$，由 Fubini 定理与 (1) 得 $\|V(x_j-R_\alpha)\psi\|_2 \le a\|-\Delta_{x_j}\psi\|_2 + b\|\psi\|_2 \le a\|H_0^{(N)}\psi\|_2 + b\|\psi\|_2$（因 Fourier 空间中 $|\xi_j|^2 \le \sum_\ell|\xi_\ell|^2$）。对排斥项 $|x_j - x_k|^{-1}$，施作保内积与保 $H_0^{(N)}$ 的正交坐标变换 $y_1 = (x_j-x_k)/\sqrt{2}$、$y_2 = (x_j+x_k)/\sqrt{2}$，该项化为单坐标库仑势 $(\sqrt{2}|y_1|)^{-1}$，同样相对 $H_0^{(N)}$ 界为 $0$。有限和相对界仍为 $0$，由定理 7.6 证毕。 $\blacksquare$

#### 例 7.9（一维 $\delta$-势与三维反平方势：Kato–Rellich 与 KLMN 的界限）

(1) 一维 $H = -\frac{\mathrm{d}^2}{\mathrm{d} x^2} - \alpha\delta(x)$（$\alpha > 0$）无法以 Kato–Rellich 处理；但对 $\psi\in H^1({\mathbb{R}})$，由 $|\psi(0)|^2 \le 2\|\psi\|_2\|\psi'\|_2 \le \varepsilon\|\psi'\|_2^2 + \varepsilon^{-1}\|\psi\|_2^2$ 知 $-\alpha|\psi(0)|^2$ 相对 $-\frac{\mathrm{d}^2}{\mathrm{d} x^2}$ 形式界为 $0$，故 KLMN 定理给出唯一自伴算子（原点跃变条件 $\psi'(0^+) - \psi'(0^-) = -\alpha\psi(0)$，唯一束缚态 $E_0 = -\alpha^2/4$）。
(2) 三维反平方势 $-\lambda/|x|^2$（$\lambda>0$）不属于 $L^2_{\mathrm{loc}}({\mathbb{R}}^3)$，但三维 Hardy 不等式 $\int |x|^{-2}|\psi|^2\,\mathrm{d} x \le 4\int|\nabla\psi|^2\,\mathrm{d} x$ 表明其形式界为 $4\lambda$：$\lambda < \frac{1}{4}$ 时 KLMN 确保下有界自伴，而 $\lambda > \frac{1}{4}$ 时二次型无下界，发生量子“跌落中心”奇性。

对自伴算子 $A$，定义**离散谱**（discrete spectrum）$\sigma_{\mathrm{disc}}(A)$ 为全体有限重孤立特征值，**本质谱**（essential spectrum）为 $\sigma_{\mathrm{ess}}(A) \coloneqq \sigma(A)\setminus\sigma_{\mathrm{disc}}(A)$。

> [!IMPORTANT] 定理 7.10（Weyl 本质谱判准与极小–极大原理）
> 设 $A$ 为无限维可分 Hilbert 空间 ${\mathcal{H}}$ 上的自伴算子。
>
> 1. **奇异 Weyl 序列判准**：$\lambda \in \sigma_{\mathrm{ess}}(A)$ 当且仅当存在**奇异 Weyl 序列** $\{\psi_n\} \subset \operatorname{dom}(A)$，满足 $\|\psi_n\|=1$、$\psi_n \rightharpoonup 0$ 且 $\|(A-\lambda)\psi_n\| \to 0$。
> 2. **Weyl 相对紧微扰不变性**：若对称算子 $B$ 相对 $A$ 紧（存在 $z\in\rho(A)$ 使 $B R_A(z)$ 紧），则 $B$ 相对 $A$ 界为 $0$、$A+B$ 自伴，且 $\sigma_{\mathrm{ess}}(A+B) = \sigma_{\mathrm{ess}}(A)$。
> 3. **极小–极大原理（Courant–Fischer）**：若 $A$ 下有界，记 $\Sigma \coloneqq \inf\sigma_{\mathrm{ess}}(A)$（若空则 $+\infty$），定义
>
> $$
> \mu_n(A)
>     \coloneqq \sup_{\substack{M \subset {\mathcal{H}} \\ \dim M = n-1}}
>     \inf_{\substack{\psi \in \mathcal{Q}(A)\cap M^\perp \\ \|\psi\|=1}}
>     q_A(\psi, \psi),
>     \qquad n = 1, 2, \dots \tag{7.10}
> $$
>
>   则要么 $\mu_n(A) < \Sigma$ 且 $\mu_n(A)$ 为 $\Sigma$ 下方按重数递增的第 $n$ 个特征值；要么 $\mu_n(A) = \Sigma$，此时 $\Sigma$ 下方至多有 $n-1$ 个特征值且对一切 $m \ge n$ 有 $\mu_m(A) = \Sigma$。

**证明.** (1) 若 $\lambda\in\sigma_{\mathrm{ess}}(A)$，则 $\operatorname{Ran} E_A((\lambda-1/n, \lambda+1/n))$ 无穷维，可递归取正交单位列 $\psi_n$，自动弱趋零且 $\|(A-\lambda)\psi_n\| \le 1/n$。反之，若 $\lambda\notin\sigma_{\mathrm{ess}}(A)$，则存在 $\delta>0$ 使 $P \coloneqq E_A((\lambda-\delta,\lambda+\delta))$ 有限秩；对任意弱趋零单位列有 $\|P\psi_n\|\to 0$，故 $\|(A-\lambda)\psi_n\| \ge \delta\|(I-P)\psi_n\| \to \delta > 0$。

(2) 当 $B R_A(z)$ 紧时，记 $T_\tau=(A-z)R_A(i\tau)$。由谱定理知 $T_\tau^*\xrightarrow{s}0$（$\tau\to\infty$），故对紧算子 $(B R_A(z))^*$ 有 $\|T_\tau^*(B R_A(z))^*\|\to0$。取伴随，知 $\|B R_A(i\tau)\|\to 0$，故相对界为 $0$ 且 $A+B$ 自伴。取 $z = i \in \rho(A)\cap\rho(A+B)$，则第二预解式方程 $R_{A+B}(i) - R_A(i) = -R_{A+B}(i)B R_A(i)$ 为紧算子。对 $\lambda\in\sigma_{\mathrm{ess}}(A)$ 的奇异 Weyl 序列 $\{\psi_n\}$，因紧算子把弱趋零列映为强趋零列，有

$$
\bigl(R_{A+B}(i) - (\lambda-i)^{-1}\bigr)\psi_n
  = \bigl(R_{A+B}(i) - R_A(i)\bigr)\psi_n + R_A(i)\frac{\lambda - A}{\lambda - i}\psi_n \to 0,
$$

从而 $(\lambda-i)^{-1}\in\sigma_{\mathrm{ess}}(R_{A+B}(i))$，即 $\lambda\in\sigma_{\mathrm{ess}}(A+B)$；对称互换即证等式。

(3) 记 $E_1 \le E_2 \le \cdots$ 为 $\Sigma$ 下方按重数排列的特征值（若仅 $N$ 个，令 $E_j = \Sigma$ 对 $j>N$）。对任意 $\varepsilon > 0$，取标准正交列 $\phi_1,\dots,\phi_n\in\mathcal{Q}(A)$ 使 $j\le N$ 为精确特征向量、$j>N$ 落于 $\operatorname{Ran} E_A([\Sigma,\Sigma+\varepsilon))$。对任给 $(n-1)$ 维子空间 $M$，存在单位向量 $\psi = \sum_{j=1}^n c_j\phi_j \in M^\perp$ 满足 $q_A(\psi,\psi) \le E_n + \varepsilon$，故 $\mu_n(A) \le E_n + \varepsilon$。反之，令 $k \coloneqq \min(n-1, N)$ 并取包含 $\mathrm{span}\{\phi_1,\dots,\phi_k\}$ 的 $(n-1)$ 维子空间 $M_0$，由谱定理对一切单位向量 $\psi\in\mathcal{Q}(A)\cap M_0^\perp$ 有 $q_A(\psi,\psi) \ge E_n$，故 $\mu_n(A) \ge E_n$。令 $\varepsilon\to 0^+$ 证毕。 $\blacksquare$

> [!IMPORTANT] 命题 7.11（Birman–Schwinger 原理与 CLR 束缚态上界）
> 设 $d \ge 3$，实势 $V$ 的正部局部可积，负部 $V_- \coloneqq \max(-V, 0) \in L^{d/2}({\mathbb{R}}^d)$，负离散特征值总重数记作 $N_-(-\Delta + V) \coloneqq \operatorname{rank} E_{-\Delta+V}((-\infty, 0))$。定义正自伴紧算子**Birman–Schwinger 核** $K_E \coloneqq V_-^{1/2}(-\Delta + E)^{-1} V_-^{1/2}$（$E > 0$）。则 $-E$ 是 $-\Delta - V_-$ 的特征值当且仅当 $1$ 是 $K_E$ 的特征值（重数相同），且
>
> $$
> N_-(-\Delta + V)
>   \le \lim_{E\to 0^+} \operatorname{rank} E_{K_E}((1,\infty))
>   \le L_{0,d}\int_{{\mathbb{R}}^d} V_-(x)^{d/2}\,\mathrm{d} x, \tag{7.11}
> $$
>
> 后者即**Cwickel–Lieb–Rozenblum（CLR）不等式**（常数 $L_{0,d}>0$ 仅依赖维数 $d \ge 3$）。

**核心机理与维数临界说明.** 映射 $\psi \mapsto \phi = V_-^{1/2}\psi$ 与 $\phi \mapsto \psi = (-\Delta+E)^{-1}V_-^{1/2}\phi$ 给出特征空间同构，且 $E\mapsto K_E$ 在 $(\operatorname{ker} V_-)^\perp$ 上严格单调递减，结合极小–极大原理得第一不等式。进一步，将 $(-\Delta+E)^{-1} = \int_0^\infty e^{-t(-\Delta+E)}\,\mathrm{d} t$ 结合第 7.4 节 Feynman–Kac 热核路径积分（或 $L^{d/2}$ 弱型插值），对非负凸阈值函数 $g$ 用 Jensen 不等式控制 $\operatorname{Tr}\,g(K_0)$，导出与半经典 Weyl 相空间体积 $(2\pi)^{-d}\omega_d \int V_-^{d/2}\,\mathrm{d} x$ 同阶的 CLR 上界 (7.11)（渐近精确常数见第 8 章）。在 $d=1, 2$ 时 $(-\Delta+E)^{-1}(x,y)$ 在 $E\to 0^+$ 发散，任意微弱非零负势都存在束缚态，故 CLR 不等式在低维失效。 $\blacksquare$

对于多电子原子，排斥势 $|x_j-x_k|^{-1}$ 在 ${\mathbb{R}}^{3N}$ 中并非相对 $H_0^{(N)}$ 紧，本质谱起点由最小电离阈值决定。

> [!IMPORTANT] 定理 7.12（Hunziker–van Winter–Zhislin（HVZ）本质谱定理）
> 考虑固定原子核电荷 $Z > 0$ 的 $N$-电子原子哈密顿量 $H^{(N)} = \sum_{j=1}^N(-\Delta_j - Z/|x_j|) + \sum_{1\le j<k\le N}|x_j-x_k|^{-1}$（$\operatorname{dom}(H^{(N)})=H^2({\mathbb{R}}^{3N})$），记 $(N-1)$-电子离子基态阈值 $\Sigma_N \coloneqq \inf\sigma(H^{(N-1)})$（约定 $H^{(0)}\coloneqq 0$，故 $\Sigma_1 = 0$）。则
>
> $$
> \sigma_{\mathrm{ess}}\bigl(H^{(N)}\bigr) = [\Sigma_N, \infty). \tag{7.12}
> $$
>
> 一般地，对两体势相对各自的自由相对运动算子紧的 $N$-体系统，分离质心后的本质谱为 $[\Sigma, \infty)$，其中 $\Sigma = \min_{D}\inf\sigma(H_D)$ 取遍全部非平凡二团簇分解 $D=(C_1,C_2)$。

**证明.** $N=1$ 时 $-Z/|x|$ 相对 $-\Delta$ 紧，故 $\sigma_{\mathrm{ess}}(H^{(1)}) = [0,\infty)$。对一般 $N \ge 2$ 分两方向证明：

**方向一（$[\Sigma_N, \infty) \subseteq \sigma_{\mathrm{ess}}(H^{(N)})$）**：任取 $E = \Sigma_N + \kappa$（$\kappa \ge 0$）及 $\varepsilon > 0$，取单位函数 $\phi_{N-1} \in C_c^\infty({\mathbb{R}}^{3(N-1)})$ 与 $\chi \in C_c^\infty({\mathbb{R}}^3)$ 使 $\|(H^{(N-1)}-\Sigma_N)\phi_{N-1}\| < \varepsilon$、$\|(-\Delta-\kappa)\chi\| < \varepsilon$。令 $\chi_m(x_N) \coloneqq \chi(x_N - R_m)$（$|R_m|\to\infty$），构造单位序列 $\psi_m(x) \coloneqq \phi_{N-1}(x_1,\dots,x_{N-1})\chi_m(x_N)$。易见 $\psi_m \rightharpoonup 0$ 且第 $N$ 个电子与核及其余电子的耦合势 $W_N$ 满足 $\|W_N\psi_m\|\to 0$，故 $\limsup_m\|(H^{(N)}-E)\psi_m\| < 2\varepsilon$；对角抽取奇异 Weyl 序列并应用定理 7.10 得 $E \in \sigma_{\mathrm{ess}}(H^{(N)})$。

**方向二（$\sigma_{\mathrm{ess}}(H^{(N)}) \subseteq [\Sigma_N, \infty)$）**：取光滑单位分解 $\{\varphi_j\}_{j=1}^N \subset C^\infty({\mathbb{R}}^{3N}, [0,1])$ 满足 $\sum_{j=1}^N \varphi_j^2 \equiv 1$，在 $|x|\ge 1$ 上有 $\operatorname{supp}(\varphi_j) \subseteq \{|x_j|\ge C|x|\}$（$0 < C < N^{-1/2}$），且齐次延拓使 $|\nabla\varphi_j(x)| = O(|x|^{-1})\to 0$。由 $\sum_j\varphi_j\nabla\varphi_j = 0$ 与 $\sum_j(|\nabla\varphi_j|^2 + \varphi_j\Delta\varphi_j) = 0$ 直接导出 **IMS 局部化公式**：$-\Delta = \sum_{j=1}^N \varphi_j(-\Delta)\varphi_j - \sum_{j=1}^N |\nabla\varphi_j|^2$。以第 $j$ 个电子解耦的子哈密顿量 $H^{(N,j)} \coloneqq H^{(N)} + Z/|x_j| - \sum_{\ell\neq j}|x_j-x_\ell|^{-1}$ 重写 $H^{(N)}$ 为

$$
H^{(N)} = \sum_{j=1}^N \varphi_j H^{(N,j)} \varphi_j + P - K,
$$

其中 $P \coloneqq \sum_{j=1}^N \varphi_j^2 \sum_{\ell\neq j}|x_j-x_\ell|^{-1} \ge 0$，$K \coloneqq \sum_{j=1}^N(\varphi_j^2 Z/|x_j| + |\nabla\varphi_j|^2)$。在 $|x|\ge R \ge 1$ 上由支集条件得 $|x_j|\ge CR$，故 $\|\chi_{|x|\ge R} K\|_\infty \to 0$（$R\to\infty$）；在有界球内取光滑截断 $\chi$，由 Rellich 紧嵌入，$\psi\mapsto\chi\psi$ 从 $H^2$ 到 $H^1$ 紧，三维 Hardy 不等式又使 $K:H^1\to L^2$ 有界。结合无穷远估计和图范数等价性知 $K$ 相对 $H^{(N)}$ 紧。由定理 7.10 得 $\sigma_{\mathrm{ess}}(H^{(N)}) = \sigma_{\mathrm{ess}}(H^{(N)}+K)$。又每个 $H^{(N,j)}$ 均满足 $H^{(N,j)} \ge \Sigma_N I$，从而对任意 $\psi\in H^2({\mathbb{R}}^{3N})$ 有

$$
\langle\psi, (H^{(N)}+K)\psi\rangle
  = \sum_{j=1}^N \langle\varphi_j\psi, H^{(N,j)}\varphi_j\psi\rangle + \langle\psi, P\psi\rangle
  \ge \Sigma_N\|\psi\|^2,
$$

故 $\sigma_{\mathrm{ess}}(H^{(N)}) \subseteq \sigma(H^{(N)}+K) \subseteq [\Sigma_N, \infty)$，证毕。 $\blacksquare$

## 7.3 解析微扰论、Borel 求和与 Berry 绝热相位

设 $H(\lambda) = H_0 + \lambda V$。严格微扰论须区分何时幂级数收敛、何时发散却可重求和，并在含时绝热演化中识别拓扑几何相位。

> [!IMPORTANT] 定理 7.13（Kato A 型解析算子族与收敛 Rayleigh–Schrödinger 级数）
> 设 $H_0$ 自伴，$V$ 对称且相对 $H_0$ 有界：$\|V\psi\| \le a\|H_0\psi\| + b\|\psi\|$。则 $H(\lambda) \coloneqq H_0 + \lambda V$ 在固定定义域 $\operatorname{dom}(H_0)$ 上构成 $|\lambda| < a^{-1}$ 内的**Kato A 型解析算子族**。若 $E_0$ 为 $H_0$ 的孤立单重特征值（单位特征向量 $\psi_0$，投影 $P_0 = \ket{\psi_0}\bra{\psi_0}$，谱隙 $d_0 \coloneqq \dist(E_0, \sigma(H_0)\setminus\{E_0\}) > 0$），取圆周 $\Gamma \coloneqq \{|z-E_0|=d_0/2\}$ 与归约预解式 $S \coloneqq (I-P_0)(H_0-E_0)^{-1}(I-P_0)$。则存在 $r_0 > 0$，使对一切 $|\lambda| < r_0$：
>
> 1. $H(\lambda)$ 在 $\Gamma$ 内恰有唯一单重特征值 $E(\lambda)$，其**Riesz 投影**
>
> $$
> P(\lambda) \coloneqq -\frac{1}{2\pi i}\oint_\Gamma \bigl(H(\lambda) - z\bigr)^{-1}\,\mathrm{d} z \tag{7.13}
> $$
>
>   在算子范数下全纯且 $\operatorname{rank} P(\lambda) = 1$；
> 2. $E(\lambda) = \sum_{n=0}^\infty E_n \lambda^n$ 在 $|\lambda| < r_0$ 绝对收敛，且前两阶**Rayleigh–Schrödinger 系数**为
>
> $$
> E_1 = \langle\psi_0, V\psi_0\rangle,
>     \qquad
>     E_2 = -\langle\psi_0, V S V\psi_0\rangle. \tag{7.14}
> $$

**证明.** 记 $R_0(z) \coloneqq (H_0 - z)^{-1}$。在 $\Gamma$ 上有 $M \coloneqq \sup_{z\in\Gamma}\|V R_0(z)\| < \infty$。取 $r_0 \le (2M)^{-1}$ 并在 $|\lambda| < r_0$ 内展开范数一致收敛的 Neumann 级数：

$$
\bigl(H(\lambda) - z\bigr)^{-1}
  = R_0(z)\bigl(I + \lambda V R_0(z)\bigr)^{-1}
  = \sum_{n=0}^\infty (-\lambda)^n R_0(z)\bigl(V R_0(z)\bigr)^n.
$$

代入 (7.13) 即知 $P(\lambda) = \sum_{n=0}^\infty \lambda^n P_n$ 解析，缩小 $r_0$ 使 $\|P(\lambda)-P_0\| < 1$，由投影连续秩不变性得 $\operatorname{rank} P(\lambda) \equiv 1$，故 $\psi(\lambda) \coloneqq P(\lambda)\psi_0 \neq 0$ 张成该特征空间且 $E(\lambda) - E_0 = \langle\psi_0, \lambda V P(\lambda)\psi_0\rangle / \langle\psi_0, P(\lambda)\psi_0\rangle$。将 $R_0(z) = -\frac{P_0}{z-E_0} + S + O(|z-E_0|)$ 代入一阶留数，得

$$
P_1 = \frac{1}{2\pi i}\oint_\Gamma R_0(z) V R_0(z)\,\mathrm{d} z = -(P_0 V S + S V P_0).
$$

因 $P_0 S = S P_0 = 0$，故 $\langle\psi_0, P_1\psi_0\rangle = 0$（分母为 $1 + O(\lambda^2)$），而分子为 $\lambda\langle\psi_0, V\psi_0\rangle - \lambda^2\langle\psi_0, V S V\psi_0\rangle + O(\lambda^3)$，比较系数证毕 (7.14)。 $\blacksquare$

许多基本物理模型并不满足 A 型条件。以一维**四次非谐振子**

$$
H(\lambda) = p^2 + x^2 + \lambda x^4 = -\frac{\mathrm{d}^2}{\mathrm{d} x^2} + x^2 + \lambda x^4 \tag{7.15}
$$

为例：$x^4$ 并非相对 $p^2 + x^2$ 有界，且对任意 $\lambda < 0$，势能 $x^2 - |\lambda|x^4 \to -\infty$ 导致束缚态经势垒隧穿演变为复共振态，虚部为 $\operatorname{Im} E(-|\lambda|+i0^+) \sim \frac{4}{\sqrt{\pi|\lambda|}} e^{-2/(3|\lambda|)}$。在复 $\lambda$-平面的黎曼面上存在趋向原点的平方根分支点列（Bender–Wu 奇点），迫使基态微扰级数 $E(\lambda) \sim \sum_{n=0}^\infty a_n\lambda^n$（$a_0=1,\,a_1=\frac{3}{4},\,a_2=-\frac{21}{16},\,a_3=\frac{333}{64}$）在 $\lambda=0$ 收敛半径为零，并经色散关系呈阶乘发散：

$$
a_n \sim (-1)^{n+1}\sqrt{\frac{24}{\pi^3}}\,\left(\frac{3}{2}\right)^n \Gamma\!\left(n + \frac{1}{2}\right),
  \qquad n \to \infty. \tag{7.16}
$$

然而这一发散级数仍唯一决定 $\lambda > 0$ 时的精确基态能量。

> [!IMPORTANT] 定理 7.14（Watson–Nevanlinna 定理与非谐振子的 Borel 可和性）
> 设 $f(\lambda)$ 在圆盘 $D_R \coloneqq \{\lambda\in{\mathbb{C}} : \operatorname{Re}(\lambda^{-1}) > R^{-1}\}$ 上解析，且一致满足**Gevrey-1 强渐近估计**：存在 $C, A > 0$ 使对一切 $N \ge 1$ 与 $\lambda \in D_R$ 有
>
> $$
> \left|f(\lambda) - \sum_{n=0}^{N-1} a_n \lambda^n\right|
>   \le C A^N N!\,|\lambda|^N. \tag{7.17}
> $$
>
> 则其**Borel 变换** $B(t) \coloneqq \sum_{n=0}^\infty \frac{a_n}{n!} t^n$ 在 $|t| < A^{-1}$ 收敛且解析延拓至带域 $S_A \coloneqq \{t\in{\mathbb{C}} : \dist(t, [0,\infty)) < A^{-1}\}$，并对一切 $\lambda \in D_R$ 由 Laplace–Borel 积分唯一重构：
>
> $$
> f(\lambda)
>   = \frac{1}{\lambda}\int_0^\infty e^{-s/\lambda}\,B(s)\,\mathrm{d} s. \tag{7.18}
> $$
>
> 当 $\lambda>0$ 时，换元 $s=\lambda t$ 又可写成 $\int_0^\infty e^{-t}B(\lambda t)\,\mathrm{d} t$。特别地，四次非谐振子 (7.15) 的基态能量 $E(\lambda)$ 在 ${\mathbb{C}}\setminus(-\infty, 0]$ 上解析并在每个 $D_R$ 上满足 (7.17)，故其微扰级数对一切 $\lambda > 0$ 严格**Borel 可和**于 $E(\lambda)$。

**核心证明（Nevanlinna–Sokal 反演框架）.** 由 (7.17) 易得 $|a_n| \le C A^n n!$，故 $B(t)$ 在 $|t|<A^{-1}$ 绝对收敛。对任意 $\rho \in (0, R)$ 与 $s \ge 0$，在变量 $\zeta \coloneqq \lambda^{-1}$ 下沿竖直线 $\operatorname{Re}\zeta = \rho^{-1}$（自下而上）定义逆 Laplace 积分：

$$
\widetilde{B}(s)
  \coloneqq a_0 + a_1 s + \frac{1}{2\pi i}\int_{\operatorname{Re}\zeta = \rho^{-1}} e^{s\zeta}\bigl(f(\zeta^{-1}) - a_0 - a_1\zeta^{-1}\bigr)\,\frac{\mathrm{d}\zeta}{\zeta}.
$$

由 (7.17)，被积函数为 $O(|\zeta|^{-3})$，积分绝对收敛，且由 Cauchy 定理与 $\rho$ 无关。对每个 $N \ge 0$，利用 $\frac{1}{2\pi i}\int e^{s\zeta}\zeta^{-n-1}\,\mathrm{d}\zeta = s^n/n!$ 从 $f$ 中减去前 $N+2$ 项，再在积分号下求导 $N$ 次，得

$$
\widetilde{B}^{(N)}(s)
  = a_N + a_{N+1}s + \frac{1}{2\pi i}\int_{\operatorname{Re}\zeta = \rho^{-1}} e^{s\zeta}\zeta^{N-1}\Bigl(f(\zeta^{-1}) - \sum_{n=0}^{N+1} a_n\zeta^{-n}\Bigr)\mathrm{d}\zeta,
$$

故 $|\widetilde{B}^{(N)}(s)| \le C_2 A^N (N+2)!\,(1+s)\,e^{s/\rho}$。于是 $\widetilde{B}$ 在每个 $s \ge 0$ 处的 Taylor 级数收敛半径不小于 $A^{-1}$，这些级数拼成带域 $S_A$ 上的全纯函数。取 $s = 0$ 并在右半平面闭合回路，得 $\widetilde{B}^{(N)}(0) = a_N$，故在 $|s| < A^{-1}$ 上 $\widetilde{B} = B$，完成解析延拓。对任意 $\operatorname{Re}(\lambda^{-1}) > \rho^{-1}$，由 Fubini 定理交换积分顺序并在右半平面顺时针闭合回路（拾取 $\zeta = \lambda^{-1}$ 处极点留数，顺时针负号与分母 $(\lambda^{-1}-\zeta)$ 负号相消）：

$$
\frac{1}{\lambda}\int_0^\infty e^{-s/\lambda}\widetilde{B}(s)\,\mathrm{d} s
  = \frac{1}{2\pi i}\int_{\operatorname{Re}\zeta=\rho^{-1}} \frac{f(\zeta^{-1})}{\lambda\zeta(\lambda^{-1}-\zeta)}\,\mathrm{d}\zeta
  = f(\lambda),
$$

证毕 (7.18)。 $\blacksquare$

转向缓慢含时哈密顿量 $H(s)$（标度时间 $s \coloneqq t/T \in [0,1]$，$T\to\infty$）：当瞬时特征值保持开启谱隙时，绝热定理以 $O(T^{-1})$ 精度锁定态演化并导出拓扑相位。

> [!IMPORTANT] 定理 7.15（量子绝热定理与 Berry 曲率、Chern 数）
> 设自伴算子族 $H(s)$（$s\in[0,1]$）在公共定义域（配 $H(0)$ 的图范数）到 ${\mathcal{H}}$ 的算子范数下为 $C^2$ 族，$E(s)$ 为 $H(s)$ 的连续孤立特征值分支，谱投影为 $P(s)$，均匀谱隙 $\dist(E(s), \sigma(H(s))\setminus\{E(s)\}) \ge g_0 > 0$。记真实演化 $i\partial_s U_T(s) = T H(s) U_T(s)$ 与**Kato 绝热演化**
>
> $$
> i\partial_s W_T(s) = \bigl(T H(s) + i[\dot{P}(s), P(s)]\bigr) W_T(s),
>   \qquad U_T(0) = W_T(0) = I. \tag{7.19}
> $$
>
> 则：
>
> 1. **精确交织性**：$W_T(s) P(0) = P(s) W_T(s)$ 对一切 $s\in[0,1]$ 恒成立；
> 2. **定量绝热估计（Kato / Avron–Seiler–Yaffe）**：存在常数 $C_A$（依赖谱隙与算子族） 使
>
> $$
> \sup_{s\in[0,1]}\|U_T(s) - W_T(s)\| \le \frac{C_A}{T}
>     \implies \bigl\|(I - P(s)) U_T(s) P(0)\bigr\| \le \frac{C_A}{T}. \tag{7.20}
> $$
> 3. **Berry 曲率与第一 Chern 数**：若 $E(\xi)$ 在光滑参数流形 $M$ 上保持单重，局部取光滑单位特征截面 $\ket{\psi(\xi)}$，则沿闭路 $\gamma \subset M$ 取沿路单值的规范，绝热演化一周附加纯几何**Berry 相位** $\gamma_{\mathrm{Berry}} = \oint_\gamma A$，其中**Berry 联络**与规范不变**Berry 曲率**分别为
>
> $$
> A \coloneqq i\langle\psi(\xi), \mathrm{d}\psi(\xi)\rangle,
>     \qquad
>     F \coloneqq \mathrm{d} A = i\operatorname{Tr}(P\,\mathrm{d} P \wedge \mathrm{d} P). \tag{7.21}
> $$
>
>   当 $M$ 为闭定向二维流形时，特征线丛 $L\to M$ 的第一 Chern 数（卷五第 16 章 Chern–Weil 理论）为拓扑整数不变量：
>
> $$
> c_1(L) = \frac{1}{2\pi}\int_M F = \frac{i}{2\pi}\int_M \operatorname{Tr}(P\,\mathrm{d} P \wedge \mathrm{d} P) \in {\mathbb{Z}}. \tag{7.22}
> $$

**证明.** 对 (1)，由 $P^2 = P$ 求导得 $\dot{P} = \dot{P}P + P\dot{P}$，夹乘 $P$ 知 $P\dot{P}P = 0$，从而 $[[\dot{P}, P], P] = \dot{P}P - 2P\dot{P}P + P\dot{P} = \dot{P}$。结合 $[H, P] = 0$ 求导得 $\partial_s(W_T^* P W_T) = W_T^*(iT[H,P] - [[\dot{P},P],P] + \dot{P})W_T = 0$，即证 $W_T(s)P(0) = P(s)W_T(s)$。

对 (2)，取归约预解式 $S(s) \coloneqq (I-P(s))(H(s)-E(s))^{-1}(I-P(s))$（$\|S\|\le g_0^{-1}$）并令自伴算子 $X(s) \coloneqq S(s)\dot{P}(s)P(s) + P(s)\dot{P}(s)S(s)$。由 $(H-E)S = S(H-E) = I-P$、$(H-E)P = 0$ 与 $P\dot{P}P=0$ 验得 $[H(s), X(s)] = (I-P)\dot{P}P - P\dot{P}(I-P) = [\dot{P}(s), P(s)]$。又 $\partial_s(U_T^* X W_T) = U_T^*(iT[H,X] + \dot{X} + X[\dot{P},P])W_T$，将其代入 $\partial_s(U_T^* W_T) = U_T^*[\dot{P},P]W_T = U_T^*[H,X]W_T$ 并从 $0$ 积至 $s$：

$$
U_T^*(s)W_T(s) - I
  = \frac{1}{iT}\Bigl[U_T^* X W_T\Bigr]_0^s
  - \frac{1}{iT}\int_0^s U_T^*(\tau)\bigl(\dot{X} + X[\dot{P}, P]\bigr)W_T(\tau)\,\mathrm{d}\tau.
$$

利用 $U_T, W_T$ 的酉性取算子范数立证 (7.20)。

对 (3)，在单重特征线丛上设 $W_T(s)\ket{\psi(\xi(0))} = e^{-iT\int_0^s E(\tau)\mathrm{d}\tau} e^{i\gamma(s)}\ket{\psi(\xi(s))}$，代入 (7.19) 并左乘 $\bra{\psi(\xi(s))}$。因 $\bra{\psi}[\dot{P}, P]\ket{\psi} = \bra{\psi}(P\dot{P}P - P\dot{P}P)\ket{\psi} = 0$，得 $-\dot{\gamma} + i\langle\psi, \partial_s\psi\rangle = 0$，积分一周即得 $\gamma_{\mathrm{Berry}} = \oint_\gamma A$。对 $P = \ket{\psi}\bra{\psi}$ 展开 $P\,\mathrm{d} P\wedge\mathrm{d} P$ 并利用 $\langle\psi,\mathrm{d}\psi\rangle + \langle\mathrm{d}\psi,\psi\rangle = 0$ 消去交叉项，立得 $\operatorname{Tr}(P\,\mathrm{d} P\wedge\mathrm{d} P) = \langle\mathrm{d}\psi,\wedge\mathrm{d}\psi\rangle$，故 $F = \mathrm{d} A = i\operatorname{Tr}(P\,\mathrm{d} P\wedge\mathrm{d} P)$ 严格规范不变；由 Chern–Weil 定理，其在闭定向曲面上的积分除以 $2\pi$ 恰为第一 Chern 数 (7.22)。 $\blacksquare$

#### 例 7.16（Bloch 球面自旋-$1/2$ 与磁单极 Chern 数）

对单位球面 $\mathbb{S}^2$ 上的哈密顿量 $H(\mathbf{n}) = \mathbf{n}\cdot\vec{\sigma}$（$\mathbf{n} = (\sin\theta\cos\phi, \sin\theta\sin\phi, \cos\theta)$），基态投影为 $P_-(\mathbf{n}) = \frac{1}{2}(I - \mathbf{n}\cdot\vec{\sigma})$。取在 $\theta \neq 0$ 处光滑的规范 $\ket{\psi_-} = (\sin\frac{\theta}{2}, -\cos\frac{\theta}{2}e^{i\phi})^\top$，算得 $A = -\cos^2\frac{\theta}{2}\,\mathrm{d}\phi$ 与

$$
F = \mathrm{d} A = \frac{1}{2}\sin\theta\,\mathrm{d}\theta\wedge\mathrm{d}\phi
  = \frac{1}{2}\,\mathbf{n}\cdot(\partial_\theta\mathbf{n}\times\partial_\phi\mathbf{n})\,\mathrm{d}\theta\wedge\mathrm{d}\phi,
$$

恰为球心处磁荷 $1/2$ 的 Dirac 磁单极场，积分得 $c_1(L_-) = \frac{1}{2\pi}\int_{\mathbb{S}^2} F = +1$，拓扑地禁止在 $\mathbb{S}^2$ 上存在全局无奇点光滑规范。

## 7.4 Trotter–Kato 公式与虚时间 Feynman–Kac 路径积分

实时间 Feynman 路径积分因振荡相位在路径空间上无复值可数可加测度；作 Wick 旋转 $t\mapsto -it$ 进入虚时间后，热半群 $e^{-tH}$ 可借乘积公式与布朗运动 Wiener 测度（卷七第 3 章）严格化。

> [!IMPORTANT] 定理 7.17（Lie–Trotter–Kato 乘积公式与 Feynman–Kac 路径积分）
> 1. **Trotter–Kato 乘积公式**：设 $A, B$ 为下有界自伴算子，且 $A+B$ 在 $\operatorname{dom}(A)\cap\operatorname{dom}(B)$ 上本质自伴（闭包仍记 $A+B$）。则对一切 $t \ge 0$ 成立强算子极限
>
> $$
> e^{-t(A+B)} = \operatorname*{s-lim}_{n\to\infty}\bigl(e^{-\frac{t}{n}A} e^{-\frac{t}{n}B}\bigr)^n,
>     \qquad
>     e^{-it(A+B)} = \operatorname*{s-lim}_{n\to\infty}\bigl(e^{-\frac{it}{n}A} e^{-\frac{it}{n}B}\bigr)^n. \tag{7.23}
> $$
>
>   当 $A, B \ge 0$ 且 $\mathcal{Q}(A)\cap\mathcal{Q}(B)$ 稠密时，Kato 的推广表明其中的热半群公式对形式和 $A\dot{+}B$ 亦成立。
> 2. **Feynman–Kac 表示**：设 $H_0 = -\frac{1}{2}\Delta$ 作用在 $L^2({\mathbb{R}}^d)$ 上，实值势 $V \in C_b({\mathbb{R}}^d)$（或更一般下有界 Kato 类势），$H = H_0 \dot{+} V$。记 $(B_s)_{s\ge 0}$ 为从 $x\in{\mathbb{R}}^d$ 出发的标准 $d$ 维布朗运动（对应 Wiener 期望 $\mathbb{E}_x$，卷七第 3 章）。则对任意 $\psi \in L^2({\mathbb{R}}^d)$ 与 $t > 0$，几乎处处成立
>
> $$
> \bigl(e^{-tH}\psi\bigr)(x)
>     = \mathbb{E}_x\!\left[\exp\!\left(-\int_0^t V(B_s)\,\mathrm{d} s\right)\psi(B_t)\right]. \tag{7.24}
> $$
>
>   其 Euclidean 热核具条件布朗桥表示（$p_t(x,y) \coloneqq (2\pi t)^{-d/2}e^{-|x-y|^2/(2t)}$）：
>
> $$
> e^{-tH}(x, y)
>     = p_t(x, y)\,\mathbb{E}_{x,0}^{y,t}\!\left[\exp\!\left(-\int_0^t V(B_s)\,\mathrm{d} s\right)\right]. \tag{7.25}
> $$

**证明.** 对 (1)，平移常数设 $A, B \ge 0$，记压缩算子 $S_\tau \coloneqq e^{-\tau A}e^{-\tau B}$、$T_\tau \coloneqq e^{-\tau(A+B)}$（$\tau \coloneqq t/n$）。套叠求和 $(S_\tau^n - T_\tau^n)\psi = \sum_{k=0}^{n-1} S_\tau^{n-1-k}(S_\tau - T_\tau)T_{k\tau}\psi$ 给出 $\|(S_\tau^n - T_\tau^n)\psi\| \le t \sup_{s\in[0,t]}\|\tau^{-1}(S_\tau - T_\tau)e^{-s(A+B)}\psi\|$。对 $\phi \in \mathcal{D} \coloneqq \operatorname{dom}(A)\cap\operatorname{dom}(B)$，有 $\tau^{-1}(S_\tau - T_\tau)\phi \to 0$（$\tau\to 0^+$）。在 $A+B$ 于 $\mathcal{D}$ 上闭自伴的情形（如 Kato–Rellich），$\mathcal{D}$ 关于图范数 $\|\phi\|_\Gamma \coloneqq (\|\phi\|^2 + \|(A+B)\phi\|^2)^{1/2}$ 完备，由一致有界性原理知 $\|\tau^{-1}(S_\tau - T_\tau)\phi\| \le C\|\phi\|_\Gamma$ 对 $\tau\in(0,1]$ 一致成立；结合 $s\mapsto e^{-s(A+B)}\psi$ 在 $[0,t]$ 上关于图范数一致连续及 $\mathcal{D}$ 稠密性，立证 (7.23)。一般本质自伴情形与形式和的热半群公式，由 Chernoff 乘积引理经强预解收敛得出；$A+B$ 本质自伴时的酉群公式同理。

对 (2)，先设 $V \in C_b({\mathbb{R}}^d)$、$\psi \in C_c^\infty({\mathbb{R}}^d)$。展开 $n$ 步 Trotter 乘积并代入自由热核 $p_{t/n}$ 与布朗运动有限维高斯分布定义，得

$$
\begin{aligned}
\Bigl(\bigl(e^{-\frac{t}{n}H_0} e^{-\frac{t}{n}V}\bigr)^n \psi\Bigr)(x)
  &= \int_{{\mathbb{R}}^{nd}}\!\left(\prod_{k=1}^n p_{t/n}(x_{k-1},x_k)e^{-\frac{t}{n}V(x_k)}\right)\psi(x_n)\,\mathrm{d} x_1\cdots\mathrm{d} x_n \\
  &= \mathbb{E}_x\!\left[\exp\!\left(-\frac{t}{n}\sum_{k=1}^n V(B_{kt/n})\right)\psi(B_t)\right]
\end{aligned}
$$

（其中 $x_0 \coloneqq x$）。由布朗路径几乎必然连续性，黎曼和几乎必然收敛至 $\int_0^t V(B_s)\,\mathrm{d} s$，且被积变量受 $e^{t\|V\|_\infty}\|\psi\|_\infty$ 一致控制。由控制收敛定理与 (7.23) 的 $L^2$ 强收敛（取子列几乎处处收敛）证得 (7.24)；按终点 $B_t=y$ 取条件期望即得 (7.25)。有界可测势先用一致有界的光滑函数几乎处处逼近，再对下有界 Kato 类势用单调形式收敛及截断 $V_m = \max(-m,\min(m,V))$ 延拓。 $\blacksquare$

> [!IMPORTANT] 命题 7.18（Mehler 热核与基态严格正性（Perron–Frobenius–Faris 定理））
> 1. **Mehler 核**：一维量子谐振子 $H_{\mathrm{osc}} \coloneqq -\frac{1}{2}\frac{\mathrm{d}^2}{\mathrm{d} x^2} + \frac{1}{2}x^2$ 的 Euclidean 热核对任意 $t > 0$ 为
>
> $$
> e^{-tH_{\mathrm{osc}}}(x, y)
>     = \frac{1}{\sqrt{2\pi\sinh t}}
>     \exp\!\left(-\frac{(x^2 + y^2)\cosh t - 2xy}{2\sinh t}\right). \tag{7.26}
> $$
> 2. **Perron–Frobenius 基态唯一性**：设 $H = -\frac{1}{2}\Delta + V$ 自伴、下有界且具 Feynman–Kac 核表示 (7.25)，且对几乎处处的端点，桥上 $\int_0^t |V(B_s)|\,\mathrm{d} s$ 几乎必然有限。若其下界 $E_0 \coloneqq \inf\sigma(H)$ 为特征值，则 $e^{-tH}$（$t>0$）为**增正算子**（positivity improving，即对任意几乎处处非负且非零的 $\psi\in L^2({\mathbb{R}}^d)$，恒有 $(e^{-tH}\psi)(x) > 0$ a.e.），进而 $E_0$ 必为**单重特征值**，且唯一归一化基态可取几乎处处严格正（$\psi_0(x) > 0$ a.e.）。

**证明.** 对 (1)，直接求导可验 (7.26) 满足 $(\partial_t + H_{\mathrm{osc}})K_t(x,y) = 0$ 且 $t\to 0^+$ 时趋于 $\delta(x-y)$（详见习题 7.3）。对 (2)，由 (7.25) 知核函数 $e^{-tH}(x,y) > 0$ a.e.，故 $A \coloneqq e^{-tH}$ 为增正有界自伴算子，最大特征值 $\Lambda \coloneqq e^{-tE_0} = \|A\|$。因 $A$ 保实函数空间，任取 $E_0$ 的实单位特征函数 $\psi$，由核严格正性有 $|A\psi| \le A|\psi|$，从而

$$
\Lambda = \langle\psi, A\psi\rangle \le \langle |\psi|, A|\psi|\rangle \le \|A\|\||\psi|\|^2 = \Lambda.
$$

于是 $\langle |\psi|, (\Lambda - A)|\psi|\rangle = 0$ 且 $\Lambda - A \ge 0$，推出 $A|\psi| = \Lambda|\psi|$。令 $\psi = \psi_+ - \psi_-$（$\psi_\pm \ge 0$），代入 $\langle\psi, A\psi\rangle = \langle|\psi|, A|\psi|\rangle$ 化简得 $\langle\psi_+, A\psi_-\rangle = 0$。若 $\psi_+, \psi_-$ 皆非零，则由增正性 $A\psi_- > 0$ a.e. 导出 $\langle\psi_+, A\psi_-\rangle > 0$，矛盾。故 $\psi$ 几乎处处不变号；再由 $\psi_0 = \Lambda^{-1}A\psi_0$ 与增正性得 $\psi_0(x) > 0$ a.e.。任意两个实特征函数皆严格定号，不可能正交，故 $E_0$ 必单重。 $\blacksquare$

### Sinc-DVR 与有限差分：双井瞬子隧穿劈裂与非谐振子 Borel–Padé 重求和

用均匀网格 Sinc-DVR 谱方法（$T_{jj}=\frac{\pi^2}{3h^2}$，$T_{jk}=\frac{2(-1)^{j-k}}{(j-k)^2 h^2}$）与二阶中心有限差分求解：(a) 一维双井势 $-\frac{\mathrm{d}^2}{\mathrm{d} x^2} + x^4 - ax^2$ 的最低能级瞬子隧穿劈裂 $\Delta E = E_1 - E_0$（按 $e^{-\frac{\sqrt{2}}{3}a^{3/2}}$ 衰减）；(b) 非谐振子 $p^2 + x^2 + \lambda x^4$ 的 $16$ 阶 Rayleigh–Schrödinger 级数发散与 $[8/8]$ Padé、$[8/8]$ Borel–Padé 重求和精度比对。

```python
import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal
from scipy.special import factorial
from scipy.integrate import quad

def sinc_dvr(V_fn, L, N, k=2):
    x = np.linspace(-L, L, N)
    h = x[1] - x[0]
    d = np.arange(N)[:, None] - np.arange(N)[None, :]
    T = np.where(d != 0, 2.0 * ((-1.0) ** d) / (np.where(d != 0, d, 1) ** 2 * h ** 2), np.pi ** 2 / (3.0 * h ** 2))
    return eigh(T + np.diag(V_fn(x)), eigvals_only=True, subset_by_index=[0, k - 1])

def fd_eigs(V_fn, L, N, k=2):
    x = np.linspace(-L, L, N)
    h = x[1] - x[0]
    return eigh_tridiagonal(2.0 / h ** 2 + V_fn(x), -np.ones(N - 1) / h ** 2, select="i", select_range=(0, k - 1), eigvals_only=True)

# (a) 1D 双井势瞬子隧穿劈裂对比
splits = []
for a in (4.0, 6.0, 8.0, 10.0):
    V = lambda x, a=a: x ** 4 - a * x ** 2
    dE_dvr = float(np.diff(sinc_dvr(V, 5.5, 130, 2))[0])
    dE_fd = float(np.diff(fd_eigs(V, 5.5, 600, 2))[0])
    assert abs(dE_dvr - dE_fd) / dE_dvr < 3e-3
    S = (np.sqrt(2.0) / 3.0) * (a ** 1.5)
    splits.append((dE_dvr, dE_dvr / ((a ** 1.25) * np.exp(-S))))
assert splits[0][0] > splits[1][0] > splits[2][0] > splits[3][0] > 0.0
assert 4.0 < splits[-1][1] < 5.5

# (b) 非谐振子 16 阶微扰系数与 Borel-Pade 重求和
M, K = 80, 16
a_op = np.diag(np.sqrt(np.arange(1, M)), 1)
x_op = (a_op + a_op.T) / np.sqrt(2.0)
x4 = x_op @ x_op @ x_op @ x_op
E0 = 2.0 * np.arange(M) + 1.0
c, psi = np.zeros(K + 1), np.zeros((K + 1, M))
c[0], psi[0, 0] = 1.0, 1.0
for n in range(1, K + 1):
    c[n] = psi[0] @ (x4 @ psi[n - 1])
    rhs = -(x4 @ psi[n - 1]) + sum(c[j] * psi[n - j] for j in range(1, n))
    psi[n, 1:] = rhs[1:] / (E0[1:] - E0[0])
assert abs(c[1] - 0.75) < 1e-12 and abs(c[2] + 1.3125) < 1e-12

def pade(coeffs, m, n):
    A = np.array([[coeffs[m + r - j] if m + r - j >= 0 else 0.0 for j in range(n)] for r in range(n)])
    q = np.concatenate(([1.0], np.linalg.solve(A, -coeffs[m + 1 : m + 1 + n])))
    p = np.array([sum(coeffs[r - j] * q[j] for j in range(min(r, n) + 1)) for r in range(m + 1)])
    return p, q

ev = lambda p, t: float(np.polyval(p[::-1], t))
pb, qb = pade(c / factorial(np.arange(K + 1)), 8, 8)
pd, qd = pade(c, 8, 8)
for lam in (0.5, 1.0):
    e_ex = sinc_dvr(lambda x, l=lam: x ** 2 + l * x ** 4, 6.0, 120, 1)[0]
    e_rs = sum(c[n] * (lam ** n) for n in range(K + 1))
    e_pd = ev(pd, lam) / ev(qd, lam)
    e_bp, _ = quad(lambda t: np.exp(-t) * ev(pb, lam * t) / ev(qb, lam * t), 0.0, np.inf)
    assert abs(e_rs) > 1e10 and abs(e_bp - e_ex) < abs(e_pd - e_ex) < 1e-3 and abs(e_bp - e_ex) < 5e-6
```

在 $\lambda=1.0$ 处，$16$ 阶直接微扰和已发散至 $-2.6\times 10^{15}$，而 $[8/8]$ Borel–Padé 重求和误差仍低于 $3\times 10^{-6}$（精确值 $E_0(1.0)\approx 1.3923516$）；双井势在 $a=10$ 时隧穿劈裂骤降至 $2.98\times 10^{-5}$，精准符合瞬子指数衰减律。

> [!WARNING] 严格量子力学中的三类典型概念误区
> 1. **混淆对称与自伴及忽略交换子定义域**：对称算子未必生成酉演化群（如半直线动量算子无自伴扩张）；且例 7.5 表明，稠密不变子空间上满足 $[X,P]=i\hbar I$ 并不能自动蕴含全局 Weyl 关系。
> 2. **将非微扰隧穿与发散级数混同于解析收敛微扰**：双井隧穿劈裂 $\Delta E \propto e^{-S(a)}$ 在 $a\to\infty$ 时比 $1/a$ 的任意幂更小，任何有限阶的 $1/a$ 展开都无法捕捉；非谐振子级数随阶数增大反而急剧发散，须经最优截断或 Borel 重求和恢复精确谱。
> 3. **将实时间 Feynman 路径积分误作 $\sigma$-可加测度**：振荡权重 $e^{\frac{i}{\hbar}\int \frac{1}{2}\dot{x}^2\mathrm{d} s}$ 总变差无穷（Cameron 定理），唯有 Wick 旋转至虚时间才由 Wiener 测度建立严格的 Feynman–Kac 积分 (7.24)。

> [!NOTE] 严格量子力学的算子论与几何分析跨卷图谱
> 本章以无界自伴算子为枢纽，将量子公理、谱分析、拓扑示性类与随机路径积分贯通为统一结构：
>
> ![矢量示意图](./figures/tikz-b83f83c358.svg)
>
> 在全套体系中：(1) 谱定理与自伴性直接承接卷三第 12 章，并支撑第 8 章量子散射/Weyl 渐近与第 9 章多体 Hartree–Fock/DFT 理论；(2) 无限自由度下 Stone–von Neumann 定理失效在第 13 章直接演化为 Haag 定理与 Osterwalder–Schrader 重构；(3) Berry 曲率与 Chern 数是卷五第 16 章主丛示性类在量子态空间的化身，而虚时间路径积分则是卷七第 3 章布朗运动向算子谱论的精确投射。

## 本章习题

1. **7.1** **[基础]**  **（Wielandt–Wintner 障碍）**证明在任意非零复 Banach 代数（含有限维矩阵代数与 $\mathcal{B}({\mathcal{H}})$）中，不存在满足 $[X, P] = i I$ 的元素对 $(X, P)$。分别给出有限维迹证明与一般有界范数归纳证明，并说明无界算子定义域如何绕开这一障碍。
2. **7.2** **[基础]**  借三维 Hardy 不等式 $\int_{{\mathbb{R}}^3}\frac{|\psi(x)|^2}{|x|^2}\,\mathrm{d} x \le 4\int_{{\mathbb{R}}^3}|\nabla\psi(x)|^2\,\mathrm{d} x$（$\psi\in H^1({\mathbb{R}}^3)$）证明三维库仑势 $V(x) = -Z/|x|$（$Z>0$）相对 $-\Delta$ 的相对形式界为 $0$，应用 KLMN 定理（定理 7.7）说明氢原子哈密顿量 $H = -\Delta - Z/|x|$ 由形式域为 $H^1({\mathbb{R}}^3)$ 的闭型唯一确定为自伴算子，并给出由 Hardy 不等式直接导出的基态能量下界 $H \ge -Z^2 I$（对比精确基态 $-Z^2/4$）。
3. **7.3** **[进阶]**  对一维量子谐振子 $H_{\mathrm{osc}} = \frac{1}{2}(-\frac{\mathrm{d}^2}{\mathrm{d} x^2} + x^2)$，利用升降算符 $a = \frac{1}{\sqrt{2}}(x + \partial_x)$ 与 $a^\dagger = \frac{1}{\sqrt{2}}(x - \partial_x)$ 求基态波函数 $\psi_0$ 与全部离散特征值 $E_n = n + \frac{1}{2}$；进而直接验证 Mehler 热核 (7.26) 满足虚时间热方程、半群 Chapman–Kolmogorov 卷积恒等式 $\int_{\mathbb{R}} K_t(x,z)K_s(z,y)\,\mathrm{d} z = K_{t+s}(x,y)$ 与初值极限 $K_t(\cdot, y)\to\delta_y$，并由 $t\to+\infty$ 渐近展开重获 $E_0$ 与 $\psi_0$。
4. **7.4** **[进阶]**  考虑固定核（$Z=2$）的氦原子哈密顿量 $H_{\mathrm{He}} = -\Delta_1 - \Delta_2 - \frac{2}{|x_1|} - \frac{2}{|x_2|} + \frac{1}{|x_1-x_2|}$ 作用在 $L^2({\mathbb{R}}^6)$ 上。应用定理 7.8 与 HVZ 定理（定理 7.12）证明 $H_{\mathrm{He}}$ 在 $H^2({\mathbb{R}}^6)$ 上自伴且 $\sigma_{\mathrm{ess}}(H_{\mathrm{He}}) = [-1, \infty)$；再取归一化变分函数 $\psi_\alpha(x_1, x_2) = \frac{\alpha^3}{\pi} e^{-\alpha(|x_1|+|x_2|)}$（$\alpha > 0$），精确计算并极小化 $\langle\psi_\alpha, H_{\mathrm{He}}\psi_\alpha\rangle$，由极小–极大原理证 $H_{\mathrm{He}}$ 在本质谱下方至少存在一个离散束缚态。
5. **7.5** **[挑战]**  **（二能级 Landau–Zener 避交跃迁公式）**考虑时变二能级方程 $i\dot{\psi}(t) = H(t)\psi(t)$，其中 $\alpha, \Delta > 0$ 且 $H(t) = \frac{1}{2}\begin{pmatrix} \alpha t & \Delta \\ \Delta & -\alpha t \end{pmatrix}$。设 $t\to-\infty$ 时系统处于绝热激发态（$|c_2(-\infty)|=1,\,c_1(-\infty)=0$）。将方程组化为二阶 ODE，借复平面 Laplace 积分表示与最速下降/Hankel 围道变形，严格证明当 $t\to+\infty$ 时发生非绝热避交跃迁的概率精确等于 $P_{\mathrm{LZ}} = \exp(-\pi\Delta^2 / 2\alpha)$，并验证另一通道概率为 $1 - P_{\mathrm{LZ}}$。
6. **7.6** **[编程]**  编写自包含 Python（NumPy/SciPy）程序，研究二维环面 ${\mathbb{T}}^2 = [0, 2\pi)^2$ 上的 $2\times 2$ 磁体（Chern 绝缘体）哈密顿量 $H(k_x, k_y) = \sin k_x\,\sigma_x + \sin k_y\,\sigma_y + (m + \cos k_x + \cos k_y)\,\sigma_z$。在 $M\times M$ 网格上以规范不变的 Fukui–Hatsugai–Suzuki 格点 Berry 曲率积分计算基态能带 Chern 数，并与连续公式 $F = \frac{1}{2}\hat{d}\cdot(\partial_{k_x}\hat{d}\times\partial_{k_y}\hat{d})$ 数值积分交叉验证；对 $m \in \{-1, +1, +3\}$ 以断言验证 Chern 数为 $+1, -1, 0$，并在相变点 $m \in \{-2, 0, 2\}$ 检验能隙闭合。
