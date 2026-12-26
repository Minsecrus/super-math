# 第 9 章 量子多体系统、Hartree–Fock 近似与密度泛函理论（DFT）

> [!TIP] 在指数维多体 Fock 空间中确立物质稳定性与可控变分近似
> 当量子力学推进至 $N$ 个相互作用全同粒子时，状态空间维数随粒子数指数增长，而带电粒子间的吸引库仑奇点在微观尺度上威胁着系统的能量下界。本章沿着四条核心主线建立现代多体量子理论的严格数学框架：
>
> 1. 在对称与反对称 Fock 空间上构造 CCR/CAR 代数与二次量子化，以 Pauli 不相容原理与 Lieb–Thirring 动能不等式严格证明宏观库仑物质的第二类稳定性（$E_0 \ge -C(N+K)$），对照带电玻色子的 $-C N^{7/5}$ 坍缩；
> 2. 以 Thomas–Fermi 凸泛函刻画重原子 $Z \to \infty$ 的半经典精确极限，通过 Lieb 变分原理将 Hartree–Fock（HF）Slater 行列式变分等价延拓至凸密度矩阵集，并证明中性与正离子体系（$Z_{\mathrm{tot}} > N - 1$）的自洽基态存在性；
> 3. 在稀薄玻色气体 Gross–Pitaevskii（GP）标度极限中揭示散射长度 $a$ 替代裸势积分的短程关联机制，并通过 Bogoliubov 辛对角化导出声子线性色散与 Landau 超流临界速度；
> 4. 以 Hohenberg–Kohn 定理、Levy–Lieb 约束搜索与 Lieb 的 Legendre–Fenchel 凸对偶（衔接卷十第 11 章）奠定密度泛函理论（DFT）的严格凸分析基础，联通 Kohn–Sham 轨道分解与强关联极限（SCE-DFT）下的多边缘最优传输等价（衔接卷十第 16 章）。

除特别说明外，本章采用原子单位制 $\hbar = m = e = 4\pi\varepsilon_0 = 1$，单电子动能算符为 $-\frac{1}{2}\Delta$。

## 9.1 全同粒子、Fock 空间与物质稳定性

设单粒子态空间为可分复 Hilbert 空间 ${\mathcal{H}}_1$（自旋-$1/2$ 电子取 ${\mathcal{H}}_1 = L^2({\mathbb{R}}^3; {\mathbb{C}}^q)$，$q = 2$；无自旋玻色子取 $L^2({\mathbb{R}}^3)$）。由对称群 $S_N$ 在 ${\mathcal{H}}_1^{\otimes N}$ 上的置换酉表示 $(U_\pi\Psi)(z_1,\dots,z_N) \coloneqq \Psi(z_{\pi(1)},\dots,z_{\pi(N)})$，定义对称化与反对称化正交投影 $P_+^{(N)} \coloneqq \frac{1}{N!}\sum_{\pi \in S_N} U_\pi$ 与 $P_-^{(N)} \coloneqq \frac{1}{N!}\sum_{\pi \in S_N} \operatorname{sgn}(\pi)\,U_\pi$，其值域 ${\mathcal{H}}_\pm^{(N)} \coloneqq P_\pm^{(N)}{\mathcal{H}}_1^{\otimes N}$ 分别为 $N$ 玻色子子空间 $\operatorname{Sym}^N({\mathcal{H}}_1)$ 与 $N$ 费米子子空间 $\bigwedge^N {\mathcal{H}}_1$。

> [!NOTE] 定义 9.1（Fock 空间与 CCR/CAR 代数）
> 在单粒子空间 ${\mathcal{H}}_1$ 上，定义**玻色/费米 Fock 空间**（bosonic/fermionic Fock space）为正交直和
>
> $$
> {\mathcal{F}}_\pm({\mathcal{H}}_1) \coloneqq \bigoplus_{N=0}^\infty {\mathcal{H}}_\pm^{(N)},
>   \qquad {\mathcal{H}}_\pm^{(0)} \coloneqq {\mathbb{C}}\,\ket{\Omega}, \tag{9.1}
> $$
>
> 其中单位向量 $\ket{\Omega}$ 称为**真空态**（vacuum state）。对任意 $f \in {\mathcal{H}}_1$，在有限粒子子空间上定义**产生算符**（creation operator）$a^*(f)$ 与**湮灭算符**（annihilation operator）$a(f) = (a^*(f))^*$：对 $\Psi \in {\mathcal{H}}_\pm^{(N)}$，
>
> $$
> a^*(f)\Psi \coloneqq \sqrt{N+1}\,P_\pm^{(N+1)}(f \otimes \Psi),
>   \qquad a(f)\ket{\Omega} \coloneqq 0. \tag{9.2}
> $$
>
> 它们分别满足**正则对易关系**（CCR，玻色子）与**正则反对易关系**（CAR，费米子）：对任意 $f, g \in {\mathcal{H}}_1$，
>
> $$
> [a(f), a^*(g)]_\mp = \braket{f}{g}\,I,
>   \qquad [a(f), a(g)]_\mp = [a^*(f), a^*(g)]_\mp = 0, \tag{9.3}
> $$
>
> 其中 $[A, B]_- \coloneqq AB - BA$，$[A, B]_+ \coloneqq AB + BA$。

由 (9.3) 立得费米子情形的**Pauli 不相容原理**代数形式 $a^*(f)^2 = 0$，且 $a^*(f)a(f) + a(f)a^*(f) = \norm{f}^2 I$ 迫使 $\norm{a(f)} = \norm{a^*(f)} = \norm{f}$，故费米产生湮灭算符有界并生成 $C^*$-代数 $\mathrm{CAR}({\mathcal{H}}_1)$；相反，玻色产生湮灭算符无界，须在粒子数算符 $\mathcal{N} \coloneqq \bigoplus_{N=0}^\infty N\,I_{{\mathcal{H}}_+^{(N)}}$ 的稠密定义域上作用。取 ${\mathcal{H}}_1$ 的标准正交基 $\{e_k\}_{k \ge 1}$，简记 $a_k \coloneqq a(e_k)$、$a_k^* \coloneqq a^*(e_k)$。

> [!IMPORTANT] 命题 9.2（二次量子化与单/双体约化密度矩阵）
> 设 $h$ 为 ${\mathcal{H}}_1$ 上的单粒子自伴算符，$w(x - y)$ 为实对称二体相互作用势，在 ${\mathcal{H}}_\pm^{(N)}$ 上定义 $H_N \coloneqq \sum_{i=1}^N h_i + \sum_{1 \le i < j \le N} w(x_i - x_j)$。以下等式先在使各矩阵元有定义的有限轨道展开上理解，无界算符的能量等式限于相应的型域。则在 ${\mathcal{F}}_\pm({\mathcal{H}}_1)$ 上，其**二次量子化**（second quantization）形式为
>
> $$
> \mathbb{H} = \sum_{p, q} h_{pq} a_p^* a_q
>   + \frac{1}{2}\sum_{p, q, r, s} w_{pqrs}\,a_p^* a_q^* a_s a_r, \tag{9.4}
> $$
>
> 其中 $h_{pq} \coloneqq \langle e_p \vert h \vert e_q \rangle$，$w_{pqrs} \coloneqq \iint \overline{e_p(z_1)}\,\overline{e_q(z_2)}\,w(x_1 - x_2)\,e_r(z_1)e_s(z_2)\,\mathrm{d} z_1\,\mathrm{d} z_2$（$z = (x,\sigma)$）。对任意归一化态 $\Psi \in {\mathcal{H}}_\pm^{(N)}$，定义其**单体约化密度矩阵**（1-RDM）$\gamma_\Psi \in \mathcal{B}({\mathcal{H}}_1)$ 与**单体密度** $\rho_\Psi(x)$：
>
> $$
> \langle g \vert \gamma_\Psi \vert f \rangle \coloneqq \langle \Psi \vert a^*(f)a(g) \vert \Psi \rangle,
>   \qquad \rho_\Psi(x) \coloneqq \sum_{\sigma=1}^q \gamma_\Psi(x,\sigma; x,\sigma). \tag{9.5}
> $$
>
> 则 $\gamma_\Psi \ge 0$、$\operatorname{Tr}(\gamma_\Psi) = N$、$\int_{{\mathbb{R}}^3}\rho_\Psi = N$，$\langle \Psi \vert \sum_{i=1}^N h_i \vert \Psi \rangle = \operatorname{Tr}(h\gamma_\Psi)$；且在费米子情形恒有
>
> $$
> 0 \le \gamma_\Psi \le I_{{\mathcal{H}}_1}. \tag{9.6}
> $$

**证明.** 在 $N$ 粒子占据数基上利用 (9.2) 直接核验：$\sum_{p,q} h_{pq} a_p^* a_q$ 逐一将各占据态指标替换为 $h e_{i_k}$ 并求和，恰等于 $\sum_{k=1}^N h_k$ 在 ${\mathcal{H}}_\pm^{(N)}$ 上的限制；$\frac{1}{2}\sum w_{pqrs} a_p^* a_q^* a_s a_r$ 对任意不同有序对 $(i_k, i_\ell)$ 作用 $w$ 并消去因子 $1/2$，同时自然排除单粒子自作用项（完整 Slater–Condon 矩阵元推导见习题 9.1）。对 1-RDM，显然 $\langle f \vert \gamma_\Psi \vert f \rangle = \norm{a(f)\Psi}^2 \ge 0$ 且 $\operatorname{Tr}\gamma_\Psi = \sum_k \langle \Psi \vert a_k^* a_k \vert \Psi \rangle = \langle \Psi \vert \mathcal{N} \vert \Psi \rangle = N$。在费米子情形，对任意单位向量 $f \in {\mathcal{H}}_1$，由 CAR 关系 $a^*(f)a(f) + a(f)a^*(f) = I$ 得 $\langle f \vert \gamma_\Psi \vert f \rangle = \norm{a(f)\Psi}^2 = 1 - \norm{a^*(f)\Psi}^2 \le 1$，故 $0 \le \gamma_\Psi \le I_{{\mathcal{H}}_1}$。 $\blacksquare$

考虑由 $N$ 个费米电子（$q = 2$）与 $K$ 个位于 $R_1, \dots, R_K \in {\mathbb{R}}^3$、电荷为 $Z_1, \dots, Z_K > 0$ 的静态原子核组成的分子库仑哈密顿量：

$$
H_{N, K} \coloneqq \sum_{i=1}^N \Bigl(-\frac{1}{2}\Delta_i - \sum_{a=1}^K \frac{Z_a}{\abs{x_i - R_a}}\Bigr)
  + \sum_{1 \le i < j \le N} \frac{1}{\abs{x_i - x_j}}
  + \sum_{1 \le a < b \le K} \frac{Z_a Z_b}{\abs{R_a - R_b}}. \tag{9.7}
$$

由第 7 章的 Kato–Rellich 定理，$H_{N,K}$ 在 $H^2({\mathbb{R}}^{3N}) \cap \bigwedge^N L^2({\mathbb{R}}^3; {\mathbb{C}}^q)$ 上本质自伴且下有界。将下有界性区分为两个本质层次：(1) **第一类稳定性**（stability of the first kind）：对固定 $N, K$ 与 $\{R_a\}$，基态能量 $E_0(N, K; \{R_a\}) \coloneqq \inf_{\norm{\Psi}=1}\langle \Psi \vert H_{N,K} \vert \Psi \rangle > -\infty$；(2) **第二类稳定性**（stability of the second kind）：存在仅依赖 $Z_{\max} \coloneqq \max_a Z_a$ 与 $q$、而与 $N, K$ 及全部核坐标 $\{R_a\}$ 无关的常数 $C > 0$，使得

$$
E_0(N, K; \{R_a\}) \ge -C(N + K). \tag{9.8}
$$

第一类稳定性仅依赖单粒子不确定性原理（如三维 Hardy 不等式 $\frac{1}{4\abs{x}^2} \le -\Delta$）；而将 Pauli 算符界 (9.6) 转化为局域密度动能下界、进而证明第二类稳定性的核心分析工具是 Lieb–Thirring 不等式。

> [!IMPORTANT] 定理 9.3（Lieb–Thirring 谱界与费米子动能不等式）
> 1. **（谱矩界）** 存在普适常数 $L_{1,3} \in [L_{1,3}^{\mathrm{cl}}, \infty)$（半经典相空间常数为 $L_{1,3}^{\mathrm{cl}} \coloneqq \frac{2\sqrt{2}}{15\pi^2}$），使得对任意非负势 $V \in L^{5/2}({\mathbb{R}}^3)$，单粒子算符 $-\frac{1}{2}\Delta - V$ 在 $L^2({\mathbb{R}}^3)$ 上的全部负特征值 $\{e_j\}_{j \ge 1}$ 满足
>
> $$
> \sum_{j \ge 1} \abs{e_j\bigl(-\tfrac{1}{2}\Delta - V\bigr)} \le L_{1,3} \int_{{\mathbb{R}}^3} V(x)^{5/2}\,\mathrm{d} x. \tag{9.9}
> $$
> 2. **（动能密度下界）** 置 $K_{\mathrm{LT}} \coloneqq \frac{3}{5}\bigl(\frac{2}{5 L_{1,3}}\bigr)^{2/3} > 0$。对任意归一化有限动能费米态 $\Psi \in \bigwedge^N L^2({\mathbb{R}}^3; {\mathbb{C}}^q)$，其总动能 $T_\Psi \coloneqq \frac{1}{2}\sum_{i=1}^N \sum_\sigma \int_{{\mathbb{R}}^{3N}} \abs{\nabla_i \Psi}^2$ 与单体密度 $\rho_\Psi$ 满足
>
> $$
> T_\Psi \ge K_{\mathrm{LT}}\, q^{-2/3} \int_{{\mathbb{R}}^3} \rho_\Psi(x)^{5/3}\,\mathrm{d} x. \tag{9.10}
> $$

**证明.** 在 Birman–Schwinger 原理确立的谱界 (9.9) 基础上，借 Legendre–Fenchel 对偶直接导出 (9.10)。设 $\gamma_\Psi$ 为 $\Psi$ 的 1-RDM，则 $0 \le \gamma_\Psi \le I$ 且 $T_\Psi = \operatorname{Tr}(-\frac{1}{2}\Delta \gamma_\Psi)$。任取非负势 $V \in L^{5/2}({\mathbb{R}}^3)$，将 $L^2({\mathbb{R}}^3; {\mathbb{C}}^q)$ 上的算符 $h_V \coloneqq (-\frac{1}{2}\Delta - V)\otimes I_{{\mathbb{C}}^q}$ 按谱定理拆为正谱部 $h_V^+ \ge 0$ 与负离散谱部 $-\sum_{j \ge 1}\abs{e_j} P_j$（各空间特征值在 ${\mathbb{C}}^q$ 上重数为 $q$，故 $\operatorname{Tr} P_j = q$）。由 $0 \le \gamma_\Psi \le I$ 知 $\operatorname{Tr}(h_V^+\gamma_\Psi) \ge 0$ 及 $\operatorname{Tr}(P_j\gamma_\Psi) \le \operatorname{Tr} P_j = q$，从而

$$
\begin{aligned}
T_\Psi - \int_{{\mathbb{R}}^3} V\rho_\Psi\,\mathrm{d} x
  &= \operatorname{Tr}(h_V\gamma_\Psi) \ge -\sum_{j \ge 1}\abs{e_j}\operatorname{Tr}(P_j\gamma_\Psi) \\
  &\ge -q\sum_{j \ge 1}\abs{e_j} \ge -q L_{1,3}\int_{{\mathbb{R}}^3} V(x)^{5/2}\,\mathrm{d} x.
\end{aligned}
$$

移项并对所有 $V \ge 0$ 取上确界，得 $T_\Psi \ge \sup_{V \ge 0}\int_{{\mathbb{R}}^3}(V\rho_\Psi - q L_{1,3} V^{5/2})\,\mathrm{d} x$。逐点求极大值：令 $\rho_\Psi - \frac{5}{2} q L_{1,3} v^{3/2} = 0$ 得 $v_*(x) = \bigl(\frac{2\rho_\Psi(x)}{5 q L_{1,3}}\bigr)^{2/3}$，代入即得 $v_*\rho_\Psi - q L_{1,3}v_*^{5/2} = \frac{3}{5}\bigl(\frac{2}{5 q L_{1,3}}\bigr)^{2/3}\rho_\Psi^{5/3} = K_{\mathrm{LT}}\, q^{-2/3}\rho_\Psi^{5/3}$。取截断 $V_R \coloneqq \min(v_*, R)\mathbf{1}_{\abs{x}\le R} \in L^{5/2}$ 并令 $R \to \infty$，由单调收敛定理即证 $\rho_\Psi \in L^{5/3}({\mathbb{R}}^3)$ 与 (9.10)。 $\blacksquare$

若将半经典常数 $L_{1,3}^{\mathrm{cl}} = \frac{2\sqrt{2}}{15\pi^2}$ 代入 $K_{\mathrm{LT}}$，恰得自由费米气体的 Thomas–Fermi 动能常数 $\frac{3}{10}(6\pi^2)^{2/3}q^{-2/3}$（与习题 9.2 的立方箱标度完全一致）。结合将多体库仑排斥界定于经典直接项下方的 **Lieb–Oxford 不等式**：对任意归一化 $N$ 粒子态 $\Psi$，

$$
\Bigl\langle \Psi \,\Big|\, \sum_{1 \le i < j \le N}\frac{1}{\abs{x_i - x_j}} \,\Big|\, \Psi \Bigr\rangle
  \ge D(\rho_\Psi, \rho_\Psi) - C_{\mathrm{LO}} \int_{{\mathbb{R}}^3} \rho_\Psi(x)^{4/3}\,\mathrm{d} x, \tag{9.11}
$$

其中 $D(\rho, \rho) \coloneqq \frac{1}{2}\iint_{{\mathbb{R}}^3\times{\mathbb{R}}^3}\frac{\rho(x)\rho(y)}{\abs{x-y}}\,\mathrm{d} x\,\mathrm{d} y$，$C_{\mathrm{LO}} \le 1.64$，即可确立宏观物质的第二类稳定性。

> [!IMPORTANT] 定理 9.4（库仑物质的第二类稳定性与玻色子坍缩）
> 1. **（费米子物质稳定性）** 对任意静态核配置 $\{R_a\}_{a=1}^K \subset {\mathbb{R}}^3$ 与 $0 < Z_a \le Z_{\max}$，费米子库仑哈密顿量 (9.7) 满足热力学广延下界
>
> $$
> H_{N, K} \ge -C(Z_{\max}, q)\,(N + K). \tag{9.12}
> $$
> 2. **（带电玻色子的超广延坍缩）** 若正负电荷粒子均为有限质量动玻色子（无 Pauli 排斥），则中性 $2N$ 粒子体系基态能量违背线性下界，按 $E_0^{\mathrm{bos}}(N) \asymp -c N^{7/5}$ 发散（Dyson–Conlon–Lieb–Yau 标度律）。

**证明.** (1) 对归一化费米态 $\Psi \in \bigwedge^N L^2({\mathbb{R}}^3; {\mathbb{C}}^q)$ 依次应用定理 9.3(2) 与 (9.11)，记 $V_{\mathrm{ne}}(x) \coloneqq -\sum_{a=1}^K \frac{Z_a}{\abs{x - R_a}}$ 与 $U_{\mathrm{nn}} \coloneqq \sum_{a<b}\frac{Z_a Z_b}{\abs{R_a - R_b}}$，得

$$
\langle \Psi \vert H_{N,K} \vert \Psi \rangle
  \ge K_{\mathrm{LT}} q^{-2/3}\int \rho_\Psi^{5/3} - C_{\mathrm{LO}}\int \rho_\Psi^{4/3}
  + \int V_{\mathrm{ne}}\rho_\Psi + D(\rho_\Psi, \rho_\Psi) + U_{\mathrm{nn}}.
$$

由 Young 不等式 $\rho^{4/3} = \rho^{5/6}\rho^{1/2} \le \frac{\varepsilon}{2}\rho^{5/3} + \frac{1}{2\varepsilon}\rho$，取 $\varepsilon \coloneqq \frac{K_{\mathrm{LT}}q^{-2/3}}{C_{\mathrm{LO}}}$、$\gamma \coloneqq \frac{1}{2}K_{\mathrm{LT}}q^{-2/3} > 0$，结合 $\int \rho_\Psi = N$ 将量子能量约化为修正系数的 Thomas–Fermi 泛函（定义 9.6）：

$$
\langle \Psi \vert H_{N,K} \vert \Psi \rangle
  \ge \mathcal{E}^{\mathrm{TF}}_\gamma[\rho_\Psi; \{R_a, Z_a\}] - \frac{C_{\mathrm{LO}}^2}{2 K_{\mathrm{LT}} q^{-2/3}}\,N.
$$

调用 **Teller 不成键定理**（Thomas–Fermi 理论中分子的极小能量不低于各孤立原子极小能量之和）及单原子标度 $E^{\mathrm{TF}}_\gamma(Z_a) = -c(\gamma) Z_a^{7/3}$（见第 9.2 节与习题 9.3），得 $\mathcal{E}^{\mathrm{TF}}_\gamma[\rho_\Psi; \{R_a, Z_a\}] \ge -\sum_{a=1}^K c(\gamma) Z_a^{7/3} \ge -c(\gamma) Z_{\max}^{7/3} K$，合并即证 (9.12)。

(2) 对 $N$ 个单位负电玻色子与 $N$ 个等质量单位正电玻色子，缺乏 Pauli 排斥允许所有粒子共处于半径 $R$ 的宏观波包（密度 $n \sim N / R^3$），总动能仅需 $O(N/R^2)$；利用 Bogoliubov 对关联试探波函数引入短程等离子体屏蔽关联能（每粒子 $-c_1 n^{1/4}$），可从标度上理解 Dyson 能量上界 $E^{\mathrm{bos}}(R) \le c_0 N R^{-2} - c_1 N^{5/4} R^{-3/4}$。对 $R$ 极小化得最优坍缩尺度 $R_* \sim N^{-1/5} \to 0$ 与 量级为 $-N^{7/5}$ 的上界。再用 Conlon–Lieb–Yau 的下界 $E_0^{\mathrm{bos}}(N)\ge-CN^{7/5}$，即得所述标度。 $\blacksquare$

#### 例 9.5（氦原子屏蔽指数与第一类稳定性显式下界）

对静态核氦原子（$N = 2,\ Z = 2$），基态为空间对称的自旋单重态。丢弃排斥项 $\frac{1}{\abs{x_1-x_2}} \ge 0$ 并应用氢原子下界 $-\frac{1}{2}\Delta - \frac{Z}{\abs{x}} \ge -\frac{Z^2}{2}$，立得第一类稳定性下界 $E_0(\mathrm{He}) \ge -Z^2 = -4$ Hartree。取乘积试探态 $\phi_\zeta(x_1)\phi_\zeta(x_2)$（其中 $\phi_\zeta(x) = (\zeta^3/\pi)^{1/2}e^{-\zeta\abs{x}}$），算得动能 $\zeta^2$、核吸引 $-2Z\zeta$ 与库仑直接积分 $\frac{5}{8}\zeta$，总能量 $E(\zeta) = \zeta^2 - (2Z - \frac{5}{8})\zeta$ 在最优屏蔽指数 $\zeta_* = Z - \frac{5}{16} = \frac{27}{16} = 1.6875$ 处达到极小值 $-(27/16)^2 \approx -2.8477$ Hartree（距精确基态 $-2.9037$ Hartree 仅差 $1.9\%$）。

## 9.2 Thomas–Fermi 与 Hartree–Fock 自洽理论

本节首先建立 Thomas–Fermi（TF）凸泛函的变分理论与重原子渐近精确性，再过渡至保留完整反对称交换非局域性的 Hartree–Fock（HF）自洽场理论。

> [!NOTE] 定义 9.6（Thomas–Fermi 凸能量泛函）
> 对自旋简并度 $q = 2$ 的电子体系，记 $c_{\mathrm{TF}} \coloneqq \frac{3}{10}(3\pi^2)^{2/3} \approx 2.8712$，外势 $V(x) \coloneqq -\sum_{a=1}^K \frac{Z_a}{\abs{x - R_a}}$（$Z_{\mathrm{tot}} \coloneqq \sum_{a=1}^K Z_a$）。在容许密度集 $\mathcal{D}_{\le N}^{\mathrm{TF}} \coloneqq \{\rho \in L^1({\mathbb{R}}^3)\cap L^{5/3}({\mathbb{R}}^3) : \rho \ge 0,\ \int_{{\mathbb{R}}^3}\rho \le N\}$ 上，定义 **Thomas–Fermi 泛函**（Thomas–Fermi functional）：
>
> $$
> \mathcal{E}^{\mathrm{TF}}[\rho]
>   \coloneqq c_{\mathrm{TF}}\int_{{\mathbb{R}}^3}\rho(x)^{5/3}\,\mathrm{d} x
>   + \int_{{\mathbb{R}}^3} V(x)\rho(x)\,\mathrm{d} x + D(\rho, \rho) + U_{\mathrm{nn}}, \tag{9.13}
> $$
>
> 最小能量记为 $E^{\mathrm{TF}}(N) \coloneqq \inf_{\rho \in \mathcal{D}_{\le N}^{\mathrm{TF}}} \mathcal{E}^{\mathrm{TF}}[\rho]$。

> [!IMPORTANT] 定理 9.7（Thomas–Fermi 极小元唯一性与重原子 $Z \to \infty$ 渐近精确性）
> 1. **（严格凸性与变分方程）** $\mathcal{E}^{\mathrm{TF}}$ 在 $\mathcal{D}_{\le N}^{\mathrm{TF}}$ 上严格凸、强制且弱下半连续，存在唯一极小元 $\rho^{\mathrm{TF}}$ 及唯一化学势 $\mu \ge 0$ 满足 **Thomas–Fermi 方程**：
>
> $$
> \frac{5}{3}c_{\mathrm{TF}}\bigl(\rho^{\mathrm{TF}}(x)\bigr)^{2/3}
>     = \bigl(\Phi_{\mathrm{TF}}(x) - \mu\bigr)_+,
>     \qquad \Phi_{\mathrm{TF}} \coloneqq -V - \rho^{\mathrm{TF}} * \abs{\cdot}^{-1}, \tag{9.14}
> $$
>
>   且总电荷恒满足 $\int_{{\mathbb{R}}^3}\rho^{\mathrm{TF}} = \min(N, Z_{\mathrm{tot}})$（故 TF 理论不存在阴离子束缚态；$N \ge Z_{\mathrm{tot}}$ 时 $\mu = 0$）。
> 2. **（Lieb–Simon 渐近精确性）** 对中性原子（$N = Z$），其真实量子基态能量 $E^{\mathrm{QM}}(Z)$ 与密度 $\rho^{\mathrm{QM}}_Z$ 在 $Z \to \infty$ 极限下精确趋近 TF 理论：
>
> $$
> \lim_{Z \to \infty} \frac{E^{\mathrm{QM}}(Z)}{E^{\mathrm{TF}}(Z)} = 1,
>     \qquad E^{\mathrm{TF}}(Z) = -c_0 Z^{7/3}\quad (c_0 \approx 0.7687), \tag{9.15}
> $$
>
>   且重标密度 $Z^{-2}\rho^{\mathrm{QM}}_Z(Z^{-1/3}x)$ 在 $L^{5/3}_{\mathrm{loc}}({\mathbb{R}}^3)$ 上弱收敛于单位核电荷 TF 密度 $\rho^{\mathrm{TF}}_{Z=1}(x)$。

**证明.** (1) 因 $t \mapsto t^{5/3}$ 严格凸且由 Plancherel 定理 $D(\rho, \rho) = \frac{1}{2}\int_{{\mathbb{R}}^3}\frac{4\pi}{\abs{k}^2}\abs{\hat{\rho}(k)}^2\frac{\mathrm{d}^3 k}{(2\pi)^3} \ge 0$ 为正定凸二次型，故 $\mathcal{E}^{\mathrm{TF}}$ 严格凸且弱下半连续。将 $1/\abs{x-R_a}$ 拆为紧支 $L^{5/2}$ 奇异部与有界部，由 Hölder 不等式得 $\int V\rho \ge -\varepsilon\int \rho^{5/3} - C_\varepsilon\bigl(1 + \int\rho\bigr)$，确立 $L^{5/3}$ 强制性，遂由直接变分法得唯一极小元 $\rho_*$ 与乘子方程 (9.14)。

记 $M \coloneqq \int\rho_*$，方程 (9.14) 蕴含分布 Poisson 方程 $-\Delta\Phi_{\mathrm{TF}} = 4\pi(\sum_a Z_a\delta_{R_a} - \rho_*)$。若 $M > Z_{\mathrm{tot}}$，则当 $\abs{x} \to \infty$ 时球平均 $\bar{\Phi}_{\mathrm{TF}}(r) \sim \frac{Z_{\mathrm{tot}} - M}{r} < 0$；但在开集 $\{\Phi_{\mathrm{TF}} < 0\}$ 上 $\rho_* = 0$，故 $\Phi_{\mathrm{TF}}$ 在其中调和，在其边界上为零且在无穷远处趋零，由极大值原理该开集为空，矛盾。反之若 $M < \min(N, Z_{\mathrm{tot}})$，则必有 $\mu = 0$ ，而由牛顿球壳定理，包围所有原子核的球面上有 $\bar{\Phi}_{\mathrm{TF}}(r)\ge (Z_{\mathrm{tot}}-M)/r$。由 Jensen 不等式和 (9.14)，球平均 $\overline{\rho_*}(r)\ge c r^{-3/2}$，与可积性矛盾。因此 $M = \min(N, Z_{\mathrm{tot}})$。若 $M=Z_{\mathrm{tot}}$ 且 $\mu>0$，则 $\rho_*$ 有紧支集，远处球面上的平均势为零。因势处处非负，它在外部恒为零，调和延拓至 $\{\Phi_{\mathrm{TF}}<\mu\}$ 的无界分支后与边界值 $\mu$ 矛盾。

(2) 标度律 $E^{\mathrm{TF}}(Z) = Z^{7/3}E^{\mathrm{TF}}(1)$ 的直接推导见习题 9.3。在重原子极限下，将 ${\mathbb{R}}^3$ 按特征尺度 $Z^{-1/3}$ 剖分为边长 $\ell \ll Z^{-1/3}$ 的 Dirichlet/Neumann 小立方体，配合相干态局域化分别给出匹配半经典常数的上下界 $E^{\mathrm{QM}}(Z) = E^{\mathrm{TF}}(Z) + o(Z^{7/3})$；将外势微扰 $V \mapsto V + \lambda Z^{4/3}W(Z^{1/3}x)$ 代入同一极限并对凹函数在 $\lambda = 0$ 处应用导数收敛定理，即证重标密度的弱收敛。 $\blacksquare$

为恢复电子反对称性与化学成键，将多体试探态限定在单一 **Slater 行列式**（Slater determinant）$\Psi_{\mathrm{SD}}(z_1,\dots,z_N) \coloneqq \frac{1}{\sqrt{N!}}\det[\phi_i(z_j)]_{i,j=1}^N$（$\braket{\phi_i}{\phi_j} = \delta_{ij}$），其 1-RDM 为秩 $N$ 正交投影 $\gamma = \sum_{i=1}^N \ket{\phi_i}\bra{\phi_i}$。由 Slater–Condon 规则（习题 9.1），**Hartree–Fock（HF）泛函**完全由 $\gamma$ 决定：

$$
\mathcal{E}^{\mathrm{HF}}[\gamma]
  \coloneqq \operatorname{Tr}(h\gamma) + D(\rho_\gamma, \rho_\gamma) - K[\gamma] + U_{\mathrm{nn}}, \tag{9.16}
$$

其中 $h \coloneqq -\frac{1}{2}\Delta + V(x)$，非负的**Fock 交换能**为 $K[\gamma] \coloneqq \frac{1}{2}\sum_{\sigma,\tau=1}^2 \iint_{{\mathbb{R}}^3\times{\mathbb{R}}^3}\frac{\abs{\gamma(x,\sigma; y,\tau)}^2}{\abs{x-y}}\,\mathrm{d} x\,\mathrm{d} y$。记秩 $N$ 有限动能投影集为 $\mathcal{P}_N \coloneqq \{\gamma = \gamma^* = \gamma^2 : \operatorname{Tr}\gamma = N,\ \operatorname{Tr}(-\Delta\gamma) < \infty\}$，并将其凸包放宽为 $\mathcal{K}_N \coloneqq \{\gamma : 0 \le \gamma \le I,\ \operatorname{Tr}\gamma = N,\ \operatorname{Tr}(-\Delta\gamma) < \infty\}$。

> [!IMPORTANT] 定理 9.8（Lieb 变分原理）
> 泛函 (9.16) 在非凸投影集 $\mathcal{P}_N$ 与凸密度矩阵集 $\mathcal{K}_N$ 上的下确界严格相等：
>
> $$
> E^{\mathrm{HF}}(N) \coloneqq \inf_{\gamma \in \mathcal{P}_N} \mathcal{E}^{\mathrm{HF}}[\gamma]
>   = \inf_{\gamma \in \mathcal{K}_N} \mathcal{E}^{\mathrm{HF}}[\gamma]. \tag{9.17}
> $$
>
> 进一步，若 $\gamma_* \in \mathcal{K}_N$ 达到右端极小，则必自动有 $\gamma_* \in \mathcal{P}_N$（即纯 Slater 行列式）。

**证明.** 因 $\mathcal{P}_N \subset \mathcal{K}_N$，仅须证反向不等式与极小元的投影性。任取 $\gamma \in \mathcal{K}_N \setminus \mathcal{P}_N$。由于 $\gamma$ 是满足 $0 \le \gamma \le I$ 且 $\operatorname{Tr}\gamma = N \in {\mathbb{Z}}$ 的紧自伴算符，其位于 $(0, 1)$ 中的特征值至少有两个，记为 $\lambda_1, \lambda_2 \in (0, 1)$ 及对应标准正交特征向量 $u_1, u_2 \in H^1({\mathbb{R}}^3; {\mathbb{C}}^2)$。考察容许线段族 $\gamma_t \coloneqq \gamma + t\,\delta\gamma$（$\delta\gamma \coloneqq \ket{u_1}\bra{u_1} - \ket{u_2}\bra{u_2}$，$t \in [t_-, t_+]$，$t_- \coloneqq -\min(\lambda_1, 1-\lambda_2) < 0 < t_+ \coloneqq \min(1-\lambda_1, \lambda_2)$）。记 $f_k(x) \coloneqq \sum_\sigma\abs{u_k(x,\sigma)}^2$（$k = 1, 2$）与 $\rho_{12}(x) \coloneqq \sum_\sigma u_1(x,\sigma)\overline{u_2(x,\sigma)}$，直接展开二次项系数中的被积函数：

$$
\delta\rho(x)\delta\rho(y) - \sum_{\sigma,\tau}\abs{\delta\gamma(x,\sigma; y,\tau)}^2
  = 2\operatorname{Re}\bigl(\rho_{12}(x)\overline{\rho_{12}(y)}\bigr) - f_1(x)f_2(y) - f_2(x)f_1(y).
$$

由 ${\mathbb{C}}^2$ 上的 Cauchy–Schwarz 不等式 $\abs{\rho_{12}(x)} \le \sqrt{f_1(x)f_2(x)}$ 与均值不等式，

$$
2\operatorname{Re}\bigl(\rho_{12}(x)\overline{\rho_{12}(y)}\bigr)
  \le 2\sqrt{f_1(x)f_2(y)}\,\sqrt{f_2(x)f_1(y)}
  \le f_1(x)f_2(y) + f_2(x)f_1(y)
$$

处处成立，且因 $u_1 \perp u_2$ 排除了处处成比例的等号情形，在正测度集上严格成立。乘以正核 $\frac{1}{2\abs{x-y}}$ 积分即得 $\frac{\mathrm{d}^2}{\mathrm{d} t^2}\mathcal{E}^{\mathrm{HF}}[\gamma_t] < 0$。故 $t \mapsto \mathcal{E}^{\mathrm{HF}}[\gamma_t]$ 在 $[t_-, t_+]$ 上严格凹，最小值必仅在端点达到；从而任何极小元 $\gamma_* \in \mathcal{K}_N$ 均无分数特征值，自动落入 $\mathcal{P}_N$。对有限秩算符（在 $\mathcal{K}_N$ 中按能量范数稠密）重复移至端点有限次即可降落至 $\mathcal{P}_N$ 且不增能量，证毕 (9.17)。 $\blacksquare$

引入**Fock 算符**（Fock operator）$F_\gamma \coloneqq h + J_\gamma - K_\gamma$，其中直接与非局域交换算符为

$$
(J_\gamma\phi)(x,\sigma) \coloneqq \Bigl(\int_{{\mathbb{R}}^3}\frac{\rho_\gamma(y)}{\abs{x-y}}\,\mathrm{d} y\Bigr)\phi(x,\sigma),
  \quad
  (K_\gamma\phi)(x,\sigma) \coloneqq \sum_{\tau=1}^2 \int_{{\mathbb{R}}^3}\frac{\gamma(x,\sigma;y,\tau)}{\abs{x-y}}\phi(y,\tau)\,\mathrm{d} y. \tag{9.18}
$$

一阶驻定条件 $[F_\gamma, \gamma] = 0$ 在占据子空间酉对角化后化为**Hartree–Fock 自洽场（SCF）方程**：

$$
F_\gamma \phi_i = \varepsilon_i \phi_i \qquad (i = 1, \dots, N),
  \qquad \gamma = \sum_{i=1}^N \ket{\phi_i}\bra{\phi_i}. \tag{9.19}
$$

> [!IMPORTANT] 定理 9.9（Lieb–Simon 原子与分子 Hartree–Fock 基态存在性）
> 若总核电荷满足 $Z_{\mathrm{tot}} = \sum_{a=1}^K Z_a > N - 1$（涵盖全部电中性体系 $Z_{\mathrm{tot}} = N$ 与正离子 $Z_{\mathrm{tot}} > N$），则 $\mathcal{E}^{\mathrm{HF}}$ 在 $\mathcal{P}_N$ 上存在极小元 $\gamma_*$，满足自洽方程 (9.19) 且全部占据特征值严格为负：$\varepsilon_1 \le \dots \le \varepsilon_N < 0$。

**证明.** 放宽至 $\mathcal{K}_{\le N} \coloneqq \{\gamma : 0 \le \gamma \le I,\ \operatorname{Tr}\gamma \le N,\ \operatorname{Tr}(-\Delta\gamma) < \infty\}$ 并取极小化序列 $\{\gamma_n\}$。因正算符核的 $2\times 2$ 主子式非负给出 $\abs{\gamma(x,\sigma;y,\tau)}^2 \le \gamma(x,\sigma;x,\sigma)\gamma(y,\tau;y,\tau)$，对自旋求和即得 $D(\rho_\gamma,\rho_\gamma) - K[\gamma] \ge 0$。结合三维 Hardy 不等式有强制下界 $\mathcal{E}^{\mathrm{HF}}[\gamma_n] \ge \frac{1}{4}\operatorname{Tr}(-\Delta\gamma_n) - C N$，故 $\operatorname{Tr}(-\Delta\gamma_n)$ 一致有界。抽弱-* 收敛子列 $\gamma_n \rightharpoonup \gamma_* \in \mathcal{K}_{\le N}$，由 Rellich–Kondrachov 紧性处理局域吸引势并由 Fatou 引理处理动能与非负项 $D - K$，得 $\mathcal{E}^{\mathrm{HF}}[\gamma_*] \le \liminf \mathcal{E}^{\mathrm{HF}}[\gamma_n]$，故 $\gamma_*$ 在 $\mathcal{K}_{\le N}$ 上极小。

下证 $\operatorname{Tr}(\gamma_*) = N$。反设 $M \coloneqq \operatorname{Tr}(\gamma_*) < N$。若 $\gamma_*$ 有分数特征值 $\lambda \in (0, 1)$ 及单位特征向量 $u$，沿秩一微扰 $\gamma_* + t\ket{u}\bra{u}$（$\abs{t}$ 充分小，可取双向）因单轨道自直接与自交换严格抵消 $D(\abs{u}^2,\abs{u}^2) - K[\ket{u}\bra{u}] = 0$，能量关于 $t$ 严格线性；由极小性必有 $\langle u \vert F_{\gamma_*} \vert u \rangle = 0$，取 $t = -\lambda$ 即可消去该特征值而不增能量。结合定理 9.8，可将极小元化为整数秩 $M \le N - 1$ 的投影 $\tilde{\gamma} \in \mathcal{P}_M$。

此时净长程吸引电荷 $\alpha \coloneqq Z_{\mathrm{tot}} - M > 0$。取充分大 $R > \max_a\abs{R_a}$，在 $M + 1$ 个互不相交同心球壳 $A_j \coloneqq \{2^j R < \abs{x} < 2^{j+1} R\}$（$j = 1,\dots,M+1$）上分别取归一化球对称光滑函数 $u_j \in C_c^\infty(A_j)$（由固定径向轮廓按 $2^j R$ 伸缩）。因 $\operatorname{rank}\tilde{\gamma} = M < M + 1$，存在单位线性组合 $\psi_R = \sum_{j=1}^{M+1} c_j u_j$ 正交于 $\operatorname{ran}\tilde{\gamma}$，使 $\tilde{\gamma} + \ket{\psi_R}\bra{\psi_R} \in \mathcal{P}_{M+1} \subset \mathcal{K}_{\le N}$。利用单轨道自能抵消与 $-\langle \psi_R \vert K_{\tilde{\gamma}} \vert \psi_R \rangle \le 0$，再对各球对称壳函数 $u_j$ 应用牛顿球壳定理（$\int\frac{\abs{u_j(x)}^2}{\abs{x-R_a}}\,\mathrm{d} x = \int\frac{\abs{u_j(x)}^2}{\abs{x}}\,\mathrm{d} x$ 及 $\int\frac{\abs{u_j(x)}^2}{\abs{x-y}}\,\mathrm{d} x = \int\frac{\abs{u_j(x)}^2}{\max(\abs{x},\abs{y})}\,\mathrm{d} x \le \int\frac{\abs{u_j(x)}^2}{\abs{x}}\,\mathrm{d} x$），由各 $u_j$ 支集不相交得

$$
\mathcal{E}^{\mathrm{HF}}[\tilde{\gamma} + \ket{\psi_R}\bra{\psi_R}] - \mathcal{E}^{\mathrm{HF}}[\tilde{\gamma}]
  = \langle \psi_R \vert F_{\tilde{\gamma}} \vert \psi_R \rangle
  \le \frac{C_0}{R^2} - \frac{\alpha}{2^{M+2} R} < 0
$$

（取 $R > 2^{M+2}C_0/\alpha$），与极小性矛盾。故必有 $\operatorname{Tr}(\gamma_*) = N$，由定理 9.8 知 $\gamma_* \in \mathcal{P}_N$；最后撤去任一占据轨道 $\phi_i$ 并重复上式论证即得 $\varepsilon_i = \mathcal{E}^{\mathrm{HF}}[\gamma_*] - \mathcal{E}^{\mathrm{HF}}[\gamma_* - \ket{\phi_i}\bra{\phi_i}] < 0$。 $\blacksquare$

## 9.3 玻色–爱因斯坦凝聚（BEC）与 Bogoliubov 谱

与费米子的 Pauli 排斥相反，玻色子在低温下倾向于宏观占据同一单粒子量子态，形成**玻色–爱因斯坦凝聚**（Bose–Einstein condensation，简称 BEC）。在统计力学层面，三维理想玻色气体于 $T_c = \frac{2\pi}{m k_B}\bigl(\frac{\rho}{\zeta(3/2)}\bigr)^{2/3}$ 以下产生零动量态凝聚分数 $N_0/N = 1 - (T/T_c)^{3/2}$；而在冷原子物理中，短程排斥相互作用深刻重塑了基态能量与低能集体激发谱。

考察囚禁在外势 $V_{\mathrm{ext}}(x) \ge 0$（$V_{\mathrm{ext}}(x) \to \infty$ 当 $\abs{x} \to \infty$）中的 $N$ 个无自旋玻色子，其哈密顿量在 **Gross–Pitaevskii（GP）标度**下写作

$$
H_N^{\mathrm{GP}}
  \coloneqq \sum_{i=1}^N \Bigl(-\frac{1}{2}\Delta_i + V_{\mathrm{ext}}(x_i)\Bigr)
  + \sum_{1 \le i < j \le N} v_N(x_i - x_j),
  \qquad v_N(x) \coloneqq N^2 v(N x), \tag{9.20}
$$

其中 $v \ge 0$ 为径向对称、紧支（或快速衰减）排斥势。相对运动零能散射方程

$$
\bigl(-\Delta + v(x)\bigr)f(x) = 0 \quad ({\mathbb{R}}^3),
  \qquad \lim_{\abs{x}\to\infty} f(x) = 1 \tag{9.21}
$$

的唯一解在势支集外呈渐近 $f(x) = 1 - \frac{a}{\abs{x}}$，常数 $a \ge 0$ 称为势 $v$ 的**s 波散射长度**（s-wave scattering length）。经伸缩可见 $v_N$ 的散射长度为 $a_N = a/N$，既满足稀薄条件 $\rho a_N^3 \sim N^{-2} \to 0$，又令单粒子有效作用能 $N a_N = a$ 保持 $O(1)$。

> [!IMPORTANT] 定理 9.10（Gross–Pitaevskii 标度极限与完全凝聚）
> 在 ${\mathcal{H}}_+^{(N)} = \operatorname{Sym}^N L^2({\mathbb{R}}^3)$ 上，记 $E_0(N)$ 与 $\Psi_N$ 为 $H_N^{\mathrm{GP}}$ 的基态能量与归一化基态，定义 **Gross–Pitaevskii 能量泛函**：
>
> $$
> \mathcal{E}^{\mathrm{GP}}_a[\phi]
>   \coloneqq \int_{{\mathbb{R}}^3} \Bigl(\frac{1}{2}\abs{\nabla\phi(x)}^2 + V_{\mathrm{ext}}(x)\abs{\phi(x)}^2 + 2\pi a\abs{\phi(x)}^4\Bigr)\mathrm{d} x \tag{9.22}
> $$
>
> 及其在单位球面 $\norm{\phi}_2 = 1$ 上的唯一正极小元 $\phi^{\mathrm{GP}}$（满足 GP 方程 $(-\frac{1}{2}\Delta + V_{\mathrm{ext}} + 4\pi a\abs{\phi}^2)\phi = \mu\phi$）。由 Lieb–Seiringer–Yngvason 与 Lieb–Seiringer 的定理，在 $N \to \infty$ 极限下有：
>
> 1. **（基态能量收敛）** $\lim_{N\to\infty} \frac{E_0(N)}{N} = \mathcal{E}^{\mathrm{GP}}_a[\phi^{\mathrm{GP}}]$；
> 2. **（$100\%$ 玻色–爱因斯坦凝聚）** 归一化 1-RDM 在迹范数下收敛至秩一投影：
>
> $$
> \lim_{N\to\infty} \operatorname{Tr}\Bigl\lvert \frac{1}{N}\gamma_{\Psi_N} - \ket{\phi^{\mathrm{GP}}}\bra{\phi^{\mathrm{GP}}} \Bigr\rvert = 0. \tag{9.23}
> $$

**散射长度出现机制与能量变分结构论证.** 对 (9.21) 乘以 $f$ 在大球 $B_R$ 上分部积分，利用球面渐近 $f(R) = 1 - a/R$ 与 $\partial_r f(R) = a/R^2$，得散射长度的精确 Dirichlet 变分表示：

$$
\int_{{\mathbb{R}}^3} \bigl(\abs{\nabla f(x)}^2 + v(x)\abs{f(x)}^2\bigr)\mathrm{d} x
  = \lim_{R\to\infty} \int_{\partial B_R} f\,\frac{\partial f}{\partial r}\,\mathrm{d} S
  = 4\pi a. \tag{9.24}
$$

若直接以无关联乘积态 $\phi^{\otimes N}$ 估算能量，相互作用给出 $\frac{N}{2}\bigl(\int v\bigr)\int\abs{\phi}^4$；由于 $0 \le f \le 1$ 蕴含 $4\pi a = \int v f < \int v$，乘积态严格高估能量（硬球势更直接发散）。真实基态须在间距 $\abs{x_i - x_j} \sim O(N^{-1})$ 处嵌入短程关联洞：构造 Jastrow 试探态 $\Psi_{\mathrm{Jas}} \propto \bigl(\prod_{i=1}^N \phi(x_i)\bigr)\prod_{i < j} f_N(x_i - x_j)$（其中 $f_N(z) \coloneqq f(Nz)$ 在截断半径 $b \gg N^{-1}$ 处平滑过渡至 $1$）。在动能 $\frac{1}{2}\sum_i\abs{\nabla_i\Psi_{\mathrm{Jas}}}^2$ 中，每对 $(i,j)$ 的相对梯度提供 $\frac{1}{2}(\abs{\nabla_i f_N}^2 + \abs{\nabla_j f_N}^2) = \abs{\nabla f_N}^2$，与二体势 $v_N\abs{f_N}^2$ 合并后对 $\binom{N}{2}$ 对求和，借助 (9.24) 得

$$
\frac{N(N-1)}{2}\int_{{\mathbb{R}}^3}\bigl(\abs{\nabla f_N}^2 + v_N\abs{f_N}^2\bigr)\mathrm{d} z \int_{{\mathbb{R}}^3}\abs{\phi}^4\,\mathrm{d} x
  = 2\pi a N \int_{{\mathbb{R}}^3}\abs{\phi}^4\,\mathrm{d} x + o(N).
$$

这揭示了有效耦合 $2\pi a\int\abs{\phi}^4$ 实为“裸势能 + 短程关联动能”之重整化总和。反向能量下界由 Dyson 引理将硬核势 $v_N$ 替换为积分值恰为 $4\pi a_N$ 的较软势，代价是用去高动量部分的动能，再经相干态局域化归结至 $\mathcal{E}^{\mathrm{GP}}_a$，完全凝聚还需要控制非凝聚部分。在能量下界中加入单体有限秩扰动后考察基态能量的一阶变化，可由 GP 极小元的唯一性识别 1-RDM 的极限，进而得到 (9.23)。 $\blacksquare$

为刻画凝聚体之上的元激发谱，转至周期立方盒 $\Lambda = [0, L]^3$（体积 $V = L^3$，均匀密度 $\rho = N/V$，倒格矢 $k \in \Lambda^* \coloneqq \frac{2\pi}{L}{\mathbb{Z}}^3$）中具非负实偶 Fourier 变换 $\hat{v}(k) \ge 0$ 的弱排斥玻色气体，假定势在盒中平方可积，以保证下文能量修正项可求和。其二次量子化哈密顿量为

$$
H = \sum_{k \in \Lambda^*} \frac{\abs{k}^2}{2} a_k^* a_k
  + \frac{1}{2V} \sum_{k, p, q \in \Lambda^*} \hat{v}(q)\,a_{p+q}^* a_{k-q}^* a_k a_p. \tag{9.25}
$$

在凝聚区实施 **Bogoliubov 近似**：以经典数 $\sqrt{N_0}$ 取代 $a_0, a_0^*$，代入粒子数守恒 $N_0 = N - \sum_{k\neq 0} a_k^* a_k$ 并截断至非零动量算符的二次项。展开中来自 $\frac{\hat{v}(0)}{2V}N_0^2$ 的 $-\rho\hat{v}(0)\sum_{k\neq 0} a_k^* a_k$ 恰与两类前向散射项之和严格相消，余下交换散射项 $+\rho\sum_{k\neq 0}\hat{v}(k)a_k^* a_k$ 与 $(k, -k)$ 对激发/湮灭项，汇成**Bogoliubov 二次哈密顿量**：

$$
H_{\mathrm{Bog}}
  \coloneqq \frac{1}{2}\rho N\hat{v}(0)
  + \frac{1}{2}\sum_{k \neq 0}\Bigl[A_k(a_k^* a_k + a_{-k}^* a_{-k}) + B_k(a_k^* a_{-k}^* + a_k a_{-k})\Bigr], \tag{9.26}
$$

其中 $A_k \coloneqq \frac{\abs{k}^2}{2} + \rho\hat{v}(k) > B_k \coloneqq \rho\hat{v}(k) \ge 0$。

> [!IMPORTANT] 定理 9.11（Bogoliubov 准粒子对角化、声子色散与 Landau 超流判准）
> 1. **（辛正则对角化）** 对各 $k \neq 0$，取实偶参数 $\theta_k$ 使 $\tanh(2\theta_k) = B_k / A_k$，令 $u_k \coloneqq \cosh\theta_k$、$v_k \coloneqq \sinh\theta_k$，定义**Bogoliubov 变换** $b_k \coloneqq u_k a_k + v_k a_{-k}^*$。则 $\{b_k, b_k^*\}$ 保持玻色 CCR $[b_k, b_p^*] = \delta_{kp}$、$[b_k, b_p] = 0$，并将 (9.26) 精确对角化为
>
> $$
> H_{\mathrm{Bog}} = E_{\mathrm{Bog}} + \sum_{k \neq 0} \omega(k)\,b_k^* b_k,
>     \qquad \omega(k) \coloneqq \sqrt{\frac{\abs{k}^4}{4} + \rho\hat{v}(k)\abs{k}^2}, \tag{9.27}
> $$
>
>   其中 $E_{\mathrm{Bog}} = \frac{1}{2}\rho N\hat{v}(0) + \frac{1}{2}\sum_{k\neq 0}\bigl(\omega(k) - A_k\bigr)$。
> 2. **（声子线性色散与 Landau 超流判准）** 在热力学极限下视 $k\in{\mathbb{R}}^3$ 为连续变量，设势各向同性。若 $\hat{v} \in C^2$ 且 $\hat{v}(0) > 0$，则长波极限呈现线性声子色散 $\omega(k) = c_s\abs{k} + O(\abs{k}^3)$（声速 $c_s \coloneqq \sqrt{\rho\hat{v}(0)} > 0$），且流体相对管壁无耗散流动的**Landau 临界速度**严格为正：
>
> $$
> v_c \coloneqq \inf_{k \neq 0} \frac{\omega(k)}{\abs{k}}
>     = \inf_{k \neq 0}\sqrt{\frac{\abs{k}^2}{4} + \rho\hat{v}(k)} > 0. \tag{9.28}
> $$
>
>   当 $\rho\bigl(\hat{v}(0) - \hat{v}(k)\bigr) \le \frac{1}{4}\abs{k}^2$ 对一切 $k$ 成立时，$v_c = c_s$。

**证明.** (1) 由 $u_k = u_{-k}$、$v_k = v_{-k}$ 与 $u_k^2 - v_k^2 = 1$ 立验 $[b_k, b_p^*] = (u_k^2 - v_k^2)\delta_{kp} = \delta_{kp}$ 与 $[b_k, b_p] = (u_k v_p - v_k u_p)\delta_{k,-p} = 0$。反解 $a_k = u_k b_k - v_k b_{-k}^*$ 代入 (9.26) 并利用 $b_{-k} b_{-k}^* = b_{-k}^* b_{-k} + 1$、$u_k^2 + v_k^2 = \cosh(2\theta_k)$、$2u_k v_k = \sinh(2\theta_k)$：非对角项 $b_k^* b_{-k}^* + b_k b_{-k}$ 的系数为 $-A_k\sinh(2\theta_k) + B_k\cosh(2\theta_k) = 0$；对角项 $b_k^* b_k + b_{-k}^* b_{-k}$ 系数为 $A_k\cosh(2\theta_k) - B_k\sinh(2\theta_k) = \sqrt{A_k^2 - B_k^2} = \omega(k)$；常数项为 $A_k(\cosh(2\theta_k) - 1) - B_k\sinh(2\theta_k) = \omega(k) - A_k$。对全体 $k \neq 0$ 求和并乘以 $1/2$ 即得 (9.27)。

(2) 流体相对静止管壁以速度 $\mathbf{v}$ 运动时，在流体静止系中激发出动量为 $\mathbf{k}$、能量为 $\omega(\mathbf{k})$ 的准粒子，经伽利略变换回到管壁系后总能量改变量为 $\Delta E = \omega(\mathbf{k}) + \mathbf{k}\cdot\mathbf{v}$。当 $\abs{\mathbf{v}}<v_c$ 时这一改变量恒正，无法以产生此类激发降低能量。当 $\abs{\mathbf{v}}>v_c$ 时，由各向同性可取与流速反向的动量使 $\Delta E<0$。在等号情形，是否存在非零动量使 $\Delta E=0$ 取决于下确界是否达到。因 $\hat{v} \ge 0$ 连续且 $\hat{v}(0) > 0$，$\frac{\omega(k)}{\abs{k}} = \sqrt{\frac{\abs{k}^2}{4} + \rho\hat{v}(k)}$ 在 $k = 0$ 附近与远离 $k = 0$ 处均有正下界，即 $v_c > 0$。该式在 $\abs{k} \to 0$ 时趋于 $c_s = \sqrt{\rho\hat{v}(0)}$，而当 $\rho(\hat{v}(0) - \hat{v}(k)) \le \frac{1}{4}\abs{k}^2$ 时处处不小于 $c_s$，此时 $v_c = c_s$。 $\blacksquare$

#### 例 9.12（硬球玻色气体散射长度与理想 BEC 非超流性）

(1) 对半径 $R_0 > 0$ 的三维硬球势（$\abs{x} < R_0$ 时 $v = +\infty$，$\abs{x} > R_0$ 时 $v = 0$），(9.21) 在球外为 $r^{-2}(r^2 f')' = 0$ 附 $f(R_0) = 0,\ f(\infty) = 1$，唯一解 $f(r) = 1 - R_0/r$ 给出 $a = R_0$。硬球势本身没有有限的裸势积分。取热力学极限后，在稀薄极限 $\rho a^3\to0$ 下，以散射长度表示相互作用，得到 Lee–Huang–Yang 公式 $E/V = 2\pi a\rho^2\bigl(1 + \frac{128}{15\sqrt{\pi}}\sqrt{\rho a^3} + o(\sqrt{\rho a^3})\bigr)$。
(2) 对比理想无相互作用玻色气体（$\hat{v} \equiv 0$）：尽管 $T < T_c$ 发生 BEC，但其自由抛物色散 $\omega(k) = \abs{k}^2/2$ 导致 Landau 临界速度 $v_c = \inf_{k\neq 0}\frac{\abs{k}}{2} = 0$，故理想 BEC 不具超流性；排斥相互作用正是将二次色散撑开为线性声子锥的决定因素。

## 9.4 密度泛函理论（DFT）的严格凸对偶结构

**密度泛函理论**（density functional theory，简称 DFT）旨在将 $3N$ 维多体波函数问题严格降维至三维单体密度 $\rho(x)$。记 $N$ 电子普适内部哈密顿量为 $H_0 \coloneqq \sum_{i=1}^N (-\frac{1}{2}\Delta_i) + \sum_{1 \le i < j \le N}\frac{1}{\abs{x_i - x_j}}$，令密度空间为 $X \coloneqq L^1({\mathbb{R}}^3)\cap L^3({\mathbb{R}}^3)$，其拓扑对偶为外势空间 $X^* \coloneqq L^\infty({\mathbb{R}}^3) + L^{3/2}({\mathbb{R}}^3)$（囊括全部三维库仑势 $-Z/\abs{x}$）。对 $v \in X^*$，置 $H(v) \coloneqq H_0 + \sum_{i=1}^N v(x_i)$ 及基态能量

$$
E(v) \coloneqq \inf_{\Psi \in \mathcal{W}_N} \langle \Psi \vert H(v) \vert \Psi \rangle,
  \qquad \mathcal{W}_N \coloneqq \Bigl\{\Psi \in \bigwedge^N L^2({\mathbb{R}}^3; {\mathbb{C}}^2) : \norm{\Psi}_2 = 1,\ \nabla\Psi \in L^2\Bigr\}. \tag{9.29}
$$

若存在 $v \in X^*$ 使 $H(v)$ 的某个纯基态 $\Psi$ 满足 $\rho_\Psi = \rho$，则称 $\rho$ 为**纯态 $v$-可表示的**（记入集合 $\mathcal{V}_N$）。

> [!IMPORTANT] 定理 9.13（Hohenberg–Kohn 第一与第二定理）
> 设外势 $v_1, v_2 \in X^*$ 满足唯一延拓性质（UCP）：$H(v_1)$ 与 $H(v_2)$ 的基态波函数不在任何正测度集上恒为零。当 $v_1, v_2 \in L^p_{\mathrm{loc}}({\mathbb{R}}^3)$（$p > 2$）时此性质成立，库仑势即属此类。
>
> 1. **（HK 第一定理）** 若 $H(v_1)$ 与 $H(v_2)$ 各自存在基态 $\Psi_1, \Psi_2 \in \mathcal{W}_N$ 满足 $\rho_{\Psi_1} = \rho_{\Psi_2} \eqqcolon \rho$，则 $v_1 - v_2$ 几乎处处为常数（且 $\Psi_1, \Psi_2$ 为二者共同基态）。
> 2. **（HK 第二定理）** 在 $\mathcal{V}_N$ 上定义普适泛函 $F_{\mathrm{HK}}(\rho) \coloneqq \langle \Psi_\rho \vert H_0 \vert \Psi_\rho \rangle$（与简并基态选取无关），则对一切具基态的 $v \in X^*$，
>
> $$
> E(v) = \inf_{\rho \in \mathcal{V}_N}\left\{F_{\mathrm{HK}}(\rho) + \int_{{\mathbb{R}}^3} v(x)\rho(x)\,\mathrm{d} x\right\}. \tag{9.30}
> $$

**证明.** (1) 互换试探态应用 Rayleigh–Ritz 原理及 $\rho_{\Psi_1} = \rho_{\Psi_2} = \rho$，得

$$
\begin{aligned}
E(v_1) &\le \langle \Psi_2 \vert H(v_1) \vert \Psi_2 \rangle = E(v_2) + \int_{{\mathbb{R}}^3} (v_1 - v_2)\rho\,\mathrm{d} x, \\
  E(v_2) &\le \langle \Psi_1 \vert H(v_2) \vert \Psi_1 \rangle = E(v_1) + \int_{{\mathbb{R}}^3} (v_2 - v_1)\rho\,\mathrm{d} x.
\end{aligned}
$$

两式相加迫使两不等式同时取等，故 $\Psi_1$ 同时为 $H(v_1)$ 与 $H(v_2)$ 的基态，从而 $\bigl(\sum_{i=1}^N (v_1(x_i) - v_2(x_i)) - C\bigr)\Psi_1 = 0$ a.e.（$C \coloneqq E(v_1) - E(v_2)$）。由 UCP 知 $\Psi_1 \neq 0$ a.e.，分离坐标变量即得 $v_1(x) - v_2(x) = C/N$ a.e.。
(2) 共享密度 $\rho$ 的两简并基态满足 $\langle \Psi_1 \vert H_0 \vert \Psi_1 \rangle = E(v) - \int v\rho = \langle \Psi_2 \vert H_0 \vert \Psi_2 \rangle$，故 $F_{\mathrm{HK}}$ 良定义；对一切 $\rho' \in \mathcal{V}_N$ 有 $F_{\mathrm{HK}}(\rho') + \int v\rho' = \langle \Psi_{\rho'} \vert H(v) \vert \Psi_{\rho'} \rangle \ge E(v)$，且在 $H(v)$ 的基态密度处取等。 $\blacksquare$

#### 例 9.14（$v$-可表示性障碍的显式反例）

物理自然的**$N$-可表示密度集**为 $\mathcal{I}_N \coloneqq \{\rho \in L^1({\mathbb{R}}^3) : \rho \ge 0,\ \sqrt{\rho} \in H^1({\mathbb{R}}^3),\ \int_{{\mathbb{R}}^3}\rho = N\} \subset X$。若只考虑满足 UCP 的外势，基态密度还必须几乎处处为正。例如，取支集避开某个开球的 $N$ 个正交光滑紧支轨道，所成 Slater 行列式的密度属于 $\mathcal I_N$，却不可能是这类势的基态密度。简并也会带来困难。简并基态密度的凸组合总能由系综实现，但判断能否由纯态实现，还须考虑叠加态中的干涉项。

为消除 $\mathcal{V}_N$ 的定义域障碍并建立完整凸对偶结构（衔接卷十第 11 章），记 $\mathcal{D}_N$ 为 $N$ 费米子有限动能密度矩阵 $\Gamma = \sum_k w_k \ket{\Psi_k}\bra{\Psi_k}$（$w_k \ge 0,\ \sum w_k = 1$）构成的凸集。在 $X$ 上定义 **Levy–Lieb 纯态泛函** $F_{\mathrm{LL}}$、系综搜索泛函 $F_{\mathrm{DM}}$ 与 **Lieb 凸对偶泛函** $F_{\mathrm{L}}$（$\rho \notin \mathcal{I}_N$ 时搜索泛函取 $+\infty$）：

$$
\begin{align*}
F_{\mathrm{LL}}(\rho) &\coloneqq \inf\bigl\{\langle \Psi \vert H_0 \vert \Psi \rangle : \Psi \in \mathcal{W}_N,\ \rho_\Psi = \rho\bigr\}, \tag{9.31} \\
  F_{\mathrm{DM}}(\rho) &\coloneqq \inf\bigl\{\operatorname{Tr}(H_0 \Gamma) : \Gamma \in \mathcal{D}_N,\ \rho_\Gamma = \rho\bigr\}, \tag{9.32} \\
  F_{\mathrm{L}}(\rho) &\coloneqq \sup_{v \in X^*} \left\{E(v) - \int_{{\mathbb{R}}^3} v(x)\rho(x)\,\mathrm{d} x\right\}. \tag{9.33}
\end{align*}
$$

> [!IMPORTANT] 定理 9.15（Levy–Lieb 约束搜索与 Lieb 凸对偶定理）
> 1. **（正则性与有限性域）** $v \mapsto E(v)$ 在 $X^*$ 上凹且范数连续；$F_{\mathrm{L}}$ 在 $X$ 上凸、关于弱拓扑 $\sigma(X, X^*)$ 下半连续，且 $F_{\mathrm{L}}(\rho) < \infty \iff \rho \in \mathcal{I}_N$。
> 2. **（系综等价与凸包刻画）** 对一切 $\rho \in X$ 恒有 $F_{\mathrm{L}}(\rho) = F_{\mathrm{DM}}(\rho)$，且 $F_{\mathrm{DM}}(\rho)$ 的下确界对每个 $\rho \in \mathcal{I}_N$ 均可达到；$F_{\mathrm{L}}$ 是 $F_{\mathrm{LL}}$ 的弱下半连续凸包。
> 3. **（互逆变分与次微分刻画）** 对一切 $v \in X^*$ 成立 Fenchel–Moreau 互逆对偶
>
> $$
> E(v) = \inf_{\rho \in \mathcal{I}_N}\left\{F_{\mathrm{L}}(\rho) + \int_{{\mathbb{R}}^3} v(x)\rho(x)\,\mathrm{d} x\right\}, \tag{9.34}
> $$
>
>   且 $\rho \in \mathcal{I}_N$ 为 $v \in X^*$ 的系综基态密度当且仅当 $-v \in \partial F_{\mathrm{L}}(\rho)$。

**证明.** (1) 作为仿射泛函族 $v \mapsto \langle \Psi \vert H_0 \vert \Psi \rangle + \int v\rho_\Psi$ 的下确界，$E(v)$ 在 $X^*$ 上凹；由三维 Sobolev 嵌入与 Hoffmann–Ostenhof 不等式 $\frac{1}{2}\int_{{\mathbb{R}}^3}\abs{\nabla\sqrt{\rho_\Psi}}^2\,\mathrm{d} x \le T_\Psi$，得 $\norm{\rho_\Psi}_{L^3} = \norm{\sqrt{\rho_\Psi}}_{L^6}^2 \le C_S T_\Psi$。将 $v$ 分解为有界部分与 $L^{3/2}$ 范数小于 $1/(2C_S)$ 的部分，后者的吸引能可由动能吸收，故 $E(v)$ 在 $X^*$ 上局部下有界从而连续（$F_{\mathrm{L}}$ 的凸性、弱下半连续性与有限性域 $\mathcal{I}_N$ 的必要条件见习题 9.5，充分性由 Harriman–Lieb 的有限动能轨道构造给出）。

(2)–(3) 将 $\inf_{\Gamma \in \mathcal{D}_N}\operatorname{Tr}(H(v)\Gamma) = E(v)$ 按固定单体密度分层，得 $E(v) = \inf_{\rho \in \mathcal{I}_N}\{F_{\mathrm{DM}}(\rho) + \int v\rho\}$。置 $G \coloneqq F_{\mathrm{DM}}$，其 Legendre–Fenchel 共轭（卷十第 11 章）为 $G^*(u) = \sup_{\rho \in X}\{\int u\rho - G(\rho)\} = -E(-u)$，从而 $F_{\mathrm{L}}(\rho) = \sup_{u\in X^*}\{\int u\rho - G^*(u)\} = G^{**}(\rho)$。因 $\mathcal{D}_N$ 凸且 $\Gamma \mapsto (\operatorname{Tr}(H_0\Gamma), \rho_\Gamma)$ 线性，$F_{\mathrm{DM}}$ 为凸泛函。若 $\rho_n \to \rho$ 于 $X$ 且 $F_{\mathrm{DM}}(\rho_n) \le M$，取近极小化序列 $\Gamma_n \in \mathcal{D}_N$ 满足 $\rho_{\Gamma_n} = \rho_n$ 与 $\operatorname{Tr}(H_0\Gamma_n) \le M + 1/n$；在迹类弱-* 拓扑抽子列 $\Gamma_n \rightharpoonup \Gamma_* \ge 0$，由 $\rho_n$ 的 $L^1$ 收敛，至少有一粒子在半径 $R$ 球外的概率一致趋零。结合动能有界与局部 Rellich 紧性，可用有限秩投影一致逼近这些态，从而子列在迹范数下收敛。对有界单体观测取极限，对 $H_0$ 先作谱截断再取上确界，即得 $\rho_{\Gamma_*} = \rho$ 且 $\operatorname{Tr}(H_0\Gamma_*) \le \liminf \operatorname{Tr}(H_0\Gamma_n)$，故 $F_{\mathrm{DM}}$ 范数下半连续，由凸性亦弱下半连续。取 $\rho_n=\rho$ 与 $M=F_{\mathrm{DM}}(\rho)$ 即得下确界可达。由 Fenchel–Moreau 二次共轭定理立得 $F_{\mathrm{L}} = G^{**} = F_{\mathrm{DM}}$ 与 (9.34)。最后，$-v \in \partial F_{\mathrm{L}}(\rho) \iff \forall\,\rho',\, F_{\mathrm{L}}(\rho') + \int v\rho' \ge F_{\mathrm{L}}(\rho) + \int v\rho \iff F_{\mathrm{L}}(\rho) + \int v\rho = E(v)$，即 $\rho$ 为系综基态密度。 $\blacksquare$

实用 DFT 通过 Kohn–Sham 轨道分解将主体动能精确剥离；而在相反的强关联半经典极限 $\hbar \to 0$ 下，库仑排斥将泛函精确转化为多边缘最优传输问题。

> [!IMPORTANT] 命题 9.16（Kohn–Sham 分解与强关联 SCE-DFT 的多边缘最优传输等价）
> 1. **（Kohn–Sham 方程）** 定义无相互作用动能泛函 $T_s(\rho) \coloneqq \inf\{\operatorname{Tr}(-\frac{1}{2}\Delta\gamma) : \gamma \in \mathcal{K}_N,\ \rho_\gamma = \rho\}$ 与**交换关联泛函** $E_{\mathrm{xc}}(\rho) \coloneqq F_{\mathrm{L}}(\rho) - T_s(\rho) - D(\rho, \rho)$。设非相互作用 $v$-可表示性与泛函导数 $v_{\mathrm{xc}}[\rho] \coloneqq \frac{\delta E_{\mathrm{xc}}}{\delta \rho}$ 存在，则极小化 (9.34) 要求自洽求解 **Kohn–Sham 方程**：
>
> $$
> \left(-\frac{1}{2}\Delta + v(x) + \int_{{\mathbb{R}}^3}\frac{\rho(y)}{\abs{x-y}}\,\mathrm{d} y + v_{\mathrm{xc}}[\rho](x)\right)\phi_i(x) = \varepsilon_i\phi_i(x), \tag{9.35}
> $$
>
>   按能量从低到高填充，$\rho(x)=\sum_i n_i\abs{\phi_i(x)}^2$，其中 $0\le n_i\le1$、$\sum_i n_i=N$，费米能级简并时允许分数占据。代表性近似包括**局域密度近似**（LDA）：$E_{\mathrm{xc}}^{\mathrm{LDA}}(\rho) = \int \rho(x)\varepsilon_{\mathrm{xc}}^{\mathrm{unif}}(\rho(x))\,\mathrm{d} x$（三维均匀气 Dirac 交换密度 $\varepsilon_x^{\mathrm{unif}}(\rho) = -\frac{3}{4}(3/\pi)^{1/3}\rho^{1/3}$）与**广义梯度近似**（GGA）：$E_{\mathrm{xc}}^{\mathrm{GGA}}(\rho) = \int f(\rho, \abs{\nabla\rho})\,\mathrm{d} x$。
> 2. **（SCE-DFT 与多边缘最优传输等价）** 对 $\rho\in\mathcal I_N$，记动能带系数 $\hbar^2$ 的 Lieb 泛函为 $F_{\mathrm{L}}^\hbar(\rho)$。在强关联极限 $\hbar \to 0$ 下，
>
> $$
> \lim_{\hbar \to 0} F_{\mathrm{L}}^\hbar(\rho)
>     = V_{\mathrm{ee}}^{\mathrm{SCE}}(\rho)
>     \coloneqq \inf_{{\mathbb{P}} \in \Pi_N(\rho/N)} \int_{{\mathbb{R}}^{3N}} \sum_{1 \le i < j \le N}\frac{1}{\abs{x_i - x_j}}\,\mathrm{d}{\mathbb{P}}, \tag{9.36}
> $$
>
>   其中 $\Pi_N(\rho/N)$ 是各单边际均等于 $\frac{\rho}{N}\,\mathrm{d} x$ 的对称 $N$ 粒子概率测度集——即库仑排斥代价下的**多边缘最优传输**（multi-marginal optimal transport，衔接卷十第 16 章），其 Kantorovich 对偶最优势是 $V_{\mathrm{ee}}^{\mathrm{SCE}}$ 在 $\rho$ 处的次梯度，可微时给出泛函导数（相差常数）。
> 3. **（一维两电子精确共动映射）** 在 ${\mathbb{R}}$ 上，对正连续密度 $\rho$（$\int_{\mathbb{R}} \rho = 2$，累积分布 $F(x) \coloneqq \frac{1}{2}\int_{-\infty}^x\rho(t)\,\mathrm{d} t$）及有下界的严格凸递减势 $w(\abs{x-y})$（$w' < 0,\ w'' > 0$），(9.36) 的唯一最优传输计划支集集中在确定性**共动映射** $y = T(x) \coloneqq F^{-1}\bigl((F(x) + \tfrac{1}{2})\bmod 1\bigr)$ 的图上。

**证明.** (1) 在 $\mathcal K_N$ 上极小化 $\operatorname{Tr}(-\tfrac12\Delta\gamma)+\int v\rho_\gamma+D(\rho_\gamma,\rho_\gamma)+E_{\mathrm{xc}}(\rho_\gamma)$。沿极小元至任一容许矩阵的线段取单侧导数，知极小元也使由 (9.35) 左端算子给出的线性单体能量最小。谱变分原理即给出轨道方程与占据规则。
(2) 由动能非负，任意 $\Gamma \in \mathcal{D}_N$ 诱导的对称概率测度 ${\mathbb{P}}_\Gamma \in \Pi_N(\rho/N)$ 立即给出 $F_{\mathrm{L}}^\hbar(\rho) \ge V_{\mathrm{ee}}^{\mathrm{SCE}}(\rho)$；反向采用 Lewin 的保持边际的混合态构造。库仑最优计划的支集与碰撞对角集相距一个正距离，故在尺度 $\varepsilon$ 充分小时可用支集互不相交的局域波包作反对称化。保持原边际的正则化给出库仑能误差 $O(\varepsilon^2)$ 与动能上界 $O(\hbar^2(1+\varepsilon^{-2}))$。取 $\varepsilon=\sqrt{\hbar}$ 即得上界。
(3) 记中位数 $a \coloneqq F^{-1}(1/2)$，则 $T$ 为保测对合映射，将 $(-\infty, a)$ 单调递增映至 $(a, \infty)$。构造 Kantorovich 对偶势 $u \in C({\mathbb{R}}) \cap C^1({\mathbb{R}}\setminus\{a\})$ 使 $u'(x) = -w'(T(x)-x) > 0$（$x < a$）且 $u'(x) = w'(x - T(x)) < 0$（$x > a$），调节常项使 $u(x) + u(T(x)) = w(\abs{x - T(x)})$（对 $x < a$ 求导得 $u'(x) + u'(T(x))T'(x) - w'(T(x)-x)(T'(x)-1) \equiv 0$，故全直线成立）。检验 $g_x(y) \coloneqq u(x) + u(y) - w(\abs{x-y}) \le 0$：固定 $x < a$，在 $(a, \infty)$ 上 $g_x'(y) = w'(y - T(y)) - w'(y - x)$，由 $T$ 递增及 $w'' > 0$ 知其在 $(a, T(x))$ 正、在 $(T(x), \infty)$ 负，故在 $y = T(x)$ 处取唯一最大值 $0$；在 $(x, a)$ 上 $g_x'(y) = -w'(T(y)-y) - w'(y-x) > 0$，故 $g_x(y) < g_x(a) < 0$；对 $y < x < a$ 由对称性 $g_x(y) = g_y(x) < 0$，同理可证 $a < x < y$ 时 $g_x(y) < 0$。故 $u$ 对偶容许且在 ${\mathbb{P}}_T = (\mathrm{id}, T)_\#(\frac{\rho}{2}\,\mathrm{d} x)$ 支集上取等，证毕最优性。 $\blacksquare$

> [!WARNING] 量子多体、Hartree–Fock 与 DFT 中的四类常见误区
> 1. **混淆第一类与第二类物质稳定性**：单原子下有界仅依赖不确定性原理，对玻色子亦成立；真正阻止宏观坍缩的是与粒子数成线性比例的第二类稳定性 (9.8)，它高度依赖 Pauli 原理与 Lieb–Thirring 动能下界。
> 2. **误将受限 Hartree–Fock（RHF）用于化学键大距离离解**：对闭壳层 $\mathrm{H}_2$，RHF 强制双电子共享同一成键轨道，$R \to \infty$ 时混入 $50\%$ 离子项 $\mathrm{H}^+\mathrm{H}^- + \mathrm{H}^-\mathrm{H}^+$，在习题的 STO-3G 最小基中，大距离总能高出同基组孤立原子极限逾 $0.33$ Hartree；破缺对称 UHF 恢复同基组的离解极限却引入自旋污染 $\langle \hat{S}^2 \rangle \to 1$（习题 9.6）。
> 3. **在 GP 极限中用裸势积分替代散射长度，或将理想 BEC 混同超流体**：短程关联洞将相互作用重整化为 $4\pi a = \int v f < \int v$；同时理想玻色气体虽具 BEC，其抛物色散给出 Landau 临界速度 $v_c = 0$，绝非超流体。
> 4. **误把 Kohn–Sham 特征值等同于准粒子激发能**：除精确泛函下的最高占据轨道（$\varepsilon_{\mathrm{HOMO}} = -I$）外，Kohn–Sham 特征值仅为辅助无相互作用体系的乘子；半局域 LDA/GGA 还存在残余自相互作用误差与导数不连续性缺失。

以下自包含 Python 脚本同步完成两项核心数值实验：(a) 向量化实现 STO-3G 最小基组受限 Hartree–Fock（RHF）求解器，计算氦原子与 $\mathrm{H}_2$ 势能曲线并暴露 RHF 拉键离解失效；(b) 对一维软库仑两电子氦模型执行稀疏精确对角化，并与纯 Hartree 及仅含交换项的一维 Kohn–Sham LDA 对比总能量与密度 $L^1$ 误差。

### Python（NumPy / SciPy）：STO-3G RHF 与 1D 软库仑 Kohn–Sham LDA

```python
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import diags, eye, kron
from scipy.sparse.linalg import eigsh
from scipy.special import erf

# (a) Vectorized STO-3G RHF for He atom and H2 dissociation
A0 = np.array([0.109818, 0.405771, 2.22766])
C0 = np.array([0.444635, 0.535328, 0.154329])

def boys0(t):
    t = np.asarray(t, dtype=float)
    out = np.ones_like(t)
    m = t > 1e-10
    s = np.sqrt(t[m])
    out[m] = 0.5 * np.sqrt(np.pi) * erf(s) / s
    return out

def sto3g_integrals(centers, zetas, nuclei):
    nb = len(centers)
    pos = np.asarray(centers, dtype=float)
    aa = np.outer(np.asarray(zetas, dtype=float) ** 2, A0)
    dd = C0 * (2.0 * aa / np.pi) ** 0.75
    p = aa[:, None, :, None] + aa[None, :, None, :]
    q = aa[:, None, :, None] * aa[None, :, None, :] / p
    R2 = np.sum((pos[:, None, :] - pos[None, :, :]) ** 2, axis=-1)
    W2 = dd[:, None, :, None] * dd[None, :, None, :] * np.exp(-q * R2[:, :, None, None])
    ov = (np.pi / p) ** 1.5
    S = np.sum(W2 * ov, axis=(2, 3))
    H = np.sum(W2 * q * (3.0 - 2.0 * q * R2[:, :, None, None]) * ov, axis=(2, 3))
    Rp = (aa[:, None, :, None, None] * pos[:, None, None, None, :]
          + aa[None, :, None, :, None] * pos[None, :, None, None, :]) / p[..., None]
    for Rc, Zc in nuclei:
        Rpc2 = np.sum((Rp - np.asarray(Rc, dtype=float)) ** 2, axis=-1)
        H -= Zc * np.sum(W2 * (2.0 * np.pi / p) * boys0(p * Rpc2), axis=(2, 3))
    p9, W9, Rp9 = p.reshape(nb, nb, 9), W2.reshape(nb, nb, 9), Rp.reshape(nb, nb, 9, 3)
    ERI = np.zeros((nb, nb, nb, nb))
    for i in range(nb):
        for j in range(nb):
            for k in range(nb):
                for l in range(nb):
                    pp, qq = p9[i, j, :, None], p9[k, l, None, :]
                    Rpq2 = np.sum((Rp9[i, j, :, None, :] - Rp9[k, l, None, :, :]) ** 2, axis=-1)
                    pref = 2.0 * np.pi ** 2.5 / (pp * qq * np.sqrt(pp + qq))
                    ERI[i, j, k, l] = np.sum(
                        W9[i, j, :, None] * W9[k, l, None, :] * pref
                        * boys0(pp * qq / (pp + qq) * Rpq2)
                    )
    return S, H, ERI

def run_rhf(centers, zetas, nuclei, n_occ=1):
    S, Hcore, ERI = sto3g_integrals(centers, zetas, nuclei)
    Enn = sum(Za * Zb / np.linalg.norm(np.asarray(Ra) - np.asarray(Rb))
              for a, (Ra, Za) in enumerate(nuclei)
              for b, (Rb, Zb) in enumerate(nuclei) if a < b)
    P, E_old = np.zeros_like(S), 0.0
    for _ in range(80):
        G = np.einsum("ls,ijls->ij", P, ERI) - 0.5 * np.einsum("ls,iljs->ij", P, ERI)
        F = Hcore + G
        _, C = eigh(F, S)
        P = 2.0 * C[:, :n_occ] @ C[:, :n_occ].T
        E = 0.5 * float(np.sum(P * (Hcore + F))) + Enn
        if abs(E - E_old) < 1e-11:
            break
        E_old = E
    return E

E_he = run_rhf([[0, 0, 0]], [1.6875], [([0, 0, 0], 2.0)])
S_h, H_h, _ = sto3g_integrals([[0, 0, 0]], [1.24], [([0, 0, 0], 1.0)])
E_2H = 2.0 * float(H_h[0, 0] / S_h[0, 0])
E_eq = run_rhf([[0, 0, 0], [0, 0, 1.4]], [1.24, 1.24], [([0, 0, 0], 1.0), ([0, 0, 1.4], 1.0)])
E_far = run_rhf([[0, 0, 0], [0, 0, 8.0]], [1.24, 1.24], [([0, 0, 0], 1.0), ([0, 0, 8.0], 1.0)])
print(f"STO-3G He={E_he:.6f}, H2(1.4)={E_eq:.6f}, H2(8.0)={E_far:.6f}, 2H={E_2H:.6f}")
assert abs(E_he + 2.8078) < 1e-3 and abs(E_eq + 1.1167) < 1e-3 and E_far - E_2H > 0.30

# (b) 1D soft-Coulomb 2e atom: exact diag vs KS-LDA vs Hartree
Ng, x = 61, np.linspace(-6.0, 6.0, 61)
dx = x[1] - x[0]
T1 = diags([np.full(Ng - 1, -0.5 / dx ** 2), np.full(Ng, 1.0 / dx ** 2),
            np.full(Ng - 1, -0.5 / dx ** 2)], [-1, 0, 1], format="csc")
H1 = T1 + diags(-2.0 / np.sqrt(x * x + 1.0), 0, format="csc")
I1, (X1, X2) = eye(Ng, format="csc"), np.meshgrid(x, x, indexing="ij")
W = 1.0 / np.sqrt((X1 - X2) ** 2 + 1.0)
H2 = kron(H1, I1, format="csc") + kron(I1, H1, format="csc") + diags(W.ravel(), 0, format="csc")
ev, ec = eigsh(H2, k=1, which="SA")
E_ex, psi2 = float(ev[0]), ec[:, 0].reshape(Ng, Ng)
psi2 /= np.sqrt(np.sum(psi2 ** 2) * dx * dx)
rho_ex = 2.0 * np.sum(psi2 ** 2, axis=1) * dx

uq, wq = np.polynomial.legendre.leggauss(48)
tq = 0.5 * (uq + 1.0)
rq = np.tan(0.5 * np.pi * tq)
drq = 0.5 * np.pi / (np.cos(0.5 * np.pi * tq) ** 2) * 0.5 * wq

def lda_x_1d(rho):
    kfr = 0.5 * np.pi * np.maximum(rho, 1e-12)[:, None] * rq[None, :]
    wr = 1.0 / np.sqrt(rq[None, :] ** 2 + 1.0)
    ex_d = -2.0 * np.sum(wr * (np.sin(kfr) / (np.pi * rq[None, :])) ** 2 * drq[None, :], axis=1)
    vx = -(1.0 / np.pi) * np.sum(np.sin(2.0 * kfr) * wr / rq[None, :] * drq[None, :], axis=1)
    return ex_d, vx

def solve_ks(use_xc):
    H1d, rho = H1.toarray(), rho_ex.copy()
    for _ in range(100):
        vH = (W @ rho) * dx
        ex_d, vx = lda_x_1d(rho) if use_xc else (np.zeros_like(rho), np.zeros_like(rho))
        eps, vecs = eigh(H1d + np.diag(vH + vx))
        rho_n = 2.0 * (vecs[:, 0] ** 2) / dx
        if np.max(np.abs(rho_n - rho)) < 1e-10:
            rho = rho_n
            break
        rho = 0.5 * rho + 0.5 * rho_n
    vH = (W @ rho) * dx
    ex_d, vx = lda_x_1d(rho) if use_xc else (np.zeros_like(rho), np.zeros_like(rho))
    E = 2.0 * float(eps[0]) - 0.5 * float(np.sum(rho * vH) * dx) + float(np.sum(ex_d - rho * vx) * dx)
    return E, rho

E_lda, rho_lda = solve_ks(True)
E_har, rho_har = solve_ks(False)
err_lda = float(np.sum(np.abs(rho_lda - rho_ex)) * dx)
err_har = float(np.sum(np.abs(rho_har - rho_ex)) * dx)
print(f"1D 2e: Exact={E_ex:.5f}, KS-LDA={E_lda:.5f} (L1={err_lda:.4f}), Hartree={E_har:.5f} (L1={err_har:.4f})")
assert err_lda < 0.02 and err_har > 10.0 * err_lda and abs(E_lda - E_ex) < 0.10
```

> [!NOTE] 多维视角与跨卷贯通：凸对偶、最优传输与多体量子场论的交汇
> 1. **与卷三、卷十的分析与优化闭环**：第 9.1 节 Lieb–Thirring 动能下界建立在卷三第 12 章谱定理与 Birman–Schwinger 紧算符估计之上；第 9.4 节将密度泛函理论纳入凸分析与 Fenchel–Moreau 对偶（卷十第 11 章），把系综 $v$-可表示性精确刻画为次微分条件 $-v \in \partial F_{\mathrm{L}}(\rho)$；而强关联 SCE-DFT 极限将多电子极小化直接等价为库仑代价下的多边缘最优传输（卷十第 16 章），赋予 Kantorovich 势精确的量子有效势意义。
> 2. **通往本卷后续章节的结构桥梁**：本章零温框架下的 Fock 空间与 CAR/CCR 代数将在第 10 章量子统计力学中推广至热力学极限下的 KMS 平衡态与准局域 $C^*$-代数；而第 9.3 节的 Bogoliubov 辛对角化与自发相位破缺声子模，正是第 13–14 章量子场论与第 16 章规范场论 Higgs 机制的非相对论原型。

## 本章习题

1. **9.1** **[基础]**  设 $\{\phi_k\}_{k \ge 1}$ 为单粒子自旋轨道空间 ${\mathcal{H}}_1$ 的标准正交基，记 $N$ 费米子 Slater 行列式 $\ket{\Phi} = a_{i_1}^*\cdots a_{i_N}^*\ket{\Omega}$（$i_1 < \dots < i_N$）。利用二次量子化形式 (9.4) 与 CAR 关系 (9.3)，严格推导 **Slater–Condon 规则**：对 $\hat{O}_1 = \sum_{p,q} h_{pq} a_p^* a_q$ 与 $\hat{O}_2 = \frac{1}{2}\sum_{p,q,r,s} w_{pqrs} a_p^* a_q^* a_s a_r$（记 $\langle pq \| rs \rangle \coloneqq w_{pqrs} - w_{pqsr}$），分别计算 $\ket{\Phi}$ 与 $\ket{\Phi'}$ 在占据轨道完全相同、相差 $1$ 个轨道（$i \to a$）、相差 $2$ 个轨道（$i, j \to a, b$）及相差 $\ge 3$ 个轨道时的全部矩阵元，并验证 Hartree–Fock 能量表达式 (9.16)。
2. **9.2** **[基础]**  考虑置于三维周期立方箱 $[0, L]^3$ 中的 $N$ 个无相互作用费米子（$\hbar = m = 1$，自旋简并度 $q \ge 1$）。严格应用 Pauli 不相容原理，证明 $N \to \infty$ 时基态总动能满足渐近标度

$$
T_0(N, L) = \frac{3}{10}(6\pi^2)^{2/3} q^{-2/3} \frac{N^{5/3}}{L^2}\bigl(1 + o(1)\bigr),
$$

  求零温费米简并压 $P = -\frac{\partial T_0}{\partial V}$（$V = L^3$），并与无相互作用玻色子基态动能标度作定量对照。
3. **9.3** **[进阶]**  考察单原子（核电荷 $Z > 0$ 置于原点）的 Thomas–Fermi 泛函 (9.13)（$U_{\mathrm{nn}} = 0$）。(1) 施加伸缩变换 $\rho(x) = Z^2 \rho_1(Z^{1/3} x)$，严格证明中性原子基态能量按 $E^{\mathrm{TF}}(Z) = Z^{7/3} E^{\mathrm{TF}}(1) = -c_0 Z^{7/3}$（$c_0 > 0$）标度且特征原子半径按 $Z^{-1/3}$ 收缩；(2) 对唯一极小元施加保质量伸缩 $\rho_\lambda(x) \coloneqq \lambda^3 \rho^{\mathrm{TF}}(\lambda x)$，严格导出 Thomas–Fermi 位力定理 $2 T^{\mathrm{TF}} + V_{\mathrm{ne}}^{\mathrm{TF}} + V_{\mathrm{ee}}^{\mathrm{TF}} = 0$ 与 $E^{\mathrm{TF}} = -T^{\mathrm{TF}}$。
4. **9.4** **[进阶]**  考虑双模挤压玻色哈密顿量 $H \coloneqq \omega_1 a_1^* a_1 + \omega_2 a_2^* a_2 + g(a_1^* a_2^* + a_1 a_2)$（$\omega_1, \omega_2 > 0$，$g \in {\mathbb{R}}$，$[a_i, a_j^*] = \delta_{ij}$）。构造双模 Bogoliubov 变换 $b_1 = u a_1 + v a_2^*$、$b_2 = u a_2 + v a_1^*$（$u = \cosh\theta,\ v = \sinh\theta$）将 $H$ 对角化：证明 $H$ 具有严格正准粒子能隙的充要条件为 $\abs{g} < \sqrt{\omega_1\omega_2}$（下有界充要条件为 $\abs{g} \le \sqrt{\omega_1\omega_2}$），求准粒子频率 $\tilde{\omega}_1, \tilde{\omega}_2$、基态能量 $E_0$ 以及新真空态 $\ket{\Omega_\theta}$ 中的平均原始玻色子数 $\langle \Omega_\theta \vert a_1^* a_1 + a_2^* a_2 \vert \Omega_\theta \rangle$。
5. **9.5** **[挑战]**  仅从 Lieb 泛函的定义 (9.33)（$F_{\mathrm{L}}(\rho) = \sup_{v \in X^*}\{E(v) - \int_{{\mathbb{R}}^3} v\rho\}$，$X = L^1({\mathbb{R}}^3) \cap L^3({\mathbb{R}}^3)$）出发，不预设定理 9.15(2)，严格证明：(1) $F_{\mathrm{L}}$ 在 $X$ 上凸且关于弱拓扑 $\sigma(X, X^*)$ 下半连续；(2) 若 $\rho < 0$ 在正测度集上成立或 $\int_{{\mathbb{R}}^3}\rho \neq N$，则 $F_{\mathrm{L}}(\rho) = +\infty$；(3) 若 $F_{\mathrm{L}}(\rho) < \infty$，利用势 $v_u \coloneqq \frac{\Delta u}{2u}$（$u > 0$，$u - \delta \in C_c^\infty({\mathbb{R}}^3)$）与基态表示恒等式直接证明 $F_{\mathrm{L}}(\rho) \ge \frac{1}{2}\int_{{\mathbb{R}}^3}\abs{\nabla\sqrt{\rho}}^2\,\mathrm{d} x$，从而 $\rho \in \mathcal{I}_N$。
6. **9.6** **[编程]**  编写自包含 Python（NumPy / SciPy）程序，在 STO-3G 最小基组（$\zeta = 1.24$）下同步实现 $\mathrm{H}_2$ 分子的受限 Hartree–Fock（RHF）与破缺对称非受限 Hartree–Fock（UHF）自洽场求解器。扫描键长 $R \in [1.0, 10.0]$ Bohr，二分定位 Coulson–Fischer 分岔点 $R_{\mathrm{CF}}$，定量验证：(1) 在 $R = 10.0$ Bohr 时 RHF 能量高出双孤立氢原子极限 $2 E_{\mathrm{STO-3G}}(\mathrm{H})$ 逾 $0.33$ Hartree；(2) UHF 在 $R < R_{\mathrm{CF}}$ 时与 RHF 重合，在 $R > R_{\mathrm{CF}}$ 时自发破缺，至 $R=10.0$ Bohr 时能量接近 $2 E_{\mathrm{STO-3G}}(\mathrm{H})$（误差 $< 10^{-5}$ Hartree），同时自旋污染 $\langle \hat{S}^2 \rangle = 1 - \operatorname{Tr}(P^\alpha S P^\beta S) \to 1$。
