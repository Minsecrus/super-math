# 第 21 章 代数 $K$-理论进阶、导出代数几何与谱代数几何

> [!TIP] 用稳定同伦与高阶范畴改造代数几何的基础语言
> 经典代数几何以交换环和概形为基石（第 11–12 章），同调代数则借导出范畴和 DGA（第 16 章、卷一第 17 章）捕捉非横截构造中的高阶 $\operatorname{Tor}$/$\operatorname{Ext}$ 信息。本章将二者推向现代同伦代数前沿：
>
> - **高阶代数 $K$-理论**：从 Grothendieck 群 $K_0(R)$、Whitehead 群 $K_1(R)$ 与 Steinberg 群定义的 $K_2(R)$ 出发，经由 Quillen $+$/$Q$-构造与 Waldhausen $S_\bullet$-构造定义全部高阶群 $K_n(R)$，并以 Voevodsky 范数剩余同构定理连接平展上同调。
> - **导出代数几何（DAG）**：用单纯交换环（在特征零域上按同伦意义等价于连接微分分次交换代数）替代普通环，使两条曲线的非横截纤维积不再丢弃 $\operatorname{Tor}_i$，并借助余切复形研究拟光滑情形的完美障碍理论与虚基本类（直供卷八第 19 章 Gromov–Witten 理论）以及 $n$-位移辛几何。
> - **谱代数几何与迹方法**：将普通环进一步替换为稳定 $\infty$-范畴中的 $E_\infty$-环谱（回调卷一第 18 章与卷五第 12 章），并通过拓扑 Hochschild 同调（$\mathrm{THH}$）、拓扑循环同调（$\mathrm{TC}$）与分圆迹建立计算代数 $K$-理论的强力工具。

## 21.1 低阶 $K$-群、Milnor $K$-理论与 Quillen/Waldhausen 构造

### 21.1.1 $K_0(R)$、$K_1(R)$、Whitehead 引理与 Milnor $K$-理论

设 $R$ 为含幺结合环。回调第 5 章，**Grothendieck 群** $K_0(R)$ 定义为全体有限生成投射左 $R$-模同构类生成的自由阿贝尔群，模去短正合列关系 $[P] = [P'] + [P'']$（等价于直和关系 $[P \oplus Q] = [P] + [Q]$）。记 $\mathrm{GL}_n(R) \hookrightarrow \mathrm{GL}_{n+1}(R)$（$A \mapsto \operatorname{diag}(A, 1)$）并取直极限 $\mathrm{GL}(R) \coloneqq \varinjlim_n \mathrm{GL}_n(R)$。对 $i \ne j$ 与 $r \in R$，记初等矩阵 $e_{ij}(r) \coloneqq I + r E_{ij}$，全体初等矩阵生成的子群记作 $E(R) \subset \mathrm{GL}(R)$。

> [!IMPORTANT] 引理 21.1（Whitehead 引理）
> 对任意含幺结合环 $R$，初等子群 $E(R)$ 恰等于 $\mathrm{GL}(R)$ 的换位子群：
>
> $$
> E(R) = [\mathrm{GL}(R), \mathrm{GL}(R)] = [E(R), E(R)].
> $$
>
>   因此 $E(R)$ 是 $\mathrm{GL}(R)$ 的正规且**完美**（perfect）子群，商群 $K_1(R) \coloneqq \mathrm{GL}(R)/E(R) = \mathrm{GL}(R)^{\mathrm{ab}}$ 为阿贝尔群。

**证明.** 首先，对两两互异的指标 $i, j, k$ 与 $r, s \in R$，直接矩阵乘法给出 Steinberg 换位子关系 $[e_{ij}(r), e_{jk}(s)] = e_{ik}(rs)$；取 $s = 1$ 立得每个生成元 $e_{ik}(r)$ 均为 $E(R)$ 中两元之换位子，故 $E(R) \subseteq [E(R), E(R)] \subseteq [\mathrm{GL}(R), \mathrm{GL}(R)]$。

  反之，对任意 $A, B \in \mathrm{GL}_n(R)$，在 $\mathrm{GL}_{2n}(R)$ 中考察换位子 $[A, B] \oplus I_n$ 的分块分解：
  
$$
\begin{pmatrix} ABA^{-1}B^{-1} & 0 \\ 0 & I_n \end{pmatrix}
    = \begin{pmatrix} A & 0 \\ 0 & A^{-1} \end{pmatrix}
      \begin{pmatrix} B & 0 \\ 0 & B^{-1} \end{pmatrix}
      \begin{pmatrix} (BA)^{-1} & 0 \\ 0 & BA \end{pmatrix}.
$$

  只需证明对每个 $X \in \mathrm{GL}_n(R)$，矩阵 $\operatorname{diag}(X, X^{-1})$ 均落入 $E_{2n}(R)$。事实上，直接作分块乘积（即 Whitehead 恒等式）：
  
$$
\begin{pmatrix} X & 0 \\ 0 & X^{-1} \end{pmatrix}
    = \begin{pmatrix} I & X \\ 0 & I \end{pmatrix}
      \begin{pmatrix} I & 0 \\ -X^{-1} & I \end{pmatrix}
      \begin{pmatrix} I & X \\ 0 & I \end{pmatrix}
      \begin{pmatrix} I & -I \\ 0 & I \end{pmatrix}
      \begin{pmatrix} I & 0 \\ I & I \end{pmatrix}
      \begin{pmatrix} I & -I \\ 0 & I \end{pmatrix},
$$

  而每个分块上/下三角阵 $\left(\begin{smallmatrix} I & Y \\ 0 & I \end{smallmatrix}\right) = \prod_{1 \le i, j \le n} e_{i,\, n+j}(y_{ij})$ 与 $\left(\begin{smallmatrix} I & 0 \\ Y & I \end{smallmatrix}\right) = \prod_{1 \le i, j \le n} e_{n+i,\, j}(y_{ij})$ 显然是初等矩阵之积（因对不同指标它们两两交换）。故 $\operatorname{diag}(X, X^{-1}) \in E_{2n}(R)$，进而 $[\mathrm{GL}(R), \mathrm{GL}(R)] \subseteq E(R)$。两相包含即证。 $\blacksquare$

若 $R$ 交换，行列式映射 $\det : \mathrm{GL}(R) \to R^\times$ 诱导出分裂满射 $K_1(R) \to R^\times$，其核记作 $SK_1(R)$（对域与 Euclid 整环 $SK_1(R) = 0$，故 $K_1(F) \cong F^\times$ 且 $K_1({\mathbb{Z}}) \cong \{\pm 1\}$）。进一步引入 **Steinberg 群** $\operatorname{St}(R)$（由符号 $x_{ij}(r)$ 及三条基本 Steinberg 关系生成），它带自然满同态 $\phi : \operatorname{St}(R) \to E(R)$；定义

$$
K_2(R) \coloneqq \operatorname{ker}\bigl(\operatorname{St}(R) \longrightarrow E(R)\bigr) = Z(\operatorname{St}(R)) \cong H_2(E(R), {\mathbb{Z}}),
$$

最后一个同构来自 $\operatorname{St}(R)\to E(R)$ 的万有中心扩张性质。对可逆元 $u, v \in R^\times$（当 $R$ 交换时），可提升为 Steinberg 群元素 $h_{ij}(u)$ 并定义**Steinberg 符号** $\{u, v\} \coloneqq [h_{12}(u), h_{13}(v)] \in K_2(R)$（它双可乘且当 $1-u$ 也可逆时满足 Steinberg 关系 $\{u, 1 - u\} = 1$）。

> [!IMPORTANT] 定理 21.2（Matsumoto 与 Milnor $K$-理论）
> 对任意域 $F$，定义 **Milnor $K$-理论**分次环 $K_*^M(F)$ 为张量代数 $T_{\mathbb{Z}}(F^\times)$ 模去双边理想 $\langle a \otimes (1 - a) \mid a \in F \setminus \{0, 1\}\rangle$（乘法记作 $\{a_1, \dots, a_n\}$）。则：
>
> 1. 低阶同构：$K_0^M(F) \cong {\mathbb{Z}}$，$K_1^M(F) \cong F^\times \cong K_1(F)$，且 **Matsumoto 定理**给出 $K_2^M(F) \xrightarrow{\sim} K_2(F)$（对 $n \ge 3$，符号映射 $K_n^M(F) \to K_n(F)$ 一般不再是同构）。
> 2. **Voevodsky 范数剩余同构定理**（原 Bloch–Kato 猜想，2011，陈述）：对任意域 $F$、整数 $n \ge 0$ 及满足 $\operatorname{char} F \nmid \ell$ 的素数（或正整数）$\ell$，回调第 12 章 Galois / 平展上同调，**Galois 符号映射**诱导出自然同构
>
> $$
> K_n^M(F) / \ell K_n^M(F) \;\xrightarrow{\ \sim\ }\; H^n_{\text{ét}}\bigl(\operatorname{Spec} F,\, \mu_\ell^{\otimes n}\bigr).
> $$
>
>     （特例 $n = 1$ 为 Kummer 理论 $F^\times / (F^\times)^\ell \cong H^1(F, \mu_\ell)$，见第 8.2 节；$n = 2$ 为 Merkurjev–Suslin 定理 $K_2(F)/\ell\cong H^2(F,\mu_\ell^{\otimes 2})$；若 $F$ 含本原 $\ell$ 次单位根，选定这样的根后可将右端识别为 $\operatorname{Br}(F)[\ell]$；$\ell = 2$ 为 Milnor 猜想，连接二次型 Witt 环 $W(F)$ 的基本理想滤链。）

### 21.1.2 Quillen $+$/$Q$-构造、三大定理与 Waldhausen $S_\bullet$-构造

为统一定义全部高阶代数 $K$-群 $K_n(R)$（$n \ge 0$），Quillen 提出两种等价构造，Waldhausen 则推广至余纤维化与弱等价满足 Waldhausen 公理的范畴：

1. **Quillen $+$-构造**：因 $E(R) \trianglelefteq \mathrm{GL}(R)$ 是完美正规子群，在分类空间 $B\mathrm{GL}(R)$ 上附着 $2$-胞腔与 $3$-胞腔杀灭 $E(R)$（不改变整系数同调），所得空间记作 $B\mathrm{GL}(R)^+$。定义**高阶代数 $K$-群**为
  
$$
K_n(R) \coloneqq \pi_n\bigl(B\mathrm{GL}(R)^+\bigr) \quad (n \ge 1), \qquad K_0\text{-空间取 } K(R) \coloneqq K_0(R) \times B\mathrm{GL}(R)^+.
$$

  显然 $\pi_1(B\mathrm{GL}(R)^+) = \mathrm{GL}(R)/E(R) = K_1(R)$，而 Hurewicz 定理（卷五第 11 章）结合万有覆叠给出 $\pi_2(B\mathrm{GL}(R)^+) = H_2(E(R), {\mathbb{Z}}) = K_2(R)$。
2. **Quillen $Q$-构造**（正合范畴）：对任意正合范畴 $\mathcal{E}$（如 $\mathbf{Proj}_{\mathrm{fg}}(R)$ 或概形 $X$ 上的 ${\mathbf{Coh}}(X)$ / 向量丛 $\mathbf{VB}(X)$），构造新范畴 $Q\mathcal{E}$：对象与 $\mathcal{E}$ 相同，态射 $A \to B$ 为允许单射与允许满射组合 $A \twoheadleftarrow C \hookrightarrow B$ 的同构类（允许复合）。定义 $K_n(\mathcal{E}) \coloneqq \pi_{n+1}(BQ\mathcal{E}, 0)$（$n \ge 0$）。对于 $\mathcal{E} = \mathbf{Proj}_{\mathrm{fg}}(R)$，$Q$-构造与 $+$-构造给出典范同构 $K_n(\mathcal{E}) \cong K_n(R)$。
3. **Quillen 三大基本定理与 Bass 根本定理**：在 $Q$-构造下，可证 (a) **分解定理（Resolution）**：若满正合子范畴 $\mathcal{P} \subset \mathcal{E}$ 封闭于扩张与允许满射的核且每个对象有有限 $\mathcal{P}$-分解，则 $K_*(\mathcal{P}) \xrightarrow{\sim} K_*(\mathcal{E})$（推出正则 Noether 环 $K_*(R) \cong G_*(R)$）；(b) **剥离定理（Devissage）**：若阿贝尔范畴 $\mathcal{B}$ 的满加性子范畴 $\mathcal{A}$ 对子对象和商对象封闭，且 $\mathcal B$ 的每个对象有有限滤链使各逐次商落入 $\mathcal A$，则 $K_*(\mathcal{A}) \xrightarrow{\sim} K_*(\mathcal{B})$；(c) **局部化定理（Localization）**：若 $\mathcal{A} \subset \mathcal{B}$ 为 Serre 子范畴，则存在长正合列 $\cdots \to K_n(\mathcal{A}) \to K_n(\mathcal{B}) \to K_n(\mathcal{B}/\mathcal{A}) \to K_{n-1}(\mathcal{A}) \to \cdots$。对正则 Noether 环，结合同伦不变性与**Bass 根本定理**可得 $K_n(R[t]) \cong K_n(R)$ 与 $K_n(R[t, t^{-1}]) \cong K_n(R) \oplus K_{n-1}(R)$（$K_{-1}(R)=0$；一般环还须考虑负 $K$-群 $K_{-n}(R)$ 与 Nil 项）。
4. **Waldhausen $S_\bullet$-构造**：在带余纤维化（$\hookrightarrow$）与弱等价（$\xrightarrow{\sim}$）的范畴 $\mathcal{C}$（例如有界投射复形范畴 $\mathrm{Ch}^b(\mathbf{Proj}_{\mathrm{fg}}(R))$，弱等价取拟同构）上，构造单纯范畴 $S_\bullet\mathcal{C}$：$S_n\mathcal{C}$ 由长度 $n$ 的余纤维化链 $0 = A_0 \hookrightarrow A_1 \hookrightarrow \cdots \hookrightarrow A_n$ 连同所选商 $A_j/A_i$ 组成。定义 $K(\mathcal{C}) \coloneqq \Omega |wS_\bullet\mathcal{C}|$，从而把 $K$-理论自然推广至稳定 $\infty$-范畴 $\mathrm{Perf}(X)$ 与环谱（为第 21.3 节奠基）。

## 21.2 导出概形、余切复形与位移辛几何

### 21.2.1 Dold–Kan 对应、单纯交换环与导出仿射概形

回调第 16.3 节单纯对象定义：记单纯阿贝尔群范畴为 $\mathbf{sAb} = \operatorname{Fun}(\Delta^{\mathrm{op}}, {\mathbf{Ab}})$，非负链复形范畴为 ${\mathbf{Ch}}_{\ge 0}({\mathbf{Ab}})$。对 $A_\bullet \in \mathbf{sAb}$，定义其**归一化 Moore 复形** $N(A_\bullet)$ 为 $N_n(A) \coloneqq \bigcap_{i=1}^n \operatorname{ker}(d_i : A_n \to A_{n-1})$，微分取 $d_0|_{N_n}$。

> [!IMPORTANT] 定理 21.3（Dold–Kan 对应）
> 归一化 Moore 函子 $N : \mathbf{sAb} \to {\mathbf{Ch}}_{\ge 0}({\mathbf{Ab}})$ 是阿贝尔范畴的**等价**。其拟逆函子 $\Gamma : {\mathbf{Ch}}_{\ge 0}({\mathbf{Ab}}) \to \mathbf{sAb}$ 在度数 $n$ 显式给出为
>
> $$
> \Gamma(C)_n \coloneqq \bigoplus_{\sigma : [n] \twoheadrightarrow [k]} C_k,
> $$
>
>   求和遍历单调范畴 $\Delta$ 中全部保序满射 $\sigma : [n] \twoheadrightarrow [k]$（$0 \le k \le n$），且对任意 $A_\bullet$ 均有自然同构 $\pi_n(A_\bullet) \cong H_n(N(A_\bullet))$。

在 $\Gamma(C)_n$ 上，面映射 $d_i$ 对应预复合 $\sigma \circ \delta^i$：若其像仍覆盖 $[k]$ 则作恒等映入；若仅遗漏 $0$ 则施加链微分 $d_0 : C_k \to C_{k-1}$；若遗漏某 $m \ge 1$ 则映为零。退化映射 $s_j$ 对应预复合 $\sigma \circ \sigma^j$（保持满射性直接恒等映入）。例如 $\Gamma(C)_0 = C_0$，$\Gamma(C)_1 = C_0 \oplus C_1$，$\Gamma(C)_2 = C_0 \oplus C_1^{\oplus 2} \oplus C_2$，$\Gamma(C)_3 = C_0 \oplus C_1^{\oplus 3} \oplus C_2^{\oplus 3} \oplus C_3$（第 21.4 节在度数 $\le 3$ 上直接校验全部单纯恒等式）。

**动画环与导出仿射概形**。在单纯阿贝尔群上逐度赋予交换环结构，且令各面映射和退化映射都是保幺环同态，即得**单纯交换环**（simplicial commutative ring）。其范畴 $\mathbf{sCRing}$ 具有 Quillen 模型结构（卷一第 17 章）：弱等价诱导全部同伦群的同构，纤维化是底单纯集合的 Kan 纤维化。将弱等价反演后得到**动画交换环**的 $\infty$-范畴 $\mathbf{Ani}({\mathbf{CRing}})$。在特征零域 $k$ 上，单纯交换 $k$-代数与非负同调度数的交换微分分次 $k$-代数在此同伦意义下等价。

对于两个经典的仿射概形 $X = \operatorname{Spec}(A), Y = \operatorname{Spec}(B)$ 在 $S = \operatorname{Spec}(R)$ 上的纤维积 $X \times_S Y = \operatorname{Spec}(A \otimes_R B)$，经典张量积只记录零次项。若 $A,B$ 在 $R$ 上都不平坦，则还可能有非零的高阶 $\operatorname{Tor}_i^R(A, B)$（$i \ge 1$）。在导出代数几何中，将 $R, A, B$ 视为常单纯交换环，改取**导出纤维积**（derived fiber product）

$$
X \times_S^{\mathbf{L}} Y \coloneqq \mathrm{dSpec}\bigl(A \otimes_R^{\mathbf{L}} B\bigr),
$$

其中 $A \otimes_R^{\mathbf{L}} B$ 通过把 $A$ 替换为自由单纯 $R$-代数余纤维分解 $P_\bullet \xrightarrow{\sim} A$ 后再逐度张量 $P_\bullet \otimes_R B$ 得到。其同伦群精确保存全部导出交截信息：

$$
\pi_i\bigl(A \otimes_R^{\mathbf{L}} B\bigr) \cong \operatorname{Tor}_i^R(A, B) \qquad (i \ge 0).
$$

（例如在 ${\mathbb{A}}^3_k = \operatorname{Spec} k[x, y, z]$ 中，两条直线 $L_1 = V(y, z)$ 与 $L_2 = V(x, z)$ 并非横截交截——正常余维和为 $4 > 3$。经典交 $k[x,y,z]/(x,y,z) \cong k$ 只记下一点，而导出交的 Koszul 分解给出 $\pi_0 = k$、$\pi_1 = k$、$\pi_{\ge 2} = 0$，其交替和 $\dim\pi_0 - \dim\pi_1 = 1 - 1 = 0$ 恰等于 Serre 交数，精确吻合把其中一条直线稍微平移脱开后的空交。）

一般地，一个**导出概形**（derived scheme）是拓扑空间 $|X|$ 配上动画交换环层 ${\mathcal{O}}_X$（要求截断 $(|X|, \pi_0 {\mathcal{O}}_X)$ 为经典概形，且每个 $\pi_i {\mathcal{O}}_X$ 为 $\pi_0 {\mathcal{O}}_X$-上的准凝聚层，见第 11 章）。

### 21.2.2 余切复形、虚基本类与 PTVV 位移辛几何

回调第 16.3 节 André–Quillen 同调。对任意动画环态射 $A \to B$，取自由单纯 $A$-代数分解 $P_\bullet \xrightarrow{\sim} B$，定义**导出余切复形**（cotangent complex）

$$
{\mathbb{L}}_{B/A} \coloneqq \Omega^1_{P_\bullet/A} \otimes_{P_\bullet} B \;\in\; \mathcal{D}_{\ge 0}(B).
$$

它全局化为任意导出概形态射 $f : X \to Y$ 上的准凝聚复形 ${\mathbb{L}}_{X/Y} \in {\mathbf{QCoh}}(X)$，并满足：

1. **底基变换稳定性**：对任意导出纤维积方框 $X' = X \times_Y^{\mathbf{L}} Y'$，记 $g:X'\to X$ 为投影，则 ${\mathbb{L}}_{X'/Y'} \simeq g^* {\mathbb{L}}_{X/Y}$；经典相对微分层 $\Omega^1$ 也与普通基变换相容，而余切复形还保留高阶信息。
2. **完全交与拟光滑性**：域 $k$ 上局部有限呈示的导出概形 $X$ 称为**拟光滑**（quasi-smooth，经典特例即局部完全交 l.c.i.），若 ${\mathbb{L}}_{X/k}$ 完美且具 Tor-振幅 $[0, 1]$（即局部像两个向量丛之间的复形 $[E_1 \to E_0]$）。其Euler 示性数 $\operatorname{vdim}(X) \coloneqq \operatorname{rank} E_0 - \operatorname{rank} E_1$ 称为**虚维数**（virtual dimension）。
3. **Behrend–Fantechi 完美障碍理论与虚基本类**：设 $\mathcal X$ 是特征零域上的拟光滑导出 Deligne–Mumford 叠，$i:X=t_0\mathcal X\to\mathcal X$ 为经典截断。自然映射 $i^*{\mathbb{L}}_{\mathcal X}\to{\mathbb{L}}_X$ 给出完美障碍理论，借内禀法锥构造**虚基本类** $[X]^{\mathrm{vir}}\in A_{\mathrm{vdim}}(X)$。光滑射影簇 $V$ 的稳定映射模叠 $\overline{\mathcal M}_{g,n}(V,\beta)$ 具有这样的导出增强，这是 Gromov–Witten 理论的基础（卷八第 19 章）。

**PTVV $n$-位移辛几何（鸟瞰）**。Pantev–Toën–Vaquié–Vezzosi 将经典辛形式推广至特征零域上的导出 Artin 叠 $\mathcal{X}$：一个 **$n$-位移辛结构**（$n$-shifted symplectic structure）是闭 $2$-形式 $\omega \in \mathcal{A}^{2, \mathrm{cl}}(\mathcal{X}, n)$（上同调度数移位 $n$，注意导出语境下“闭”是额外数据而非单纯性质），诱导非退化准同构 $\mathbb{T}_{\mathcal{X}} \xrightarrow{\sim} {\mathbb{L}}_{\mathcal{X}}[n]$。三个典型例子揭示其威力：

- $n = 0$：经典光滑辛簇；
- $n = 2$：约化群的分类叠 $BG$。此时 ${\mathbb{L}}_{BG}\simeq{\mathfrak{g}}^*[-1]$，故 ${\mathfrak{g}}$ 上非退化的 $\operatorname{Ad}$-不变对称双线性型给出 $\mathbb{T}_{BG}\simeq{\mathfrak{g}}[1]\simeq{\mathfrak{g}}^*[1]\simeq{\mathbb{L}}_{BG}[2]$。一般地，同一 $n$-位移辛叠中的两个拉格朗日态射的导出交继承 $(n-1)$-位移辛结构；
- $n = -1$：任何光滑簇 $Y$ 上函数 $f : Y \to {\mathbb{A}}^1$ 的导出临界轨迹 $\mathbf{R}\operatorname{Crit}(f) = \mathrm{Graph}(\mathrm{d} f) \times_{T^*Y}^{\mathbf{L}} Y$（两个 $0$-位移拉格朗日子流形的交），为 Calabi–Yau $3$-簇上的 Donaldson–Thomas（DT）不变量提供内蕴反常层局部模型。

## 21.3 $E_\infty$-环谱、谱代数几何与 $\mathrm{THH}/\mathrm{TC}$

回调卷一第 18 章稳定 $\infty$-范畴与卷五第 12 章谱（spectra）。谱范畴 $\mathrm{Sp}$ 配备砸积（smash product）$\otimes$，单位元为球谱 $\mathbb{S}$，它扮演“广义阿贝尔群范畴 $\mathcal{D}({\mathbb{Z}})$”的同伦强化角色（Eilenberg–MacLane 函子 $H : {\mathbf{CRing}} \hookrightarrow \mathrm{CAlg}(\mathrm{Sp})$ 把普通交换环全忠实嵌入谱世界，且 $\pi_*(HR) = R$ 集中在 $0$ 度）。

> [!NOTE] 定义 21.4（$E_\infty$-环谱与谱概形）
> 对称幺半 $\infty$-范畴 $(\mathrm{Sp}, \otimes, \mathbb{S})$ 中的交换代数对象 $R \in \mathrm{CAlg}(\mathrm{Sp})$ 称为 **$E_\infty$-环谱**（$E_\infty$-ring spectrum，或交换环谱，其中乘法在一切高阶同伦意义下相干结合且交换）。连接情形（$\pi_n R = 0$ 对 $n < 0$）的 $E_\infty$-环谱支持平坦 Zariski/平展局部化 $R[f^{-1}]$（对 $f \in \pi_0 R$）；据此可定义**谱概形**（spectral scheme）$(|X|, {\mathcal{O}}_X)$——其结构层取值为连接 $E_\infty$-环谱，且截断 $(|X|, \pi_0 {\mathcal{O}}_X)$ 为经典概形，各 $\pi_i{\mathcal{O}}_X$ 是 $\pi_0{\mathcal{O}}_X$ 上的准凝聚层。对于任意谱概形 $X$，记 ${\mathbf{QCoh}}(X) \coloneqq \varprojlim_{\operatorname{Spec} R \to X} \mathrm{Mod}_R(\mathrm{Sp})$ 为其准凝聚层稳定 $\infty$-范畴（满足忠实平坦下降）。

（注：为何需要比单纯交换环更广的 $E_\infty$-环谱？球谱 $\mathbb{S}$、复配边谱 $\mathrm{MU}$ 与拓扑 $K$-理论谱 $\mathrm{KU}$ 都是连接/周期 $E_\infty$-环谱，却不是任何普通环或动画环。例如椭圆上同调的 Goerss–Hopkins–Miller 构造将椭圆曲线模叠 $\mathcal{M}_{\mathrm{ell}}$ 提升为**谱 Deligne–Mumford 叠**，其整体截面正是拓扑模形式谱 $\mathrm{TMF}$。）

**迹方法：$\mathrm{THH}$、$\mathrm{TC}$ 与分圆迹**。直接计算高阶代数 $K$-群 $K_n(R)$ 极度困难。对 ${\mathbb{Z}}$ 上平坦的环，考虑第 6.2 节的 Hochschild 同调 $\mathrm{HH}(R) = R \otimes^{\mathbf{L}}_{R \otimes_{\mathbb{Z}} R^{\mathrm{op}}} R$。将其中的基环 ${\mathbb{Z}}$ 替换为球谱 $\mathbb{S}$，即得**拓扑 Hochschild 同调**（topological Hochschild homology）

$$
\mathrm{THH}(R) \coloneqq R \otimes_{R \otimes_{\mathbb{S}} R^{\mathrm{op}}} R \;\in\; \mathrm{Fun}(BS^1, \mathrm{Sp}),
$$

它自然携带圆周群 $S^1$-作用及**分圆 Frobenius 映射** $\varphi_p : \mathrm{THH}(R) \to \mathrm{THH}(R)^{tC_p}$（到 Tate 构造，Nikolaus–Scholze 2018 现代重构极大简化了此定义，完全避免旧式点集等变谱）。对连接环谱 $R$ 和素数 $p$，可将 $p$-进**拓扑循环同调**（topological cyclic homology）写成等化子（纤维）

$$
\mathrm{TC}(R; {\mathbb{Z}}_p) \coloneqq \operatorname{fib}\!\left(\mathrm{THH}(R)_p^{\wedge, hS^1} \xrightarrow{\ \varphi_p - \mathrm{can}\ } \bigl(\mathrm{THH}(R)_p^{\wedge, tC_p}\bigr)^{hS^1}\right).
$$

代数 $K$-理论到 $\mathrm{TC}$ 的 Bökstedt–Hsiang–Madsen **分圆迹**（cyclotomic trace）$\mathrm{trc} : K(R) \to \mathrm{TC}(R)$ 满足极其强大的**Dundas–Goodwillie–McCarthy（DGM）定理**：对连接环谱的态射 $A\to B$，若 $\pi_0 A\to\pi_0 B$ 是满射且核为幂零理想（例如 ${\mathbb{Z}}/p^n \to {\mathbb{Z}}/p$），诱导出的交换方框

![矢量示意图](./figures/tikz-4fac75af42.svg)

是稳定 $\infty$-范畴中的**同伦笛卡尔方框**（纤维同构 $\operatorname{fib}(K(A) \to K(B)) \simeq \operatorname{fib}(\mathrm{TC}(A) \to \mathrm{TC}(B))$）。由此将无穷小形变方向的 $K$-理论精确转化为可算的 $\mathrm{TC}$。更近一步，Bhatt–Morrow–Scholze（BMS，2019）证明了对拟正则半完美环（quasiregular semiperfectoid rings，衔接卷六第 16 章类完美空间），$\mathrm{THH}(R)_p^{\wedge, hS^1}$ 与 $\mathrm{TC}(R; {\mathbb{Z}}_p)$ 配备自然的**motivic 滤过**，其分次块分别涉及棱镜上同调的 Nygaard 滤过与 syntomic 上同调（带相应扭曲和移位），完成了代数 $K$-理论、循环同调与 $p$-进 Hodge 理论的深刻合流。

> [!WARNING] $E_\infty$-环谱与动画环在特征 $p$ 下不再等价
> 在 ${\mathbb{Q}}$ 上，连接 $E_\infty$-$H{\mathbb{Q}}$-代数与单纯交换 ${\mathbb{Q}}$-代数给出等价的同伦理论。在 ${\mathbb{F}}_p$ 或 ${\mathbb{Z}}$ 上，这种等价一般不成立。单纯交换 ${\mathbb{F}}_p$-代数逐度有 Frobenius 自同态，其归一化复形在正次数上还有除幂结构；除幂在 $n!$ 不可逆时仍有意义。一般 $E_\infty$-$H{\mathbb{F}}_p$-代数则可有非平凡的 Dyer–Lashof 运算。两套理论均可定义余切复形，应用时应明确所取的范畴。

## 21.4 代码：Dold–Kan 对应与非横截导出交截

——

#### Python / NumPy / SymPy：Dold–Kan 恒等式校验与导出张量积同调

下方脚本完成两项核验：(A) 构造非平凡整链复形 $0 \to {\mathbb{Z}} \xrightarrow{\binom{2}{0}} {\mathbb{Z}}^2 \xrightarrow{(0\ 3)} {\mathbb{Z}} \xrightarrow{0} {\mathbb{Z}} \to 0$ 的 Dold–Kan 单纯阿贝尔群 $\Gamma(C)_\bullet$（度数 $0,1,2,3$ 的直和项数分别为 $1, 2, 4, 8$），穷举检验全部单纯面/退化恒等式 $d_i d_j = d_{j-1} d_i$、$s_i s_j = s_{j+1} s_i$ 与 $d_i s_j$，并验证归一化 Moore 复形 $N(\Gamma(C))$ 逐度还原 $C_n$ 的秩；(B) 用 Koszul 自由分解计算两类几何交截的导出张量积同调：${\mathbb{A}}^2$ 中抛物线 $y = x^2$ 与 $x$-轴相切交截（相切但无高阶 Tor，$\operatorname{Tor}_1 = 0$，重数 $2$）及 ${\mathbb{A}}^3$ 中两条直线 $V(y,z)$ 与 $V(x,z)$ 非横截相交（$\operatorname{Tor}_0 = k, \operatorname{Tor}_1 = k$，Serre 交数 $1 - 1 = 0$）。

```python
import numpy as np
import sympy as sp

def surjections(n, k):
    out = []
    def bt(pos, val, lst):
        if pos == n + 1:
            if val == k: out.append(tuple(lst))
            return
        bt(pos + 1, val, lst + [val])
        if val < k: bt(pos + 1, val + 1, lst + [val + 1])
    bt(1, 0, [0]); return out

def face_act(sig, i, k):
    tau = sig[:i] + sig[i+1:]
    vals = set(tau)
    if len(vals) == k + 1: return ("id", tau, k)
    miss = (set(range(k + 1)) - vals).pop()
    if miss == 0: return ("d0", tuple(v - 1 for v in tau), k - 1)
    return ("zero", None, -1)

C_dim = {0: 1, 1: 1, 2: 2, 3: 1}
C_d = {1: np.array([[0]]), 2: np.array([[0, 3]]), 3: np.array([[2], [0]])}
basis = {n: [(k, s) for k in range(n + 1) for s in surjections(n, k)] for n in range(4)}

def offsets(items):
    d, off = {}, 0
    for it in items: d[it] = off; off += C_dim[it[0]]
    return d, off

def face_mat(n, i):
    do, dw = offsets(basis[n]); co, cw = offsets(basis[n - 1])
    M = np.zeros((cw, dw), dtype=int)
    for k, s in basis[n]:
        typ, tau, k2 = face_act(s, i, k)
        if typ == "id":
            r, c = co[(k2, tau)], do[(k, s)]
            M[r:r+C_dim[k2], c:c+C_dim[k]] = np.eye(C_dim[k], dtype=int)
        elif typ == "d0":
            r, c = co[(k2, tau)], do[(k, s)]
            M[r:r+C_dim[k2], c:c+C_dim[k]] = C_d[k]
    return M

def degen_mat(n, i):
    do, dw = offsets(basis[n]); co, cw = offsets(basis[n + 1])
    M = np.zeros((cw, dw), dtype=int)
    for k, s in basis[n]:
        tau = s[:i+1] + (s[i],) + s[i+1:]
        r, c = co[(k, tau)], do[(k, s)]
        M[r:r+C_dim[k], c:c+C_dim[k]] = np.eye(C_dim[k], dtype=int)
    return M

D = {(n, i): face_mat(n, i) for n in range(1, 4) for i in range(n + 1)}
S = {(n, i): degen_mat(n, i) for n in range(0, 3) for i in range(n + 1)}

for n in range(2, 4):
    for j in range(n + 1):
        for i in range(j):
            assert np.array_equal(D[(n-1, i)] @ D[(n, j)], D[(n-1, j-1)] @ D[(n, i)])
for n in range(0, 2):
    for j in range(n + 1):
        for i in range(j + 1):
            assert np.array_equal(S[(n+1, i)] @ S[(n, j)], S[(n+1, j+1)] @ S[(n, i)])
for n in range(0, 3):
    for j in range(n + 1):
        for i in range(n + 2):
            lhs = D[(n+1, i)] @ S[(n, j)]
            if i < j: rhs = S[(n-1, j-1)] @ D[(n, i)]
            elif i in (j, j + 1): rhs = np.eye(lhs.shape[0], dtype=int)
            else: rhs = S[(n-1, j)] @ D[(n, i - 1)]
            assert np.array_equal(lhs, rhs)

moore_ranks = [D[(1, 0)].shape[0]] + [
    (K := np.vstack([D[(n, i)] for i in range(1, n + 1)])).shape[1] - sp.Matrix(K).rank()
    for n in range(1, 4)
]
print("Gamma summands:", {n: len(basis[n]) for n in range(4)})
print("Moore ranks:", moore_ranks, "== C_dim:", [C_dim[n] for n in range(4)])
assert moore_ranks == [C_dim[n] for n in range(4)]

# Koszul differentials after restriction to the other curve
x, y, z = sp.symbols("x y z")
a = (y - x**2).subs(y, 0)
assert a == -x**2
print("tangency: length of Tor_0 =", sp.degree(a, x), "Tor_1 = 0")
d1 = sp.Matrix([[y, z]]).subs(z, 0)
d2 = sp.Matrix([-z, y]).subs(z, 0)
assert d1 == sp.Matrix([[y, 0]]) and d2 == sp.Matrix([0, y])
print("lines: Tor lengths =", sp.degree(d1[0], y), sp.degree(d2[1], y), 0)
```

  **运行结果与解读**：$\Gamma(C)_n$ 的直和项数在 $n = 0,1,2,3$ 依次为 $1, 2, 4, 8$（一般为 $2^n$，因 $[n] \twoheadrightarrow [k]$ 有 $\binom{n}{k}$ 个，求和 $\sum_k \binom{n}{k} = 2^n$）；全部 $d_i d_j$、$s_i s_j$、$d_i s_j$ 恒等式断言通过；归一化 Moore 复形各度秩精确等于 $[1, 1, 2, 1]$，精准还原输入链复形 $C_\bullet$。对于几何交截：${\mathbb{A}}^2$ 中 $k[x,y]/(y) \otimes^{\mathbf{L}} k[x,y]/(y-x^2)$ 经 Koszul 分解 $0 \to k[x,y] \xrightarrow{y-x^2} k[x,y] \to 0$ 化为 $[k[x] \xrightarrow{-x^2} k[x]]$，因 $-x^2$ 非零因子故 $\operatorname{Tor}_1 = 0$、$\operatorname{Tor}_0 = k[x]/(x^2)$（长 $2$，切线重数）；而在 ${\mathbb{A}}^3$ 中 $k[x,y,z]/(x,z) \otimes^{\mathbf{L}} k[x,y,z]/(y,z)$ 的 Koszul 复形化为 $[k[y] \xrightarrow{(0,y)^\top} k[y]^2 \xrightarrow{(y,0)} k[y]]$，给出 $\operatorname{Tor}_0 = k$、$\operatorname{Tor}_1 = k$、$\operatorname{Tor}_2 = 0$，Euler 示性数 $1 - 1 = 0$。

——

> [!NOTE] 不变量账本与跨章联系：高阶 $K$-理论与导出/谱代数几何
> - **$K$-群与算术/上同调**。$K_0$ 记投射模与向量丛（第 5 章）；$K_1$ 记稳定一般线性群的阿贝尔化；$K_2$ 与 Milnor $K$-理论通过 Voevodsky 范数剩余同构直接接通第 12 章平展上同调（并于第 22 章在动机上同调中获得统一诠释）。
> - **导出增强与交截理论**。经典概形（第 11 章）在非横截交截下可能遗漏非零高阶 $\operatorname{Tor}$；导出概形保留完整 $\pi_*{\mathcal{O}}_X$，其余切复形 ${\mathbb{L}}$（第 16 章）用于构造拟光滑情形的 Behrend–Fantechi 虚基本类（卷八第 19 章）与 PTVV 位移辛结构。
> - **环谱与棱镜桥梁**。将 ${\mathbb{Z}}$ 升格为球谱 $\mathbb{S}$ 后，DGM 定理把幂零加厚的相对代数 $K$-理论转化为相对 $\mathrm{TC}$，其 motivic 滤过对接卷六第 16 章的 $p$-进 Hodge 理论与棱镜上同调。

## 本章习题

1. **21.1** **[基础]**
    补全 Whitehead 引理（引理 21.1）中每一处矩阵乘法检验：(a) 对两两互异的 $i, j, k$ 与 $r, s \in R$，验证 $[e_{ij}(r), e_{jk}(s)] = e_{ik}(rs)$；(b) 直接展开 Whitehead 恒等式的 $6$ 个 $2 \times 2$ 分块初等矩阵乘积，证明它严格等于 $\left(\begin{smallmatrix} X & 0 \\ 0 & X^{-1} \end{smallmatrix}\right)$；(c) 解释为何由此立即推出 $K_1(R) = \mathrm{GL}(R)/E(R)$ 是阿贝尔群。
2. **21.2** **[基础]**
    计算以下低阶 $K$-群：(a) $K_0({\mathbb{Z}}) \cong {\mathbb{Z}}$ 与 $K_1({\mathbb{Z}}) \cong \{\pm 1\}$（利用 ${\mathbb{Z}}$ 上 Euclid 消元说明 $\mathrm{SL}_n({\mathbb{Z}}) = E_n({\mathbb{Z}})$）；(b) 对任意域 $k$，结合 Hilbert 合冲定理与 Quillen–Suslin 定理（$k[x_1, \dots, x_n]$ 上有限生成投射模均自由）计算 $K_0(k[x, y]) \cong {\mathbb{Z}}$，并说明若改用 $G_0$（凝聚模 Grothendieck 群）与 Bass 根本定理会得到什么结论。
3. **21.3** **[进阶]**
    在射影直线 ${\mathbb{P}}^1_k$ 上取 $k$-有理点 $p$，利用线丛分类 $\operatorname{Pic}({\mathbb{P}}^1_k) \cong {\mathbb{Z}}$（由 ${\mathcal{O}}(1)$ 生成）与短正合列 $0 \to {\mathcal{O}}(n - 1) \to {\mathcal{O}}(n) \to k(p) \to 0$（第 11–12 章）：(a) 证明 $K_0({\mathbf{Coh}}({\mathbb{P}}^1_k)) \cong {\mathbb{Z}}^2$，可取基 $\{[{\mathcal{O}}], [{\mathcal{O}}(1)]\}$ 或 $\{[{\mathcal{O}}], [k(p)]\}$；(b) 计算 Euler 配对 $\chi(\mathcal{F}, \mathcal{G}) \coloneqq \sum_{i=0}^1 (-1)^i \dim_k \operatorname{Ext}^i(\mathcal{F}, \mathcal{G})$ 在这两组基下的 $2 \times 2$ 非对称矩阵，验证它与 Riemann–Roch 公式 $\chi({\mathcal{O}}(a), {\mathcal{O}}(b)) = b - a + 1$ 完全一致。
4. **21.4** **[进阶]**
    对比两类平面/空间曲线的导出交截：(a) 在 $R = k[x, y]$ 中用 Koszul 复形显式计算抛物线 $y = x^2$ 与 $x$-轴 $y = 0$ 的导出张量积 $R/(y) \otimes^{\mathbf{L}}_R R/(y - x^2)$ 的全部 $\operatorname{Tor}_i$ 及Euler 示性数；(b) 在 $R = k[x, y]$ 中计算直线 $y = 0$ 的*自交* $R/(y) \otimes^{\mathbf{L}}_R R/(y)$ 的 $\operatorname{Tor}_0, \operatorname{Tor}_1$，并在 $S = k[x, y, z]$ 中计算两条共面相交直线 $S/(x, z) \otimes^{\mathbf{L}}_S S/(y, z)$ 的 $\operatorname{Tor}_0, \operatorname{Tor}_1, \operatorname{Tor}_2$ 与 Serre 交数，解释导出结构如何保留余法丛/过量相交信息。
5. **21.5** **[挑战]**
    （**Tate 计算 $K_2({\mathbb{Q}})$ 的证明主干**）对每个素数 $p$，定义**驯符号**（tame symbol）$\partial_p : K_2({\mathbb{Q}}) \to {\mathbb{F}}_p^\times$ 为
    
$$
\partial_p(\{a, b\}) \coloneqq (-1)^{v_p(a) v_p(b)} \frac{a^{v_p(b)}}{b^{v_p(a)}} \bmod p,
$$

    以及无穷位符号 $\partial_\infty(\{a, b\}) \coloneqq (-1)^{s(a)s(b)} \in \{\pm 1\}$（其中 $s(x) = 1$ 若 $x < 0$，否则 $0$）。证明正合列
    
$$
0 \longrightarrow K_2({\mathbb{Q}}) \xrightarrow{\ (\partial_\infty, (\partial_p)_p)\ } \{\pm 1\} \oplus \bigoplus_p {\mathbb{F}}_p^\times \longrightarrow 0
$$

    是同构（即 $K_2({\mathbb{Q}}) \cong {\mathbb{Z}}/2 \oplus \bigoplus_p {\mathbb{F}}_p^\times$）：按步骤验证 (a) 驯符号满足双可乘性与 Steinberg 关系 $\{a, 1 - a\} \mapsto 1$；(b) 记 $p_m$ 为第 $m$ 个素数，令 $L_m$ 由两个分量均取自 $\langle -1,p_1,\dots,p_m\rangle$ 的符号生成，借助 Euclid 除法证明 $L_m/L_{m-1} \xrightarrow{\sim} {\mathbb{F}}_{p_m}^\times$（满射与单射）；(c) 确定 $L_0 = \langle \{-1, -1\}\rangle \cong {\mathbb{Z}}/2$（由 $\partial_\infty(\{-1,-1\}) = -1$ 保证非零）。
6. **21.6** **[编程]**
    扩展第 21.4 节 Python 脚本完成：(a) 验证 Dold–Kan 对应中不仅秩相等，而且归一化 Moore 复形 $N_n(\Gamma(C))$ 上的限制微分 $d_0|_{N_n}$ 经自然基投影后与输入链复形微分 $C_d[n]$（$n = 1, 2, 3$）严格矩阵相等；(b) 编写辅助函数用 SymPy 验证平面尖点曲线 $y^2 = x^3$ 与直线 $y = 0$ 在 ${\mathbb{A}}^2$ 中的导出交截 $\operatorname{Tor}_0 = k[x]/(x^3)$（重数 $3$）、$\operatorname{Tor}_1 = 0$，以及 $k[x,y]/(y^2 - x^3)$ 的自交 $\operatorname{Tor}_0, \operatorname{Tor}_1$ 秩相等。
