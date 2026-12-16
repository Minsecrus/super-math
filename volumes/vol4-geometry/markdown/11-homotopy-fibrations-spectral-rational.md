# 第 11 章 高阶同伦群、纤维化、谱序列与有理同伦论

> [!TIP] 从圆周到高维球面：同伦纠缠、纤维拆分与有理线性化
> 基本群能刻画 $S^1$、$T^2$ 与 ${\mathbb{RP}}^n$ 的一维回路，却无法分辨单连通空间的高维拓扑结构。若用高维球面 $S^n$ 替代圆周作为探针，便得到高阶同伦群 $\pi_n(X,x_0)$。四大试水标本立刻呈现出截然不同的图景：$S^1$ 与 $T^2$ 的万有覆叠皆可缩，因而高阶同伦群全部为零（与 $H_2(T^2;{\mathbb{Z}})\cong{\mathbb{Z}}$ 形成鲜明反差）；${\mathbb{RP}}^n$ 经双叶覆叠 $S^n\to{\mathbb{RP}}^n$ 与 $S^n$ 共享全部 $k\ge 2$ 阶同伦群；而在最简单的单连通曲面 $S^2$ 上，其高维同调全为零，却因 Hopf 纤维化 $S^1\to S^3\to S^2$ 而具有 $\pi_3(S^2)\cong{\mathbb{Z}}$——高维球面能以非平凡方式映射到低维球面。本章先建立高阶同伦群、Serre 纤维化长正合列、Whitehead 与 Hurewicz 定理；再以 Eilenberg–MacLane 空间与 Serre 谱序列将纤维化的上同调环系统化；最后借 Sullivan 极小模型将有理同伦类型完整翻译为交换微分分次代数，直接读出球面与复射影空间的有理同伦群。

## 11.1 高阶同伦群、Serre 纤维化、Hurewicz 与 Whitehead 定理

> [!NOTE] 定义 11.1（绝对与相对高阶同伦群）
> 记单位 $n$-立方体 $I^n=[0,1]^n$ 及其边界 $\partial I^n$。将 $I^{n-1}$ 视作面 $s_n=0$，记其余各面之并为 $J^{n-1}=\overline{\partial I^n\setminus I^{n-1}}$。
>
> 1. 对带基点空间 $(X,x_0)$ 与 $n\ge 1$，定义第 $n$ **同伦群** $\pi_n(X,x_0)$ 为连续映射对 $f:(I^n,\partial I^n)\to(X,x_0)$ 在保持 $\partial I^n\mapsto x_0$ 的同伦下的等价类集合；等价地，压扁 $\partial I^n$ 得 $\pi_n(X,x_0)=[(S^n,s_0),(X,x_0)]_*$。当 $n=0$ 时，$\pi_0(X,x_0)$ 为道路连通分支的带基点集。群加法定义为沿第一坐标拼接：
>
> $$
> (f+g)(s_1,\dots,s_n)=
>     \begin{cases}
>       f(2s_1,s_2,\dots,s_n), & s_1\in[0,\tfrac{1}{2}],\\
>       g(2s_1-1,s_2,\dots,s_n), & s_1\in[\tfrac{1}{2},1].
>     \end{cases} \tag{11.1}
> $$
>
>   在球面视角下，$f+g$ 恰为压扁赤道映射 $c:S^n\to S^n\vee S^n$ 与 $f\vee g:S^n\vee S^n\to X$ 的复合。
> 2. 对带基点空间对 $(X,A,x_0)$（$x_0\in A\subseteq X$）与 $n\ge 1$，定义**相对同伦群** $\pi_n(X,A,x_0)$ 为映射三元组 $(I^n,\partial I^n,J^{n-1})\to(X,A,x_0)$（等价地 $(D^n,S^{n-1},s_0)\to(X,A,x_0)$）在同类型同伦下的等价类集合。沿 $s_1$ 拼接使 $\pi_n(X,A,x_0)$ 在 $n\ge 2$ 时成群、$n\ge 3$ 时为阿贝尔群（$s_n$ 受限故少一自由坐标）。

在相对同伦群中，元素 $[f]\in\pi_n(X,A,x_0)$ 为零当且仅当满足**压缩判准**：$f:(D^n,S^{n-1},s_0)\to(X,A,x_0)$ 相对 $S^{n-1}$ 同伦于像落入 $A$ 中的映射（将 $D^n\times\{0\}$ 经 $D^n\times I$ 扫过至 $D^n\times\{1\}\cup S^{n-1}\times I$ 即得证）。若对一切 $i\le n$ 均有 $\pi_i(X,x_0)=0$（或对所有 $x_0\in A$ 有 $\pi_i(X,A,x_0)=0$，且 $X$ 的每个道路分支都与 $A$ 相交），则称 $X$（或 $(X,A)$）是**$n$-连通的**。

> [!IMPORTANT] 定理 11.2（Eckmann–Hilton 论证与高阶同伦群阿贝尔性）
> 对任意带基点空间 $(X,x_0)$ 与一切 $n\ge 2$，同伦群 $\pi_n(X,x_0)$ 是阿贝尔群。进一步：
>
> 1. 任意道路 $\gamma:I\to X$（从 $x_0$ 到 $x_1$）诱导群同构 $\beta_\gamma:\pi_n(X,x_1)\xrightarrow{\sim}\pi_n(X,x_0)$，特别地 $\pi_1(X,x_0)$ 以自同构作用在 $\pi_n(X,x_0)$ 上，使之成为 ${\mathbb{Z}}[\pi_1(X,x_0)]$-模。
> 2. 覆叠投影 $p:(\tilde X,\tilde x_0)\to(X,x_0)$ 对一切 $n\ge 2$ 诱导群同构 $p_*:\pi_n(\tilde X,\tilde x_0)\xrightarrow{\sim}\pi_n(X,x_0)$。

**证明.** 设 $n\ge 2$。除沿 $s_1$ 拼接的运算 $+_1$（式 (11.1)）外，沿 $s_2$ 拼接定义第二二元运算 $+_2$，常值映射 $e(s)\equiv x_0$ 同为两者的双侧单位元。将正方形 $[0,1]^2$（前两坐标）等分为四个象限，直接核对逐点定义即得互换律 $(f+_1 g)+_2(h+_1 k)=(f+_2 h)+_1(g+_2 k)$。由此直接调用卷一·第 18 章（定理 18.2）的 Eckmann–Hilton 论证，立知 $+_1$ 与 $+_2$ 重合并满足交换律，故 $\pi_n(X,x_0)$ 为阿贝尔群。（几何上，这等价于将 $f,g$ 的支集缩入 $I^n$ 中两个不相交小立方体，借第二坐标绕行互换位置后再扩张。）

(1) 将 $f:(I^n,\partial I^n)\to(X,x_1)$ 缩入同心小立方体，在内外立方体之间的径向壳层填入 $\gamma$，得 $\gamma\cdot f:(I^n,\partial I^n)\to(X,x_0)$。沿 $s_1$ 切除中间对称带易验证 $\gamma\cdot(f+g)\simeq\gamma\cdot f+\gamma\cdot g$，且 $(\gamma\eta)\cdot f\simeq\gamma\cdot(\eta\cdot f)$，$1\cdot f\simeq f$，故 $\beta_\gamma$ 为同构。

(2) 当 $n\ge 2$ 时 $S^n$ 单连通，由第 9 章覆叠提升判准，每个映射 $(S^n,s_0)\to(X,x_0)$ 唯一提升到 $(\tilde X,\tilde x_0)$，故 $p_*$ 满射；同伦 $S^n\times I\to X$ 亦由覆叠同伦提升性质唯一提升且保持边界不动，故 $p_*$ 单射。 $\blacksquare$

由定理 11.2(2)，因万有覆叠 ${\mathbb{R}}\to S^1$、${\mathbb{R}}^m\to T^m$ 皆可缩，立得 $\pi_n(S^1)=\pi_n(T^m)=0$（$\forall n\ge 2$）；而双叶覆叠 $S^m\to{\mathbb{RP}}^m$ 给出 $\pi_n({\mathbb{RP}}^m)\cong\pi_n(S^m)$（$\forall n\ge 2$）。此外，对任意乘积空间有自然同构 $\pi_n(\prod_\alpha X_\alpha)\cong\prod_\alpha\pi_n(X_\alpha)$。

对空间对 $(X,A,x_0)$，包含 $i:(A,x_0)\hookrightarrow(X,x_0)$、$j:(X,x_0,x_0)\hookrightarrow(X,A,x_0)$ 与限制边界 $\partial:\pi_n(X,A,x_0)\to\pi_{n-1}(A,x_0)$（将 $(I^n,\partial I^n,J^{n-1})\to(X,A,x_0)$ 限制到面 $I^{n-1}$）构成**空间对同伦长正合列**：

$$
\begin{gathered}
\cdots\to\pi_n(A,x_0)\xrightarrow{i_*}\pi_n(X,x_0)\xrightarrow{j_*}\pi_n(X,A,x_0)\\
  \xrightarrow{\partial}\pi_{n-1}(A,x_0)\to\cdots\to\pi_0(X,x_0).
\end{gathered} \tag{11.2}
$$

其正合性直接由压缩判准验证：$\operatorname{ker} j_*=\operatorname{im} i_*$（在 $(X,A)$ 中零伦等价于相对 $\partial I^n$ 压入 $A$）；$\operatorname{ker}\partial=\operatorname{im} j_*$（$f|_{I^{n-1}}$ 在 $A$ 中零伦时将零伦贴附于 $I^{n-1}$ 侧面即得 $(I^n,\partial I^n)\to(X,x_0)$）；$\operatorname{ker} i_*=\operatorname{im}\partial$（$f:I^{n-1}\to A$ 在 $X$ 中的零伦 $I^{n-1}\times I\to X$ 本身即给出相对元）。

为系统计算流形与纤维丛的高阶同伦群，引入纤维化概念（在卷一·第 17 章模型范畴的语言中，Serre 纤维化恰是 ${\mathbf{Top}}$ 上标准 Quillen 模型结构中的纤维化 $\mathcal{F}$）。

> [!NOTE] 定义 11.3（Serre 纤维化与 Hurewicz 纤维化）
> 称连续映射 $p:E\to B$ 对空间 $Y$ 满足**同伦提升性质**（HLP），若对任意连续映射 $\tilde g:Y\to E$ 与同伦 $H:Y\times I\to B$（满足 $p\circ\tilde g=H(-,0)$），存在提升同伦 $\tilde H:Y\times I\to E$ 使得 $p\circ\tilde H=H$ 且 $\tilde H(-,0)=\tilde g$。
>
> - 若 $p$ 对一切拓扑空间 $Y$ 满足 HLP，称 $p$ 为**Hurewicz 纤维化**；
> - 若 $p$ 对一切闭圆盘 $D^k$（$k\ge 0$，等价于对一切 CW 复形）满足 HLP，称 $p$ 为**Serre 纤维化**。
>
> 对基点 $b_0\in B$，称 $F=p^{-1}(b_0)$ 为 $p$ 在 $b_0$ 处的**纤维**。任何仿紧基空间上的局部平凡纤维丛（特别是光滑流形间的纤维丛）都是 Hurewicz 纤维化，从而是 Serre 纤维化。

> [!IMPORTANT] 定理 11.4（Serre 纤维化的同伦长正合列）
> 设 $p:E\to B$ 是 Serre 纤维化，$b_0\in B$，$F=p^{-1}(b_0)$，$x_0\in F$。则对一切 $n\ge 1$，诱导映射
>
> $$
> p_*:\pi_n(E,F,x_0)\xrightarrow{\;\sim\;}\pi_n(B,b_0)
> $$
>
> 是双射（$n\ge 2$ 时为群同构）。代入式 (11.2) 得**纤维化同伦长正合列**：
>
> $$
> \begin{gathered}
> \cdots\to\pi_n(F,x_0)\xrightarrow{i_*}\pi_n(E,x_0)\xrightarrow{p_*}\pi_n(B,b_0)\\
>   \xrightarrow{\partial}\pi_{n-1}(F,x_0)\to\cdots\to\pi_0(E,x_0)\to\pi_0(B,b_0)
> \end{gathered} \tag{11.3}
> $$
>
> （当 $B$ 道路连通时右端 $\pi_0(E)\to\pi_0(B)$ 满射）。

**证明.** 只须证明 $p_*:\pi_n(E,F,x_0)\to\pi_n(B,b_0)$ 双射。

**满射性**：任取 $f:(I^n,\partial I^n)\to(B,b_0)$。将 $I^n$ 视为 $I^{n-1}\times I$（末坐标 $s_n\in[0,1]$），注意对的同胚 $(I^n,J^{n-1})\cong(I^{n-1}\times I,I^{n-1}\times\{1\}\cup\partial I^{n-1}\times I)\cong(I^{n-1}\times I,I^{n-1}\times\{0\})$，即立方体 $I^n$ 可从其可缩子集 $J^{n-1}$ 沿 $I$ 扫出。以 $J^{n-1}\to\{x_0\}\subseteq E$ 为初值，由 Serre 纤维化的 HLP 将 $f$ 提升为 $\tilde f:I^n\to E$，满足 $p\circ\tilde f=f$ 且 $\tilde f(J^{n-1})=x_0$。因 $p(\tilde f(\partial I^n))=f(\partial I^n)=\{b_0\}$，必有 $\tilde f(\partial I^n)\subseteq F$，故 $\tilde f:(I^n,\partial I^n,J^{n-1})\to(E,F,x_0)$ 且 $p_*([\tilde f])=[f]$。

**单射性**：设 $\tilde f_0,\tilde f_1:(I^n,\partial I^n,J^{n-1})\to(E,F,x_0)$ 满足 $p\circ\tilde f_0\simeq p\circ\tilde f_1$，记同伦为 $H:I^n\times I\to B$（保持 $\partial I^n\times I\mapsto b_0$）。记立方体 $I^n\times I$ 的三面之并 $K=I^n\times\{0,1\}\cup J^{n-1}\times I$，易见 $(I^n\times I,K)\cong(I^n\times I,I^n\times\{0\})$。在 $K$ 上已有相容提升 $\tilde g:K\to E$（在底顶两面取 $\tilde f_0,\tilde f_1$，在 $J^{n-1}\times I$ 上取常值 $x_0$）。应用 HLP 将 $H$ 提升为 $\tilde H:I^n\times I\to E$ 使 $\tilde H|_K=\tilde g$ 且 $p\circ\tilde H=H$。于是对一切 $t\in I$，有 $p(\tilde H(\partial I^n\times\{t\}))=H(\partial I^n\times\{t\})=\{b_0\}$，故 $\tilde H(\partial I^n\times\{t\})\subseteq F$ 且 $\tilde H(J^{n-1}\times\{t\})=x_0$，即 $\tilde H$ 正是 $\tilde f_0$ 到 $\tilde f_1$ 的相对同伦。

将同构 $p_*^{-1}$ 代入空间对 $(E,F,x_0)$ 的长正合列 (11.2)，边界同态 $\partial:\pi_n(B,b_0)\to\pi_{n-1}(F,x_0)$ 恰为限制 $\partial_{\mathrm{pair}}\circ p_*^{-1}$，全列正合性立得。 $\blacksquare$

#### 例 11.5（Hopf 纤维化与 $\pi_3(S^2)\cong{\mathbb{Z}}$）

将单位 $3$-球面写为 $S^3=\{(z_1,z_2)\in{\mathbb{C}}^2:|z_1|^2+|z_2|^2=1\}$。群 $S^1=\{e^{i\theta}\}$ 通过 $(z_1,z_2)\mapsto(e^{i\theta}z_1,e^{i\theta}z_2)$ 自由光滑作用在 $S^3$ 上，商空间为 ${\mathbb{CP}}^1\cong S^2$，投影显式写为**Hopf 映射** $\eta:S^3\to S^2\subset{\mathbb{R}}^3$：

$$
\eta(z_1,z_2)=\bigl(2\operatorname{Re}(z_1\bar z_2),\; 2\operatorname{Im}(z_1\bar z_2),\; |z_1|^2-|z_2|^2\bigr). \tag{11.4}
$$

这是主 $S^1$-丛 $S^1\hookrightarrow S^3\xrightarrow{\eta} S^2$。应用定理 11.4 并代入 $\pi_k(S^1)=0$（$k\ge 2$）与 $\pi_1(S^1)\cong{\mathbb{Z}}$：

- 在低维处有 $0=\pi_2(S^3)\to\pi_2(S^2)\xrightarrow{\partial}\pi_1(S^1)\to\pi_1(S^3)=0$，给出 $\pi_2(S^2)\xrightarrow{\sim}\pi_1(S^1)\cong{\mathbb{Z}}$；
- 对一切 $k\ge 3$，有 $0=\pi_k(S^1)\to\pi_k(S^3)\xrightarrow{\eta_*}\pi_k(S^2)\to\pi_{k-1}(S^1)=0$，故
  
$$
\eta_*:\pi_k(S^3)\xrightarrow{\;\sim\;}\pi_k(S^2)\qquad (\forall k\ge 3).
$$

结合 $\pi_3(S^3)\cong{\mathbb{Z}}$（由恒等映射生成：上一条的 $\pi_2(S^2)\cong{\mathbb{Z}}$ 经第 12 章 Freudenthal 悬置同构 $\pi_2(S^2)\xrightarrow{\sim}\pi_3(S^3)$ 得到，亦即映射度给出同构，与下文 Hurewicz 同构一致），立得 $\pi_3(S^2)\cong{\mathbb{Z}}$，且生成元正是 Hopf 映射 $[\eta]$。同理，用四元数单位球面 $S^3\subset{\mathbb{H}}$ 作用在 $S^7\subset{\mathbb{H}}^2$ 上得四元数 Hopf 纤维化 $S^3\to S^7\to{\mathbb{H}}{\mathbb{P}}^1\cong S^4$，其长正合列含片段 $\pi_7(S^3)\to\pi_7(S^7)\to\pi_7(S^4)\to\pi_6(S^3)$（已知 $\pi_7(S^3)\cong{\mathbb{Z}}/2,\pi_6(S^3)\cong{\mathbb{Z}}/12$，且 $\pi_7(S^4)\cong{\mathbb{Z}}\oplus{\mathbb{Z}}/12$）。

> [!IMPORTANT] 定理 11.6（Whitehead 定理）
> 设 $f:X\to Y$ 是连通 CW 复形间的连续映射。若对一切 $n\ge 1$，诱导映射 $f_*:\pi_n(X,x_0)\to\pi_n(Y,f(x_0))$ 皆为同构（即 $f$ 为**弱同伦等价**），则 $f$ 是同伦等价。

**证明.** 核心引理（**压缩引理**）：设 $(K,L)$ 为 CW 对，$(Z,B)$ 为任意空间对（$B\ne\emptyset$），且对 $K\setminus L$ 中出现的每个胞腔维数 $k$ 均有 $\pi_k(Z,B,b)=0$（$\forall b\in B$；$k=0$ 指 $(Z,B)$ 为 $0$-连通）。则任意映射 $g:(K,L)\to(Z,B)$ 相对 $L$ 同伦于映入 $B$ 的映射。其证明沿骨架 $K^k$ 归纳：假设 $g$ 已将 $K^{k-1}\cup L$ 映入 $B$，对每个 $k$-胞腔 $e^k_\alpha\subseteq K\setminus L$，特征映射 $g\circ\Phi_\alpha:(D^k,\partial D^k)\to(Z,B)$ 因 $\pi_k(Z,B)=0$ 可相对 $\partial D^k$ 同伦压入 $B$；拼合全部 $k$-胞腔并由 CW 对的同伦扩张性质（HEP）延拓至全空间 $K$。将第 $k$ 步同伦安排在时间区间 $[1-2^{-k},1-2^{-k-1}]$ 上，因每个有限骨架仅动有限次，按弱拓扑定义出全局同伦 $g_t$ 使 $g_1(K)\subseteq B$。

现证 Whitehead 定理：先用胞腔逼近将 $f:X\to Y$ 同伦变形为胞腔映射，故其映射柱 $M_f=(X\times I\sqcup Y)/(x,1)\sim f(x)$ 构成 CW 复形，包含 $i:X=X\times\{0\}\hookrightarrow M_f$ 为子复形包含，且 $Y$ 是 $M_f$ 的强形变收缩核（故 $f$ 同伦等价当且仅当 $i$ 同伦等价）。因 $f_*=r_*\circ i_*$ 在所有同伦群上同构，$i_*:\pi_n(X)\xrightarrow{\sim}\pi_n(M_f)$ 对一切 $n\ge 0$ 同构。由空间对 $(M_f,X)$ 的同伦长正合列 (11.2)，得 $\pi_n(M_f,X,x)=0$ 对一切 $n\ge 1$ 与 $x\in X$ 成立。对恒等映射 $\mathrm{id}:(M_f,X)\to(M_f,X)$ 应用压缩引理，得相对 $X$ 的同伦 $h_t:M_f\to M_f$ 使 $h_0=\mathrm{id}_{M_f}$ 且 $h_1(M_f)\subseteq X$。故 $X$ 是 $M_f$ 的强形变收缩核，从而 $i$ 及 $f$ 均为同伦等价。 $\blacksquare$

> [!IMPORTANT] 定理 11.7（Hurewicz 定理）
> 对任意带基点空间 $(X,x_0)$ 与 $n\ge 1$，固定基本类 $\mu_n\in H_n(S^n;{\mathbb{Z}})\cong{\mathbb{Z}}$，定义**Hurewicz 同态** $h:\pi_n(X,x_0)\to H_n(X;{\mathbb{Z}})$ 为 $h([f])=f_*(\mu_n)$。
>
> 1. 若 $X$ 道路连通，则 $h:\pi_1(X,x_0)\to H_1(X;{\mathbb{Z}})$ 是满射，核为换位子群，即诱导同构 $\pi_1(X,x_0)^{\mathrm{ab}}\xrightarrow{\sim} H_1(X;{\mathbb{Z}})$。
> 2. 若 $n\ge 2$ 且 $X$ 是 $(n-1)$-连通空间，则 $\tilde H_i(X;{\mathbb{Z}})=0$（$\forall i<n$）且 Hurewicz 同态 $h:\pi_n(X,x_0)\xrightarrow{\sim} H_n(X;{\mathbb{Z}})$ 是群同构。
> 3. **相对形式**：若 $(X,A)$ 是 $(n-1)$-连通对（$n\ge 2$）且 $A$ 单连通非空，则 $H_i(X,A;{\mathbb{Z}})=0$（$\forall i<n$）且相对 Hurewicz 同态 $\pi_n(X,A)\xrightarrow{\sim} H_n(X,A;{\mathbb{Z}})$ 是同构。

**证明要点.** (1) 将回路 $f:I\to X$ 视作奇异 $1$-单纯形（$\Delta^1\cong I$），它是 $1$-循环。逐条验证：常道路是边缘；$f\simeq g$（定端点）时 $f-g$ 是边缘；$f\cdot g-f-g$ 是以 $g,\,f\cdot g,\,f$ 为三边的奇异 $2$-单纯形之边缘；从而 $\bar f\equiv -f$。故 $h$ 是良定义同态，且经阿贝尔化 $\pi_1^{\mathrm{ab}}$ 分解。满射：对 $1$-循环 $\sum n_i\sigma_i$，取 $x_0$ 到每个端点 $x$ 的道路 $\gamma_x$，令回路 $\hat\sigma_i=\gamma_{\sigma_i(0)}\cdot\sigma_i\cdot\bar\gamma_{\sigma_i(1)}$，由循环条件端点修正项相消，$\sum n_i\sigma_i$ 与 $\sum n_i\hat\sigma_i$ 同调，即为 $h(\prod_i[\hat\sigma_i]^{n_i})$。核：若 $f=\partial\bigl(\sum m_j\tau_j\bigr)$，对每个奇异 $2$-单纯形 $\tau_j$ 的三条边作同样修正，所得三条回路之积沿 $\tau_j$ 零伦；在阿贝尔群 $\pi_1^{\mathrm{ab}}$ 中把这些平凡关系按 $m_j$ 相加，各边成对抵消后恰剩 $[f]$，故 $[f]=1\in\pi_1^{\mathrm{ab}}$。下证 (2) 与 (3)，其中所用输入 $\pi_k(S^k)\cong{\mathbb{Z}}$（由映射度给出）可由 $\pi_2(S^2)\cong{\mathbb{Z}}$（例 11.5）与第 12 章 Freudenthal 悬置定理得到，不依赖本定理。对任意空间取 CW 逼近（存在弱同伦等价 $Z\to X$，诱导同伦与同调同构），可不失一般性设 $X$ 为 CW 复形。因 $X$ 是 $(n-1)$-连通的，可逐维压缩 $(n-1)$-骨架至单点而将 $X$ 替换为同伦等价的 CW 复形，其 $(n-1)$-骨架为单点 $x_0$。立得对 $i<n$ 有 $C_i^{\mathrm{CW}}(X)=0$，故 $\tilde H_i(X;{\mathbb{Z}})=0$。

考察 $(n+1)$-骨架 $X^{n+1}=\bigl(\bigvee_\alpha S^n_\alpha\bigr)\cup_{\{\varphi_\beta\}} \bigsqcup_\beta e^{n+1}_\beta$。由胞腔逼近，高于 $n+1$ 维的胞腔不影响 $\pi_n$ 与 $H_n$，故可设 $X=X^{n+1}$。一方面，由切平（同伦切除）定理，商映射诱导同构 $\pi_{n+1}(X,X^n)\xrightarrow{\sim}\pi_{n+1}(X/X^n)\cong\pi_{n+1}(\bigvee_\beta S^{n+1}_\beta)\cong\bigoplus_\beta{\mathbb{Z}}$（利用 $\pi_k(S^k)\cong{\mathbb{Z}}$ 由映射度给出，结合有限楔和嵌入乘积 $\bigvee S^k\hookrightarrow\prod S^k$ 的 $(2k-1)$-连通性）。于是空间对 $(X,X^n)$ 的同伦长正合列尾部与胞腔链复形构成自然交换图：

```mermaid
flowchart LR
    n0_0["π_n+1(X,X^n)"]
    n0_1["π_n(X^n)"]
    n0_2["π_n(X)"]
    n0_3["0"]
    n1_0["H_n+1(X,X^n)"]
    n1_1["H_n(X^n)"]
    n1_2["H_n(X)"]
    n1_3["0"]
    n0_0 -->|"\partial"| n0_1
    n0_0 -->|"h_rel \wr"| n1_0
    n0_1 --> n0_2
    n0_1 -->|"h \wr"| n1_1
    n0_2 --> n0_3
    n0_2 -->|"h"| n1_2
    n1_0 -->|"d_n+1"| n1_1
    n1_1 --> n1_2
    n1_2 --> n1_3
```

其中 $d_{n+1}$ 的矩阵元正是贴附映射经商压扁的映射度，与边界 $\partial$ 在 $\pi_n(S^n)\cong{\mathbb{Z}}$ 下的系数完全一致。因左两列垂直箭头皆为同构，故 $\pi_n(X)\cong\operatorname{coker}\partial\xrightarrow{\sim}\operatorname{coker} d_{n+1}\cong H_n(X)$。对相对形式 (3)，取 CW 逼近后因 $(X,A)$ 是 $(n-1)$-连通且 $A$ 单连通，同伦切除给出 $\pi_i(X,A)\xrightarrow{\sim}\pi_i(X/A)$（$i\le n$），而同调切除给出 $H_i(X,A)\cong\tilde H_i(X/A)$，直接归结为绝对情形 (2)。 $\blacksquare$

由此得到常用的**同调 Whitehead 推论**：若 $f:X\to Y$ 是单连通 CW 复形间的连续映射且 $f_*:H_n(X;{\mathbb{Z}})\to H_n(Y;{\mathbb{Z}})$ 对一切 $n$ 同构，则 $f$ 是同伦等价（取映射柱化为包含 $X\hookrightarrow M_f$，长正合列给出 $H_*(M_f,X)=0$，由相对 Hurewicz 定理逐维推出 $\pi_*(M_f,X)=0$，再由 Whitehead 定理即得）。

> [!WARNING] Whitehead 定理与同调 Whitehead 推论的三类误区
> 1. **群同构不等于存在诱导同构的映射**：比较流形 $M_1={\mathbb{RP}}^2\times S^3$ 与 $M_2=S^2\times{\mathbb{RP}}^3$。由覆叠定理 11.2(2) 与乘积公式，二者对一切 $k\ge 1$ 均有完全同构的同伦群（$\pi_1\cong{\mathbb{Z}}/2$，$\pi_k\cong\pi_k(S^2)\oplus\pi_k(S^3)$，$k\ge 2$）；然而 Künneth 公式给出 $H_2(M_1;{\mathbb{Z}})=0$ 而 $H_2(M_2;{\mathbb{Z}})\cong{\mathbb{Z}}$，且 $M_1$ 不可定向而 $M_2$ 可定向，故二者不同伦等价。不存在任何映射同时诱导所有 $\pi_k$ 上的同构。
> 2. **不可省去 CW 复形假设**：由拓扑学家正弦曲线闭环而成的 Warsaw 圆 $W$ 满足 $\pi_k(W)=0$（$\forall k\ge 0$），常值映射 $W\to\mathrm{pt}$ 是弱同伦等价，但 $W$ 不可缩（其 Čech 上同调 $\check H^1(W;{\mathbb{Z}})\cong{\mathbb{Z}}$）。
> 3. **同调 Whitehead 推论不可省去单连通假设**：Poincaré 同调 $3$-球面 $\Sigma^3=\mathrm{SO}(3)/A_5$ 满足 $H_*(\Sigma^3;{\mathbb{Z}})\cong H_*(S^3;{\mathbb{Z}})$，将 $\Sigma^3$ 挖去一小球后压扁到点可得映射 $f:\Sigma^3\to S^3$ 诱导全部同调同构，但 $\pi_1(\Sigma^3)\cong 2I$（$120$ 阶完满群）非平凡，故 $f$ 非同伦等价。

## 11.2 Eilenberg–MacLane 空间与 Serre 谱序列

若将同伦群浓缩到单一维数，便得到代数拓扑的“基本频率”——Eilenberg–MacLane 空间，它把抽象的上同调群直接实现为映射同伦类。

> [!NOTE] 定义 11.8（Eilenberg–MacLane 空间）
> 设 $n\ge 1$，$G$ 为群（当 $n\ge 2$ 时须为阿贝尔群）。称道路连通 CW 复形 $K$ 为**Eilenberg–MacLane 空间** $K(G,n)$，若
>
> $$
> \pi_i(K)\cong
>   \begin{cases}
>     G, & i=n,\\
>     0, & i\ne n.
>   \end{cases}
> $$

**存在性与唯一性**：对任意 $(G,n)$，先取 $G$ 的群表示 $\langle \{g_\alpha\}\mid\{r_\beta\}\rangle$，对球面楔和 $\bigvee_\alpha S^n_\alpha$ 按关系 $r_\beta$ 贴附 $(n+1)$-胞腔，得 $(n-1)$-连通 CW 复形 $X^{n+1}$ 满足 $\pi_n(X^{n+1})\cong G$。继而对 $k=n+1,n+2,\dots$ 归纳：任取生成 $\pi_k(X^k)$ 的映射族 $S^k\to X^k$ 并贴附 $(k+1)$-胞腔以消去 $\pi_k$（而不影响低维同伦群）。令 $K=\bigcup_{k\ge n+1} X^k$，由紧致性即得 $\pi_n(K)\cong G$ 且其余全为零。若 $K'$ 为另一 $K(G,n)$，可由胞腔归纳构造映射 $f:K\to K'$ 在 $\pi_n$ 上实现给定同构（因更高维延拓障碍落入 $\pi_k(K')=0$），再由 Whitehead 定理知 $f$ 为同伦等价，故 $K(G,n)$ 在同伦等价意义下唯一。

典型几何模型如下：

- $K({\mathbb{Z}},1)\simeq S^1$（万有覆叠 ${\mathbb{R}}$ 可缩）；
- $K({\mathbb{Z}}/2,1)\simeq{\mathbb{RP}}^\infty$（万有覆叠 $S^\infty$ 可缩，且 $\pi_1({\mathbb{RP}}^\infty)\cong{\mathbb{Z}}/2$）；
- $K({\mathbb{Z}},2)\simeq{\mathbb{CP}}^\infty$（由纤维化 $S^1\to S^\infty\to{\mathbb{CP}}^\infty$ 与 $S^\infty$ 可缩，定理 11.4 立即给出 $\pi_2({\mathbb{CP}}^\infty)\cong\pi_1(S^1)\cong{\mathbb{Z}}$ 且 $\pi_k({\mathbb{CP}}^\infty)=0$ 对 $k\ne 2$）。

对任意带基点空间 $K$，记**基点环路空间** $\Omega K=\operatorname{Map}_*((S^1,s_0),(K,k_0))$（赋予紧开拓扑）。约化悬置 $\Sigma X=S^1\wedge X$ 与环路空间构成伴随对：

$$
[\Sigma X,K]_*\cong [X,\Omega K]_*.
$$

取 $X=S^k$ 得 $\pi_k(\Omega K)\cong\pi_{k+1}(K)$。因此，当 $G$ 为阿贝尔群且 $n\ge 1$ 时，$K(G,n+1)$ 与 $K(G,n+2)$ 均存在且满足 $\Omega K(G,n+1)\simeq K(G,n)$；利用环路拼接及其二次迭代 $\Omega^2 K(G,n+2)$，集合 $[X,K(G,n)]_*$ 天然成为阿贝尔群。相反，当 $n=1$ 且 $G$ 非交换时，$K(G,2)$ 并不存在，且 $[S^1, K(G,1)]_*\cong G$ 并非阿贝尔群。

> [!IMPORTANT] 定理 11.9（上同调的可表性定理）
> 对任意 CW 复形 $X$、阿贝尔群 $G$ 与整数 $n\ge 1$，存在自然群同构
>
> $$
> T:[X,K(G,n)]_*\xrightarrow{\;\sim\;}\tilde H^n(X;G),\qquad T([f])=f^*(\iota_n), \tag{11.5}
> $$
>
> 非带基点形式为 $[X,K(G,n)]\xrightarrow{\sim} H^n(X;G)$。其中**基本类** $\iota_n\in H^n(K(G,n);G)$ 是经万有系数定理 $H^n(K(G,n);G)\cong\operatorname{Hom}(H_n(K(G,n);{\mathbb{Z}}),G)$ 对应于 Hurewicz 同构之逆 $h^{-1}:H_n(K(G,n);{\mathbb{Z}})\xrightarrow{\sim} G$ 的唯一类。

**证明.** 记 $h^n(X)=[X,K(G,n)]_*$（$n\ge 1$），并由 $K(G,0)=G$（离散群）与 $h^n(X)=0$（$n<0$）延拓至全整数。因序列 $\{K(G,n)\}$ 满足弱同伦等价 $K(G,n)\simeq\Omega K(G,n+1)$（构成 $\Omega$-谱，详见第 12 章），对任意 CW 对 $(X,A)$ 的 Puppe 上纤维序列

$$
A\hookrightarrow X\to X/A\to\Sigma A\to\Sigma X\to\Sigma(X/A)\to\cdots
$$

作用函子 $[-,K(G,n)]_*$ 并结合悬置-环路伴随，得完全正合的约化上同调长正合列 $\cdots\to h^n(X/A)\to h^n(X)\to h^n(A)\to h^{n+1}(X/A)\to\cdots$。此外同伦不变性与楔和公理 $\bigl[\bigvee_\alpha X_\alpha,K\bigr]_*\cong\prod_\alpha[X_\alpha,K]_*$ 显然成立，且维数公理满足 $h^n(S^0)=\pi_0(K(G,n))=0$（$n\ne 0$）、$h^0(S^0)=G$。由 Eilenberg–Steenrod 唯一性定理（通过比较 CW 胞腔上链复形），自然变换 $T([f])=f^*(\iota_n)$ 在球面上即为恒等同构 $\pi_n(K(G,n))\xrightarrow{h} H_n(K(G,n))\xrightarrow{h^{-1}} G$，从而在一切 CW 复形上诱导同构。 $\blacksquare$

以 Eilenberg–MacLane 空间作为单频积木，可以将任意连通 CW 复形沿同伦群维数逐层拆解（对偶于按骨架逐维拼装），并由此建立判定连续映射延拓存在性的障碍理论。

> [!NOTE] 定义 11.10（Postnikov 塔与 Whitehead 塔）
> 设 $X$ 为道路连通 CW 复形。
>
> 1. $X$ 的一个 **Postnikov 塔**（Postnikov tower）是一列纤维化 $\cdots\to X_n\xrightarrow{p_n} X_{n-1}\to\cdots\to X_1\to X_0=\mathrm{pt}$ 连同相容映射 $f_n\colon X\to X_n$（满足 $p_n\circ f_n = f_{n-1}$），使对每个 $n\ge 1$ 成立
>
> $$
> (f_n)_*\colon \pi_k(X)\xrightarrow{\;\sim\;}\pi_k(X_n)\quad(k\le n),
>     \qquad \pi_k(X_n) = 0\quad(k > n)
> $$
>
>   （构造上，对 $X$ 逐维贴附维数 $\ge n+2$ 的胞腔以消去一切 $\pi_{>n}$ 即得 $X_n$）。当 $X$ 为**单空间**（例如单连通，即 $\pi_1(X)$ 在所有 $\pi_n(X)$ 上作用平凡）时，每层 $p_n\colon X_n\to X_{n-1}$ 都是以 $K(\pi_n(X),n)$ 为纤维的主纤维化，它作为路径-环路纤维化沿分类映射 $k_{n+1}\colon X_{n-1}\to K(\pi_n(X),n+1)$ 的拉回完全由上同调类（称 **$k$-不变量**）$[k_{n+1}]\in H^{n+1}(X_{n-1};\pi_n(X))$ 决定。
> 2. 对偶地，$X$ 的 **Whitehead 塔**（Whitehead tower）是一列向下截断低维同伦群的纤维化 $\cdots\to X\langle n\rangle\to X\langle n-1\rangle\to\cdots\to X\langle 1\rangle\to X\langle 0\rangle=X$，其中 $X\langle n\rangle$ 为 $n$-连通覆叠，满足 $\pi_k(X\langle n\rangle)=0$（$k\le n$）且投影在 $k>n$ 上诱导同构 $\pi_k(X\langle n\rangle)\xrightarrow{\sim}\pi_k(X)$；对每个 $n\ge 1$，相邻层 $X\langle n\rangle\to X\langle n-1\rangle$ 的纤维恰为 $K(\pi_n(X), n-1)$（特别地 $X\langle 1\rangle = \tilde X$ 为万有覆叠，其纤维为离散群 $\pi_1(X)=K(\pi_1(X),0)$）。对分类空间 $B\mathrm{O}$，其 Whitehead 塔依次给出几何结构群层次 $B\mathrm{O} \leftarrow B\mathrm{SO} \leftarrow B\mathrm{Spin} \leftarrow B\mathrm{String}$，相邻层由第 16 章的示性类 $w_1, w_2, \frac{1}{2}p_1$ 分类。

> [!IMPORTANT] 定理 11.11（CW 映射延拓的障碍理论）
> 设 $(X,A)$ 为相对 CW 对，$Y$ 为单空间（例如单连通空间）。假定连续映射 $f\colon X^{(n)}\cup A\to Y$ 已定义在相对 $n$-骨架上（$n\ge 1$）。对每个 $(n+1)$-胞腔 $e_\alpha^{n+1}\subseteq X\setminus A$（贴附映射 $\varphi_\alpha\colon S^n\to X^{(n)}$），赋值 $e_\alpha^{n+1}\mapsto [f\circ\varphi_\alpha]\in\pi_n(Y)$ 定义胞腔上链 $c^{n+1}(f)\in C^{n+1}_{\mathrm{CW}}(X,A;\pi_n(Y))$，称为**障碍上链**（obstruction cochain）。则：
>
> 1. $c^{n+1}(f)$ 必为上循环（$\delta c^{n+1}(f)=0$），且 $f$ 可延拓至 $X^{(n+1)}\cup A$ 当且仅当 $c^{n+1}(f)=0$；
> 2. 保持 $f|_{X^{(n-1)}\cup A}$ 不变而在 $n$-胞腔上修改 $f$，会使 $c^{n+1}(f)$ 改变一个上边缘 $\delta d^n$（其中差异上链 $d^n\in C^n_{\mathrm{CW}}(X,A;\pi_n(Y))$ 记录各 $n$-胞腔上两映射拼成球面的同伦类）；由此，$f|_{X^{(n-1)}\cup A}$ 可重新延拓至 $X^{(n+1)}\cup A$，当且仅当**障碍上同调类**
>
> $$
> \bigl[c^{n+1}(f)\bigr] \in H^{n+1}\bigl(X,A;\,\pi_n(Y)\bigr)
> $$
>
>   为零。

特别地，若 $Y$ 是 $(n-1)$-连通空间，任何 $A\to Y$ 都可无障碍延拓至 $X^{(n)}\cup A$，遇到的首个非平凡障碍落入 $H^{n+1}(X,A;\pi_n(Y))$（称为**第一障碍**）；当 $Y=K(G,n)$ 时更高维同伦群全为零，从而第一障碍之后再无延拓障碍，这从障碍理论角度直接解释了定理 11.9 的可表性（而将其推广至纤维丛截面延拓问题，则在第 16 章直接导出向量丛的 Euler 类与 Stiefel–Whitney 类）。

有了纤维化与上同调，便需要系统计算纤维化 $F\to E\xrightarrow{p} B$ 的总空间上同调环。核心代数工具是**正合偶**与**谱序列**。

> [!IMPORTANT] 引理 11.12（正合偶的导出偶）
> 设阿贝尔群与同态构成每个顶点皆正合的三角（**正合偶**）：
>
> ```mermaid
flowchart LR
    n0_0["A"]
    n0_2["A"]
    n1_1["E"]
    n0_0 -->|"i"| n0_2
    n0_2 -->|"j"| n1_1
    n1_1 -->|"k"| n0_0
```
>
> 令 $d=j\circ k:E\to E$，则 $d^2=j(kj)k=0$。定义**导出偶** $A'=i(A)$、$E'=\operatorname{ker} d/\operatorname{im} d$，以及 $i'=i|_{A'}$、$j'(ia)=[ja]$、$k'[e]=ke$。则 $(A',E',i',j',k')$ 仍为正合偶。

**证明.** 先核良定义：$d(ja)=jkja=0$，若 $ia_1=ia_2$ 则 $a_1-a_2\in\operatorname{ker} i=\operatorname{im} k$，故 $j(a_1-a_2)\in\operatorname{im}(jk)=\operatorname{im} d$，所以 $j'$ 良定义；对 $e\in\operatorname{ker} d$ 有 $jke=0$，故 $ke\in\operatorname{ker} j=\operatorname{im} i=A'$，且 $e\in\operatorname{im} d\subseteq\operatorname{im} j=\operatorname{ker} k$ 时 $ke=0$，所以 $k'$ 良定义。三处正合性由简短追图即得：
(i) $j'i'(ia)=j'(i(ia))=[jia]=0$；若 $j'(ia)=0$，则 $ja=jke$，故 $a-ke\in\operatorname{ker} j=\operatorname{im} i$，写 $a-ke=ib$ 得 $ia=i(a-ke)=i^2b\in\operatorname{im} i'$。
(ii) $k'j'(ia)=kja=0$；若 $k'[e]=ke=0$，则 $e=ja$，故 $[e]=j'(ia)\in\operatorname{im} j'$。
(iii) $i'k'[e]=ike=0$；若 $i'(a')=ia'=0$，则 $a'=ke=k'[e]\in\operatorname{im} k'$。 $\blacksquare$

反复取导出偶便得一列链复形（页）$(E_r,d_r)$ 满足 $E_{r+1}=H(E_r,d_r)$，称为**谱序列**（一般代数框架与滤过谱序列见卷三·第 6 章）。对 CW 基空间 $B$ 上的 Serre 纤维化 $F\to E\xrightarrow{p} B$，以原像滤过 $E_p=p^{-1}(B^p)$ 的上同调长正合列拼成正合偶，便得 Serre 谱序列。

> [!IMPORTANT] 定理 11.13（上同调 Serre 谱序列及其乘法结构）
> 设 $F\hookrightarrow E\xrightarrow{p} B$ 是 Serre 纤维化，$B$ 道路连通且 $\pi_1(B)$ 在 $H^*(F;R)$ 上的单值作用平凡（特别地，$B$ 单连通），其中 $R$ 为交换幺环。则存在第一象限上同调谱序列 $\{E_r^{p,q},\mathrm{d}_r\}_{r\ge 2}$，满足：
>
> 1. 微分 $\mathrm{d}_r:E_r^{p,q}\to E_r^{p+r,q-r+1}$ 满足 $\mathrm{d}_r^2=0$ 且 $E_{r+1}^{p,q}=\operatorname{ker}\mathrm{d}_r/\operatorname{im}\mathrm{d}_r$；固定 $(p,q)$，当 $r>\max(p,q+1)$ 时出入微分均落出第一象限而为零，稳定项记作 $E_\infty^{p,q}$。
> 2. $E_2$ 页由底空间与纤维的上同调给出：
>
> $$
> E_2^{p,q}\cong H^p\bigl(B;\,H^q(F;R)\bigr). \tag{11.6}
> $$
>
>   当各 $H^q(F;R)$ 为有限生成自由 $R$-模（例如 $R$ 为域且各 $H^q(F;R)$ 有限维），或 $B$ 的整系数同调在各维均为有限生成自由阿贝尔群（例如 $B=S^n,{\mathbb{CP}}^n$）时，$E_2^{p,q}\cong H^p(B;R)\otimes_R H^q(F;R)$。
> 3. **收敛性**：对每个 $n\ge 0$ 存在递降滤过 $H^n(E;R)=F^0H^n\supseteq F^1H^n\supseteq\cdots\supseteq F^{n+1}H^n=0$，满足 $F^pH^n/F^{p+1}H^n\cong E_\infty^{p,n-p}$。纵边同态 $H^q(E;R)\twoheadrightarrow E_\infty^{0,q}\hookrightarrow E_2^{0,q}=H^q(F;R)$ 即纤维包含诱导的 $i^*$；横边同态由常数上链诱导的系数映射与谱序列边缘复合给出：
>
> $$
> H^p(B;R)\longrightarrow H^p\bigl(B;\,H^0(F;R)\bigr)=E_2^{p,0}\twoheadrightarrow E_\infty^{p,0}\hookrightarrow H^p(E;R),
> $$
>
>   它恰与投影拉回 $p^*$ 重合，且当纤维 $F$ 道路连通时 $H^0(F;R)\cong R$，第一支箭头成为恒等同构 $H^p(B;R)=E_2^{p,0}$。
> 4. **乘法结构与 Leibniz 律**：每页 $E_r$ 装备结合分次双线性乘积 $E_r^{p,q}\times E_r^{s,t}\to E_r^{p+s,q+t}$，按总次数 $p+q$ 分次交换，在 $E_2$ 页上为 $(-1)^{qs}$ 倍系数杯积，诱导 $E_{r+1}$ 及 $E_\infty$ 乘积（并与 $H^*(E;R)$ 滤过相容），且每个微分 $\mathrm{d}_r$ 满足总次数 **Leibniz 导子律**：
>
> $$
> \mathrm{d}_r(xy)=(\mathrm{d}_r x)y+(-1)^{p+q}x(\mathrm{d}_r y),\qquad x\in E_r^{p,q}. \tag{11.7}
> $$

下面通过三个经典算例说明定理 11.13 的计算方法。

#### 例 11.14（路径-环路纤维化与 $H^*(\Omega S^n;{\mathbb{Z}})$ 的除幂代数）

对 $n\ge 2$，考察路径-环路纤维化 $\Omega S^n\hookrightarrow PS^n\xrightarrow{\operatorname{ev}_1} S^n$，其中 $PS^n=\{\gamma:I\to S^n\mid\gamma(0)=s_0\}$ 可缩（直线收缩至常路径）。因 $S^n$ 单连通，$E_2^{p,q}\cong H^p(S^n;{\mathbb{Z}})\otimes H^q(\Omega S^n;{\mathbb{Z}})$ 仅在 $p=0$ 与 $p=n$ 两列非零。故唯一可能非零的微分是 $\mathrm{d}_n:E_n^{0,q}\to E_n^{n,q-n+1}$，且 $E_2=E_n$、$E_{n+1}=E_\infty$。因总空间 $PS^n$ 可缩，$E_\infty^{p,q}=0$（$(p,q)\ne(0,0)$），迫使：

- 当 $0<q<n-1$ 时，$\mathrm{d}_n$ 出入皆零，故 $H^q(\Omega S^n;{\mathbb{Z}})=0$；
- 对一切 $q\ge n-1$，$\mathrm{d}_n:E_n^{0,q}\xrightarrow{\sim} E_n^{n,q-n+1}$ 必为同构。

由此归纳立得 $H^q(\Omega S^n;{\mathbb{Z}})\cong{\mathbb{Z}}$ 当且仅当 $(n-1)\mid q$，其余全为零。进一步用 Leibniz 律 (11.7) 定出环结构：记 $u\in E_n^{n,0}=H^n(S^n;{\mathbb{Z}})$ 为生成元，$a\in E_n^{0,n-1}$ 满足 $\mathrm{d}_n(a)=u$。

1. **$n=2m+1$ 为奇数**：总次数 $|a|=2m$ 为偶数。设 $a_k\in E_n^{0,2mk}$ 为生成元且 $a_0=1,a_1=a$，按 $\mathrm{d}_n(a_k)=a_{k-1}u$ 归纳确定符号。由 Leibniz 律计算
  
$$
\mathrm{d}_n(a\cdot a_{k-1})=(\mathrm{d}_n a)a_{k-1}+a(\mathrm{d}_n a_{k-1})=u a_{k-1}+a a_{k-2}u.
$$

  若归纳假设 $a\cdot a_{k-2}=(k-1)a_{k-1}$，则 $\mathrm{d}_n(a\cdot a_{k-1})=k a_{k-1}u=\mathrm{d}_n(k a_k)$；因 $\mathrm{d}_n$ 单射，必有 $a\cdot a_{k-1}=k a_k$，从而 $a^k=k!a_k$。故 $H^*(\Omega S^{2m+1};{\mathbb{Z}})\cong\Gamma_{\mathbb{Z}}[a_{2m}]$ 是**除幂代数**（而非普通多项式环）。
2. **$n=2m$ 为偶数**：总次数 $|a|=2m-1$ 为奇数，分次交换性给出 $a^2=-a^2$，又因无挠故 $a^2=0$。取 $b_1\in E_n^{0,4m-2}$ 使 $\mathrm{d}_n(b_1)=au$；则 $|b_1|=4m-2$ 为偶数，归纳取 $b_k\in E_n^{0,k(4m-2)}$ 使 $\mathrm{d}_n(b_k)=ab_{k-1}u$，由 $\mathrm{d}_n(b_1b_{k-1})=k ab_{k-1}u$ 得 $b_1^k=k!b_k$，故 $H^*(\Omega S^{2m};{\mathbb{Z}})\cong\Lambda_{\mathbb{Z}}[a_{2m-1}]\otimes\Gamma_{\mathbb{Z}}[b_{4m-2}]$。

#### 例 11.15（复射影空间上同调环 $H^*({\mathbb{CP}}^n;{\mathbb{Z}})$）

考察圆周丛 $S^1\hookrightarrow S^{2n+1}\to{\mathbb{CP}}^n$（$n\ge 1$）。因 ${\mathbb{CP}}^n$ 单连通，$E_2^{p,q}\cong H^p({\mathbb{CP}}^n;{\mathbb{Z}})\otimes H^q(S^1;{\mathbb{Z}})$ 仅含 $q=0,1$ 两行，唯一可能非零的微分是 $\mathrm{d}_2:E_2^{p,1}\to E_2^{p+2,0}$。令 $t\in E_2^{0,1}\cong{\mathbb{Z}}$ 为纤维生成元。因 $H^k(S^{2n+1};{\mathbb{Z}})=0$（$0<k<2n+1$），故对 $0\le p\le 2n-2$，$\mathrm{d}_2:E_2^{p,1}\xrightarrow{\sim} E_2^{p+2,0}$ 必为同构，且 $H^1({\mathbb{CP}}^n;{\mathbb{Z}})=0$ 进而奇次上同调全为零。记 $x=\mathrm{d}_2(t)\in H^2({\mathbb{CP}}^n;{\mathbb{Z}})\cong{\mathbb{Z}}$。由 Leibniz 律（$|t|=1$ 为奇数，$\mathrm{d}_2(x)=0$）：

$$
\mathrm{d}_2(t\cdot x^k)=(\mathrm{d}_2 t)x^k-t\,\mathrm{d}_2(x^k)=x^{k+1}\qquad (0\le k\le n-1).
$$

因 $\mathrm{d}_2$ 同构，$x^k$ 恰为 $H^{2k}({\mathbb{CP}}^n;{\mathbb{Z}})\cong{\mathbb{Z}}$ 的生成元；当 $k=n$ 时 $E_2^{2n+2,0}=0$，故 $x^{n+1}=0$ 而 $t\cdot x^n$ 存活至 $E_\infty^{2n,1}\cong H^{2n+1}(S^{2n+1};{\mathbb{Z}})\cong{\mathbb{Z}}$。由此直接重获 $H^*({\mathbb{CP}}^n;{\mathbb{Z}})\cong{\mathbb{Z}}[x]/(x^{n+1})$（以及 $n=\infty$ 时的 $H^*({\mathbb{CP}}^\infty;{\mathbb{Z}})\cong{\mathbb{Z}}[x]$）。

> [!IMPORTANT] 推论 11.16（Gysin 与 Wang 长正合列）
> 1. **Gysin 序列**：设 $S^k\hookrightarrow E\xrightarrow{p} B$（$k\ge 1$）为可定向球面纤维化（即 $\pi_1(B)$ 在 $H^k(S^k;R)$ 上平凡）。令 $u\in E_{k+1}^{0,k}\cong R$ 为纤维生成元，定义**Euler 类** $e=\mathrm{d}_{k+1}(u)\in H^{k+1}(B;R)$。因 $E_2$ 仅含 $q=0,k$ 两行，微分 $\mathrm{d}_{k+1}(u\cdot y)=e\smile y$ 与滤过短正合列 $0\to E_\infty^{n,0}\to H^n(E;R)\to E_\infty^{n-k,k}\to 0$ 拼接为正合列：
>
> $$
> \begin{gathered}
> \cdots\to H^{n-k-1}(B;R)\xrightarrow{\;\smile e\;} H^n(B;R)\xrightarrow{\;p^*\;}\\
>     H^n(E;R)\to H^{n-k}(B;R)\xrightarrow{\;\smile e\;} H^{n+1}(B;R)\to\cdots.
> \end{gathered}
> $$
> 2. **Wang 序列**：设 $F\hookrightarrow E\xrightarrow{p} S^k$（$k\ge 2$）为底空间是球面的纤维化。因 $E_2$ 仅含 $p=0,k$ 两列，唯一非零微分 $\mathrm{d}_k:H^q(F;R)\to H^{q-k+1}(F;R)$（记作 $\theta$）是次数为 $1-k$ 的分次导子，拼接 $0\to E_\infty^{k,n-k}\to H^n(E;R)\to E_\infty^{0,n}\to 0$ 得正合列：
>
> $$
> \cdots\to H^n(E;R)\xrightarrow{\;i^*\;} H^n(F;R)\xrightarrow{\;\theta\;} H^{n-k+1}(F;R)\to H^{n+1}(E;R)\to\cdots.
> $$

纤维化长正合列与 Serre 谱序列的一个重要几何应用是刻画流形上多粒子无碰撞构型空间的同伦与上同调结构。

> [!NOTE] 定义 11.17（有序与无序构型空间）
> 设 $M$ 为拓扑流形，$n\ge 1$。定义 $M$ 上 $n$ 点的**有序构型空间**（ordered configuration space）与**无序构型空间**为
>
> $$
> \begin{aligned}
> \mathrm{Conf}_n(M) &\coloneqq \bigl\{(x_1,\dots,x_n)\in M^n \mid x_i \neq x_j,\;\forall\,i\neq j\bigr\}, \\
>   \mathrm{UConf}_n(M) &\coloneqq \mathrm{Conf}_n(M)/S_n,
> \end{aligned}
> $$
>
> 其中对称群 $S_n$ 通过置换坐标自由作用在 $\mathrm{Conf}_n(M)$ 上，故商投影 $\mathrm{Conf}_n(M)\to\mathrm{UConf}_n(M)$ 为正规 $n!$-叶覆叠。

> [!IMPORTANT] 定理 11.18（Fadell–Neuwirth 纤维化定理与平面构型空间）
> 设 $M$ 为连通无边光滑流形（$\dim M\ge 2$），$1\le k < n$。则遗忘后 $n-k$ 个坐标的投影
>
> $$
> \pi_{n,k}\colon \mathrm{Conf}_n(M)\longrightarrow \mathrm{Conf}_k(M),
>   \qquad (x_1,\dots,x_n)\longmapsto (x_1,\dots,x_k) \tag{11.8}
> $$
>
> 是局部平凡纤维丛（从而为 Serre 纤维化），其典型纤维为 $\mathrm{Conf}_{n-k}(M\setminus\{p_1,\dots,p_k\})$。特别地，当 $M={\mathbb{R}}^2={\mathbb{C}}$ 时：
>
> 1. $\mathrm{Conf}_n({\mathbb{C}})$ 与 $\mathrm{UConf}_n({\mathbb{C}})$ 皆为非球面空间（$\pi_m=0$，$\forall\,m\ge 2$），即 $\mathrm{Conf}_n({\mathbb{C}})\simeq K(P_n,1)$、$\mathrm{UConf}_n({\mathbb{C}})\simeq K(B_n,1)$，其中 $B_n\coloneqq\pi_1(\mathrm{UConf}_n({\mathbb{C}}))$ 为 **Artin 辫群**（Artin braid group），$P_n\coloneqq\pi_1(\mathrm{Conf}_n({\mathbb{C}}))$ 为**纯辫群**（pure braid group），且构成短正合列 $1\to P_n\to B_n\to S_n\to 1$；
> 2. 整系数上同调环 $H^*(\mathrm{Conf}_n({\mathbb{C}});{\mathbb{Z}})$ 由 $1$ 次对数形式类 $\omega_{ij}\coloneqq\bigl[\frac{1}{2\pi i}\frac{\mathrm{d}(z_i-z_j)}{z_i-z_j}\bigr]$（$1\le i<j\le n$，约定 $\omega_{ji}=\omega_{ij}$）生成，同构于外代数 $\Lambda_{\mathbb{Z}}[\omega_{ij}]$ 模去全体**Arnold 关系** $\omega_{ij}\omega_{jk}+\omega_{jk}\omega_{ki}+\omega_{ki}\omega_{ij}=0$（$i,j,k$ 两两相异）的商代数，且 Poincaré 多项式为 $\prod_{r=0}^{n-1}(1+rt)$。

**纤维化构造与非球面性证明.** 给定底点 $\mathbf{p}=(p_1,\dots,p_k)\in\mathrm{Conf}_k(M)$，选取两两不相交的坐标开球 $B_1,\dots,B_k\subset M$ 使 $p_i\in B_i$。存在光滑映射族 $\phi\colon (B_1\times\cdots\times B_k)\times M\to M$，使对每个 $\mathbf{x}=(x_1,\dots,x_k)\in\prod B_i$，$\phi_{\mathbf{x}}\in\operatorname{Diff}_c(M)$ 支集落在 $\bigsqcup B_i$ 内且将 $p_i$ 映至 $x_i$（在各独立坐标球上作紧支平移同痕拼合即得）。由此映射 $(\mathbf{x}, y_{k+1},\dots,y_n)\mapsto\bigl(x_1,\dots,x_k,\phi_{\mathbf{x}}(y_{k+1}),\dots,\phi_{\mathbf{x}}(y_n)\bigr)$ 给出 $\pi_{n,k}$ 在开邻域 $\prod_{i=1}^k B_i$ 上的显式局部平凡化。

对 (1)，取 $M={\mathbb{C}}$ 与 $k=n-1$，纤维化 (11.8) 的纤维是挖去 $n-1$ 个点的复平面 ${\mathbb{C}}\setminus\{p_1,\dots,p_{n-1}\}\simeq\bigvee_{r=1}^{n-1} S^1$，其万有覆叠为树（可缩），故 $\pi_m=0$（$m\ge 2$）。对 $n$ 归纳（$n=1$ 时 $\mathrm{Conf}_1({\mathbb{C}})={\mathbb{C}}$ 可缩），代入定理 11.4 的纤维化同伦长正合列立得 $\pi_m(\mathrm{Conf}_n({\mathbb{C}}))=0$（$\forall\,m\ge 2$）；由 $n!$-叶覆叠定理 11.2(2) 知 $\mathrm{UConf}_n({\mathbb{C}})$ 亦非球面且诱导出短正合列 $1\to P_n\to B_n\to S_n\to 1$（该辫群恰为第 13 章纽结与链环的辫表示基础）。对 (2)，在 ${\mathbb{C}}\setminus\{p_1,\dots,p_{n-1}\}$ 上利用 $\omega_{ij}$ 的外代数关系与 Serre 谱序列在 $E_2$ 页坍塌归纳即得 Poincaré 多项式与 Arnold 展示。 $\blacksquare$

## 11.3 有理同伦论导引：Sullivan 极小模型

球面同伦群中的有限挠部分十分复杂，但一旦与 ${\mathbb{Q}}$ 作张量积滤去全部挠元，单连通空间的**有理同伦类型**即可由交换微分分次代数（CDGA，参见卷三·第 17 章）完全刻画。障碍在于奇异上链复形 $C^*(X;{\mathbb{Q}})$ 的杯积仅在同调层交换，上链层并不严格分次交换；而第 3 章光滑流形上的 de Rham 复形 $(\Omega^\bullet(M),\mathrm{d})$ 虽严格分次交换，却限于实系数与光滑流形。Sullivan 的突破是用单纯形上的多项式微分形式弥合二者。

> [!NOTE] 定义 11.19（分段线性多项式微分形式与 Sullivan 极小模型）
> 1. 对每个 $n\ge 0$，定义标准 $n$-单纯形上的**多项式微分形式 CDGA** 为
>
> $$
> A_n^*=\Lambda_{\mathbb{Q}}(t_0,\dots,t_n;\mathrm{d} t_0,\dots,\mathrm{d} t_n)\big/\Bigl(\sum_{i=0}^n t_i-1,\;\sum_{i=0}^n\mathrm{d} t_i\Bigr),
> $$
>
>   其中 $|t_i|=0$、$|\mathrm{d} t_i|=1$。面映射 $\partial_i$ 令 $t_i=0$，退化映射合并相邻重心坐标，使 $A^*_\bullet$ 成为单纯 CDGA。对任意拓扑空间 $X$，记奇异单纯集为 $S_\bullet(X)$，定义**分段线性微分形式 CDGA** 为单纯态射集
>
> $$
> A_{\mathrm{PL}}(X)=\operatorname{Hom}_{\mathbf{sSet}}\bigl(S_\bullet(X),A^*_\bullet\bigr).
> $$
>
>   多项式 Stokes–de Rham 定理表明，单纯形积分 $\int:A_{\mathrm{PL}}(X)\to C^*(X;{\mathbb{Q}})$ 是上链映射，并诱导分次代数同构 $H^*(A_{\mathrm{PL}}(X))\xrightarrow{\sim} H^*(X;{\mathbb{Q}})$。
> 2. 对非负分次 ${\mathbb{Q}}$-向量空间 $V=\bigoplus_{k\ge 1} V^k$，记 $\Lambda V=\operatorname{Sym}(V^{\mathrm{even}})\otimes_{\mathbb{Q}} \Lambda(V^{\mathrm{odd}})$ 为 $V$ 生成的自由分次交换代数。称 CDGA $(\Lambda V,\mathrm{d})$ 为**Sullivan 代数**，若 $V$ 有良序基 $\{v_\alpha\}_{\alpha\in J}$ 满足 $\mathrm{d} v_\beta\in\Lambda V_{<\beta}$；若进一步满足 $\alpha<\beta\Rightarrow |v_\alpha|\le |v_\beta|$，则称其为**极小 Sullivan 代数**。当 $V^1=0$（单连通情形）时，极小性等价于微分纯落入可分解元：
>
> $$
> \mathrm{d}(V)\subseteq\Lambda^{\ge 2} V. \tag{11.9}
> $$
> 3. 空间 $X$ 的**Sullivan 极小模型**是指存在拟同构（在所有上同调上诱导同构的 CDGA 态射）$\varphi:(\Lambda V,\mathrm{d})\xrightarrow{\sim} A_{\mathrm{PL}}(X)$，其中 $(\Lambda V,\mathrm{d})$ 是极小 Sullivan 代数。

> [!IMPORTANT] 定理 11.20（Sullivan 极小模型与有理同伦群读出定理）
> 设 $X$ 为单连通且具**有限有理型**（即每个 $H_k(X;{\mathbb{Q}})$ 有限维）的拓扑空间。则：
>
> 1. $X$ 存在 Sullivan 极小模型 $\varphi:(\Lambda V,\mathrm{d})\xrightarrow{\sim} A_{\mathrm{PL}}(X)$，且在 CDGA 同构意义下唯一；
> 2. 两空间有理同伦等价（存在诱导 $\pi_*(-)\otimes{\mathbb{Q}}$ 同构的映射链）当且仅当它们的 Sullivan 极小模型同构；
> 3. **有理同伦群读出公式**：对一切 $n\ge 2$，存在自然 ${\mathbb{Q}}$-向量空间同构
>
> $$
> V^n\cong\operatorname{Hom}_{\mathbb{Q}}\bigl(\pi_n(X)\otimes_{\mathbb{Z}}{\mathbb{Q}},\,{\mathbb{Q}}\bigr),
>     \quad\text{故}\quad \dim_{\mathbb{Q}}\bigl(\pi_n(X)\otimes_{\mathbb{Z}}{\mathbb{Q}}\bigr)=\dim_{\mathbb{Q}} V^n. \tag{11.10}
> $$

代数背景参见卷三·第 17 章，其存在性与唯一性的按次归纳构造要点如下：按次数递增构造 $V^k$——在每一步先添入闭元生成元以满射覆盖新的上同调类，再添入微分映至多余乘积闭元的消去生成元使映射在低维成为上同调同构；极小性条件 (11.9) 保证微分无一次项，从而拟同构的极小模型必同构（单纯集与 CDGA 间以多项式形式 $A^*_\bullet$ 为对偶对象的 Quillen 伴随对则给出 (2) 中有理同伦范畴的等价，模型范畴语言见卷一·第 17 章）。特别地，微分 $\mathrm{d}$ 的二次部分 $\mathrm{d}_2:V\to\Lambda^2 V$ 对偶地编码了同伦群上的 Whitehead 积。

下面直接手算三大核心几何空间的 Sullivan 极小模型，并读出它们的全部有理同伦群。

> [!IMPORTANT] 命题 11.21（球面与复射影空间的 Sullivan 极小模型及 Serre 有理同伦群）
> 1. **奇维球面 $S^{2k+1}$（$k\ge 1$）**：极小模型为 $(\Lambda(x_{2k+1}),\mathrm{d} x=0)$，其中 $|x|=2k+1$。于是
>
> $$
> \pi_i(S^{2k+1})\otimes_{\mathbb{Z}}{\mathbb{Q}}\cong
>     \begin{cases}
>       {\mathbb{Q}}, & i=2k+1,\\
>       0, & \text{其他}.
>     \end{cases}
> $$
> 2. **偶维球面 $S^{2k}$（$k\ge 1$）**：极小模型为 $(\Lambda(x_{2k},y_{4k-1}),\mathrm{d})$，其中 $|x|=2k$、$|y|=4k-1$，$\mathrm{d} x=0$、$\mathrm{d} y=x^2$。于是
>
> $$
> \pi_i(S^{2k})\otimes_{\mathbb{Z}}{\mathbb{Q}}\cong
>     \begin{cases}
>       {\mathbb{Q}}, & i=2k\;\text{或}\; i=4k-1,\\
>       0, & \text{其他}.
>     \end{cases} \tag{11.11}
> $$
> 3. **复射影空间 ${\mathbb{CP}}^n$（$n\ge 1$）与 ${\mathbb{CP}}^\infty$**：${\mathbb{CP}}^n$ 的极小模型为 $(\Lambda(u_2,x_{2n+1}),\mathrm{d})$（$\mathrm{d} u=0,\mathrm{d} x=u^{n+1}$），故 $\pi_i({\mathbb{CP}}^n)\otimes{\mathbb{Q}}\cong{\mathbb{Q}}$ 仅在 $i=2,2n+1$ 成立，其余为零；${\mathbb{CP}}^\infty$ 的极小模型为 $(\Lambda(u_2),0)$，仅 $\pi_2({\mathbb{CP}}^\infty)\otimes{\mathbb{Q}}\cong{\mathbb{Q}}$ 非零。

**证明.** (1) 因 $|x|=2k+1$ 为奇数，外代数中 $x^2=0$，故 $\Lambda(x)={\mathbb{Q}}\cdot 1\oplus{\mathbb{Q}}\cdot x$，微分全为零，上同调与 $H^*(S^{2k+1};{\mathbb{Q}})$ 同构。取闭形式 $\omega\in A_{\mathrm{PL}}^{2k+1}(S^{2k+1})$ 代表基本类，令 $\varphi(x)=\omega$ 即得 CDGA 拟同构。因 $\mathrm{d}=0\subseteq\Lambda^{\ge 2}V$，此模型极小，由式 (11.10) 读出有理同伦群。

(2) 取闭形式 $\omega\in A_{\mathrm{PL}}^{2k}(S^{2k})$ 代表 $H^{2k}(S^{2k};{\mathbb{Q}})\cong{\mathbb{Q}}$ 的生成元。在偶次对称代数中 $x^2\ne 0$，但 $H^{4k}(S^{2k};{\mathbb{Q}})=0$，故 $\omega^2$ 在 $A_{\mathrm{PL}}(S^{2k})$ 中必为上边缘：存在 $\eta\in A_{\mathrm{PL}}^{4k-1}(S^{2k})$ 使 $\mathrm{d}\eta=\omega^2$。定义 CDGA 态射 $\varphi:\Lambda(x_{2k},y_{4k-1})\to A_{\mathrm{PL}}(S^{2k})$ 为 $\varphi(x)=\omega,\varphi(y)=\eta$，且 $\mathrm{d} x=0,\mathrm{d} y=x^2\in\Lambda^2 V$（满足极小性）。核对 $\Lambda(x,y)$ 的上同调：因 $y^2=0$，全空间基为 $\{x^m,x^m y\}_{m\ge 0}$，微分给出

$$
\mathrm{d}(x^m)=0,\qquad \mathrm{d}(x^m y)=x^m(\mathrm{d} y)=x^{m+2}\qquad (m\ge 0).
$$

由此每个 $x^r$（$r\ge 2$）都是上边缘，而任何非零线性组合 $\sum c_m x^m y$ 的微分非零，故 $H^*(\Lambda(x,y),\mathrm{d})={\mathbb{Q}}\cdot 1\oplus{\mathbb{Q}}\cdot[x]$。于是 $\varphi^*$ 在一切维数同构，$\varphi$ 为 Sullivan 极小模型。由式 (11.10) 立刻读出式 (11.11)。

(3) 对 ${\mathbb{CP}}^n$，取 $\omega\in A_{\mathrm{PL}}^2({\mathbb{CP}}^n)$ 代表 $H^2({\mathbb{CP}}^n;{\mathbb{Q}})$ 生成元。因 $H^*({\mathbb{CP}}^n;{\mathbb{Q}})\cong{\mathbb{Q}}[u]/(u^{n+1})$，必有 $[\omega^{n+1}]=0$，故存在 $\xi\in A_{\mathrm{PL}}^{2n+1}({\mathbb{CP}}^n)$ 满足 $\mathrm{d}\xi=\omega^{n+1}$。置 $\varphi(u)=\omega,\varphi(x)=\xi$ 并令 $\mathrm{d} u=0,\mathrm{d} x=u^{n+1}\in\Lambda^{\ge 2}V$。在基 $\{u^m,u^m x\}_{m\ge 0}$ 上 $\mathrm{d}(u^m x)=u^{m+n+1}$，恰将一切 $u^r$（$r\ge n+1$）消为零且不产生奇维上同调，故 $\varphi$ 为拟同构。对 ${\mathbb{CP}}^\infty$，$H^*({\mathbb{CP}}^\infty;{\mathbb{Q}})={\mathbb{Q}}[u]$ 无截断关系，直接由 $(\Lambda(u_2),0)$ 建模。 $\blacksquare$

命题 11.21(1)–(2) 用不到十行纯代数运算便再现了 Serre 有限性定理的有理核心：对一切 $i>n$，$\pi_i(S^n)$ 全为有限群，**唯一例外**是偶维球面上的 $\pi_{4k-1}(S^{2k})$（秩为 $1$，含一个 ${\mathbb{Z}}$ 直和项，在 $k=1,2$ 时正由复与四元数 Hopf 映射生成）。

> [!NOTE] 两套视角贯通：几何纤维化、上同调可表性与模型范畴代数化
> 回顾本章三条主线，它们共同勾勒出“从几何到代数再回几何”的闭环：
>
> 1. **映射方向的对偶性**：同伦群 $\pi_n(X)=[S^n,X]_*$ 从球面*映入* $X$，因球面自身高阶同伦结构复杂而难以直接计算；上同调 $H^n(X;G)\cong[X,K(G,n)]$ 则是从 $X$ *映出*到仅在单维非平凡的 $K(G,n)$，借助胞腔与线性代数则易于计算。
> 2. **局部到整体的谱序列机制**：纤维化把复杂空间拆成底空间 $B$ 与纤维 $F$；同伦群用长正合列精确耦合（每三项相接），上同调则用 Serre 谱序列逐页逼近（微分 $\mathrm{d}_r$ 精确度量空间偏离直积 $B\times F$ 的整体扭曲障碍）。
> 3. **有理化的 Quillen 等价**：结合卷一·第 17 章模型范畴与卷三·第 17 章 CDGA，一旦与 ${\mathbb{Q}}$ 张量舍弃素数挠，单连通有限型空间的全部有理同伦信息便无损压缩进极小模型 $(\Lambda V,\mathrm{d})$——余下的素数挠部分，将在第 12 章的 Steenrod 代数与稳定同伦论中进一步研究。

## 11.4 拓扑镜像：Hopf 纤维化环绕数与有理极小模型校验

球面高阶同伦群 $\pi_i(S^n)$ 在低维呈现“规整规律与素数挠混沌并存”的独特格局，下表摘录 $1\le n\le 6$、$1\le i\le 8$ 的经典结果（对角线为 ${\mathbb{Z}}$，斜对角线逐步稳定，而 $\pi_3(S^2)$ 与 $\pi_7(S^4)$ 出现自由项 ${\mathbb{Z}}$）：

| $n\backslash i$ | $1$ | $2$ | $3$ | $4$ | $5$ | $6$ | $7$ | $8$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $1$ | ${\mathbb{Z}}$ | $0$ | $0$ | $0$ | $0$ | $0$ | $0$ | $0$ |
| $2$ | $0$ | ${\mathbb{Z}}$ | ${\mathbb{Z}}$ | ${\mathbb{Z}}/2$ | ${\mathbb{Z}}/2$ | ${\mathbb{Z}}/12$ | ${\mathbb{Z}}/2$ | ${\mathbb{Z}}/2$ |
| $3$ | $0$ | $0$ | ${\mathbb{Z}}$ | ${\mathbb{Z}}/2$ | ${\mathbb{Z}}/2$ | ${\mathbb{Z}}/12$ | ${\mathbb{Z}}/2$ | ${\mathbb{Z}}/2$ |
| $4$ | $0$ | $0$ | $0$ | ${\mathbb{Z}}$ | ${\mathbb{Z}}/2$ | ${\mathbb{Z}}/2$ | ${\mathbb{Z}}\oplus{\mathbb{Z}}/12$ | $({\mathbb{Z}}/2)^2$ |
| $5$ | $0$ | $0$ | $0$ | $0$ | ${\mathbb{Z}}$ | ${\mathbb{Z}}/2$ | ${\mathbb{Z}}/2$ | ${\mathbb{Z}}/24$ |
| $6$ | $0$ | $0$ | $0$ | $0$ | $0$ | ${\mathbb{Z}}$ | ${\mathbb{Z}}/2$ | ${\mathbb{Z}}/2$ |

Hopf 映射 $\eta:S^3\to S^2$ 之所以代表 $\pi_3(S^2)\cong{\mathbb{Z}}$ 的生成元，有一个直观的三维几何刻画：对底球面 $S^2$ 上任意两个不同正则值 $p_1,p_2$，其原像纤维圆环 $F_{p_1},F_{p_2}\subset S^3$ 经球极投影 $\sigma:S^3\setminus\{N\}\to{\mathbb{R}}^3$ 变为两条互不相交的空间闭合曲线 $\gamma_1,\gamma_2\subset{\mathbb{R}}^3$，它们的 **Gauss 环绕数**

$$
\operatorname{lk}(\gamma_1,\gamma_2)=\frac{1}{4\pi}\oint_{\gamma_1}\oint_{\gamma_2}
  \frac{(\gamma_1(s)-\gamma_2(t))\cdot(\gamma_1'(s)\times\gamma_2'(t))}{\|\gamma_1(s)-\gamma_2(t)\|^3}\,\mathrm{d} s\,\mathrm{d} t
$$

恰好等于 $\eta$ 的 Hopf 不变量 $\pm 1$。以下纯 NumPy 代码显式实现式 (11.4)、求取底点原像并作解析切向量的球极投影，以周期梯形法高精度验证多对 Hopf 纤维的环绕数恒为 $+1$，同时自动比对球面低维同伦群自由秩与 Sullivan 极小模型维数。

——

#### 数值与代码镜像：Hopf 纤维环绕积分与球面极小模型自动校验

```python
import numpy as np

def hopf_map(z1, z2):
    # Hopf 映射 S3 到 S2
    x = 2.0 * np.real(z1 * np.conj(z2))
    y = 2.0 * np.imag(z1 * np.conj(z2))
    z = np.abs(z1)**2 - np.abs(z2)**2
    return np.stack([x, y, z], axis=-1)

def hopf_fiber_r3(theta, phi, n_pts=128):
    # 求底点原像纤维并作球极投影及切向量解析计算
    t = np.linspace(0.0, 2.0 * np.pi, n_pts, endpoint=False)
    z1 = np.cos(theta / 2.0) * np.exp(1j * (t + phi))
    z2 = np.sin(theta / 2.0) * np.exp(1j * t)
    p = hopf_map(z1, z2)
    err = float(np.max(np.linalg.norm(p - p[0], axis=-1)))
    x1, x2 = np.real(z1), np.imag(z1)
    x3, x4 = np.real(z2), np.imag(z2)
    denom = 1.0 - x4
    c = np.stack([x1, x2, x3], axis=-1) / denom[:, None]
    # 沿纤维 dz1=i*z1, dz2=i*z2, 故 dx=(-x2,x1,-x4,x3)
    dc = (np.stack([-x2, x1, -x4], axis=-1)
          + x3[:, None] * c) / denom[:, None]
    return c, dc, err

def gauss_linking(c1, dc1, c2, dc2):
    # 周期梯形法计算 Gauss 环绕积分
    dt1 = 2.0 * np.pi / len(c1)
    dt2 = 2.0 * np.pi / len(c2)
    diff = c1[:, None, :] - c2[None, :, :]
    r3 = np.linalg.norm(diff, axis=-1)**3
    cr = np.cross(dc1[:, None, :], dc2[None, :, :])
    val = np.sum(np.sum(diff * cr, axis=-1) / r3)
    return float(val * dt1 * dt2 / (4.0 * np.pi))

pairs = [((np.pi/2, 0.0), (np.pi/2, np.pi/2)),
         ((np.pi/3, 0.2), (2*np.pi/3, 1.7)),
         ((0.4, 1.0), (1.9, 4.2))]
for (t1, p1), (t2, p2) in pairs:
    c1, dc1, e1 = hopf_fiber_r3(t1, p1)
    c2, dc2, e2 = hopf_fiber_r3(t2, p2)
    lk = gauss_linking(c1, dc1, c2, dc2)
    print(f"lk={lk:+.14f}, err={max(e1, e2):.2e}")

# 球面低维同伦群自由秩表与 Sullivan 极小模型生成元维数校验
free_rk = {2: {2: 1, 3: 1}, 3: {3: 1}, 4: {4: 1, 7: 1},
           5: {5: 1}, 6: {6: 1, 11: 1}}
for n in range(2, 7):
    vd = {n: 1} if n % 2 else {n: 1, 2 * n - 1: 1}
    print(f"S^{n}: V={vd}, match={vd == free_rk[n]}")
```

**实测数值输出**：

```text
lk=+1.00000000000000, err=5.91e-16
lk=+1.00000000000000, err=5.82e-16
lk=+1.00000000000000, err=9.37e-16
S^2: V={2: 1, 3: 1}, match=True
S^3: V={3: 1}, match=True
S^4: V={4: 1, 7: 1}, match=True
S^5: V={5: 1}, match=True
S^6: V={6: 1, 11: 1}, match=True
```

**结果解读**：三组任选底点原像在机器精度 $10^{-16}$ 内严格映至单点（验证其为 Hopf 纤维）；由于解析切向量使被积函数光滑周期，仅 $128$ 个节点便实现 $14$ 位有效数字的谱收敛，$\operatorname{lk}(F_{p_1},F_{p_2})=+1$ 直接印证 Hopf 纤维两两相扣（Hopf 不变量为 $1$），直观解释了为何 $\eta$ 不可零伦且生成 $\pi_3(S^2)\cong{\mathbb{Z}}$；第二部分校验了 $S^2$ 至 $S^6$ 的 Sullivan 极小模型生成元维数与同伦群自由秩完全吻合。

——

## 本章习题

1. **11.1** **[基础]**  设 $n\ge 2$。利用覆叠空间与纤维化长正合列证明：(a) 对一切 $k\ge 2$ 有 $\pi_k({\mathbb{RP}}^n)\cong\pi_k(S^n)$，且 $\pi_2({\mathbb{CP}}^n)\cong{\mathbb{Z}}$、$\pi_k({\mathbb{CP}}^n)\cong\pi_k(S^{2n+1})$（$k\ge 3$）；(b) 任意连续映射 $f:S^2\to T^2$ 必零伦（即同伦于常值映射）。
2. **11.2** **[基础]**  利用四元数 Hopf 纤维化 $S^3\hookrightarrow S^7\to S^4$ 的同伦长正合列，结合 $\pi_i(S^7)=0$（$i<7$）及已知有限群事实 $\pi_7(S^3)\cong{\mathbb{Z}}/2$，证明：(a) 对一切 $1\le k\le 6$ 有 $\pi_k(S^4)\cong\pi_{k-1}(S^3)$（从而 $\pi_4(S^4)\cong{\mathbb{Z}},\pi_5(S^4)\cong{\mathbb{Z}}/2$）；(b) $\pi_7(S^4)$ 包含一个与 ${\mathbb{Z}}$ 同构的无限循环子群。
3. **11.3** **[进阶]**  设 $F\hookrightarrow E\xrightarrow{p} B$ 是单连通底空间上的 Serre 纤维化。利用上同调 Serre 谱序列证明：(a) 对四元数 Hopf 纤维化 $S^3\to S^7\to S^4$，其 Gysin 序列中的 Euler 类 $e\in H^4(S^4;{\mathbb{Z}})$ 必为生成元 $\pm 1$；(b) 若 $S^2\to E\to S^2$ 为任意底空间是 $S^2$ 的 $S^2$-纤维化，则整系数 Serre 谱序列在 $E_2$ 页坍塌（$E_2=E_\infty$），故 $H^k(E;{\mathbb{Z}})$ 加法同构于 $H^k(S^2\times S^2;{\mathbb{Z}})$。
4. **11.4** **[进阶]**  特殊酉群 $\mathrm{SU}(3)$ 通过在 ${\mathbb{C}}^3$ 上作用给出纤维化 $\mathrm{SU}(2)\hookrightarrow\mathrm{SU}(3)\to S^5$，且 $\mathrm{SU}(2)\cong S^3$。利用 Serre 谱序列（或 Wang 序列）计算整系数上同调环 $H^*(\mathrm{SU}(3);{\mathbb{Z}})\cong\Lambda_{\mathbb{Z}}(x_3,x_5)$，并写出 $\mathrm{SU}(3)$ 的 Sullivan 极小模型以读出全部有理同伦群 $\pi_i(\mathrm{SU}(3))\otimes_{\mathbb{Z}}{\mathbb{Q}}$。
5. **11.5** **[挑战]**  构造球面楔和 $X=S^2\vee S^2$ 的 Sullivan 极小模型 $(\Lambda V,\mathrm{d})$ 直至 $4$ 次生成元（明确给出 $V^2,V^3,V^4$ 的基及其微分公式，并验证至 $5$ 次上同调同构），由此精确算出 $\dim_{\mathbb{Q}}\bigl(\pi_k(S^2\vee S^2)\otimes{\mathbb{Q}}\bigr)$ 对 $k=2,3,4$ 的值。
6. **11.6** **[编程]**  编写自包含 Python（NumPy）程序完成两项验证：(a) 显式实现四元数 Hopf 映射 $\pi_{{\mathbb{H}}}:S^7\subset{\mathbb{H}}^2\to S^4\subset{\mathbb{H}}\times{\mathbb{R}}$，$\pi_{{\mathbb{H}}}(q_1,q_2)=(2q_1\bar q_2,|q_1|^2-|q_2|^2)$，在 $S^7$ 上随机采样 $100$ 组点与单位四元数 $u\in S^3$，检验像的单位范数误差与右 $S^3$ 不变性 $\pi_{{\mathbb{H}}}(q_1u,q_2u)=\pi_{{\mathbb{H}}}(q_1,q_2)$；(b) 对 ${\mathbb{CP}}^n$（$n=1,2,3$）的 Sullivan 极小模型 $(\Lambda(u_2,x_{2n+1}),\mathrm{d} x=u^{n+1})$ 显式构造低次微分矩阵，数值计算各维有理 Betti 数并与 $H^*({\mathbb{CP}}^n;{\mathbb{Q}})$ 对照。
