# 第 4 章 可表函子与米田引理——范畴论的核心定理

> [!TIP] 从“单个核点”结晶出的整个宇宙
> 如果说前面三章为你搭建了范畴论的语法（对象、态射、函子与自然变换），那么本章将迎来整门学科当之无愧的皇冠——**米田引理（Yoneda Lemma）**。正如 Eugenia Cheng 所打趣的：“范畴论研究者的日常工作，某种意义上就是弄清楚眼前这个数学现象在哪种意义下是米田引理的特例。”
>
> 这一引理的诞生本身就充满传奇色彩。据 Saunders Mac Lane 回忆，1954–1955 年间日本数学家米田信夫（Nobuo Yoneda）旅居法国，Mac Lane 慕名在巴黎北站（Gare du Nord）的咖啡馆里采访他，谈兴未尽，一直聊到米田登上的列车发车前的最后一刻——就在这场站台对话中，Mac Lane 听到了这个惊人的引理，并亲手为它命名。
>
>
> - **探测与投影**：固定范畴 $\mathcal{C}$ 中的一个对象 $S$，协变态射函子 $\mathcal{C}(S,-) : \mathcal{C} \to \mathbf{Set}$ 仿佛把 $S$ 当作一根“探针”去探测任意对象 $X$ 内部有哪些形如 $S$ 的结构；逆变态射函子 $\mathcal{C}(-,S) : \mathcal{C}^{\mathrm{op}} \to \mathbf{Set}$ 则仿佛把 $S$ 当作一块“屏幕”，记录从 $X$ 投射到 $S$ 上的所有观测方式。
> - **全景航拍**：不同的对象 $A$ 各自以 $H^A = \mathcal{C}(A,-)$ 的视角“观看”整个范畴，如同航拍飞机在不同坐标拍下的局部照片；所有视角拼在一起不仅彼此相容，而且完整决定了原范畴的一切信息。
> - **单核结晶**：自然变换的约束极强。给定从态射函子 $\mathcal{C}(A,-)$ 到任意集合值函子 $F$ 的自然变换 $\alpha$，一旦你定下单个“晶核”——即恒等态射 $\mathrm{id}_A$ 在 $\alpha_A$ 下的像 $\alpha_A(\mathrm{id}_A) \in F(A)$——自然性便会沿着 $\mathcal{C}$ 中所有箭头向外“结晶蔓延”，唯一地决定 $\alpha$ 在每一个对象、每一个态射上的全部取值。

## 4.1 可表函子与广义元素

在一般范畴 $\mathcal{C}$ 中，对象并没有集合论意义上的“内部元素”；然而，只要 $\mathcal{C}$ 是**局部小范畴（locally small category）**——即任意两对象 $A, B$ 之间的态射集 $\mathcal{C}(A, B)$ 都是一个（小）集合——我们就能借助集合范畴 $\mathbf{Set}$，通过对象之间的态射来“看见”对象的内部结构。

> [!NOTE] 定义 4.1（态射函子与可表函子）
> 设 $\mathcal{C}$ 为局部小范畴，$A \in \operatorname{Ob}(\mathcal{C})$。
>
> 1. **协变态射函子（covariant hom-functor）** $H^A = \mathcal{C}(A, -) : \mathcal{C} \to \mathbf{Set}$ 定义如下：
>     对每个对象 $B \in \mathcal{C}$，令 $H^A(B) = \mathcal{C}(A, B)$；对每个态射 $g : B \to B'$，定义映射
>
> $$
> H^A(g) = \mathcal{C}(A, g) = g_* : \mathcal{C}(A, B) \to \mathcal{C}(A, B'), \qquad p \mapsto g \circ p.
> $$
>
>     协变函子 $F : \mathcal{C} \to \mathbf{Set}$ 称为**可表的（representable）**，若存在对象 $A \in \mathcal{C}$ 及自然同构 $\alpha : H^A \cong F$。二元组 $(A, \alpha)$ 称为 $F$ 的一个**表示（representation）**，$A$ 称为**表示对象（representing object）**。
> 2. **逆变态射函子（contravariant hom-functor）** $H_A = \mathcal{C}(-, A) : \mathcal{C}^{\mathrm{op}} \to \mathbf{Set}$ 定义如下：
>     对每个对象 $B \in \mathcal{C}$，令 $H_A(B) = \mathcal{C}(B, A)$；对每个态射 $g : B' \to B$，定义映射
>
> $$
> H_A(g) = \mathcal{C}(g, A) = g^* : \mathcal{C}(B, A) \to \mathcal{C}(B', A), \qquad p \mapsto p \circ g.
> $$
>
>     预层（逆变集合值函子）$X : \mathcal{C}^{\mathrm{op}} \to \mathbf{Set}$ 称为**可表的**，若存在对象 $A \in \mathcal{C}$ 及自然同构 $\alpha : H_A \cong X$。
> 3. 两者可统一为**双变态射函子** $\operatorname{Hom}_{\mathcal{C}} : \mathcal{C}^{\mathrm{op}} \times \mathcal{C} \to \mathbf{Set}$，将 $(A, B)$ 映至 $\mathcal{C}(A, B)$，将态射对 $(f : A' \to A,\, g : B \to B')$ 映至前复合兼后复合映射 $p \mapsto g \circ p \circ f$。

只有取值于 $\mathbf{Set}$ 的函子才能谈论“可表性”。直观上，协变可表函子刻画的是对象 $A$ 的**“映出（mapping out）”泛性质**（$A$ 如何看世界，常对应“自由构造”），而逆变可表函子刻画的是对象 $A$ 的**“映入（mapping in）”泛性质**（世界如何看 $A$，常对应“余自由”或“分类”构造）。

为了进一步把“没有元素的一般范畴”翻译成几何与代数直觉，我们采用 Lawvere 倡导的**广义元素**视角：

> [!NOTE] 定义 4.2（广义元素）
> 设 $A, S$ 是范畴 $\mathcal{C}$ 中的对象。从 $S$ 到 $A$ 的态射 $p : S \to A$ 称为对象 $A$ 的一个**形状为 $S$ 的广义元素（generalized element of shape $S$）**（在几何语境下亦称“形状为 $S$ 的图形”）。于是 $H^S(A) = \mathcal{C}(S, A)$ 便是 $A$ 的所有 $S$-形广义元素构成的集合。

#### 例 4.3（横跨数学各大分支的可表函子全景）

许多数学家每天都在使用的核心概念，本质上都是可表函子：

  
  
  
  
| 范畴与函子 | 方差 | 表示对象 $A$ | 直觉与广义元素含义 |
| --- | --- | --- | --- |
| $\mathrm{id}_{\mathbf{Set}} : \mathbf{Set} \to \mathbf{Set}$ | 协 | $1 = \{*\}$ | 普通元素即形状为 $1$ 的态射 $1 \to X$ |
| $U : \mathbf{Top} \to \mathbf{Set}$ | 协 | 单点空间 $1$ | 拓扑空间的点 $1 \to X$ |
| $\operatorname{Loop} : \mathbf{Top}_* \to \mathbf{Set}$ | 协 | 基点圆周 $S^1$ | 基点闭路 $S^1 \to X$（同伦类表出 $\pi_1$） |
| $U : \mathbf{Grp} \to \mathbf{Set}$ | 协 | 整数加群 $\mathbb{Z}$ | 群同态 $\mathbb{Z} \to G$ 由 $1$ 的像唯一决定 |
| $U_p : \mathbf{Grp} \to \mathbf{Set}$ | 协 | $\mathbb{Z}/p\mathbb{Z}$ | 群同态 $\mathbb{Z}/p\mathbb{Z} \to G$ 对应满足 $g^p = e$ 的元素 |
| $U : \mathbf{CRing} \to \mathbf{Set}$ | 协 | $\mathbb{Z}[x]$ | 环同态 $\mathbb{Z}[x] \to R$ 由不定元 $x$ 的像决定 |
| $(-)^\times : \mathbf{Ring} \to \mathbf{Set}$ | 协 | $\mathbb{Z}[x, x^{-1}]$ | 环同态将 $x$ 映到可逆元 $R^\times$ |
| $\{(a,b)\in R^2 \mid a^2+b^2=1\}$ | 协 | $\mathbb{Z}[x,y]/(x^2+y^2-1)$ | 交换环 $R$ 中方程解即该商环的广义元素$^*$ |
| $\operatorname{Ob}, \operatorname{Mor}, \operatorname{Iso} : \mathbf{Cat} \to \mathbf{Set}$ | 协 | $\mathbf{1}, \mathbf{2}, \mathbf{I}$ | 自由对象、行走箭头 $\mathbf{2}$、行走同构 $\mathbf{I}$ |
| $\operatorname{Vert}, \operatorname{Edge} : \mathbf{MGraph} \to \mathbf{Set}$ | 协 | $G_0, G_1$ | 用单点/单边图探测有向多重图顶点与边 |
| $\operatorname{Bilin}(V, W; -)$ | 协 | $V \otimes_k W$ | 双线性映射 $V\times W \to U$ 即 $V\otimes_k W \to U$ |
| 幂集 $\mathcal{P} : \mathbf{Set}^{\mathrm{op}} \to \mathbf{Set}$ | 逆 | $\Omega = \{\top, \bot\}$ | 子集 $A' \subseteq A$ 对应特征函数 $\chi_{A'}$ |
| 开/闭集 $\mathcal{O}, \mathcal{C}$ | 逆 | Sierpinski $S$ | 开集与闭集均由连续映射 $X \to S$ 分类 |
| $\mathbf{Set}(- \times A, B)$ | 逆 | 函数空间 $B^A$ | 柯里化 $\mathbf{Set}(X\times A, B) \cong \mathbf{Set}(X, B^A)$ |
| 对偶 $U(-)^* : \mathbf{Vect}_k^{\mathrm{op}} \to \mathbf{Set}$ | 逆 | 一维空间 $k$ | 对偶向量即线性泛函 $V \to k$ |
| $H^n(-; A) : \mathbf{Htpy}_{\mathrm{CW}}^{\mathrm{op}} \to \mathbf{Set}$ | 逆 | $K(A, n)$ | 奇异上同调类对应到 $K(A,n)$ 的同伦类 |

（注$^*$：表第 8 行为 $\mathbf{CRing} \to \mathbf{Set}$；若换作非交换环范畴 $\mathbf{Ring}$，表示对象须改为自由非交换商环 $\mathbb{Z}\langle x,y\rangle/(x^2+y^2-1)$。）

值得特别玩味的是 Sierpinski 空间 $S = \{0, 1\}$（其开集为 $\{\emptyset, \{1\}, \{0,1\}\}$，即 $1$ 是开点而 $0$ 是闭点）。连续映射 $f : X \to S$ 既由开点原像 $f^{-1}(1) \in \mathcal{O}(X)$ 唯一决定，也由闭点原像 $f^{-1}(0) \in \mathcal{C}(X)$ 唯一决定。于是两条自然同构复合 $\mathcal{O} \cong \mathbf{Top}(-, S) \cong \mathcal{C}$ 恰好给出“开集取补得闭集”的自然同构！

反面例子同样富有启发性：拓扑空间和多重图的**连通分支函子** $\pi_0 : \mathbf{Top} \to \mathbf{Set}$ 与 $\pi_0 : \mathbf{MGraph} \to \mathbf{Set}$ 都*不是*可表函子，因为任意单射（例如把两个孤立点嵌入线段 $[0,1]$）经 $\pi_0$ 后可能坍缩为非单射，违反可表函子必保单态射的性质（见习题 4.3）。

随机挑选一个集合值函子通常并不可表，但代数与拓扑中绝大多数**遗忘函子**都可表，其背后正是将在第 6 章深入展开的“自由–遗忘伴随”：

> [!IMPORTANT] 命题 4.4（带左伴随的集合值函子皆可表）
> 设 $\mathcal{A}$ 是局部小范畴，若函子 $G : \mathcal{A} \to \mathbf{Set}$ 存在左伴随 $F : \mathbf{Set} \to \mathcal{A}$，则 $G$ 可表，且由自由对象 $F(1)$ 表示，即 $G \cong H^{F(1)} = \mathcal{A}(F(1), -)$。

**证明.** 对任意 $A \in \mathcal{A}$，结合 $\mathrm{id}_{\mathbf{Set}} \cong \mathbf{Set}(1, -)$ 与伴随关系的自然双射，有关于 $A$ 自然的双射链

$$
G(A) \cong \mathbf{Set}(1, G(A)) \cong \mathcal{A}(F(1), A) = H^{F(1)}(A),
$$

由此即得自然同构 $G \cong H^{F(1)}$。例如，自由群在单点集上的值为 $\mathbb{Z}$，自由 $k$-向量空间在单点集上的值为 $k$，自由交换环在单点集上的值为 $\mathbb{Z}[x]$，于是对应遗忘函子分别由 $\mathbb{Z}, k, \mathbb{Z}[x]$ 表示。 $\blacksquare$

## 4.2 米田引理的严格陈述与完整证明

固定局部小范畴 $\mathcal{C}$、对象 $A \in \mathcal{C}$ 以及任意预层 $X \in [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$。从可表预层 $H_A = \mathcal{C}(-, A)$ 到 $X$ 究竟有多少个自然变换？换言之，预层范畴中的态射集 $[\mathcal{C}^{\mathrm{op}}, \mathbf{Set}](H_A, X)$ 是什么？为便于直观暖身，先看对偶的**协变情形** $[\mathcal{C}, \mathbf{Set}](H^A, F)$ 下的两个经典特例：

- **序数范畴 $\omega = (0 \to 1 \to 2 \to \cdots)$**：函子 $F : \omega \to \mathbf{Set}$ 是一串集合与映射 $F_0 \xrightarrow{f_0} F_1 \xrightarrow{f_1} \cdots$。可表函子 $\omega(k, -)$ 在 $n < k$ 时取空集 $\emptyset$，在 $n \ge k$ 时取单点集 $\{*\}$。要给出自然变换 $\alpha : \omega(k, -) \Rightarrow F$，对 $n < k$ 只有唯一的空映射；对 $n \ge k$ 每个分量 $\alpha_n$ 只是挑出一个元素 $x_n \in F_n$，而自然性强制要求 $x_{n+1} = f_n(x_n)$。因此一旦任选 $x_k = \alpha_k(\mathrm{id}_k) \in F_k$，后续所有分量即被归纳唯一锁定！
- **单对象群范畴 $BG$**：设 $G$ 为群，看作只有一个对象 $\bullet$ 的范畴 $BG$。协变函子 $X : BG \to \mathbf{Set}$ 即左 $G$-集合；唯一的可表函子 $BG(\bullet, -)$ 即 $G$ 通过左乘作用在自身上（左正则表示）。自然变换 $\phi : G \Rightarrow X$ 即 $G$-等变映射，满足 $\phi(g \cdot h) = g \cdot \phi(h)$。取 $h = e$（即 $\mathrm{id}_\bullet$），立即强制 $\phi(g) = g \cdot \phi(e)$；反之，任取 $x \in X$ 令 $\phi(g) = g \cdot x$ 必给出合法的 $G$-等变映射。故 $\operatorname{Hom}_{G\text{-}\mathbf{Set}}(G, X) \cong X$。

还有一个绝妙的启发式检验可以帮助预判结论：给定输入 $(A, X)$，我们构造了集合 $[\mathcal{C}^{\mathrm{op}}, \mathbf{Set}](H_A, X)$；仅凭这一对输入，最朴素还能构造出什么集合？只有 $X(A)$！更深一层，若米田引理不成立，那么从任意预层 $X$ 出发定义新预层 $X'(A) = [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}](H_A, X)$，我们就可能一路迭代出无穷多个彼此不同的预层 $X, X', X'', \dots$；而米田引理断言这一高塔在第一步就坍缩为 $X' \cong X$。

> [!IMPORTANT] 定理 4.5（米田引理）
> 设 $\mathcal{C}$ 为局部小范畴。
>
> 1. **逆变（预层）形式**：对任意对象 $A \in \mathcal{C}$ 与任意预层 $X : \mathcal{C}^{\mathrm{op}} \to \mathbf{Set}$，存在双射
>
> $$
> \Phi_{A, X} : [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}](H_A, X) \xrightarrow{\;\sim\;} X(A), \qquad \alpha \longmapsto \alpha_A(\mathrm{id}_A),
> $$
>
>     且该双射对 $A \in \mathcal{C}$ 与 $X \in [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ **双边自然**。
> 2. **协变形式（对偶）**：对任意对象 $A \in \mathcal{C}$ 与任意协变函子 $F : \mathcal{C} \to \mathbf{Set}$，存在双射
>
> $$
> [\mathcal{C}, \mathbf{Set}](H^A, F) \xrightarrow{\;\sim\;} F(A), \qquad \alpha \longmapsto \alpha_A(\mathrm{id}_A),
> $$
>
>     且对 $A \in \mathcal{C}$ 与 $F \in [\mathcal{C}, \mathbf{Set}]$ 双边自然。

> **注 4.6（大小问题的一个惊喜）**：
当 $\mathcal{C}$ 仅仅局部小而非小范畴时，两预层之间的所有自然变换全体先验上可能是一个真类（未必构成小集合）。但下面双射的构造性证明自动表明，$[\mathcal{C}^{\mathrm{op}}, \mathbf{Set}](H_A, X)$ 与小集合 $X(A)$ 等势，因此它本身必然是一个**小集合**！此外，“双边自然”的严格含义是：复合双函子

$$
\begin{aligned}
\mathcal{C}^{\mathrm{op}} \times [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]
    &\xrightarrow{\;\mathbf{y}^{\mathrm{op}} \times \mathrm{id}\;} [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]^{\mathrm{op}} \times [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}] \xrightarrow{\;\operatorname{Hom}\;} \mathbf{Set}, \\
  (A, X) &\longmapsto [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}](H_A, X)
\end{aligned}
$$

与求值双函子 $\operatorname{ev} : \mathcal{C}^{\mathrm{op}} \times [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}] \to \mathbf{Set},\; (A, X) \mapsto X(A)$ 之间存在自然同构。

米田引理的证明看似篇幅较长，实际上每一步都“别无选择”，堪称学习范畴论追图技艺的最佳范本。下面我们给出逆变形式的**完整证明**（协变形式仅需将 $\mathcal{C}$ 换作 $\mathcal{C}^{\mathrm{op}}$ 即可立得）。

**米田引理的完整证明.** **第一步：构造互逆映射 $\Phi$ 与 $\Psi$。**
固定 $A \in \mathcal{C}$ 与 $X : \mathcal{C}^{\mathrm{op}} \to \mathbf{Set}$。为了简洁，将函子 $X$ 作用在态射 $f$ 上的映射简记为 $Xf$。

- 定义 $\Phi : [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}](H_A, X) \to X(A)$ 为在恒等态射处求值：
    
$$
\Phi(\alpha) \coloneqq \alpha_A(\mathrm{id}_A) \in X(A).
$$
- 反向定义 $\Psi : X(A) \to [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}](H_A, X)$：给定元素 $x \in X(A)$，我们需要构造自然变换 $\Psi(x) : H_A \Rightarrow X$。对任意对象 $B \in \mathcal{C}$ 及态射 $f \in H_A(B) = \mathcal{C}(B, A)$，由于 $Xf : X(A) \to X(B)$，唯一自然的选择是令
    
$$
\Psi(x)_B(f) \coloneqq (Xf)(x) \in X(B).
$$

**第二步：验证 $\Psi(x)$ 确为自然变换。**
任取 $\mathcal{C}$ 中态射 $g : B' \to B$，需要验证下图交换：

```mermaid
flowchart LR
    n0_0["C(B, A)"]
    n0_1["C(B', A)"]
    n1_0["X(B)"]
    n1_1["X(B')"]
    n0_0 -->|"H_A(g) = -∘ g"| n0_1
    n0_0 -->|"\Psi(x)_B"| n1_0
    n0_1 -->|"\Psi(x)_B'"| n1_1
    n1_0 -->|"Xg"| n1_1
```

对任意 $f \in \mathcal{C}(B, A)$，沿右下方路径计算得 $\Psi(x)_{B'}(f \circ g) = X(f \circ g)(x)$；沿左下方路径计算得 $(Xg)(\Psi(x)_B(f)) = (Xg)((Xf)(x))$。因为 $X : \mathcal{C}^{\mathrm{op}} \to \mathbf{Set}$ 是逆变函子，故 $X(f \circ g) = Xg \circ Xf$，两者严格相等！因此 $\Psi(x)$ 是合法的自然变换。

**第三步：验证 $\Phi$ 与 $\Psi$ 互为逆映射。**

- 对任意 $x \in X(A)$，由函子保恒等态射立即得到
    
$$
(\Phi \circ \Psi)(x) = \Psi(x)_A(\mathrm{id}_A) = (X\mathrm{id}_A)(x) = \mathrm{id}_{X(A)}(x) = x.
$$
- 对任意自然变换 $\alpha : H_A \Rightarrow X$，欲证 $\Psi(\Phi(\alpha)) = \alpha$，需对一切对象 $B \in \mathcal{C}$ 与一切态射 $f : B \to A$ 证明 $\Psi(\alpha_A(\mathrm{id}_A))_B(f) = \alpha_B(f)$，亦即证明**米田基本恒等式**：
    
$$
(Xf)(\alpha_A(\mathrm{id}_A)) = \alpha_B(f).
$$

    考察 $\alpha$ 关于态射 $f : B \to A$ 的自然性方框：
    
```mermaid
flowchart LR
    n0_0["C(A, A)"]
    n0_1["C(B, A)"]
    n1_0["X(A)"]
    n1_1["X(B)"]
    n0_0 -->|"H_A(f) = -∘ f"| n0_1
    n0_0 -->|"α_A"| n1_0
    n0_1 -->|"α_B"| n1_1
    n1_0 -->|"Xf"| n1_1
```

    将左上角的恒等态射 $\mathrm{id}_A \in \mathcal{C}(A, A)$ 沿两条路径追踪到右下角：上右路径给出 $\alpha_B(\mathrm{id}_A \circ f) = \alpha_B(f)$，左下路径给出 $(Xf)(\alpha_A(\mathrm{id}_A))$。方框交换直接导出上述米田基本恒等式！由此 $\Psi \circ \Phi = \mathrm{id}$，双射性证毕。

**第四步：验证双边自然性。**
利用两个省力引理：第一，要证明一族双射自然，只需证明其中单方向（此处取 $\Phi$）自然，其逆自动自然；第二，双变量变换的自然性等价于分别对每个固定变量自然。

1. **对 $A$ 的自然性**：固定 $X \in [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$，任取态射 $h : B \to A$，它诱导出预层自然变换 $H_h = h_* : H_B \Rightarrow H_A$（后复合 $h \circ -$）。需证下图交换：
    
```mermaid
flowchart LR
    n0_0["[C^op, Set](H_A, X)"]
    n0_1["[C^op, Set](H_B, X)"]
    n1_0["X(A)"]
    n1_1["X(B)"]
    n0_0 -->|"-∘ H_h"| n0_1
    n0_0 -->|"\Phi_A,X"| n1_0
    n0_1 -->|"\Phi_B,X"| n1_1
    n1_0 -->|"Xh"| n1_1
```

    对任意 $\alpha : H_A \Rightarrow X$，沿上右路径计算：
    
$$
\Phi_{B,X}(\alpha \circ H_h) = (\alpha \circ H_h)_B(\mathrm{id}_B) = \alpha_B\bigl((H_h)_B(\mathrm{id}_B)\bigr) = \alpha_B(h \circ \mathrm{id}_B) = \alpha_B(h).
$$

    沿左下路径计算得 $(Xh)(\Phi_{A,X}(\alpha)) = (Xh)(\alpha_A(\mathrm{id}_A))$。由前述米田基本恒等式（将 $f$ 取作 $h$），两者相等！
2. **对 $X$ 的自然性**：固定 $A \in \mathcal{C}$，任取预层间自然变换 $\theta : X \Rightarrow X'$，需证下图交换：
    
```mermaid
flowchart LR
    n0_0["[C^op, Set](H_A, X)"]
    n0_1["[C^op, Set](H_A, X')"]
    n1_0["X(A)"]
    n1_1["X'(A)"]
    n0_0 -->|"θ ∘ -"| n0_1
    n0_0 -->|"\Phi_A,X"| n1_0
    n0_1 -->|"\Phi_A,X'"| n1_1
    n1_0 -->|"θ_A"| n1_1
```

    对任意 $\alpha : H_A \Rightarrow X$，由自然变换的竖直复合定义，立即有
    
$$
\Phi_{A, X'}(\theta \circ \alpha) = (\theta \circ \alpha)_A(\mathrm{id}_A) = \theta_A\bigl(\alpha_A(\mathrm{id}_A)\bigr) = \theta_A\bigl(\Phi_{A,X}(\alpha)\bigr).
$$

两处自然性均已确立，米田引理证毕。 $\blacksquare$

> [!WARNING] 米田引理的两大经典陷阱
> 1. **方向不可颠倒**：米田引理刻画的是*从可表函子出发*的自然变换 $H_A \Rightarrow X$（或 $H^A \Rightarrow F$），而**不是**映入可表函子的自然变换 $X \Rightarrow H_A$！对偶化 定理 4.5 时，我们反转的是一般范畴 $\mathcal{C}$ 为 $\mathcal{C}^{\mathrm{op}}$，而没有反转 $\mathbf{Set}$ 为 $\mathbf{Set}^{\mathrm{op}}$。从任意函子映入可表函子的自然变换通常并无简洁闭式表达。
> 2. **绝不能遗漏“自然性”**：推论 4.9 断言若 $\mathcal{C}(B, A) \cong \mathcal{C}(B, A')$ 对 $B$ *自然*，则 $A \cong A'$。若仅要求对每个 $B$ 逐点等势而不要求自然性，结论彻底失效！例如在 $\mathbf{Grp}$ 中，无限自由群 $F_2$ 与 $F_3$ 彼此可单同态嵌入（$F_2 \hookrightarrow F_3$ 且 $F_3 \hookrightarrow F_2$），由 Cantor–Bernstein 定理，对*任意群* $B$ 均有 $|\mathbf{Grp}(B, F_2)| = |\mathbf{Grp}(B, F_3)|$，然而 $F_2 \ncong F_3$（注：对*有限群*而言，Lovász 于 1967 年证明仅凭逐点等势反而足以推出同构，故反例必须取无限群！）。同理，在 $\mathbf{Top}$ 中开区间 $(0, 1)$ 与闭区间 $[0, 1]$ 可相互拓扑嵌入，故对一切拓扑空间 $B$ 均有 $|\mathbf{Top}(B, (0,1))| = |\mathbf{Top}(B, [0,1])|$，但 $(0,1)$ 与 $[0,1]$ 并不同胚。

## 4.3 米田嵌入与四大深远推论

米田引理看似只是关于自然变换的“计数公式”，可一旦将任意预层 $X$ 特化为另一个可表预层 $H_{A'}$，它便释放出撼动整个现代数学的威力。

> [!NOTE] 定义 4.7（米田嵌入）
> 设 $\mathcal{C}$ 为局部小范畴。**（协变）米田嵌入（Yoneda embedding）**定义为函子
>
> $$
> \mathbf{y} = H_\bullet : \mathcal{C} \longrightarrow [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}],
> $$
>
> 它将对象 $A \in \mathcal{C}$ 映至可表预层 $H_A = \mathcal{C}(-, A)$，将态射 $f : A \to A'$ 映至后复合自然变换 $H_f = f_* : H_A \Rightarrow H_{A'}$（其 $B$-分量为 $p \mapsto f \circ p$）。对偶地，**逆变米田嵌入** $\mathbf{y}^{\mathrm{op}} = H^\bullet : \mathcal{C}^{\mathrm{op}} \to [\mathcal{C}, \mathbf{Set}]$ 将 $A$ 映至 $H^A$，将 $f : A \to A'$ 映至前复合 $f^* : H^{A'} \Rightarrow H^A$。

> [!IMPORTANT] 推论 4.8（米田嵌入定理）
> 对任意局部小范畴 $\mathcal{C}$，米田嵌入 $\mathbf{y} : \mathcal{C} \to [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ 与 $\mathbf{y}^{\mathrm{op}} : \mathcal{C}^{\mathrm{op}} \to [\mathcal{C}, \mathbf{Set}]$ 都是**满忠实函子（full and faithful functors）**。即对任意对象 $A, A' \in \mathcal{C}$，诱导映射
>
> $$
> \mathcal{C}(A, A') \xrightarrow{\;\sim\;} [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}](H_A, H_{A'}), \qquad f \longmapsto H_f
> $$
>
> 是双射。

**证明.** 在米田引理（定理 4.5）中取 $X = H_{A'}$，得到双射 $\Phi : [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}](H_A, H_{A'}) \xrightarrow{\sim} H_{A'}(A) = \mathcal{C}(A, A')$。对任意 $f \in \mathcal{C}(A, A')$，计算

$$
\Phi(H_f) = (H_f)_A(\mathrm{id}_A) = f \circ \mathrm{id}_A = f.
$$

可见映射 $f \mapsto H_f$ 正是双射 $\Phi$ 的逆映射 $\Psi$，故必为双射！ $\blacksquare$

这一推论意味着：任何局部小范畴 $\mathcal{C}$ 都可以毫无信息损失地嵌入其预层范畴 $[\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$，等价于由可表预层张成的满子范畴。其战略价值极高——即使 $\mathcal{C}$ 本身缺乏极限、余极限或指数对象，预层范畴 $[\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ 却拥有完备、余完备乃至 Topos 的绝佳性质（第 5、11 章）。

先回顾一个简短的通用引理：若 $J : \mathcal{A} \to \mathcal{B}$ 是满忠实函子，则 $f : A \to A'$ 是 $\mathcal{A}$ 中的同构当且仅当 $J(f)$ 是 $\mathcal{B}$ 中的同构，且 $J$ 诱导同构集之间的双射 $\operatorname{Iso}_{\mathcal{A}}(A, A') \cong \operatorname{Iso}_{\mathcal{B}}(J(A), J(A'))$（满性提供候选逆 $h : A' \to A$ 满足 $J(h) = J(f)^{-1}$，忠实性由 $J(h \circ f) = \mathrm{id}_{J(A)} = J(\mathrm{id}_A)$ 推出 $h \circ f = \mathrm{id}_A$，同理 $f \circ h = \mathrm{id}_{A'}$）。由此立即获得著名的**米田视角（Yoneda perspective）**：

> [!IMPORTANT] 推论 4.9（同构的对象即不可分辨的对象）
> 设 $\mathcal{C}$ 为局部小范畴，$A, A' \in \operatorname{Ob}(\mathcal{C})$。则下列三条件等价：
>
> $$
> H_A \cong H_{A'} \quad \Longleftrightarrow \quad A \cong A' \quad \Longleftrightarrow \quad H^A \cong H^{A'}.
> $$
>
> 特别地，若 $A$ 与 $A'$ 表示同一个集合值函子 $F$（分别带有表示 $\alpha : H_A \cong F$ 与 $\beta : H_{A'} \cong F$），则存在**唯一**同构 $f : A \cong A'$ 使 $\beta \circ H_f = \alpha$ 交换。

**证明.** 前一半直接由 推论 4.8 与满忠实函子反映同构的性质给出（亦可直接用 $\alpha_A(\mathrm{id}_A) : A \to A'$ 与 $\alpha^{-1}_{A'}(\mathrm{id}_{A'}) : A' \to A$ 显式验证互逆）。对于后一半，自然同构 $\beta^{-1} \circ \alpha : H_A \cong H_{A'}$ 通过满忠实的 $\mathbf{y}$ 唯一对应于同构 $f : A \cong A'$ 使 $H_f = \beta^{-1} \circ \alpha$，即 $\beta \circ H_f = \alpha$。 $\blacksquare$

在哲学中，“不可分辨者同一律（identity of indiscernibles）”只能是一条悬而未决的公设；而在范畴论中，它是一条被严格证明的**定理**——一个对象在同构意义下完全由它与范畴中一切对象的交互网络所决定！由此也更能看清集合范畴的特殊性：在一般范畴里你必须收集*所有形状*的广义元素才能认出对象（例如在 $\mathbf{Grp}$ 中，知道 $H_A(1)$ 毫无用处，知道 $H_A(\mathbb{Z})$ 只知群的阶，知道 $H_A(\mathbb{Z}/p\mathbb{Z})$ 只知素数阶元个数）；唯独在 $\mathbf{Set}$ 中，单凭形状 $1$ 的广义元素 $H_A(1) \cong A$ 就足以唯一确定对象，这正是集合论“集合只由其元素决定”的范畴化身。

#### 例 4.10（张量积交换律的纯米田证明）

对任意域 $k$ 上的向量空间 $V, W$，证明 $V \otimes_k W \cong W \otimes_k V$ 无需选取基，也无需展开繁琐商空间定义！只需利用可表性与交换坐标双射 $\hat{f}(w, v) = f(v, w)$，立得关于 $U \in \mathbf{Vect}_k$ 的自然同构链：

$$
\mathbf{Vect}_k(V \otimes_k W, U) \cong \operatorname{Bilin}(V, W; U) \cong \operatorname{Bilin}(W, V; U) \cong \mathbf{Vect}_k(W \otimes_k V, U).
$$

由 推论 4.9，表示对象必同构：$V \otimes_k W \cong W \otimes_k V$。更妙的是，沿着这条同构链追踪 $\mathrm{id}_{V\otimes_k W}$（米田引理的显式公式！）：它先映至泛双线性映射 $\otimes : V\times W \to V\otimes_k W$，再复合换位 $(w,v) \mapsto (v,w)$，最后经 $W\otimes_k V$ 的泛性质唯一诱导线性同构 $\phi : W\otimes_k V \to V\otimes_k W$，使下图交换：

```mermaid
flowchart LR
    n0_0["W × V"]
    n0_1["W ⊗_k V"]
    n1_0["V × W"]
    n1_1["V ⊗_k W"]
    n0_0 -->|"⊗"| n0_1
    n0_0 -->|"(w,v)↦(v,w)"| n1_0
    n0_1 -.->|"∃! φ"| n1_1
    n1_0 -->|"⊗"| n1_1
```

由此自动读出 $\phi(w \otimes v) = v \otimes w$。同样的技巧可直接用于证明“伴随函子在自然同构意义下唯一”（见习题 4.5）。

#### 例 4.11（Cayley 定理与矩阵初等行变换）

1. **群论 Cayley 定理**：把群 $G$ 视作单对象范畴 $BG$。逆变可表函子 $H_\bullet : (BG)^{\mathrm{op}} \to \mathbf{Set}$ 即带右乘作用的右 $G$-集合 $G$。由米田嵌入（推论 4.8），有群同构
    
$$
G = BG(\bullet, \bullet) \xrightarrow{\;\sim\;} \operatorname{End}_{\text{右}G\text{-}\mathbf{Set}}(G), \qquad g \longmapsto (h \mapsto g \cdot h).
$$

    特别地，右 $G$-集合 $G$ 的任何 $G$-等变自映射必由左乘某个 $g \in G$ 给出，从而必为双射（置换）！再经忠实的遗忘函子映入对称群 $\operatorname{Sym}(G)$，即得经典 Cayley 定理：任意群同构于某个置换群的子群。
2. **线性代数行变换定理**：考虑矩阵范畴 $\mathbf{Mat}_R$（对象为正整数 $n$，态射 $m \to n$ 为 $R$ 上 $n\times m$ 矩阵，复合即矩阵乘法）。可表预层 $\mathbf{Mat}_R(-, n)$ 给出所有 $n$ 行矩阵构成的族。任一初等行变换（例如“把第 2 行的 $2$ 倍加到第 1 行”）与右乘任意矩阵可交换，故构成自然自同态 $\phi : \mathbf{Mat}_R(-, n) \Rightarrow \mathbf{Mat}_R(-, n)$。由米田嵌入，$\phi$ 必然等价于左乘某个 $n\times n$ 矩阵 $E$；且由米田公式，这个矩阵正是 $\phi_n(I_n)$——把该行变换施加于单位矩阵 $I_n$ 所得的初等矩阵！例如对 $2\times 3$ 矩阵：
    
$$
\begin{gathered}
\begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix} \longmapsto \begin{pmatrix} 1 & 2 \\ 0 & 1 \end{pmatrix}, \\
      \begin{pmatrix} 1 & 2 \\ 0 & 1 \end{pmatrix} \begin{pmatrix} a & b & c \\ d & e & f \end{pmatrix} = \begin{pmatrix} a+2d & b+2e & c+2f \\ d & e & f \end{pmatrix}.
\end{gathered}
$$

#### 例 4.12（预序与有向多重图中的米田引理）

1. **预序范畴**：设 $(P, \le)$ 为预序视作瘦范畴。任意两对象间至多有一条态射，故 $H_a(x)$ 在 $x \le a$ 时为单点集，否则为空集。集合间不存在从单点集到空集的映射，因此自然变换 $H_a \Rightarrow H_b$ 存在（且唯一）当且仅当对一切 $x$，只要 $x \le a$ 必有 $x \le b$。米田嵌入立即给出预序的基本刻画：
    
$$
a \le b \quad \Longleftrightarrow \quad \forall x \in P,\; (x \le a \implies x \le b).
$$
2. **有向多重图**：记范畴 $\mathbf{Par}$ 包含两对象 $V, E$ 及两条平行非恒等态射 $s, t : V \rightrightarrows E$。预层范畴 $[\mathbf{Par}^{\mathrm{op}}, \mathbf{Set}]$ 正是有向多重图范畴 $\mathbf{MGraph}$（其中 $G(V)$ 为顶点集、$G(E)$ 为边集、$G(s), G(t)$ 取起点与终点）。容易验证可表预层 $H_V$ 恰好对应单点无边图 $G_0$，$H_E$ 对应两点一有向边图 $G_1$。对任意多重图 $G$ 应用米田引理，立刻复原几何直觉：
    
$$
\mathbf{MGraph}(G_0, G) \cong \operatorname{Vert}(G), \qquad \mathbf{MGraph}(G_1, G) \cong \operatorname{Edge}(G).
$$

## 4.4 泛元素与元素范畴：泛性质的大一统

第 2 章中我们把“泛性质”描述为某个辅助范畴中的始对象或终对象，而本章 第 4.1 节 又把泛性质描述为“集合值函子的可表性”。这两套范式究竟如何贯通？米田引理给出的第三个重大推论——**泛元素（universal element）**与**元素范畴（category of elements）**——将它们严丝合缝地统一为一体。

> [!IMPORTANT] 推论 4.13（表示即泛元素）
> 设 $\mathcal{C}$ 为局部小范畴。
>
> 1. 对预层 $X : \mathcal{C}^{\mathrm{op}} \to \mathbf{Set}$，给出一个表示 $(A, \alpha : H_A \cong X)$ 与给出一个对象 $A \in \mathcal{C}$ 及元素 $u \in X(A)$（称为**泛元素**）一一对应，该元素满足如下泛性质：
>
> $$
> \forall B \in \mathcal{C},\; \forall x \in X(B),\quad \exists!\,\bar{x} : B \to A \text{ 使得 } (X\bar{x})(u) = x.
> $$
> 2. 对偶地，对协变函子 $F : \mathcal{C} \to \mathbf{Set}$，给出表示 $(A, \alpha : H^A \cong F)$ 与给出泛元素 $u \in F(A)$ 一一对应，满足：
>
> $$
> \forall B \in \mathcal{C},\; \forall x \in F(B),\quad \exists!\,\bar{x} : A \to B \text{ 使得 } (F\bar{x})(u) = x.
> $$

**证明.** 由米田引理（定理 4.5），自然变换 $H_A \Rightarrow X$ 与元素 $u \in X(A)$ 通过 $u \leftrightarrow \Psi(u)$ 一一对应。自然变换 $\Psi(u)$ 是自然同构当且仅当每个分量 $\Psi(u)_B : \mathcal{C}(B, A) \to X(B)$（即 $\bar{x} \mapsto (X\bar{x})(u)$）都是双射，这恰恰等价于上述存在唯一性条件！协变情形由对偶性即得。 $\blacksquare$

#### 例 4.14（经典泛元素一览）

- 遗忘函子 $U : \mathbf{Grp} \to \mathbf{Set}$ 由 $\mathbb{Z}$ 表示，泛元素为生成元 $1 \in \mathbb{Z}$（对任意 $g \in G$ 有唯一群同态 $\phi : \mathbb{Z} \to G$ 使 $\phi(1) = g$）。另一生成元 $-1 \in \mathbb{Z}$ 同样是泛元素，且由 推论 4.8 知 $H^{\mathbb{Z}} \cong U$ 的自然同构恰有 $|\operatorname{Aut}_{\mathbf{Grp}}(\mathbb{Z})| = 2$ 个，即对应 $\pm 1$。
- 遗忘函子 $U : \mathbf{Ring} \to \mathbf{Set}$ 的泛元素是不定元 $x \in \mathbb{Z}[x]$；幂集函子 $\mathcal{P} : \mathbf{Set}^{\mathrm{op}} \to \mathbf{Set}$ 的泛元素是子集 $\{\top\} \in \mathcal{P}(\Omega)$（注意不是元素 $\top \in \Omega$，而是子集分类子 $\{\top\} \subseteq \Omega$！）。
- 双线性函子 $\operatorname{Bilin}(V, W; -)$ 的泛元素正是泛双线性映射 $\otimes : V\times W \to V \otimes_k W$；拓扑积预层 $\mathbf{Top}(-, X) \times \mathbf{Top}(-, Y)$ 的泛元素正是双投影对 $(p_1 : X\times Y \to X,\; p_2 : X\times Y \to Y)$。
- **$G$-扭子（$G$-torsor）与仿射空间**：左 $G$-集合 $E : BG \to \mathbf{Set}$ 可表当且仅当它是自由且传递的非空 $G$-集合，即“忘记了单位元的群”。例如 $n$ 维实仿射空间 $\mathbb{A}^n$ 是加法群 $\mathbb{R}^n$ 的扭子；任选一个原点 $o \in \mathbb{A}^n$ 作为泛元素，就建立了同构 $\mathbb{R}^n \cong \mathbb{A}^n$（坐标化）。

作为 Grothendieck 构造的一个重要特例，**元素范畴**进一步将 推论 4.13 提升到范畴结构层面：

> [!NOTE] 定义 4.15（元素范畴）
> 设 $\mathcal{C}$ 为局部小范畴。
>
> 1. 协变函子 $F : \mathcal{C} \to \mathbf{Set}$ 的**元素范畴（category of elements）**记作 $\int F$：其对象为二元组 $(c, x)$（其中 $c \in \mathcal{C},\, x \in Fc$）；态射 $f : (c, x) \to (c', x')$ 为 $\mathcal{C}$ 中态射 $f : c \to c'$ 且满足 $(Ff)(x) = x'$。
> 2. 逆变函子 $X : \mathcal{C}^{\mathrm{op}} \to \mathbf{Set}$ 的元素范畴 $\int X$ 定义为：对象为二元组 $(c, x)$（其中 $x \in Xc$）；态射 $f : (c, x) \to (c', x')$ 为 $\mathcal{C}$ 中态射 $f : c \to c'$ 且满足 $(Xf)(x') = x$。
>
> 两者均配有自然的协变遗忘投影函子 $\Pi : \int F \to \mathcal{C},\; (c, x) \mapsto c$。特别地，由米田引理易证 $\int X$ 同构于逗号范畴 $\mathbf{y} \downarrow X$；而可表函子的元素范畴正是切片范畴：$\int H^c \cong c/\mathcal{C}$，$\int H_c \cong \mathcal{C}/c$。

> [!IMPORTANT] 命题 4.16（泛元素即元素范畴中的始/终对象）
> 设 $\mathcal{C}$ 为局部小范畴。
>
> 1. 对协变函子 $F : \mathcal{C} \to \mathbf{Set}$，元素 $u \in F(A)$ 是泛元素当且仅当 $(A, u)$ 是 $\int F$ 中的**始对象**。因此，$F$ 可表当且仅当 $\int F$ 有始对象。
> 2. 对逆变函子 $X : \mathcal{C}^{\mathrm{op}} \to \mathbf{Set}$，元素 $u \in X(A)$ 是泛元素当且仅当 $(A, u)$ 是 $\int X$ 中的**终对象**。因此，$X$ 可表当且仅当 $\int X$ 有终对象。
> 3. 由所有表示组成的满子范畴要么为空，要么是一个**可缩群胚（contractible groupoid）**——任意两个表示之间存在唯一同构。

**证明.** 由 推论 4.13，对协变函子 $F$，$u \in F(A)$ 为泛元素当且仅当对任意对象 $(B, x) \in \int F$，存在唯一态射 $\bar{x} : A \to B$ 使 $(F\bar{x})(u) = x$——这按 定义 4.15 恰恰是说在 $\int F$ 中存在唯一态射 $\bar{x} : (A, u) \to (B, x)$，即 $(A, u)$ 为始对象！逆变情形完全对称（注意 定义 4.15(2) 中态射方向指向 $(A, u)$，故 $(A, u)$ 为终对象）。由于任意范畴的始（或终）对象之间存在唯一同构，第 (3) 条立即成立。 $\blacksquare$

至此，第 2 章与第 4 章彻底合流：一切泛性质（张量积、自由群、幂集分类子、离散动力系统 $\mathbb{N}$ 等）既可表述为函子可表性，又可等价地表述为元素范畴中的始/终对象。

## 4.5 代码与类型镜像：CPS 变换、Yoneda 融合与 Lens

在函数式编程范畴 $\mathbf{Hask}$ 中，局部小范畴 $\mathcal{C}$ 即类型与函数构成的范畴，协变态射函子 $\mathbf{Hask}(a, -)$ 正是读者函子 `Reader a x = a -> x`（其 `fmap f h = f . h`），而自然变换 $\alpha : \mathbf{Hask}(a, -) \Rightarrow f$ 借由参数多态（parametricity）写作全称量化多态函数 `forall x. (a -> x) -> f x`。

——

#### 代码与类型镜像：米田同构、CPS 变换与免费函子融合

在 Haskell 中，米田引理化作如下惊人的类型同构：

$$
(\forall x.\; (a \to x) \to f\, x) \;\cong\; f\, a.
$$

右侧是常见的**数据结构（容器）**，左侧是接受续延函数 `a -> x` 的**多态高阶函数**！两者的互逆变换与米田证明丝毫不差：

```haskell
{-# LANGUAGE RankNTypes, ExistentialQuantification #-}

-- 1. 米田同构的互逆实现
phi :: (forall x. (a -> x) -> f x) -> f a
phi alpha = alpha id                     -- 在恒等函数 id 处求值

psi :: Functor f => f a -> (forall x. (a -> x) -> f x)
psi fa h = fmap h fa                     -- 由自然性结晶出全部变换

-- 2. 特化 f = Identity：编译器中的 CPS (Continuation Passing Style) 变换
-- forall r. (a -> r) -> r  ~=  a
toCPS :: a -> (forall r. (a -> r) -> r)
toCPS a k = k a

fromCPS :: (forall r. (a -> r) -> r) -> a
fromCPS cps = cps id

-- 3. 米田嵌入即函数的 CPS 编码
-- forall x. (a -> x) -> (b -> x)  ~=  b -> a
toYEmb :: (b -> a) -> (forall x. (a -> x) -> b -> x)
toYEmb btoa f b = f (btoa b)

fromYEmb :: (forall x. (a -> x) -> b -> x) -> (b -> a)
fromYEmb y = y id

-- 4. 工程绝技：Yoneda 与 Coyoneda 函子融合 (Functor Fusion)
newtype Yoneda f a = Yoneda { runYoneda :: forall x. (a -> x) -> f x }

-- 注意：此 Functor 实例不需要约束 f 是 Functor，且连续 fmap 只做 O(1) 函数复合！
instance Functor (Yoneda f) where
  fmap g (Yoneda y) = Yoneda (\k -> y (k . g))

liftYoneda :: Functor f => f a -> Yoneda f a
liftYoneda fa = Yoneda (\k -> fmap k fa)

lowerYoneda :: Yoneda f a -> f a
lowerYoneda (Yoneda y) = y id

-- Coyoneda (免费函子)：无需 Functor f 即可对任意类型构造子 f 延迟融合 fmap
data Coyoneda f a = forall b. Coyoneda (b -> a) (f b)

instance Functor (Coyoneda f) where
  fmap g (Coyoneda h fb) = Coyoneda (g . h) fb

lowerCoyoneda :: Functor f => Coyoneda f a -> f a
lowerCoyoneda (Coyoneda h fb) = fmap h fb
```

在大型列表或树结构上连续执行 $k$ 次 `fmap` 本会遍历数据结构 $k$ 遍并分配 $k-1$ 个中间副本；通过 `liftYoneda` 切换至米田表示后，所有 `fmap` 都在续延端以 $O(1)$ 成本纯函数复合，直到最后一次 `lowerYoneda` 才一次性遍历容器！这正是 Haskell 中 `Control.Lens` 与流融合优化的范畴论基石。

在 TypeScript 中，我们同样可以精确镜像 CPS 与米田融合（用闭包封装“等待续延”的列表映射，消除链式 `.map()` 产生的中间数组分配）：

```typescript
// 1. TypeScript 中的 CPS 同构 (f = Identity)
type CPS<A> = <R>(k: (a: A) => R) => R;
const toCPS = <A>(a: A): CPS<A> => (k) => k(a);
const fromCPS = <A>(cps: CPS<A>): A => cps((a) => a);

// 2. 数组上的 Yoneda 融合：多次 map 合并为单次遍历，零中间数组分配
interface YonedaArray<A> {
  run: <B>(k: (a: A) => B) => B[];
}

const liftYonedaArray = <A>(xs: readonly A[]): YonedaArray<A> => ({
  run: (k) => xs.map(k),
});

const mapYoneda = <A, B>(
  y: YonedaArray<A>,
  g: (a: A) => B
): YonedaArray<B> => ({
  run: (k) => y.run((a) => k(g(a))), // 仅组合函数，绝不立刻遍历数组！
});

const lowerYonedaArray = <A>(y: YonedaArray<A>): A[] =>
  y.run((a) => a);

// 实际调用：三次 map 最终只执行一次 xs.map(...)
const result = lowerYonedaArray(
  mapYoneda(
    mapYoneda(
      mapYoneda(liftYonedaArray([1, 2, 3, 4]), (x) => x + 1),
      (x) => x * 10
    ),
    (x) => `v=${x}`
  )
);
```

——

> [!NOTE] 多维透视：米田引理的四重视角
> - **广义元素与可表视角**：以“对象如何映出、如何被映入”以及形状为 $S$ 的广义元素为起点，经由双边自然的米田双射，直接导出泛元素、满忠实米田嵌入与表示唯一性三大支柱推论。
> - **结构与语境视角**：将米田引理嵌入现代代数学与拓扑学的核心构造——从 Cayley 定理、矩阵行变换、$G$-扭子到无基张量积证明，并经由**元素范畴 $\int F$** 与离散纤维化将一切泛性质统一归结为始/终对象。
> - **探测与辨识视角**：把协变与逆变态射函子分别视作“探针”与“投影屏幕”，借助多重图预层 $\mathbf{Par}$ 与矩阵算子等具象模型，使哲学的“不可分辨者同一律”升华为可严格证明的范畴定理。
> - **计算与优化视角**：通过参数多态把米田同构落实为 CPS 续延变换，揭示了具体数据结构与高阶续延函数之间的深层对偶，并直接驱动了 Lens 与 `Yoneda`/`Coyoneda` 函子融合等零中间分配优化。

## 本章习题

1. **4.1** **[基础]**
    (a) 设 $p$ 为素数，函子 $U_p : \mathbf{Grp} \to \mathbf{Set}$ 将每个群 $G$ 映至其中阶为 $1$ 或 $p$ 的元素集合。给出 $U_p$ 在群同态上的定义，并证明 $U_p \cong \mathbf{Grp}(\mathbb{Z}/p\mathbb{Z}, -)$。
    (b) 设 $S = \{0, 1\}$ 为 Sierpinski 空间（开集为 $\emptyset, \{1\}, S$）。证明对任意拓扑空间 $X$，$X$ 的开集与连续映射 $X \to S$ 之间存在自然双射，从而 $\mathcal{O} \cong \mathbf{Top}(-, S)$。
2. **4.2** **[基础]**
    将幺半群 $M$ 视作单对象范畴，其逆变预层即右 $M$-集合。证明：
    (a) 唯一可表预层 $M^{\mathrm{op}} \to \mathbf{Set}$ 恰好对应右正则表示（$M$ 以右乘 $x \cdot m = xm$ 作用在自身上）；
    (b) 对任意右 $M$-集合 $X$ 与 $x \in X$，存在唯一右 $M$-等变映射 $\alpha : M \to X$ 满足 $\alpha(1) = x$；由此重新导出单对象范畴情形的米田引理。
3. **4.3** **[进阶]**
    (a) 证明：若协变函子 $F : \mathcal{C} \to \mathbf{Set}$ 可表，则 $F$ 保持单态射（将 $\mathcal{C}$ 中任意单态射映为单射）。利用逆否命题，给出一个你熟悉的非可表协变集合值函子（如 $\pi_0 : \mathbf{Top} \to \mathbf{Set}$）并严格证明其不可表。
    (b) 利用米田引理，分类并显式写出逆变幂集函子 $\mathcal{P} : \mathbf{Set}^{\mathrm{op}} \to \mathbf{Set}$ 的全部自然自同态 $\mathcal{P} \Rightarrow \mathcal{P}$。（提示：共有 $|\mathcal{P}(\Omega)| = 4$ 个，其中一个即“取补集”。）
4. **4.4** **[进阶]**
    仿照 例 4.10 的纯米田手法（不选取基），仅利用张量积的泛性质 $\mathbf{Vect}_k(V\otimes_k W, U) \cong \operatorname{Bilin}(V, W; U)$ 与 推论 4.9，证明对任意 $k$-向量空间 $U, V, W$ 均有自然同构：
    (a) $k \otimes_k V \cong V$； (b) $U \otimes_k (V \otimes_k W) \cong (U \otimes_k V) \otimes_k W$。
5. **4.5** **[挑战]**
    设 $\mathcal{B}, \mathcal{C}, \mathcal{D}$ 为范畴，$J : \mathcal{C} \to \mathcal{D}$ 为函子，考察后复合函子 $J \circ - : [\mathcal{B}, \mathcal{C}] \to [\mathcal{B}, \mathcal{D}]$。
    (a) 证明若 $J$ 满忠实，则 $J \circ -$ 也满忠实；
    (b) 推出若 $J$ 满忠实且 $G, G' : \mathcal{B} \to \mathcal{C}$ 满足 $J \circ G \cong J \circ G'$，则 $G \cong G'$；
    (c) 取 $J$ 为米田嵌入，严格证明右伴随的唯一性：若 $F \dashv G$ 且 $F \dashv G'$，则 $G \cong G'$（不仅是逐点同构，而是自然同构！）。
6. **4.6** **[编程]**
    (a) 在 Haskell 中结合 `Functor` 法则与自由定理（自然性条件 `fmap f . alpha = alpha . (f .)`），严格推导 第 4.5 节 中的 `phi . psi = id` 与 `psi . phi = id`。
    (b) 单位类型列表 `[()]` 仅靠长度编码自然数（`[]` 表示 $0$，`[(), ()]` 表示 $2$）。对列表函子 `[]` 应用米田引理，构造等价类型 `forall x. (() -> x) -> [x]`，并写出它与 Church 自然数编码之间的联系；在 TypeScript 中实现 `Coyoneda` 并将它与 `YonedaArray` 做对比。
