# 第 14 章 代数理论、算畴、正则范畴与局部可表示范畴

> [!TIP] 从泛代数语法到良态范畴的四个支柱
> 在前十三章中，$\mathbf{Set}$、$\mathbf{Grp}$、$\mathbf{Mod}_R$、$\mathbf{Ab}$ 与 $\mathbf{Sh}(\mathcal{C}, J)$ 等具体范畴呈现出一系列共同性质：代数结构总存在自由对象与满–单像分解，伴随函子普遍存在，而 $\mathbf{Top}$ 却表现出显著差异。本章系统建立现代泛代数与良态范畴论的四个核心框架：
>
> 1. **Lawvere 理论与草图**：摆脱繁琐的生成元与等式表示，把一整套代数运算封装为保有限积范畴 $\mathcal{T}$，让模型化作保积函子，并与有限元单子建立精确等价；
> 2. **多范畴与算畴**（Operads）：当张量积不再允许随意复制或丢弃变量（如线性代数与李代数），或运算本身须携带连续拓扑与同伦结构（如拓扑环路空间）时，需要采用带多个输入槽的树状运算来描述；
> 3. **正交分解系统、正则与 Barr-正合范畴**：提炼“像分解”与“按等价关系作商”的最小公理，把代数簇、阿贝尔范畴与 Topos 收归同一底座；
> 4. **过滤余极限与局部可表示范畴**：刻画可由有限可表示对象过滤生成的良态范畴，使伴随函子定理不再依赖显式解集检验，并说明 $\mathbf{Top}$ 为何不具备这一性质。

## 14.1 Lawvere 理论与有限积草图

在经典 Birkhoff 泛代数中，一个代数理论由运算符号集（signature）与等式公理集给出。然而，同一个群理论既可以用 $(m, e, i)$ 表示，也可以只用一个二元除法 $x/y = xy^{-1}$ 表示，类似于用不同坐标系描述同一几何流形。Lawvere 理论给出了泛代数的无坐标公理化表述：**代数理论本身是一个具有有限积的范畴，而代数模型即保有限积函子（函子语义，functorial semantics）**。

> [!NOTE] 定义 14.1（Lawvere 理论与模型范畴）
> 记 $\mathbf{FinSet}_{\mathrm{sk}}$ 为有限集范畴的骨架，其对象为 $\mathbf{n} = \{1, \dots, n\}$（$n \in \mathbb{N}$）。因 $\mathbf{FinSet}_{\mathrm{sk}}$ 中 $\mathbf{n} = \coprod_{i=1}^n \mathbf{1}$，对偶范畴 $\mathbf{FinSet}_{\mathrm{sk}}^{\mathrm{op}}$ 正是由单个对象 $1$ 自由生成的有限积范畴（对象 $n$ 即 $n$ 重积 $1^n$）。
>
>   一个**（单类）Lawvere 理论**（Lawvere theory）是小范畴 $\mathcal{T}$ 配备对象恒等且严格保有限积的函子 $I : \mathbf{FinSet}_{\mathrm{sk}}^{\mathrm{op}} \to \mathcal{T}$。由此 $\operatorname{Ob}(\mathcal{T}) = \mathbb{N}$，$n \cong 1^n$ 带典范投影 $\pi_1, \dots, \pi_n : n \to 1$：
>
> - 态射 $\omega \in \mathcal{T}(n, 1)$ 代表**$n$ 元导出运算**（模去等式公理后的 $n$ 变量项）；
> - 态射 $\langle \omega_1, \dots, \omega_m \rangle \in \mathcal{T}(n, m) \cong \mathcal{T}(n, 1)^m$ 代表 $m$ 个 $n$ 元运算的元组，态射复合正是**项的代入**（substitution）。
>
>   对任意具有限积的范畴 $\mathcal{E}$，一个**$\mathcal{E}$ 中的 $\mathcal{T}$-模型**是保有限积函子 $M : \mathcal{T} \to \mathcal{E}$；模型态射是自然变换，组成满子范畴 $\mathbf{Mod}(\mathcal{T}, \mathcal{E}) = \mathrm{FP}(\mathcal{T}, \mathcal{E}) \subseteq [\mathcal{T}, \mathcal{E}]$。当 $\mathcal{E} = \mathbf{Set}$ 时简记 $\mathbf{Mod}(\mathcal{T}) \coloneqq \mathbf{Mod}(\mathcal{T}, \mathbf{Set})$，其遗忘函子为 $U_{\mathcal{T}} : \mathbf{Mod}(\mathcal{T}) \to \mathbf{Set},\; M \mapsto M(1)$。

一个 $\mathcal{T}$-模型 $M : \mathcal{T} \to \mathcal{E}$ 将对象 $1$ 映为载体 $X = M(1)$，因保积而自动给出 $M(n) \cong X^n$，并将抽象运算 $\omega : n \to 1$ 解释为 $M(\omega) : X^n \to X$，函子复合性自动强制所有等式成立。更换目标范畴 $\mathcal{E}$ 立刻得到跨领域对象：$\mathbf{Mod}(\mathcal{T}_{\mathbf{Grp}}, \mathbf{Top})$ 是**拓扑群**，$\mathbf{Mod}(\mathcal{T}_{\mathbf{Grp}}, \mathbf{Diff})$ 是**李群**，而由 Eckmann–Hilton 论证可知 $\mathbf{Mod}(\mathcal{T}_{\mathbf{Grp}}, \mathbf{Grp}) \simeq \mathbf{Ab}$（群中的群对象恰为阿贝尔群）。

#### 例 14.2（六类经典 Lawvere 理论）

  一般地，若 $\mathcal{V}$ 为等式代数簇，其 Lawvere 理论等价于有限生成自由代数满子范畴的对偶 $\mathcal{T} \simeq (\mathcal{V}_{\mathrm{fg,free}})^{\mathrm{op}}$（满足 $\mathcal{T}(n, 1) \cong F(n)$）：
  
1. **幺半群 $\mathcal{T}_{\mathbf{Mon}}$**：$\mathcal{T}_{\mathbf{Mon}}(n, 1)$ 为 $\{x_1, \dots, x_n\}$ 上的自由幺半群（所有有限字），$0 \to 1$ 对应空字；
2. **群 $\mathcal{T}_{\mathbf{Grp}}$**：$\mathcal{T}_{\mathbf{Grp}}(n, 1) \cong F_{\mathbf{Grp}}(x_1, \dots, x_n)$（既约字），复合即代入并约化；
3. **环与交换环 $\mathcal{T}_{\mathbf{Ring}}, \mathcal{T}_{\mathbf{CRing}}$**：$\mathcal{T}_{\mathbf{Ring}}(n, 1) \cong \mathbb{Z}\langle x_1, \dots, x_n \rangle$，$\mathcal{T}_{\mathbf{CRing}}(n, 1) \cong \mathbb{Z}[x_1, \dots, x_n]$；
4. **左 $R$-模 $\mathcal{T}_{\mathbf{Mod}_R}$**：对环 $R$，$\mathcal{T}_{\mathbf{Mod}_R}(n, 1) \cong R^n$，故 $\mathcal{T}_{\mathbf{Mod}_R}(n, m) \cong \mathbf{Mat}_{m \times n}(R)$（复合即矩阵乘法）。保积函子 $\mathbf{Mat}_R \to \mathbf{Set}$ 恰好赋予载体左 $R$-模结构；
5. **布尔代数 $\mathcal{T}_{\mathbf{Bool}}$**：$n$ 元自由布尔代数有 $2^{2^n}$ 个元素（所有布尔函数 $\{0,1\}^n \to \{0,1\}$），故 $\mathcal{T}_{\mathbf{Bool}}(n, m) \cong \mathbf{Set}(2^n, 2^m)$，等价于 $\mathbf{FinSet}$ 中幂集对象 $2^n$ 所成满子范畴；
6. **带基点集合 $\mathcal{T}_{\mathbf{Set}_*}$**：$\mathcal{T}_{\mathbf{Set}_*}(n, 1) \cong \{*, x_1, \dots, x_n\}$（$0$-元常数 $*$ 与 $n$ 个投影）。

第 7 章用**单子**与 Eilenberg–Moore 代数刻画代数结构，而 Lawvere 理论仅允许**有限元**运算（排除紧 Hausdorff 空间对应的无穷元超滤子单子 $\beta$）。只要把单子限制为**有限元单子**，两大框架便精确等价。

> [!IMPORTANT] 定理 14.3（Linton–Lawvere 对应定理）
> 称 $\mathbf{Set}$ 上的单子 $(T, \eta, \mu)$ 为**有限元单子**（finitary monad），若 $T : \mathbf{Set} \to \mathbf{Set}$ 保持所有过滤余极限（见第 14.4 节，等价于 $TX \cong \operatorname{colim}_{S \subseteq_{\mathrm{fin}} X} TS$）。记 $\mathbf{Law}$ 为 Lawvere 理论及严格与结构函子交换的函子 $H : \mathcal{T}_1 \to \mathcal{T}_2$（即满足 $H \circ I_1 = I_2$，从而自动在对象上恒等并严格保持典范有限积）所成范畴，$\mathbf{Mnd}_{\mathrm{fin}}(\mathbf{Set})$ 为 $\mathbf{Set}$ 上有限元单子及单子态射所成范畴，则存在范畴等价
>
> $$
> \begin{aligned}
> \mathbf{Law} &\;\simeq\; \mathbf{Mnd}_{\mathrm{fin}}(\mathbf{Set}), \\
>     \mathbf{Mod}(\mathcal{T}, \mathbf{Set}) &\;\simeq\; \mathbf{Set}^{T_{\mathcal{T}}},
> \end{aligned}
> $$
>
>   其中后者在遗忘至 $\mathbf{Set}$ 上严格相容。

**证明.** 分三步构造互逆等价并验证单子性：
  
1. **单子 $\to$ 理论（$\Phi$）**：给定有限元单子 $T$，取其 Kleisli 范畴 $\mathbf{Set}_T$ 限制在有限集骨架 $\mathbf{FinSet}_{\mathrm{sk}}$ 上的满子范畴的对偶 $\mathcal{T}_T \coloneqq (\mathbf{Set}_T|_{\mathbf{FinSet}_{\mathrm{sk}}})^{\mathrm{op}}$，则 $\mathcal{T}_T(n, m) = \mathbf{Set}(\mathbf{m}, T\mathbf{n}) \cong (T\mathbf{n})^m$。因自由函子 $F_T : \mathbf{Set} \to \mathbf{Set}_T$ 保余积，对偶后诱导 $I : \mathbf{FinSet}_{\mathrm{sk}}^{\mathrm{op}} \to \mathcal{T}_T$ 严格保有限积，故 $\mathcal{T}_T$ 为 Lawvere 理论。
2. **理论 $\to$ 单子（$\Psi$）**：给定 $\mathcal{T}$，先造遗忘函子 $U_{\mathcal{T}} : \mathbf{Mod}(\mathcal{T}) \to \mathbf{Set}$ 的左伴随 $F_{\mathcal{T}}$。对有限集 $\mathbf{n}$，可表函子 $\mathcal{T}(n, -)$ 自动保有限积，由米田引理对任意 $M \in \mathbf{Mod}(\mathcal{T})$ 有自然双射
    
$$
\begin{aligned}
\mathbf{Mod}(\mathcal{T})(\mathcal{T}(n, -), M) &\cong M(n) \cong M(1)^n \\
      &\cong \mathbf{Set}(\mathbf{n}, U_{\mathcal{T}} M),
\end{aligned}
$$

    故 $F_{\mathcal{T}}(\mathbf{n}) = \mathcal{T}(n, -)$。对一般集合 $X = \operatorname{colim}_{S \subseteq_{\mathrm{fin}} X} S$，在 $[\mathcal{T}, \mathbf{Set}]$ 中逐点定义 $F_{\mathcal{T}}(X) \coloneqq \operatorname{colim}_{S \subseteq_{\mathrm{fin}} X} \mathcal{T}(|S|, -)$。由定理 14.15，**$\mathbf{Set}$ 中有限积与过滤余极限可交换**，故 $F_{\mathcal{T}}(X)$ 仍保有限积且 $F_{\mathcal{T}} \dashv U_{\mathcal{T}}$。诱导单子 $T_{\mathcal{T}} \coloneqq U_{\mathcal{T}} F_{\mathcal{T}}$ 满足 $T_{\mathcal{T}}(X) \cong \operatorname{colim}_{S \subseteq_{\mathrm{fin}} X} \mathcal{T}(|S|, 1)$，自动为有限元单子。
3. **单子性与互逆**：检验第 7 章 Beck 单子性定理：(a) 若自然变换 $\alpha : M \Rightarrow N$ 的分量 $\alpha_1$ 双射，由 $M(n) \cong M(1)^n$ 知全部 $\alpha_n$ 双射，故 $U_{\mathcal{T}}$ 反射同构；(b) 分裂余等化子是绝对余极限，自动被 $\mathbf{Set}$ 中的有限幂函子 $(-)^n$ 保持，故 $U_{\mathcal{T}}$ 创造 $U_{\mathcal{T}}$-分裂余等化子，得 $\mathbf{Mod}(\mathcal{T}) \simeq \mathbf{Set}^{T_{\mathcal{T}}}$。最后，$\mathcal{T}_{T_{\mathcal{T}}}(n, 1) = T_{\mathcal{T}}(\mathbf{n}) = \mathcal{T}(n, 1)$ 给出 $\Phi\Psi(\mathcal{T}) \cong \mathcal{T}$；由 $T$ 保过滤余极限得 $T(X) \cong \operatorname{colim}_{S \subseteq_{\mathrm{fin}} X} TS = T_{\mathcal{T}_T}(X)$，即 $\Psi\Phi(T) \cong T$。\qedhere $\blacksquare$

Lawvere 理论要求一切运算皆**全定义**（total）；若运算只定义在由等式约束切出的拉回子集上（如**小范畴**中的复合 $\circ$），则需 Ehresmann 的**草图**（sketches）：

> [!NOTE] 定义 14.4（有限积草图与有限极限草图（Ehresmann））
> 一个**草图**（sketch）为三元组 $\mathcal{S} = (\mathcal{A}, \mathcal{L}, \mathcal{K})$，其中 $\mathcal{A}$ 为小范畴，$\mathcal{L}$ 为 $\mathcal{A}$ 中一族指定锥，$\mathcal{K}$ 为一族指定余锥。模型 $M : \mathcal{A} \to \mathcal{E}$ 是将 $\mathcal{L}$ 中锥映为极限锥、将 $\mathcal{K}$ 中余锥映为余极限余锥的函子。
>
> - 若 $\mathcal{K} = \emptyset$ 且 $\mathcal{L}$ 仅含有限离散锥，称**有限积草图**（FP-sketch）（多类代数理论）；
> - 若 $\mathcal{K} = \emptyset$ 且 $\mathcal{L}$ 仅含有限锥，称**有限极限草图**（FL-sketch / 实质代数理论），能用拉回或等化子刻画偏定义运算的定义域。

#### 例 14.5（小范畴是有限极限草图的模型，却不是 Lawvere 理论的模型）

  构造有限极限草图 $\mathcal{S}_{\mathbf{Cat}} = (\mathcal{A}, \mathcal{L}, \emptyset)$：在 $\mathcal{A}$ 中放入对象 $C_0$（对象）、$C_1$（态射）、$C_2$（可复合对）、$C_3$（可复合三元组），态射 $d_0, d_1 : C_1 \to C_0$、$i : C_0 \to C_1$ 与 $m : C_2 \to C_1$，在 $\mathcal{L}$ 中指定拉回锥 $C_2 = C_1 \times_{C_0} C_1$ 与 $C_3 = C_1 \times_{C_0} C_1 \times_{C_0} C_1$，并施加结合律与单位律等式。则 $\mathbf{Mod}(\mathcal{S}_{\mathbf{Cat}}, \mathbf{Set}) \simeq \mathbf{Cat}$，且对任意具有限极限范畴 $\mathcal{E}$，$\mathbf{Mod}(\mathcal{S}_{\mathbf{Cat}}, \mathcal{E})$ 恰为**内部范畴**。从直觉上看，复合运算 $m$ 的定义域依赖拉回 $C_2$；严格地讲，排除 $\mathbf{Cat}$ 等价于任何 Lawvere 理论模型范畴需要借助等价不变的范畴障碍。由第 14.3 节可知，任意 $\mathbf{Mod}(\mathcal{T})$ 必为正则范畴，其中正则满态射对拉回稳定；但 $\mathbf{Cat}$ 并非正则范畴：将两段孤立箭头的末端与始端粘合而成的余等化子 $e : \mathbf{2} \sqcup \mathbf{2} \to \mathbf{3}$ 是正则满态射，将它沿映至复合箭头 $0 \to 2$ 的包含函子 $j : \mathbf{2} \hookrightarrow \mathbf{3}$ 拉回后，由于 $e$ 的像不含复合箭头 $0 \to 2$，拉回态射退化为离散二点包含 $\mathbf{1} \sqcup \mathbf{1} \hookrightarrow \mathbf{2}$，连满态射都不是，因此 $\mathbf{Cat}$ 不可能等价于任何 Lawvere 理论的模型范畴。

## 14.2 多范畴与算畴（Operads）

Lawvere 理论依赖笛卡尔积，从而隐含变量**复制**（$\Delta : X \to X \times X$）与**丢弃**（$! : X \to 1$）。但在向量空间张量积 $(\mathbf{Vect}_k, \otimes_k, k)$ 或链复形 $(\mathbf{Ch}_k, \otimes_k, k)$ 中，对角复制与丢弃不复存在；而在拓扑空间中，运算对象本身往往还须携带连续拓扑结构（如刻画同伦相干代数的算畴 $E_n$）。此时需要仅刻画“**多输入单输出复合树**”并支持一般对称幺半丰富基的语言——即**多范畴**（multicategory）与**算畴**（operad）。

> [!NOTE] 定义 14.6（多范畴与算畴（平面与对称））
> 一个**多范畴**（multicategory） $\mathcal{M}$ 包含对象（颜色）类 $\operatorname{Ob}(\mathcal{M})$、对任意有限输入列表 $(A_1, \dots, A_n)$（$n \ge 0$）与输出 $B$ 的**多态射**集 $\mathcal{M}(A_1, \dots, A_n; B)$（记作 $f : A_1, \dots, A_n \to B$）、恒等多态射 $1_A \in \mathcal{M}(A; A)$，以及**算畴复合（树状嫁接）**：对 $g : B_1, \dots, B_k \to C$ 与 $f_i : A_{i,1}, \dots, A_{i,n_i} \to B_i$（$1 \le i \le k$），给出
>
> $$
> \gamma(g; f_1, \dots, f_k) : A_{1,1}, \dots, A_{k,n_k} \longrightarrow C,
> $$
>
>   满足**结合律**（三层平面树的两种嫁接次序相等）与**单位律** $\gamma(1_B; f) = f$、$\gamma(g; 1_{B_1}, \dots, 1_{B_k}) = g$。
>
>   一个**平面算畴**（plain operad） $\mathcal{O}$ 即**单对象多范畴**：由 $n$-元运算对象 $\mathcal{O}(n)$（$n \ge 0$）、单位 $\eta : I \to \mathcal{O}(1)$ 及复合
>
> $$
> \begin{aligned}
> \gamma : \mathcal{O}(k) \otimes \mathcal{O}(n_1) &\otimes \dots \otimes \mathcal{O}(n_k) \\
>     &\longrightarrow \mathcal{O}(n_1 + \dots + n_k)
> \end{aligned}
> $$
>
>   构成（取丰富于任意对称幺半范畴 $(\mathcal{V}, \otimes, I)$，如 $\mathbf{Set}, \mathbf{Vect}_k, \mathbf{Top}, \mathbf{Ch}_k$）。若每个 $\mathcal{O}(n)$ 还配备与 $\gamma$ 等变的对称群 $S_n$ 右作用（重排输入槽），则称为**对称算畴**（symmetric operad）。

算畴复合 $\gamma(g; f_1, f_2)$ 的几何本质一目了然——将子树 $f_1, f_2$ 的树根嫁接到 $g$ 的输入叶子上形成一棵更大的树：

```mermaid
flowchart TD
    A1((A1)) --> f1["f1"]
    A2((A2)) --> f1
    A3((A3)) --> f2["f2"]
    A4((A4)) --> f2
    A5((A5)) --> f2
    f1 -->|"B1"| g["g"]
    f2 -->|"B2"| g
    g --> C((C))
```

> [!IMPORTANT] 命题 14.7（幺半范畴诱导可表多范畴）
> 任意幺半范畴 $(\mathcal{C}, \otimes, I, \alpha, \lambda, \rho)$ 皆诱导一个底多范畴 $\mathcal{M}_{\mathcal{C}}$：对象与 $\mathcal{C}$ 相同，多态射集为
>
> $$
> \mathcal{M}_{\mathcal{C}}(A_1, \dots, A_n; B) \;\coloneqq\; \mathcal{C}(A_1 \otimes \dots \otimes A_n, B)
> $$
>
>   （空张量积取 $I$，多重张量积按左结合加括号）。若 $\mathcal{C}$ 对称，则 $\mathcal{M}_{\mathcal{C}}$ 亦具兼容对称群作用。

**证明.** 令 $1_A \coloneqq \mathrm{id}_A$。对 $g : B_1 \otimes \dots \otimes B_k \to C$ 及 $f_i : A_{i,1} \otimes \dots \otimes A_{i,n_i} \to B_i$，由第 12 章 Mac Lane 相干定理，存在唯一由 $\alpha, \lambda, \rho$ 及其逆生成的典范重括号同构
  
$$
\alpha_{\mathrm{can}} : A_{1,1} \otimes \dots \otimes A_{k,n_k} \xrightarrow{\;\cong\;} \bigotimes_{i=1}^k \Big(\bigotimes_{j=1}^{n_i} A_{i,j}\Big),
$$

  据此定义 $\gamma(g; f_1, \dots, f_k) \coloneqq g \circ (f_1 \otimes \dots \otimes f_k) \circ \alpha_{\mathrm{can}}$。左右单位律由 $\mathrm{id}_B \circ f = f$、$g \circ (\mathrm{id}_{B_1} \otimes \dots \otimes \mathrm{id}_{B_k}) = g$ 及 $\alpha_{\mathrm{can}}$ 唯一性立得。对三层复合，利用 $\otimes$ 的双函子互换律与 $\alpha_{\mathrm{can}}$ 的自然性将所有相干同构推至最右端，再由 Mac Lane 相干定理知两条路径合成的典范重括号同构必然相等，故结合律严格成立。 $\blacksquare$

反之并非所有多范畴都来自幺半范畴（无需预先存在张量积对象来“表出”多态射）；正因如此，多范畴是比幺半范畴更灵活的框架。

#### 例 14.8（算畴的四大典范世界）

  
1. **自同态算畴与算畴代数**：对闭对称幺半范畴 $\mathcal{V}$ 中对象 $X$，定义其**$\mathcal{V}$-自同态算畴** $\mathcal{E}\mathrm{nd}_X(n) \coloneqq [X^{\otimes n}, X]$（其底 $\mathbf{Set}$-算畴为 $\mathcal{V}(X^{\otimes n}, X)$，复合由普通复合与张量积给出，$S_n$ 置换因子）。对象 $X$ 上的**$\mathcal{O}$-代数**结构正是一条算畴态射 $\mathcal{O} \to \mathcal{E}\mathrm{nd}_X$（类比群表示 $G \to \operatorname{Aut}(V)$）。
2. **三大经典线性算畴**（丰富于 $\mathbf{Vect}_k$）：**结合算畴** $\mathsf{Ass}(n) = k[S_n]$（平面版 $\mathsf{Ass}(n) = k$），代数为结合幺代数；**交换算畴** $\mathsf{Com}(n) = k$（平凡 $S_n$-作用），代数为交换代数；**李算畴** $\mathsf{Lie}$ 由反对称括号 $[-,-]$ 模去 Jacobi 恒等式生成，满足 $\mathsf{Lie}(0) = 0$ 且对 $n \ge 1$ 有 $\dim_k \mathsf{Lie}(n) = (n-1)!$，代数为李代数。
3. **小 $n$-圆盘算畴 $E_n$**：在 $\mathbf{Top}$ 中，$E_n(k)$ 是 $k$ 个内部互不相交的 $n$ 维圆盘 $D^n$ 沿保定向平移缩放嵌入外层 $D^n$ 的构型空间，$\gamma$ 即嵌套式圆盘嵌入。$E_1$（小区间）刻画**$A_\infty$-空间**，其群状（grouplike）代数识别一重环路空间 $\Omega X$；$E_2(k)$（小 2-圆盘）的基本群是纯辫群 $P_k$，模去 $S_k$ 对称作用后的 $E_2(k)/S_k$ 基本群为辫群 $B_k$，刻画**辫幺半结构**与二重环路空间 $\Omega^2 X$；$E_\infty = \operatorname{colim}_n E_n$ 刻画**同伦交换代数**，其群状代数识别无穷环路空间（May 识别定理）。
4. **抽象语法树**（AST）**与接线图**：多元构造子签名自由生成的算畴恰由**有根平面树**（AST）组成，$\gamma$ 即子树替换（宏展开）；应用范畴论中开放动力系统的**接线图**（wiring diagrams）也构成彩色算畴，其代数即具体动力学方程。

## 14.3 正交分解系统与正则 / Barr-正合范畴

在 $\mathbf{Set}$ 中任意映射皆分解为满射接单射；在阿贝尔范畴（第 10 章）中总有 $\operatorname{coim}(f) \cong \operatorname{im}(f)$。背后的纯范畴核心正是**正交分解系统**与**正则范畴**。

> [!NOTE] 定义 14.9（正交分解系统（OFS））
> 在范畴 $\mathcal{C}$ 中，称态射 $e : A \to B$ **左正交**于 $m : X \to Y$（记 $e \perp m$），若对任意交换方框 $m \circ u = v \circ e$，皆存在**唯一**对角提升 $d : B \to X$ 使两个三角形同时交换：
>
> ```mermaid
flowchart LR
    n0_0["A"]
    n0_1["X"]
    n1_0["B"]
    n1_1["Y"]
    n0_0 -->|"u"| n0_1
    n0_0 -->|"e"| n1_0
    n0_1 -->|"m"| n1_1
    n1_0 -->|"v"| n1_1
    n1_0 -.->|"∃!  d"| n0_1
```
>
>   称态射类对 $(\mathcal{E}, \mathcal{M})$ 为 $\mathcal{C}$ 上的**正交分解系统**（OFS），若：(1) $\mathcal{E}, \mathcal{M}$ 均含全部同构且各自对复合封闭；(2) 每条态射 $f$ 皆可分解为 $f = m \circ e$（$e \in \mathcal{E},\; m \in \mathcal{M}$）；(3) 对一切 $e \in \mathcal{E},\; m \in \mathcal{M}$ 恒有 $e \perp m$。

正交提升的唯一性带来高度刚性（习题 14.2）：必有 $\mathcal{E} \cap \mathcal{M} = \mathrm{Iso}(\mathcal{C})$；两类互相唯一决定（$\mathcal{E} = {}^\perp\mathcal{M},\; \mathcal{M} = \mathcal{E}^\perp$）；分解在**唯一同构**意义下唯一；$\mathcal{M}$ 对拉回与极限封闭，$\mathcal{E}$ 对推出与余极限封闭。

#### 例 14.10（四类经典正交分解系统）

  
- $\mathbf{Set}$ 中的 $(\mathrm{Surj}, \mathrm{Inj})$（满射，单射）；
- $\mathbf{Grp}$、任意 Lawvere 模型范畴 $\mathbf{Mod}(\mathcal{T})$ 与初等 Topos（第 11 章）中的 $(\mathrm{RegEpi}, \mathrm{Mono})$（正则满态射，单态射）；
- 任意阿贝尔范畴（第 10 章）中的 $(\mathrm{Epi}, \mathrm{Mono})$（因每个满态射都是其核的余核，自动正则）；
- $\mathbf{Cat}$ 中的 $(\mathrm{BO}, \mathrm{FF})$（对象上双射的函子，全忠实函子）——任意函子 $F : \mathcal{C} \to \mathcal{D}$ 皆可典范分解为 $\mathcal{C} \xrightarrow{\mathrm{BO}} \mathcal{I}_F \xrightarrow{\mathrm{FF}} \mathcal{D}$。

> [!NOTE] 定义 14.11（正则范畴（Regular Category））
> 回忆**正则满态射**即某对平行态射的余等化子；态射 $f : A \to B$ 的**核对**（kernel pair）是 $f$ 沿自身的拉回 $k_1, k_2 : R_f = A \times_B A \rightrightarrows A$。称范畴 $\mathcal{C}$ 为**正则范畴**（regular category），若：
>
> 1. $\mathcal{C}$ 具有所有有限极限（故每条态射皆有核对）；
> 2. 每条核对 $(k_1, k_2)$ 都存在余等化子；
> 3. 正则满态射**对拉回稳定**：任意正则满态射沿任意态射的拉回仍是正则满态射。

> [!IMPORTANT] 定理 14.12（正则范畴中的像分解定理）
> 在任意正则范畴 $\mathcal{C}$ 中，$(\mathrm{RegEpi}, \mathrm{Mono})$ 构成**拉回稳定的正交分解系统**。特别地，每条态射 $f : A \to B$ 皆有唯一同构意义下唯一的**像分解** $A \xrightarrow{e} \operatorname{im}(f) \xrightarrow{m} B$（$e \in \mathrm{RegEpi},\; m \in \mathrm{Mono}$），其中 $e$ 是 $f$ 的核对的余等化子。

**证明.** 分三步严格证明：
  
1. **正交性 $\mathrm{RegEpi} \perp \mathrm{Mono}$**：设 $e : A \twoheadrightarrow B$ 是 $p_1, p_2 : K \rightrightarrows A$ 的余等化子，$m : X \hookrightarrow Y$ 单且 $m \circ u = v \circ e$。则 $m \circ u \circ p_1 = v \circ e \circ p_1 = v \circ e \circ p_2 = m \circ u \circ p_2$；因 $m$ 单得 $u \circ p_1 = u \circ p_2$。由余等化子泛性质得唯一 $d : B \to X$ 使 $d \circ e = u$；又 $m \circ d \circ e = m \circ u = v \circ e$，由 $e$ 满消去 $e$ 即得 $m \circ d = v$。
2. **像分解存在且 $m$ 单**：给定 $f : A \to B$，取核对 $k_1, k_2 : R_f \rightrightarrows A$ 及其余等化子 $e : A \twoheadrightarrow I$。因 $f \circ k_1 = f \circ k_2$ 得唯一 $m : I \to B$ 使 $f = m \circ e$。为证 $m$ 单，取 $m$ 的核对 $r_1, r_2 : P \rightrightarrows I$，只需证 $r_1 = r_2$。利用正则满态射的拉回稳定性做两次拉回（先沿 $r_1$ 拉回 $e$ 得 $q_1 : Q_1 \twoheadrightarrow P$ 与 $a_1 : Q_1 \to A$，再沿 $r_2 \circ q_1$ 拉回 $e$ 得 $q_2 : Q_2 \twoheadrightarrow Q_1$ 与 $a_2 : Q_2 \to A$）：
    
```mermaid
flowchart LR
    n0_0["Q_1"]
    n0_1["A"]
    n1_0["P"]
    n1_1["I"]
    n0_0 -->|"a_1"| n0_1
    n0_0 -->|"q_1"| n1_0
    n0_1 -->|"e"| n1_1
    n1_0 -->|"r_1"| n1_1
```

    
```mermaid
flowchart LR
    n0_0["Q_2"]
    n0_1["A"]
    n1_0["Q_1"]
    n1_1["I"]
    n0_0 -->|"a_2"| n0_1
    n0_0 -->|"q_2"| n1_0
    n0_1 -->|"e"| n1_1
    n1_0 -->|"r_2 ∘ q_1"| n1_1
```

    于是 $f \circ a_1 \circ q_2 = m \circ e \circ a_1 \circ q_2 = m \circ r_1 \circ q_1 \circ q_2 = m \circ r_2 \circ q_1 \circ q_2 = m \circ e \circ a_2 = f \circ a_2$。由核对 $(R_f, k_1, k_2)$ 的泛性质，存在唯一 $h : Q_2 \to R_f$ 使 $k_1 \circ h = a_1 \circ q_2$ 且 $k_2 \circ h = a_2$。两边左复合 $e$（因 $e \circ k_1 = e \circ k_2$）得
    
$$
\begin{aligned}
r_1 \circ q_1 \circ q_2 &= e \circ a_1 \circ q_2 = e \circ k_1 \circ h \\
      &= e \circ k_2 \circ h = e \circ a_2 = r_2 \circ q_1 \circ q_2.
\end{aligned}
$$

    因 $q_2, q_1$ 皆为正则满态射（故为满态射），依次右消去即得 $r_1 = r_2$，从而 $m$ 是单态射。
3. **$\mathrm{RegEpi}$ 对复合封闭**：设 $e_1 : A \twoheadrightarrow B$ 与 $e_2 : B \twoheadrightarrow C$ 为正则满态射，按第 2 步分解 $e_2 \circ e_1 = m \circ e$（$e \in \mathrm{RegEpi},\; m \in \mathrm{Mono}$）。由 $m \circ e = e_2 \circ e_1$ 与 $e_1 \perp m$ 得 $d_1 : B \to I$ 使 $d_1 \circ e_1 = e,\; m \circ d_1 = e_2$；再由 $m \circ d_1 = \mathrm{id}_C \circ e_2$ 与 $e_2 \perp m$ 得 $d_2 : C \to I$ 使 $d_2 \circ e_2 = d_1,\; m \circ d_2 = \mathrm{id}_C$。因 $m$ 单且 $m \circ (d_2 \circ m) = m$，故 $d_2 \circ m = \mathrm{id}_I$，$m$ 为同构，于是 $e_2 \circ e_1 = m \circ e$ 仍是正则满态射。

  单态射天然对复合与拉回封闭，而正则满态射按定义对拉回稳定，证毕。 $\blacksquare$

> [!NOTE] 定义 14.13（内部等价关系与 Barr-正合范畴）
> 在具有限极限的范畴 $\mathcal{C}$ 中，单态射 $\langle r_1, r_2 \rangle : R \hookrightarrow A \times A$ 称为**内部等价关系**，若对任意对象 $X$，子集 $\mathcal{C}(X, R) \subseteq \mathcal{C}(X, A)^2$ 是等价关系。若该关系恰好是某条态射的核对（在正则范畴中等价于它是其余等化子的核对），则称其为**有效等价关系**。**Barr-正合范畴**（Barr-exact category）是指**所有内部等价关系都有效的正则范畴**。

正则与 Barr-正合范畴构成了代数簇、阿贝尔范畴（Tierney 定理：阿贝尔 $\iff$ Barr-正合 + 加性）与 Grothendieck Topos（第 11 章 Giraud 定理：Barr-正合 + 不交泛余积 + 小生成集）的精确公共底座：

  
  
  
  
**表 14.1：正则与 Barr-正合范畴：横跨三大数学世界的公共底座**

  
  
| 范畴家族 | 正则？ | Barr-正合？ | 刻画该家族的附加特征公理 |
| --- | --- | --- | --- |
| Lawvere 代数簇 $\mathbf{Mod}(\mathcal{T})$ | 是 | 是 | 余完备 + 存在单个有限可表示正则投射生成元 |
| 阿贝尔范畴（第 10 章） | 是 | 是 | **Tierney 定理**：Barr-正合 + 加性（$\mathbf{Ab}$-丰富） |
| 初等 Topos（第 11 章） | 是 | 是 | 笛卡尔闭 + 子对象分类子（等价于存在幂对象） |
| Grothendieck Topos（第 11 章） | 是 | 是 | 不交拉回稳定小余积 + 小生成集（Giraud 定理） |
| 偏序集 $\mathbf{Pos}$ / 拓扑空间 $\mathbf{Top}$ | 否 | 否 | 正则满态射（商映射）对拉回不稳定 |

## 14.4 过滤余极限与局部可表示 / 可及范畴

在代数学中，任意群都是有限表示群的定向并（过滤余极限）。本节建立过滤余极限与局部可表示范畴理论，一方面补全定理 14.3 所需的交换定理，另一方面将第 6 章的伴随函子定理简化为更易验证的形式。

> [!NOTE] 定义 14.14（过滤范畴与过滤余极限）
> 称小范畴 $\mathcal{J}$ 为**过滤范畴**（filtered category），若：(1) $\mathcal{J}$ 非空；(2) 对任意对象 $j, j'$ 存在 $j \to k \leftarrow j'$；(3) 对任意平行对 $u, v : j \rightrightarrows j'$ 存在 $w : j' \to k$ 使 $w \circ u = w \circ v$。特例：偏序集为过滤范畴当且仅当它是**有向偏序集**。以过滤范畴为指标的余极限称为**过滤余极限**。更一般地，对正则基数 $\lambda$，若任意态射数 $< \lambda$ 的图表 $D : \mathcal{K} \to \mathcal{J}$ 皆在 $\mathcal{J}$ 中有余锥，则称 $\mathcal{J}$ 为**$\lambda$-过滤范畴**（普通过滤即 $\aleph_0$-过滤）。

在 $\mathbf{Set}$ 中，过滤余极限 $\operatorname{colim}_{\mathcal{J}} F$ 等于不交并 $\coprod_{j} F(j)$ 模去关系 $(j, x) \sim (j', x') \iff \exists (j \xrightarrow{u} k \xleftarrow{v} j'),\; Fu(x) = Fv(x')$（过滤公理 2 与 3 自动保证传递性）。由此导出集合范畴中最核心的交换定理：

> [!IMPORTANT] 定理 14.15（$\mathbf{Set}$ 中有限极限与过滤余极限可交换）
> 对任意有限范畴 $\mathcal{I}$、小过滤范畴 $\mathcal{J}$ 及函子 $D : \mathcal{I} \times \mathcal{J} \to \mathbf{Set}$，典范映射
>
> $$
> \Phi : \operatorname{colim}_{j \in \mathcal{J}} \lim_{i \in \mathcal{I}} D(i, j) \xrightarrow{\;\cong\;} \lim_{i \in \mathcal{I}} \operatorname{colim}_{j \in \mathcal{J}} D(i, j)
> $$
>
>   是双射。

**证明.** 由第 5 章“积与等化子造极限定理”，只需对终对象、二元积与等化子三种形状分别验证 $\Phi$ 为双射：
  
1. **终对象（$\mathcal{I} = \emptyset$）**：因 $\mathcal{J}$ 非空且连通（公理 1、2），$\operatorname{colim}_{\mathcal{J}} 1 \cong \pi_0(\mathcal{J}) \cong 1$。
2. **二元积（$\mathcal{I} = \{1, 2\}$）**：对 $F, G : \mathcal{J} \to \mathbf{Set}$，$\Phi([(j, (x, y))]) = ([(j, x)], [(j, y)])$。
    *满射性*：对 $([(j_1, x)], [(j_2, y)])$，由公理 2 取 $u_1 : j_1 \to k,\; u_2 : j_2 \to k$，即得原像 $[(k, (Fu_1(x), Gu_2(y)))]$。
    *单射性*：若 $[(j, x)] = [(j', x')]$ 且 $[(j, y)] = [(j', y')]$，取跨度 $j \xrightarrow{u_1} k_1 \xleftarrow{v_1} j'$（使 $Fu_1(x) = Fv_1(x')$）与 $j \xrightarrow{u_2} k_2 \xleftarrow{v_2} j'$（使 $Gu_2(y) = Gv_2(y')$）；由公理 2 取 $w_1 : k_1 \to k,\; w_2 : k_2 \to k$；对 $w_1 u_1, w_2 u_2 : j \rightrightarrows k$ 用公理 3 取 $t_1 : k \to k'$ 使之相等；再对 $t_1 w_1 v_1, t_1 w_2 v_2 : j' \rightrightarrows k'$ 用公理 3 取 $t_2 : k' \to k''$ 使之相等。令 $a = t_2 t_1 w_1 u_1,\; b = t_2 t_1 w_1 v_1$，即同时有 $Fa(x) = Fb(x')$ 与 $Ga(y) = Gb(y')$，故 $[(j, (x,y))] = [(j', (x',y'))]$。
3. **等化子（$\mathcal{I} = (\bullet \rightrightarrows \bullet)$）**：对 $\alpha, \beta : F \Rightarrow G$，记 $E(j) = \{x \in F(j) \mid \alpha_j(x) = \beta_j(x)\}$。
    *单射性*：若 $Fu(x) = Fv(x')$，因 $Fu, Fv$ 限制到 $E(j), E(j')$ 即为 $Eu, Ev$，故在 $\operatorname{colim} E$ 中亦相等。
    *满射性*：若 $[(j, x)] \in \operatorname{colim} F$ 满足 $[(j, \alpha_j(x))] = [(j, \beta_j(x))]$，则存在 $u, v : j \rightrightarrows k$ 使 $Gu(\alpha_j(x)) = Gv(\beta_j(x))$。由公理 3 取 $w : k \to k'$ 使 $wu = wv$，记 $t \coloneqq wu = wv : j \to k'$。由自然性得
    
$$
\begin{aligned}
\alpha_{k'}(Ft(x)) &= Gt(\alpha_j(x)) = G(wu)(\alpha_j(x)) \\
      &= G(wv)(\beta_j(x)) = Gt(\beta_j(x)) = \beta_{k'}(Ft(x)),
\end{aligned}
$$

    故 $Ft(x) \in E(k')$，且 $\Phi([(k', Ft(x))]) = [(j, x)]$。\qedhere $\blacksquare$

> **注 14.16（有限极限一般**不**与普通余极限交换）**：
  一旦丢掉过滤性，定理 14.15 立时失效：取二元积 $\mathcal{I} = \{1, 2\}$、离散二元余积 $\mathcal{J} = \{a, b\}$ 与常值单点函子 $D(i, j) = 1$，则
  
$$
\begin{aligned}
\operatorname{colim}_j \lim_i D(i,j) &= (1 \times 1) \amalg (1 \times 1) \cong 2, \\
    \lim_i \operatorname{colim}_j D(i,j) &= (1 \amalg 1) \times (1 \amalg 1) \cong 4 \not\cong 2.
\end{aligned}
$$

> [!NOTE] 定义 14.17（$\lambda$-可表示对象、可及范畴与局部可表示范畴）
> 设 $\lambda$ 为正则基数，$\mathcal{C}$ 为局部小范畴：
>
> 1. 若 $\mathcal{C}(X, -) : \mathcal{C} \to \mathbf{Set}$ 保持所有 $\lambda$-过滤余极限，称 $X$ 为**$\lambda$-可表示对象**（$\lambda = \aleph_0$ 时称**有限可表示 / 紧对象**）；
> 2. 若 $\mathcal{C}$ 具有一切 $\lambda$-过滤余极限，且存在小集合 $\mathcal{G}$ 的 $\lambda$-可表示对象使 $\mathcal{C}$ 中每对象皆为 $\mathcal{G}$ 中对象的 $\lambda$-过滤余极限，称 $\mathcal{C}$ 为**$\lambda$-可及范畴**（对某 $\lambda$ 成立即称**可及范畴**）；
> 3. 若 $\mathcal{C}$ 既为 $\lambda$-可及范畴又**余完备**，称 $\mathcal{C}$ 为**局部 $\lambda$-可表示范畴**（LP；可证局部可表示范畴自动**完备**且**良幂**）。

#### 例 14.18（局部可表示范畴全景与反例 $\mathbf{Top}$）

  $\mathbf{Set}$（有限可表示对象 = 有限集）、$\mathbf{Grp}$、$\mathbf{Mod}_R$、$\mathbf{Ring}$ 及任意 Lawvere 理论或 FL-草图的模型范畴（有限可表示对象 = 有限生成且有限关系表示的代数）、$\mathbf{Cat}$ 与 $\mathbf{Pos}$ 皆为**局部有限可表示**（lfp）范畴；所有**Grothendieck Topos $\mathbf{Sh}(\mathcal{C}, J)$**（第 11 章 Giraud 定理）皆为局部可表示范畴（预层范畴为 lfp，层化反射对充分大 $\lambda$ 保 $\lambda$-过滤余极限）。然而**$\mathbf{Top}$ 不是局部可表示范畴**（见下方误区警示）。

> [!IMPORTANT] 定理 14.19（Gabriel–Ulmer 对偶与局部可表示范畴伴随函子定理）
> 1. **Gabriel–Ulmer 定理**：范畴 $\mathcal{C}$ 为局部 $\lambda$-可表示范畴，当且仅当 $\mathcal{C} \simeq \mathrm{Lex}_\lambda(\mathcal{A}, \mathbf{Set})$（其中 $\mathcal{A}$ 为 $\lambda$-可表示对象满子范畴对偶 $(\mathcal{C}_\lambda)^{\mathrm{op}}$ 的一个小骨架，具备 $\lambda$-小极限）。对 $\lambda = \aleph_0$，lfp 范畴恰为有限极限草图的模型范畴。
> 2. **伴随函子定理**：设 $F : \mathcal{C} \to \mathcal{D}$ 为局部可表示范畴间的函子，则：
>
> - $F$ 是**左伴随** $\iff$ $F$ 保持所有小余极限；
> - $F$ 是**右伴随** $\iff$ $F$ 保持所有小极限**且是可及函子**（对某 $\lambda$ 保持 $\lambda$-过滤余极限）。

**核心证明（第 2 部分）.** **左伴随判定**：由 Gabriel–Ulmer 定理认同 $\mathcal{C} \simeq \mathrm{Lex}_\lambda(\mathcal{A}, \mathbf{Set})$，其中 $y : \mathcal{A}^{\mathrm{op}} \hookrightarrow \mathcal{C}$ 为小骨架包含，保 $\lambda$-小余极限。若 $F : \mathcal{C} \to \mathcal{D}$ 保所有小余极限，对任意 $D \in \mathcal{D}$ 令 $G(D) : \mathcal{A} \xrightarrow{y^{\mathrm{op}}} \mathcal{C}^{\mathrm{op}} \xrightarrow{F^{\mathrm{op}}} \mathcal{D}^{\mathrm{op}} \xrightarrow{\mathcal{D}(-, D)} \mathbf{Set}$，则 $G(D)$ 自动保 $\lambda$-小极限，从而落在 $\mathrm{Lex}_\lambda(\mathcal{A}, \mathbf{Set}) \simeq \mathcal{C}$ 中。将任意 $C \in \mathcal{C}$ 写为 $\lambda$-可表示对象的典范余极限 $C \cong \operatorname{colim}_k y(A_k)$，由米田引理得
  
$$
\begin{aligned}
\mathcal{D}(FC, D) &\cong \lim_k \mathcal{D}(F(yA_k), D) = \lim_k G(D)(A_k) \\
    &\cong \lim_k \mathcal{C}(yA_k, G(D)) \cong \mathcal{C}(C, G(D)),
\end{aligned}
$$

  即 $F \dashv G$。

  **右伴随判定**：若 $L \dashv R$，因 $\mathcal{D}$ 的生成集 $\mathcal{G}_{\mathcal{D}}$ 为小集合，可取充分大正则基数 $\mu$ 使 $\mathcal{C}, \mathcal{D}$ 皆局部 $\mu$-可表示且 $L(\mathcal{G}_{\mathcal{D}}) \subseteq \mathcal{C}_\mu$。对任意 $\mu$-过滤图表 $(C_i)$ 及 $G \in \mathcal{G}_{\mathcal{D}}$：
  
$$
\begin{aligned}
\mathcal{D}(G, R(\operatorname{colim} C_i)) &\cong \mathcal{C}(LG, \operatorname{colim} C_i) \cong \operatorname{colim} \mathcal{C}(LG, C_i) \\
    &\cong \operatorname{colim} \mathcal{D}(G, RC_i) \cong \mathcal{D}(G, \operatorname{colim} RC_i),
\end{aligned}
$$

  由 $\mathcal{G}_{\mathcal{D}}$ 稠密得 $R(\operatorname{colim} C_i) \cong \operatorname{colim} R(C_i)$，故 $R$ 可及。反之，设 $\mathcal{C}$ 局部 $\lambda_{\mathcal{C}}$-可表示、$R$ 保小极限且 $\lambda$-可及，对任意 $D \in \mathcal{D}$ 取正则基数 $\mu \ge \max(\lambda, \lambda_{\mathcal{C}})$ 使 $D \in \mathcal{D}_\mu$（此时 $\mathcal{C}$ 亦局部 $\mu$-可表示）；因任一 $C = \operatorname{colim} C_k$（$C_k \in \mathcal{C}_\mu$ 的 $\mu$-过滤余极限）满足 $RC \cong \operatorname{colim} R(C_k)$，任何态射 $D \to RC$ 必穿过某个 $R(C_k)$ 分解，故本质小范畴 $\mathcal{C}_\mu$ 的小骨架自动提供第 6 章 Freyd 定理所需的**解集**，从而存在左伴随 $L \dashv R$。 $\blacksquare$

> [!WARNING] 代数结构与良态范畴中的三大陷阱
> 1. **为何 $\mathbf{Top}$ 不是局部可表示范畴？** 对任意正则基数 $\lambda$，$\mathbf{Top}$ 中的 $\lambda$-可表示对象必为**离散空间**。事实上，设 $X$ 为任意非离散空间，则存在一点 $x_0 \in X$ 使单点集 $\{x_0\}$ 在 $X$ 中不开。取正则基数 $\mu > \max(\lambda, |X|)$，在集合 $Z \coloneqq \{x_0\} \cup \bigl((X \setminus \{x_0\}) \times \mu\bigr)$ 上赋拓扑：记各切片为 $W_\alpha \coloneqq \{x \in X \setminus \{x_0\} \mid (x,\alpha) \in W\} \cup (W \cap \{x_0\})$，规定 $W \subseteq Z$ 开当且仅当不含 $x_0$ 时每个 $W_\alpha$ 皆在 $X$ 中开，含 $x_0$ 时除基数 $< \mu$ 的例外指标集 $E \subseteq \mu$ 外每个 $W_\alpha$ 皆在 $X$ 中开且对 $\alpha \in E$ 有 $W_\alpha \setminus \{x_0\}$ 在 $X$ 中开。对每个满足 $0 \in A \subseteq \mu$ 且 $|A| < \mu$ 的子集 $A$，作商空间 $Z_A$ 将每个 $x \in X \setminus \{x_0\}$ 的纤维 $\{x\} \times A$ 粘为一点 $[x]_A$。因 $\mu > \lambda$ 正则，族 $\{Z_A\}$ 构成 $\lambda$-有向图表，且自然投影 $\pi : Z \to X$ 诱导出同胚 $\operatorname{colim}_A Z_A \cong X$。若 $\mathrm{id}_X$ 通过某个 $Z_A$ 分解为 $q_A \circ f = \mathrm{id}_X$，则 $f(x_0) = x_0$，且落在 $Z_A$ 未粘合分支上的指标集 $B \coloneqq \{\alpha \in \mu \setminus A \mid \exists x,\, f(x) = (x,\alpha)\}$ 满足 $|B| \le |X| < \mu$；令 $F \coloneqq A \cup B$，则 $|F| < \mu$，开集 $W = \{x_0\} \cup \bigl((X \setminus \{x_0\}) \times (\mu \setminus F)\bigr)$ 饱和且在 $Z_A$ 中的像 $U$ 开，却给出 $f^{-1}(U) = \{x_0\}$，与 $\{x_0\}$ 不开矛盾。故任何非离散空间皆非 $\lambda$-可表示；而离散空间函子 $D \dashv U$ 保一切余极限，从而离散空间的余极限仍是离散空间，非离散空间无法表为 $\lambda$-可表示对象的余极限。此外 $\mathbf{Top}$ 中商映射对拉回不稳定，故 $\mathbf{Top}$ 连正则范畴都不是。
> 2. **为何 $(\mathrm{Epi}, \mathrm{Mono})$ 在 $\mathbf{Ring}$ 与 $\mathbf{Top}$ 中不是 OFS？** 任何 OFS 必满足 $\mathcal{E} \cap \mathcal{M} = \mathrm{Iso}$。然而在 $\mathbf{Ring}$ 中，包含 $\mathbb{Z} \hookrightarrow \mathbb{Q}$ 既是单态射又是满态射（任意环同态 $\mathbb{Q} \to R$ 由其在 $\mathbb{Z}$ 上取值唯一决定）却非同构。故 $(\mathrm{Epi}, \mathrm{Mono})$ 非 OFS（正确 OFS 是 $(\mathrm{RegEpi}, \mathrm{Mono}) = (\mathrm{Surj}, \mathrm{Inj})$）。同理，$\mathbf{Top}$ 中连续双射 $X_{\mathrm{disc}} \to X$ 同为满、单态射却非同胚。
> 3. **Lawvere 理论 vs 有限极限草图**：切勿试图用 Lawvere 理论刻画偏定义运算（如 $\mathbf{Cat}$ 的复合，需升至 FL-草图）或带析取公理的结构（如域论 $x=0 \lor \exists y.\, xy=1$，需升至几何草图与一般可及范畴）。

> [!NOTE] 从泛代数到 Topos 与高阶代数的统一框架
> - **横向统一**：代数簇 $\mathbf{Mod}(\mathcal{T})$、Grothendieck 阿贝尔范畴（第 10 章）与 Grothendieck Topos（第 11 章）全部共享 Barr-正合性与局部可表示性；只需“保余极限即左伴随”，即可直接得到层化函子、自由代数函子与张量–Hom 伴随。
> - **纵向升维**：把 $\mathbf{Set}$-算畴换作拓扑/单纯算畴，即进入高阶代数中的**$\infty$-算畴**（$E_n$-代数统一结合、交换与同伦环路代数）；把局部可表示范畴推广为**可表示 $\infty$-范畴** $\mathrm{Pr}^L$ 后，定理 14.19 的伴随函子定理在 $\infty$-范畴意义下依然成立。

——

#### 代码与类型镜像：算畴表达式树与正则像分解实战（Haskell & TypeScript）

**Haskell 实现**（自由算畴作为多叉表达式树、树嫁接复合 `gamma` 与算畴代数求值）：

```haskell
-- 多叉有根树: 自由算畴中的 n-元导出运算 (叶子为输入槽)
data OpTree op a = Slot a | Node op [OpTree op a]
  deriving (Show, Eq)

-- 算畴复合 gamma: 按输入槽编号将子树列表嫁接到外层树 g
gamma :: OpTree op Int -> [OpTree op a] -> OpTree op a
gamma (Slot i)    fs = fs !! i
gamma (Node o ts) fs = Node o (map (`gamma` fs) ts)

-- 算畴代数 O -> End(v): 用算符解释 alg 递归折叠求值
evalAlg :: (op -> [v] -> v) -> OpTree op v -> v
evalAlg _   (Slot v)    = v
evalAlg alg (Node o ts) = alg o (map (evalAlg alg) ts)

mapTree :: (a -> b) -> OpTree op a -> OpTree op b
mapTree h (Slot x)    = Slot (h x)
mapTree h (Node o ts) = Node o (map (mapTree h) ts)

data Arith = Add | Mul deriving (Show, Eq)

arithAlg :: Arith -> [Int] -> Int
arithAlg Add xs = sum xs
arithAlg Mul xs = product xs

-- 外层 g(b0, b1) = b0 * b1; f0 = x0+x1, f1 = x2+x3
-- 嫁接后在 [2, 3, 4, 5] 上求值: (2+3)*(4+5) = 45
runDemo :: Int
runDemo = evalAlg arithAlg (mapTree ([2, 3, 4, 5] !!) comp)
  where g    = Node Mul [Slot 0, Slot 1]
        f0   = Node Add [Slot 0, Slot 1]
        f1   = Node Add [Slot 2, Slot 3]
        comp = gamma g [f0, f1]
```

  **TypeScript 实现**（有限映射的 $(\mathrm{RegEpi}, \mathrm{Mono})$ 像分解、正交对角提升检验与有向过滤余极限）：

```typescript
// 有限映射 f: 0..dom-1 -> 0..cod-1 的正则像分解 A ->> Im(f) >-> B
interface FinMap {
  dom: number; cod: number; fn: (x: number) => number;
}

function imageFactorize(f: FinMap): { epi: FinMap; mono: FinMap } {
  const valToCls = new Map<number, number>();
  const repVal: number[] = [];
  const epiTab: number[] = [];
  for (let a = 0; a < f.dom; a++) {
    const b = f.fn(a);
    let cls = valToCls.get(b);
    if (cls === undefined) {
      cls = repVal.length; valToCls.set(b, cls); repVal.push(b);
    }
    epiTab.push(cls);
  }
  const k = repVal.length;
  return {
    epi:  { dom: f.dom, cod: k, fn: (a) => epiTab[a] },
    mono: { dom: k, cod: f.cod, fn: (i) => repVal[i] }
  };
}

// 正交提升 e perp m: 已知 m o u = v o e, 唯一构造对角 d: B -> X
function diagonalLift(
  e: FinMap, m: FinMap, u: FinMap, v: FinMap
): FinMap {
  const mInv = new Map<number, number>();
  for (let x = 0; x < m.dom; x++) mInv.set(m.fn(x), x);
  const dTab = new Array<number>(e.cod);
  for (let b = 0; b < e.cod; b++) {
    const x = mInv.get(v.fn(b));
    if (x === undefined) throw new Error("Not orthogonal");
    dTab[b] = x;
  }
  for (let a = 0; a < e.dom; a++) {
    if (dTab[e.fn(a)] !== u.fn(a)) throw new Error("Mismatch");
  }
  return { dom: e.cod, cod: m.dom, fn: (b) => dTab[b] };
}

// 有向图表的过滤余极限: 不交并按过渡映射做并查集合并
type Edge = {
  src: number; dst: number; map: (x: number) => number;
};
function filteredColimit(
  sizes: number[], edges: Edge[]
): number[][] {
  const off: number[] = [];
  let total = 0;
  for (const s of sizes) { off.push(total); total += s; }
  const par = Array.from({ length: total }, (_, i) => i);
  const find = (i: number): number =>
    par[i] === i ? i : (par[i] = find(par[i]));
  for (const ed of edges) {
    for (let x = 0; x < sizes[ed.src]; x++) {
      par[find(off[ed.src] + x)] = find(off[ed.dst] + ed.map(x));
    }
  }
  const grp = new Map<number, number[]>();
  for (let id = 0; id < total; id++) {
    const r = find(id);
    if (!grp.has(r)) grp.set(r, []);
    grp.get(r)!.push(id);
  }
  return Array.from(grp.values());
}
```

——

## 本章习题

1. **14.1** **[基础]**  **矩阵范畴即 $R$-模的 Lawvere 理论**：设 $R$ 为带单位元的环，$\mathcal{T} = \mathbf{Mat}_R$ 为对象为自然数 $n \in \mathbb{N}$、态射 $n \to m$ 为 $R$ 上 $m \times n$ 矩阵、复合为矩阵乘法的范畴。验证 $\mathcal{T}$ 是 Lawvere 理论，并详细证明保有限积函子范畴 $\mathrm{FP}(\mathbf{Mat}_R, \mathbf{Set})$ 等价于左 $R$-模范畴 $\mathbf{Mod}_R$。
2. **14.2** **[基础]**  **正交分解系统的基本刚性性质**：设 $(\mathcal{E}, \mathcal{M})$ 为范畴 $\mathcal{C}$ 上的正交分解系统（定义 14.9）。证明：(1) $\mathcal{E} \cap \mathcal{M} = \mathrm{Iso}(\mathcal{C})$；(2) 若 $f = m_1 \circ e_1 = m_2 \circ e_2$ 为两条 $(\mathcal{E}, \mathcal{M})$-分解，则存在唯一同构 $\varphi$ 使 $\varphi \circ e_1 = e_2$ 且 $m_2 \circ \varphi = m_1$；(3) 若 $\mathcal{C}$ 有拉回，则 $\mathcal{M}$ 对拉回封闭。
3. **14.3** **[进阶]**  **有限极限草图刻画偏序集与小范畴**：仿照例 14.5 构造有限极限草图 $\mathcal{S}_{\mathbf{Pos}}$，使得 $\mathbf{Mod}(\mathcal{S}_{\mathbf{Pos}}, \mathbf{Set}) \simeq \mathbf{Pos}$（提示：取两个对象 $P$ 与 $R$，利用拉回把单射 $\langle r_1, r_2 \rangle : R \hookrightarrow P \times P$ 表达为“核对投影相等”，再用拉回表述自反、反对称与传递公理）。说明为何 $\mathbf{Pos}$ 不能被任何单类 Lawvere 理论刻画。
4. **14.4** **[进阶]**  **正则范畴中的满–单同构与强满态射**：设 $\mathcal{C}$ 为正则范畴。(1) 利用定理 14.12 证明：$\mathcal{C}$ 中一条态射是同构，当且仅当它既是正则满态射又是单态射；(2) 证明 $\mathcal{C}$ 中的正则满态射恰好等于**强满态射**（即对所有单态射左正交的态射：$\mathrm{RegEpi} = {}^\perp\mathrm{Mono}$）。
5. **14.5** **[挑战]**  **无穷积不与过滤余极限交换，及 $\mathbf{Grp}$ 中有限可表示对象的刻画**：(1) 在 $\mathbf{Set}$ 中构造一个可数离散索引集 $\mathcal{I} = \mathbb{N}$（可数无穷积）与有向偏序集 $\mathcal{J} = (\mathbb{N}, \le)$ 上的图表 $D : \mathcal{I} \times \mathcal{J} \to \mathbf{Set}$，明确证明 $\operatorname{colim}_j \prod_i D(i, j) \not\cong \prod_i \operatorname{colim}_j D(i, j)$；(2) 利用定义 14.17 证明：在群范畴 $\mathbf{Grp}$ 中，一个群 $G$ 是有限可表示对象（$\aleph_0$-可表示）当且仅当 $G$ 可由有限个生成元与有限条关系给出（即经典意义下的有限表示群）。
6. **14.6** **[编程]**  **算畴树复合与正则像分解编程实验**：(1) 扩展本章 Haskell 代码，为 `OpTree` 实现对称群置换作用及树嫁接结合律的自动化性质测试（验证三层算畴树两种嫁接次序得到完全相同的树与求值结果）；(2) 运行本章 TypeScript 的 `imageFactorize` 与 `diagonalLift`，构造一对具体的有限映射交换方框并验证唯一对角填充，同时用 `filteredColimit` 计算嵌套有限集链 $X_n = \{0, \dots, n\}$ 模去 $x \sim x+2$ 尾映射的过滤余极限。
