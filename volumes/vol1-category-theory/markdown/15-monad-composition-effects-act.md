# 第 15 章 单子复合、代数效应、超图范畴与双向计算

> [!TIP] 让效应与开放系统真正“可组合”：从单子复合到双向光学与多项式
> 在函数式编程与开放系统工程中，单个模块的抽象往往轻而易举，真正的难题永远是**组合性（compositionality）**：状态单子与异常单子如何叠加？成百上千条并行电路如何沿端口无损拼接？深层不可变数据结构的读写与交互式状态机如何双向流转？本章将范畴论的代数与几何兵器推向当代计算与工程最前沿：
>
> 1. **Beck 分配律**：解剖单子复合 $T \circ S$ 的结构障碍，证明分配律、提升至 Eilenberg–Moore 范畴与延拓至 Kleisli 范畴的四重等价，并直击不可行定理；
> 2. **自由单子与代数效应处理器**：用初始代数造出自由单子，以签名余积彻底化解单子变换器的组合困境，并揭示效应处理器即 Eilenberg–Moore 代数；
> 3. **PROPs、Frobenius 蜘蛛与超图范畴**：承接第 12 章的对称幺半范畴、弦图演算与 Frobenius 蜘蛛，展开开放网络与超图范畴的严格公理化，并用蜘蛛定理、$\mathbf{Cospan}(\mathbf{FinSet})$ 与装饰余跨度精确组装无向电路与网络；
> 4. **Tambara 模、Profunctor Optics 与多项式函子 $\mathbf{Poly}$**：借助余端与米田引理大一统 Lens、Prism、Traversal，并借依值透镜与多项式余代数建模交互式动力系统与状态机。

## 15.1 单子复合的障碍与 Beck 分配律

设 $(S, \eta^S, \mu^S)$ 与 $(T, \eta^T, \mu^T)$ 为范畴 $\mathcal{C}$ 上的两个单子。我们自然想问：复合自函子 $TS$ 是否仍是一个单子？单位自然变换信手拈来：$\eta^{TS} := \eta^T S \circ \eta^S = T\eta^S \circ \eta^T : \mathrm{id}_{\mathcal{C}} \Rightarrow TS$。然而一写乘法 $\mu^{TS} : TSTS \Rightarrow TS$，立刻撞上一堵结构高墙——中间的 $ST$ 挡在那里，让 $\mu^T$ 与 $\mu^S$ 无法碰面！跨越这堵墙的钥匙正是 Jon Beck（1969）提出的**分配律**。

> [!NOTE] 定义 15.1（Beck 分配律（Distributive Law））
> 单子 $(S, \eta^S, \mu^S)$ 在单子 $(T, \eta^T, \mu^T)$ 上的一个**Beck 分配律**是一条自然变换 $\lambda : ST \Rightarrow TS$，满足如下四张相干交换图（两条单位三角形与两条乘法五边形）：
>
> ```mermaid
flowchart LR
    n0_1["T"]
    n1_0["ST"]
    n1_2["TS"]
    n0_1 -->|"η^S T"| n1_0
    n0_1 -->|"T η^S"| n1_2
    n1_0 -->|"λ"| n1_2
```
>
>
> ```mermaid
flowchart LR
    n0_1["S"]
    n1_0["ST"]
    n1_2["TS"]
    n0_1 -->|"S η^T"| n1_0
    n0_1 -->|"η^T S"| n1_2
    n1_0 -->|"λ"| n1_2
```
>
>
> ```mermaid
flowchart LR
    n0_0["SST"]
    n0_1["STS"]
    n0_2["TSS"]
    n1_0["ST"]
    n1_2["TS"]
    n0_0 -->|"S λ"| n0_1
    n0_0 -->|"μ^S T"| n1_0
    n0_1 -->|"λ S"| n0_2
    n0_2 -->|"T μ^S"| n1_2
    n1_0 -->|"λ"| n1_2
```
>
>
> ```mermaid
flowchart LR
    n0_0["STT"]
    n0_1["TST"]
    n0_2["TTS"]
    n1_0["ST"]
    n1_2["TS"]
    n0_0 -->|"λ T"| n0_1
    n0_0 -->|"S μ^T"| n1_0
    n0_1 -->|"T λ"| n0_2
    n0_2 -->|"μ^T S"| n1_2
    n1_0 -->|"λ"| n1_2
```

分配律的深刻之处在于它同时扮演着四重等价角色，把复合单子、代数范畴与 Kleisli 范畴编织成完美整体：

> [!IMPORTANT] 定理 15.2（Beck 分配律等价定理（Beck, 1969））
> 对范畴 $\mathcal{C}$ 上的任意两个单子 $(S, \eta^S, \mu^S)$ 与 $(T, \eta^T, \mu^T)$，以下四类结构之间存在典范双射：
>
> 1. 一条 Beck 分配律 $\lambda : ST \Rightarrow TS$；
> 2. $TS$ 上与 $S, T$ **相容的单子结构**（即单位为 $\eta^{TS} = \eta^T \eta^S$，$\eta^T S : S \Rightarrow TS$ 与 $T \eta^S : T \Rightarrow TS$ 为单子态射，且满足中位律 $\mu^{TS} \circ (T \eta^S \eta^T S) = \mathrm{id}_{TS}$）；
> 3. 单子 $T$ 到 Eilenberg–Moore 范畴 $\mathcal{C}^S$ 的**提升（lifting）** $\widetilde{T}$（即满足 $U^S \widetilde{T} = T U^S$、$U^S \widetilde{\eta}^T = \eta^T U^S$、$U^S \widetilde{\mu}^T = \mu^T U^S$ 的单子）；
> 4. 单子 $S$ 到 Kleisli 范畴 $\mathcal{C}_T$ 的**延拓（extension）** $\widehat{S}$（即满足 $\widehat{S} F_T = F_T S$、$\widehat{\eta}^S F_T = F_T \eta^S$、$\widehat{\mu}^S F_T = F_T \mu^S$ 的单子）。
>
>   而且在此对应下，自动成立范畴同构 $(\mathcal{C}^S)^{\widetilde{T}} \cong \mathcal{C}^{TS}$ 与 $(\mathcal{C}_T)_{\widehat{S}} \cong \mathcal{C}_{TS}$。

**证明.** 我们逐一建立四重对应：
  
1. **（1）$\iff$（2）**：给定 $\lambda$，定义复合乘法 $\mu^{TS} := (\mu^T \mu^S) \circ (T\lambda S) : TSTS \Rightarrow TS$，其中 $\mu^T \mu^S = (T\mu^S) \circ (\mu^T S^2) = (\mu^T S) \circ (T^2 \mu^S)$。验证左单位律：由 $\eta^T$ 自然性知 $\eta^{TS}_{TS} = (T\eta^S_{TS}) \circ \eta^T_{TS}$，故
    
$$
\begin{aligned}
\mu^{TS} \circ \eta^{TS}_{TS} &= (T\mu^S) \circ (\mu^T_{S^2}) \circ T(\lambda_S \circ \eta^S_{TS}) \circ \eta^T_{TS} \\
      &= (T\mu^S) \circ (\mu^T_{S^2}) \circ (T^2\eta^S_S) \circ \eta^T_{TS} \\
      &= (T\mu^S) \circ (T\eta^S_S) \circ (\mu^T_S \circ \eta^T_{TS}) = \mathrm{id}_{TS}
\end{aligned}
$$

    （第二步用单位律 1，第三步用 $\mu^T$ 自然性与 $T$ 左单位律）。对称地，利用 $\eta^{TS} = T\eta^S \circ \eta^T$、$\lambda$ 自然性与单位律 2 立得右单位律 $\mu^{TS} \circ TS\eta^{TS} = \mathrm{id}_{TS}$。对于结合律，将 $\mu^{TS} \circ \mu^{TS}_{TS}$ 与 $\mu^{TS} \circ TS\mu^{TS}$ 展开，反复运用 $\lambda, \mu^T, \mu^S$ 自然性、互换律 $(T^2 S\lambda S) \circ (T\lambda STS) = (T\lambda TS^2) \circ (TST\lambda S)$ 及两条乘法五边形，两者均规约至
    
$$
\begin{aligned}
(\mu^T \circ T\mu^T)(\mu^S \circ S\mu^S)
      &\circ (T^2\lambda S^2) \\
      &\circ (T\lambda TS^2) \circ (TST\lambda S),
\end{aligned}
$$

    故 $TS$ 为相容单子！反之，由相容 $\mu^{TS}$ 可唯一复原 $\lambda := \mu^{TS} \circ (\eta^T S T \eta^S) : ST \Rightarrow TS$，四条公理直接由相容性导出。
2. **（1）$\iff$（3）**：给定 $\lambda$，对任意 $S$-代数 $(A, a : SA \to A)$ 定义 $\widetilde{T}(A, a) := (TA,\; STA \xrightarrow{\lambda_A} TSA \xrightarrow{Ta} TA)$。$\lambda$ 的单位律 1 与乘法律 1 精确等价于 $(TA, Ta \circ \lambda_A)$ 满足 $S$-代数公理；单位律 2 与乘法律 2 精确等价于 $\eta^T_A : A \to TA$ 与 $\mu^T_A : T^2 A \to TA$ 均为 $S$-代数同态！反之，给定提升 $\widetilde{T}$，将其作用于自由 $S$-代数 $(SA, \mu^S_A)$ 得 $S$-代数结构 $\sigma_A : STSA \to TSA$，令 $\lambda_A := \sigma_A \circ (ST\eta^S_A)$ 即逆向复原 $\lambda$。此时一个 $\widetilde{T}$-代数即三元组 $(A, a : SA \to A, b : TA \to A)$ 满足 $b \circ Ta \circ \lambda_A = a \circ Sb$，令 $c = b \circ Ta : TSA \to A$（逆向取 $a = c \circ \eta^T_{SA},\; b = c \circ T\eta^S_A$）即给出同构 $(\mathcal{C}^S)^{\widetilde{T}} \cong \mathcal{C}^{TS}$。
3. **（1）$\iff$（4）**：对偶于（3）！给定 $\lambda$，定义 Kleisli 范畴 $\mathcal{C}_T$ 上的自函子 $\widehat{S}$：对象上 $\widehat{S} A = SA$，对 Kleisli 态射 $f : A \to TB$ 令 $\widehat{S}(f) := (SA \xrightarrow{Sf} STB \xrightarrow{\lambda_B} TSB)$。单位律 2 与乘法律 2 恰好保证 $\widehat{S}$ 保恒等与 Kleisli 复合；单位律 1 与乘法律 1 保证 $\widehat{\eta}^S_A = \eta^T_{SA} \circ \eta^S_A$ 与 $\widehat{\mu}^S_A = \eta^T_{SA} \circ \mu^S_A$ 构成 $\mathcal{C}_T$ 上的单子，且 $(\mathcal{C}_T)_{\widehat{S}} \cong \mathcal{C}_{TS}$。反之，给定延拓 $\widehat{S}$，取 $\lambda_A := \widehat{S}(\mathrm{id}_{TA}) : STA \to TSA$（将 $\mathrm{id}_{TA}$ 视作 $\mathcal{C}_T$ 中态射 $TA \to A$）即复原 $\lambda$。\qedhere $\blacksquare$

#### 例 15.3（分配律的正例、不可行定理与 `Traversable`）

  
1. **环论即“乘法对加法的分配律”**：令 $S = \mathrm{Free}_{\mathbf{Mon}}$（自由幺半群单子）与 $T = \mathrm{Free}_{\mathbf{Ab}}$（自由阿贝尔群单子）。展开乘积之和的运算 $(a+b)(c+d) = ac + ad + bc + bd$ 正是一条 Beck 分配律 $\lambda : ST \Rightarrow TS$！由定理 15.2，$T(S(X)) \cong \mathbb{Z}\langle X \rangle$ 自动成为自由环单子，且 $\mathbf{Set}^{TS} \simeq \mathbf{Ring}$！
2. **`List` 与 `Maybe` 的正例，以及著名的不可行定理（No-Go Theorems）**：
    
- 对异常单子 $E(X) = X + 1$（`Maybe`）与列表单子 $L(X) = X^*$（`List`），经典 `sequence :: [Maybe a] -> Maybe [a]`（任一元素为 `Nothing` 则整体失败）满足全部四条 Beck 分配律 $LE \Rightarrow EL$；反向 $\lambda : EL \Rightarrow LE$（将 `Nothing` 映为 `[Nothing]`）同样成立。
- 然而对**`List` 复合 `List`**，自然候选笛卡尔积 `sequence :: [[a]] -> [[a]]` 却在三层列表 $A = [[[x, y]],\; [[u], [v]]]$ 上**打破乘法律 2**：左侧 $L\mu^L$ 后得 $[[x,u],[x,v],[y,u],[y,v]]$，右侧却产生 $[[x,u],[y,u],[x,v],[y,v]]$（顺序不等！）。
- 更震撼的是**不可行定理**：Klin–Salamanca（2018）证明共变幂集单子自身**不存在任何分配律 $\mathcal{P}\mathcal{P} \Rightarrow \mathcal{P}\mathcal{P}$**——例如在 $\mathcal{Y} = \{\{\{x\},\{y\}\}, \{\{x,y\}\}\}$ 上，选择函数候选的乘法律 2 左侧 $\lambda \circ \mathcal{P}\mu$ 因外层集合并的幂等坍缩将 $\{\{x,y\},\{x,y\}\}$ 合并为 $\{\{x,y\}\}$，使结果收缩为 $\{\{x\},\{y\}\}$，而右侧则保留 $\{x,y\}$ 得到 $\{\{x\},\{y\},\{x,y\}\}$！类似地，有限概率分布单子 $\mathcal{D}$ 与有限幂集单子 $\mathcal{P}_{\mathrm{fin}}$ 之间亦不存在分配律：Varacca–Winskel（2006）排除了 $\mathcal{D}\mathcal{P}_{\mathrm{fin}} \Rightarrow \mathcal{P}_{\mathrm{fin}}\mathcal{D}$，而 Zwart–Marsden（2019）进一步排除了反向 $\mathcal{P}_{\mathrm{fin}}\mathcal{D} \Rightarrow \mathcal{D}\mathcal{P}_{\mathrm{fin}}$（非确定性与概率无法直接靠 Beck 分配律复合）。
3. **Haskell 中的 `Traversable` 函子**：`sequenceA :: (Traversable t, Applicative f) => t (f a) -> f (t a)` 本质上是函子对应用函子/单子的弱分配律 $TF \Rightarrow FT$（满足单位与函子复合律）；但上述 `[[a]]` 反例提醒我们，即使 $T$ 同时是单子与 `Traversable`，`sequenceA` 也不一定满足 Beck 乘法五边形！

## 15.2 自由单子、单子变换器与代数效应处理器

既然任意两个单子未必存在分配律，函数式编程如何模块化地组合多种计算效应？两条主流技术路线依次登场：**单子变换器（monad transformers）**与基于**自由单子**的**代数效应与处理器（algebraic effects and handlers）**。

> [!IMPORTANT] 定理 15.4（自由单子即初始代数与伴随构造）
> 设范畴 $\mathcal{C}$ 具有二元余积，自函子 $F : \mathcal{C} \to \mathcal{C}$ 满足：对每个对象 $A \in \mathcal{C}$，自函子 $X \mapsto A + FX$ 皆有初始代数（例如当 $\mathcal{C}$ 余完备且 $F$ 保 $\omega$-过滤余极限时，结合第 7 章初始代数与第 14 章过滤余极限，由 Ad\'{a}mek 链 $X_0 = 0,\; X_{n+1} = A + FX_n$ 取余极限 $F^* A = \operatorname{colim}_n X_n$ 构造）。记
>
> $$
> F^*(A) \;:=\; \mu X.\, (A + FX),
> $$
>
>   其 Lambek 同构记作 $[\eta_A, \mathrm{roll}_A] : A + F(F^* A) \xrightarrow{\cong} F^* A$。则：
>
> 1. $F^*$ 携带典范单子结构（称为 $F$ 生成的**自由单子**），满足泛性质 $\mathbf{Mnd}(\mathcal{C})(F^*, T) \cong [\mathcal{C}, \mathcal{C}](F, UT)$（对遗忘函子 $U : \mathbf{Mnd}(\mathcal{C}) \to [\mathcal{C}, \mathcal{C}]$ 成立）；当限制到存在自由单子的自函子满子范畴时，$(-)^* \dashv U$ 构成左伴随（注：并非所有自函子皆有自由单子，例如 $\mathbf{Set}$ 上的幂集函子 $\mathcal{P}$ 无自由单子）；
> 2. 自由单子的 Eilenberg–Moore 范畴同构于 $F$-代数范畴：$\mathcal{C}^{F^*} \cong \operatorname{Alg}(F)$。

**证明.** 对任意 $F$-代数 $\alpha : FC \to C$ 与态射 $f : A \to C$，配对 $[f, \alpha] : A + FC \to C$ 是 $(A + F(-))$-代数；由 $F^* A$ 的初始性，存在唯一态射 $\mathrm{fold}(f, \alpha) : F^* A \to C$ 满足
  
$$
\mathrm{fold}(f, \alpha) \circ \eta_A = f, \qquad
    \mathrm{fold}(f, \alpha) \circ \mathrm{roll}_A = \alpha \circ F(\mathrm{fold}(f, \alpha)).
$$

  由此立得全套单子数据：（a）在态射 $g : A \to B$ 上令 $F^*(g) := \mathrm{fold}(\eta_B \circ g, \mathrm{roll}_B)$；（b）单位即 $\eta_A : A \to F^* A$；（c）乘法定义为 $\mu_A := \mathrm{fold}(\mathrm{id}_{F^* A}, \mathrm{roll}_A) : F^*(F^* A) \to F^* A$。由初始态射唯一性直接验证左单位律 $\mu_A \circ \eta_{F^* A} = \mathrm{id}_{F^* A}$、右单位律 $\mu_A \circ F^*(\eta_A) = \mathrm{id}_{F^* A}$ 与结合律 $\mu_A \circ \mu_{F^* A} = \mu_A \circ F^*(\mu_A)$（只需验证两边在 $\eta$ 与 $\mathrm{roll}$ 上一致！）。

  验证泛性质 $\mathbf{Mnd}(\mathcal{C})(F^*, T) \cong [\mathcal{C}, \mathcal{C}](F, UT)$：对任意单子 $(T, \eta^T, \mu^T)$ 与自然变换 $\theta : F \Rightarrow T$，$(TA, \mu^T_A \circ \theta_{TA})$ 是 $F$-代数，故定义单子态射 $\bar{\theta}_A := \mathrm{fold}(\eta^T_A,\; \mu^T_A \circ \theta_{TA}) : F^* A \to TA$；反之由单子态射 $\psi : F^* \Rightarrow T$ 限制在 $\mathrm{roll} \circ F\eta : F \Rightarrow F^*$ 上即复原 $\theta$。最后，每个 $F$-代数 $(C, \alpha)$ 对应 $F^*$-代数 $\mathrm{fold}(\mathrm{id}_C, \alpha) : F^* C \to C$，反之每个 $F^*$-代数 $h : F^* C \to C$ 对应 $F$-代数 $h \circ \mathrm{roll}_C \circ F\eta_C : FC \to C$，两者互逆，证得 $\mathcal{C}^{F^*} \cong \operatorname{Alg}(F)$！ $\blacksquare$

> **注 15.5（对偶构造：余自由余单子）**：
  将余积换作积、初始代数换作终余代数，即得**余自由余单子（cofree comonad）** $F^\infty(A) := \nu X.\, (A \times FX)$，其余单子余代数范畴同构于 $F$-余代数范畴：$\operatorname{Coalg}_{\mathrm{cmd}}(F^\infty) \cong \operatorname{Coalg}(F)$，在计算中刻画每个节点都带标签的无穷流与无穷共归纳树。

### 15.2.1 单子变换器与顺序敏感性

实践中常用的**单子变换器（monad transformers）**为任意基底单子 $m$ 穿上一层新效应，并配备单子态射 $\mathrm{lift} : m \Rightarrow t(m)$：

$$
\begin{aligned}
\texttt{ReaderT}\; r\; m\; a &\;=\; r \to m\; a, \\
  \texttt{ExceptT}\; e\; m\; a &\;=\; m\; (\texttt{Either}\; e\; a), \\
  \texttt{StateT}\; s\; m\; a  &\;=\; s \to m\; (a, s).
\end{aligned}
$$

然而单子变换器的叠放顺序**绝不可交换**！对比状态与异常的两种组合：

- `StateT s (Either e) a` $= s \to \texttt{Either}\; e\; (a, s)$：一旦抛出异常 `Left e`，更新后的状态 $s'$ 连同结果一并丢弃——实现**事务回滚（transactional rollback）**语义；
- `ExceptT e (State s) a` $= s \to (\texttt{Either}\; e\; a, s)$：即使抛出异常 `Left e`，对状态 $s$ 的修改依然保留——实现**持久状态 / 审计日志（persistent state）**语义！

此外，叠加 $n$ 层变换器往往需要 $O(n^2)$ 份 `lift` 样板代码。为此，Plotkin–Power（2003）与 Plotkin–Pretnar（2009）提出将**效应语法**与**效应语义**彻底解耦的革命性范式：

> [!NOTE] 定义 15.6（代数效应与处理器（Plotkin–Power–Pretnar））
> 一个**代数效应签名（effect signature）** $\Sigma$ 是一族带参数类型 $A_{\mathrm{op}}$ 与响应类型 $B_{\mathrm{op}}$ 的操作符号 $\mathrm{op} : A_{\mathrm{op}} \to B_{\mathrm{op}}$，生成多项式签名自函子
>
> $$
> F_\Sigma(X) \;=\; \coprod_{\mathrm{op} \in \Sigma} A_{\mathrm{op}} \times X^{B_{\mathrm{op}}}.
> $$
>
>   由定理 15.4 生成的自由单子 $F_\Sigma^*(V) = \mu X.\, (V + F_\Sigma X)$ 即带效应计算树：每个节点要么是纯返回值 $\mathrm{Pure}(v)$，要么是一次操作调用 $\mathrm{Op}(a, k)$（携带参数 $a \in A_{\mathrm{op}}$ 与**界定续体** $k : B_{\mathrm{op}} \to F_\Sigma^*(V)$）。
>
>   一个将签名 $\Sigma$ 解释至载体 $C$ 的**效应处理器（effect handler）**由值子句 $\mathrm{ret} : V \to C$ 与每个操作的操作子句 $h_{\mathrm{op}} : A_{\mathrm{op}} \times C^{B_{\mathrm{op}}} \to C$ 构成。由定理 15.4，族 $(h_{\mathrm{op}})$ 正是一个**$F_\Sigma$-代数**（即 Eilenberg–Moore $F_\Sigma^*$-代数），而运行处理器正是唯一诱导的自由 $F_\Sigma^*$-代数同态
>
> $$
> \mathrm{handle}(\mathrm{ret}, h) = \mathrm{fold}(\mathrm{ret}, h) : F_\Sigma^*(V) \longrightarrow C!
> $$

代数效应为何优雅地化解了单子复合难题？因为左伴随 $(-)^*$ 保持余积！合并两套效应签名 $\Sigma_1$ 与 $\Sigma_2$ 无需手写任何分配律，直接取签名的**余积**即可自动得到单子范畴 $\mathbf{Mnd}(\mathcal{C})$ 中自由单子的余积：

$$
(F_{\Sigma_1} + F_{\Sigma_2})^* \;\cong\; F_{\Sigma_1}^* + F_{\Sigma_2}^*
$$

（其中左端 $+$ 为自函子范畴中的逐点余积，右端 $+$ 为单子范畴 $\mathbf{Mnd}(\mathcal{C})$ 中的余积）。
不同的效应交互顺序（如回滚 vs 持久状态）被延迟到最终套用不同嵌套次序的处理器时再自由选择；而且处理器能显式拿到续体 $k : B_{\mathrm{op}} \to C$，选择不调用 $k$（异常中止）、调用一次（状态/日志）或多次调用 $k$（非确定性回溯与协程调度）！

## 15.3 PROPs、Frobenius 蜘蛛与超图范畴

从软件中的串行计算效应转向工程中的**空间并行与无向开放网络**，我们承接第 12 章的对称幺半范畴与弦图演算，建立面向开放网络与应用范畴论的严格公理体系。

> [!NOTE] 定义 15.7（PROP 与图形线性代数）
> 一个**PROP（Products and Permutations category）**（Mac Lane, 1965）是对象集为自然数 $\operatorname{Ob}(\mathcal{P}) = \mathbb{N}$、对象上张量积为加法 $m + n$（单位对象为 $0$）的严格对称幺半范畴。PROP 态射是对象上恒等的严格对称幺半函子。
>
>   典型例子是交换半环/环 $R$ 上的矩阵 PROP $\mathbf{Mat}_R$：态射 $n \to m$ 为 $m \times n$ 矩阵，复合为矩阵乘法，张量积 $\oplus$ 为分块对角直和。控制论中的**信号流图（signal flow graphs）**正是由加法、零源、复制、丢弃与标量放大器生成的自由 PROP，其函子语义直达 $\mathbf{Mat}_R$，使线性代数化作纯图形重写！

为刻画无向电路、化学反应网与并发端口等允许导线任意**分叉、合并、生成与终止**的网络拓扑，我们引入特殊交换 Frobenius 结构与超图范畴：

> [!NOTE] 定义 15.8（特殊交换 Frobenius 幺半群与超图范畴）
> 设 $(\mathcal{C}, \otimes, I)$ 为对称幺半范畴。对象 $X$ 上的**特殊交换 Frobenius 幺半群（SCFM）**为四元组 $(\mu : X \otimes X \to X,\; \eta : I \to X,\; \delta : X \to X \otimes X,\; \varepsilon : X \to I)$，满足：
>
> 1. $(X, \mu, \eta)$ 为交换幺半群（结合、单位、交换 $\mu \circ \gamma = \mu$）；
> 2. $(X, \delta, \varepsilon)$ 为余交换余幺半群（余结合、余单位、余交换 $\gamma \circ \delta = \delta$）；
> 3. **Frobenius 律**：
>
> $$
> (\mathrm{id}_X \otimes \mu) \circ (\delta \otimes \mathrm{id}_X) = \delta \circ \mu = (\mu \otimes \mathrm{id}_X) \circ (\mathrm{id}_X \otimes \delta);
> $$
> 4. **特殊律（special law）**：$\mu \circ \delta = \mathrm{id}_X$。
>
>   若 $\mathcal{C}$ 中每个对象皆配备与 $\otimes$ 和 $I$ 相容的 SCFM 结构（即 $X \otimes Y$ 上的 Frobenius 结构由 $X, Y$ 逐分量张量给出），称 $\mathcal{C}$ 为**超图范畴（hypergraph category）**。

在弦图中，将 $\mu, \eta, \delta, \varepsilon$ 均画作实心黑点，Frobenius 律与特殊律共同驱动惊人的**蜘蛛融合规则**：

```mermaid
flowchart LR
    in1(( )) --> s1((μ/δ))
    in2(( )) --> s1
    s1 --> s2((μ/δ))
    s1 --> s2
    s2 --> out1(( ))
    s2 --> out2(( ))
```

> [!IMPORTANT] 定理 15.9（蜘蛛定理与 $\mathbf{Cospan}(\mathbf{FinSet})$ 等价定理）
> 1. **（蜘蛛定理）**在配备 SCFM $(X, \mu, \eta, \delta, \varepsilon)$ 的对称幺半范畴中，记 $s_{m,n} : X^{\otimes m} \to X^{\otimes n}$ 为“先以迭代 $\mu$ 将 $m$ 根输入合并成 1 根，再以迭代 $\delta$ 分叉为 $n$ 根输出”的典范 $(m,n)$-蜘蛛（$m=0$ 用 $\eta$，$n=0$ 用 $\varepsilon$）。则任意仅由 $\mu, \eta, \delta, \varepsilon, \gamma, \mathrm{id}_X$ 拼成的**连通弦图**均等于 $s_{m,n}$；特别地，两只蜘蛛只要通过 $p \ge 1$ 根导线相连，便自动融合为一只大蜘蛛！
> 2. **（Lack, 2004）**由单个 SCFM 生成元自由生成的 PROP 同构于有限集余跨度范畴的骨架 $\mathbf{Cospan}(\mathbf{FinSet})$（态射 $m \to n$ 为余跨度同构类 $\mathbf{m} \to N \leftarrow \mathbf{n}$，复合由**推出**粘合顶点，张量为不交并 $\amalg$）。

**核心证明思路.** 对任意连通弦图，反复应用 Frobenius 律 $(\mathrm{id} \otimes \mu)(\delta \otimes \mathrm{id}) = \delta \circ \mu = (\mu \otimes \mathrm{id})(\mathrm{id} \otimes \delta)$ 与（余）结合/（余）交换律，可将所有乘法节点 $\mu$ 逐步推至左侧、所有余乘法节点 $\delta$ 推至右侧，使每条连通分支化为两只或多只蜘蛛沿若干平行边相连的标准形；若两只蜘蛛间有多于一条连边（$p \ge 2$），则多出的平行环路形如 $\mu \circ \delta$，由**特殊律 $\mu \circ \delta = \mathrm{id}_X$** 逐条消去直至只剩单边，从而彻底塌缩为 $s_{m,n}$。在 $\mathbf{Cospan}(\mathbf{FinSet})$ 中，每条余跨度 $\mathbf{m} \xrightarrow{f} N \xleftarrow{g} \mathbf{n}$ 按顶点 $v \in N$ 恰好分解为不交蜘蛛 $\bigotimes_{v \in N} s_{|f^{-1}(v)|, |g^{-1}(v)|}$，而余跨度的推出复合正是在计算粘合后的连通分支——精确对应蜘蛛融合！ $\blacksquare$

若想给抽象导线顶点赋予物理含义（例如在端口间连上电阻、电容或马尔可夫转移率），只需引入 Brendan Fong（2015）的**装饰余跨度（decorated cospans）**：给定一个松对称幺半函子 $F : (\mathbf{FinSet}, +) \to (\mathbf{Set}, \times)$（为每个有限节点集 $N$ 分配其上所有网络结构的集合 $F(N)$），一个**$F$-装饰余跨度**即余跨度 $\mathbf{m} \to N \leftarrow \mathbf{n}$ 附带装饰 $d \in F(N)$；复合时底余跨度取推出 $N_1 +_{\mathbf{k}} N_2$，装饰经 $F(N_1) \times F(N_2) \xrightarrow{\varphi} F(N_1 + N_2) \xrightarrow{F([i_1,i_2])} F(N_1 +_{\mathbf{k}} N_2)$ 合并。由此构成的超图范畴 $F\mathbf{Cospan}$ 让两个开放电路像积木一样沿共享端子拼接，其黑箱电压–电流行为通过超图函子 $F\mathbf{Cospan} \to \mathbf{LinRel}$ 严格保持组合性！

## 15.4 Tambara 模、Profunctor Optics 与多项式函子 $\mathbf{Poly}$

最后我们转向**双向数据流与交互式计算**：既有“前向读取/输出”，又有“反向写回/输入”。最简洁的原型是第 7 章（第 7.3 节 `Store` 余单子，亦见第 4 章第 4.5 节）初遇的**良态透镜**。

> [!IMPORTANT] 命题 15.10（良态透镜即 Store 余单子余代数）
> 定义状态存储余单子 $\mathrm{Store}_A(S) = (A \to S) \times A$，其余单位 $\varepsilon(g, a) = g(a)$、余乘法 $\delta(g, a) = (\lambda a'.\, (g, a'),\; a)$。则一对映射 $\mathrm{get} : S \to A$ 与 $\mathrm{set} : S \times A \to S$ 满足三条透镜定律（GetPut: $\mathrm{set}(s, \mathrm{get}(s)) = s$；PutGet: $\mathrm{get}(\mathrm{set}(s, a)) = a$；PutPut: $\mathrm{set}(\mathrm{set}(s, a), a') = \mathrm{set}(s, a')$），当且仅当 $\mathrm{coalg}(s) = (\lambda a.\, \mathrm{set}(s, a),\; \mathrm{get}(s))$ 是 $\mathrm{Store}_A$-余代数。

**证明.** 余单位律 $\varepsilon(\mathrm{coalg}(s)) = s$ 直接展开为 $\mathrm{set}(s, \mathrm{get}(s)) = s$（GetPut）。余结合律 $\delta(\mathrm{coalg}(s)) = \mathrm{Store}_A(\mathrm{coalg})(\mathrm{coalg}(s))$ 展开为等式
  
$$
\begin{aligned}
&\bigl(\lambda a.\, (\lambda a'.\, \mathrm{set}(s, a'),\; a),\; \mathrm{get}(s)\bigr) \\
    &= \bigl(\lambda a.\, (\lambda a'.\, \mathrm{set}(\mathrm{set}(s, a), a'),\;
       \mathrm{get}(\mathrm{set}(s, a))),\; \mathrm{get}(s)\bigr),
\end{aligned}
$$

  逐分量对比恰等价于 PutPut 与 PutGet！ $\blacksquare$

怎样把透镜推广到积、余积、遍历等所有双向访问模式？答案是把“拆分上下文”抽象为**幺半作用**，再用第 8 章的**余端**与**Tambara 模**将其一网打尽！

> [!NOTE] 定义 15.11（幺半作用、光学组件与 Tambara 模）
> 设幺半范畴 $(\mathcal{M}, \otimes, I)$ 分别通过强幺半作用（actegory）$\bullet : \mathcal{M} \times \mathcal{C} \to \mathcal{C}$ 与 $\bullet : \mathcal{M} \times \mathcal{D} \to \mathcal{D}$ 作用于范畴 $\mathcal{C}, \mathcal{D}$（满足相干同构 $(M \otimes N) \bullet A \cong M \bullet (N \bullet A)$ 与 $I \bullet A \cong A$）。
>
> 1. 一个从 $(A, B)$ 到 $(S, T)$ 的**$\mathcal{M}$-光学组件（$\mathcal{M}$-optic）**是如下余端集合中的元素：
>
> $$
> \mathrm{Optic}_{\mathcal{M}}(S, T; A, B) \;=\; \int^{M \in \mathcal{M}} \mathcal{C}(S, M \bullet A) \times \mathcal{D}(M \bullet B, T).
> $$
>
>     （直觉：$M$ 是把 $S$ 拆成 $(M, A)$ 时暂存的**残差环境**，再与新值 $B$ 重组为 $T$；余端等价关系把沿 $M \to M'$ 滑动的无关内部变换商掉。）
> 2. 一个**Tambara 模（Tambara module）**是副函子 $P : \mathcal{C}^{\mathrm{op}} \times \mathcal{D} \to \mathbf{Set}$，配备对 $A, B$ 自然、对 $M$ 双自然的映射族
>
> $$
> \alpha_{M, A, B} : P(A, B) \longrightarrow P(M \bullet A, M \bullet B),
> $$
>
>     与单位 $I$ 及张量 $\otimes$ 相容。Tambara 模及其相容自然变换构成范畴 $\mathbf{Tamb}_{\mathcal{M}}$。

下面这条被誉为“函数式光学圣杯”的定理，用短短几行米田引理便揭示了为何 Haskell 的 `Profunctor Optics` 能直接用普通函数复合 `(.)` 混搭组合！

> [!IMPORTANT] 定理 15.12（Profunctor 表示定理（Pastro–Street / Riley / Clarke et al.））
> 设小幺半范畴 $\mathcal{M}$ 作用于小范畴 $\mathcal{C}, \mathcal{D}$。则存在自然双射（写作高阶多态类型即 $\forall P \in \mathbf{Tamb}_{\mathcal{M}}.\; P(A, B) \to P(S, T)$）：
>
> $$
> \mathrm{Optic}_{\mathcal{M}}(S, T; A, B) \;\cong\; \int_{P \in \mathbf{Tamb}_{\mathcal{M}}} \mathbf{Set}(P(A, B), P(S, T)).
> $$

**证明.** 记遗忘函子 $U : \mathbf{Tamb}_{\mathcal{M}} \to \mathbf{Prof}(\mathcal{C}, \mathcal{D})$。构造其左伴随**自由 Tambara 模函子** $\Theta : \mathbf{Prof}(\mathcal{C}, \mathcal{D}) \to \mathbf{Tamb}_{\mathcal{M}}$：对任意副函子 $Q$，定义
  
$$
\begin{aligned}
(\Theta Q)(S, T) \;:=\; \int^{M \in \mathcal{M},\; A', B'} &\mathcal{C}(S, M \bullet A') \\
    &\times \mathcal{D}(M \bullet B', T) \times Q(A', B'),
\end{aligned}
$$

  其 Tambara 结构 $\alpha_N$ 由 $M \mapsto N \otimes M$ 诱导。对任意 Tambara 模 $(P, \alpha)$，自然变换 $\varphi : Q \Rightarrow UP$ 唯一延拓为 Tambara 态射 $\Theta Q \to P,\; (l, r, q) \mapsto P(l, r)(\alpha_M(\varphi(q)))$，反之取 $M = I$ 即复原 $\varphi$，故 $\Theta \dashv U$。

  现在取可表副函子 $Y_{A, B} := \mathcal{C}(-, A) \times \mathcal{D}(B, -)$。由第 8 章**忍者米田引理（余端米田引理）**计算自由 Tambara 模 $\Theta(Y_{A, B})$：
  
$$
\begin{aligned}
\Theta(Y_{A, B})(S, T)
    &= \int^{M, A', B'} \mathcal{C}(S, M \bullet A') \times \mathcal{D}(M \bullet B', T) \\
    &\qquad\qquad \times \mathcal{C}(A', A) \times \mathcal{D}(B, B') \\
    &\cong \int^{M \in \mathcal{M}} \mathcal{C}(S, M \bullet A) \times \mathcal{D}(M \bullet B, T) \\
    &= \mathrm{Optic}_{\mathcal{M}}(S, T; A, B).
\end{aligned}
$$

  另一方面，对任意 $P \in \mathbf{Tamb}_{\mathcal{M}}$，由米田引理与伴随 $\Theta \dashv U$ 得
  
$$
P(A, B) \;\cong\; \mathbf{Prof}(Y_{A, B}, UP) \;\cong\; \mathbf{Tamb}_{\mathcal{M}}(\Theta Y_{A, B}, P).
$$

  最后对求值函子 $\mathrm{Ev}_{S, T}(P) := P(S, T)$ 在 $\mathbf{Tamb}_{\mathcal{M}}$ 中再施一次米田引理（用端表达自然变换集）：
  
$$
\begin{aligned}
\int_{P \in \mathbf{Tamb}_{\mathcal{M}}} &\mathbf{Set}(P(A, B), P(S, T)) \\
    &\cong \int_{P} \mathbf{Set}(\mathbf{Tamb}_{\mathcal{M}}(\Theta Y_{A, B}, P), \mathrm{Ev}_{S, T}(P)) \\
    &\cong \mathrm{Ev}_{S, T}(\Theta Y_{A, B}) \cong \mathrm{Optic}_{\mathcal{M}}(S, T; A, B)! \qedhere
\end{aligned}
$$ $\blacksquare$

更换作用幺半范畴 $(\mathcal{M}, \bullet)$，整座光学组件家族瞬间被同一台引擎统一生成：

  
  
  
  
**表 15.1：同一套 Tambara 引擎下的 Profunctor Optics 大一统**

  
  
| 光学组件 | 幺半作用 $(\mathcal{M}, \bullet)$ | Haskell Tambara 类 | 显式具体等价表示 |
| --- | --- | --- | --- |
| **Iso（同构）** | 平凡作用 $(\mathbf{1}, \mathrm{id})$ | `Profunctor` | $(S \to A) \times (B \to T)$ |
| **Lens（透镜）** | 笛卡尔积 $(\mathcal{C}, \times)$ | `Strong`（`first'`） | $(S \to A) \times (S \times B \to T)$ |
| **Prism（棱镜）** | 余积 $(\mathcal{C}, +)$ | `Choice`（`left'`） | $(S \to T + A) \times (B \to T)$ |
| **Traversal（遍历）** | 有限幂 / `Traversable` | `Wander`（`wander`） | $S \to \sum_{n \ge 0} A^n \times (B^n \to T)$ |
| **Grate（光栅）** | 指数作用 $(-)^M$ | `Closed`（`closed`） | $((S \to A) \to B) \to T$ |

然而普通 Lens 有一个局限：无论当前处于何种状态 $s \in S$，允许写入的输入类型 $B$ 永远固定不变。若系统在**不同模式下允许接受不同输入**（如交互式菜单、协议状态机与依值容器），便迈入了 David Spivak 与 Nelson Niu 大力推动的**多项式函子范畴 $\mathbf{Poly}$**！

> [!NOTE] 定义 15.13（多项式函子范畴 $\mathbf{Poly}$、依值透镜与状态机）
> 一个**多项式函子（polynomial functor）** $p : \mathbf{Set} \to \mathbf{Set}$ 是可表函子的余积
>
> $$
> p(y) \;=\; \sum_{i \in p(1)} y^{p[i]},
> $$
>
>   其中集合 $p(1)$ 的元素称为**位置（positions / 输出模式）**，对每个 $i \in p(1)$，集合 $p[i]$ 的元素称为位置 $i$ 处的**方向（directions / 该模式下合法输入）**。多项式函子及其自然变换构成范畴 $\mathbf{Poly}$。
>
>   由米田引理，自然变换 $\varphi : p \Rightarrow q$ 精确双射于一条**依值透镜（dependent lens）** $(\varphi_1, \varphi^\#)$：
>
> $$
> \begin{aligned}
> \mathbf{Poly}(p, q) &\cong \prod_{i \in p(1)} \operatorname{Nat}\Big(y^{p[i]},\; \sum_{j \in q(1)} y^{q[j]}\Big) \\
>     &\cong \prod_{i \in p(1)} \sum_{j \in q(1)} \mathbf{Set}(q[j], p[i]),
> \end{aligned}
> $$
>
>   亦即前向位置映射 $\varphi_1 : p(1) \to q(1)$ 搭配一族反向方向映射 $\varphi^\#_i : q[\varphi_1(i)] \to p[i]$（对普通单项式 $S y^T \to A y^B$ 恰好退化为普通多态透镜，单态版为 $S y^S \to A y^A$！）。
>
>   在 $\mathbf{Poly}$ 上定义**复合（代入）张量积** $(p \triangleleft q)(y) := p(q(y))$，使 $(\mathbf{Poly}, \triangleleft, y)$ 成为非对称幺半范畴，其位置与方向为
>
> $$
> (p \triangleleft q)(1) = \sum_{i \in p(1)} q(1)^{p[i]}, \quad
>     (p \triangleleft q)[(i, f)] = \sum_{d \in p[i]} q[f(d)].
> $$

$\mathbf{Poly}$ 为动力系统与自动机提供了惊艳的统一建模语言：将状态空间 $S$ 打包为单项式 $S y^S$，将系统接口打包为多项式 $p = B y^A$（输出集 $B$、输入集 $A$），则一条 $\mathbf{Poly}$-态射（又称**动力系统 / $p$-余代数**）

$$
\varphi : S y^S \longrightarrow B y^A
$$

由前向输出映射 $\varphi_1 : S \to B$ 与反向状态转移映射 $\varphi^\# : S \times A \to S$ 构成——这**恰好就是一台确定性 Moore 状态机**！把接口换成 $p = B^A y^A$，态射 $S y^S \to B^A y^A$ 给出 $(S \to B^A,\; S \times A \to S)$，恰好是 **Mealy 状态机**；若 $p = \sum_{i \in p(1)} y^{p[i]}$ 为一般多项式，则 $S y^S \to p$ 是**模式依赖的动态接口机**——在状态 $s$ 输出模式 $i = \varphi_1(s)$，且仅接受当前模式下的合法输入 $a \in p[i]$ 以跳转至新状态 $\varphi^\#_s(a)$！更奇妙的是（Ahman–Uustalu 定理），$(\mathbf{Poly}, \triangleleft, y)$ 中的**余幺半群对象恰与小范畴一一对应**（而 $S y^S$ 正是集合 $S$ 上的平庸/不可分余幺半群，经余幺半群迭代余乘法 $\delta^{(n)} : S y^S \to (S y^S)^{\triangleleft n}$ 复合的 $\varphi^{\triangleleft n} \circ \delta^{(n)} : S y^S \to p^{\triangleleft n}$ 即连续运行状态机 $n$ 步）！

> [!WARNING] 效应组合与双向结构中的三大误区
> 1. **误以为单子变换器可以随意交换顺序**：`StateT s (Either e)`（失败回滚）与 `ExceptT e (State s)`（失败保留状态）语义截然不同；更不能假定任意两个单子总能用 Beck 分配律复合（如 $\mathcal{P}\mathcal{P}$ 与 $\mathcal{D}\mathcal{P}_{\mathrm{fin}}$ 均已被证不存在分配律）。
> 2. **编写破坏法则的“非良态透镜（Unlawful Lenses）”**：例如在 `set` 中顺手清洗字符串空格、或忽略输入值，都会打破命题 15.10 中的 $\mathrm{Store}_A$-余代数定律，导致光学组件在复合与代码重构时出现难以追踪的状态错乱。
> 3. **混淆特殊 Frobenius（超图范畴）与非特殊 Frobenius 代数（2D TQFT）**：在超图范畴与 $\mathbf{Cospan}(\mathbf{FinSet})$ 中，**特殊律 $\mu \circ \delta = \mathrm{id}_X$** 消灭了一切内部环路，因此连通弦图只取决于输入/输出端口数 $(m, n)$；但在二维拓扑量子场论（2D TQFT，即对称幺半函子 $\mathbf{2Cob} \to \mathbf{Vect}_k$）中**必须去掉特殊律**，因为 $\mu \circ \delta$ 代表一个**亏格为 1 的环柄（环面孔洞）**——非特殊交换 Frobenius 代数分类 2D TQFT，连通配边由端口数 $(m, n)$ 与**亏格 $g$** 共同决定！

> [!NOTE] 大师视界：效应模块化与双向组合性的统一蓝图
> 回望本章的四大板块，编程语言理论（PL）与应用范畴论（ACT）在深层结构上遥相呼应：
>
> - **效应模块化轴**：从 Beck 分配律的相干约束出发，经由自由单子的初始代数构造，最终抵达代数效应与处理器（驱动了 Eff、Koka、OCaml 5 等现代效应语言），实现“语法取余积、语义写代数”的彻底解耦；
> - **空间与双向组合轴**：PROPs 与超图范畴用蜘蛛定理和装饰余跨度统治无向开放网络，Tambara 模以米田引理大一统 Profunctor Optics，而多项式函子 $\mathbf{Poly}$ 则将依值透镜、Moore/Mealy 状态机乃至小范畴本身（余幺半群）全部纳入同一代数屋檐之下！

——

#### 代码与类型镜像：代数效应、Profunctor Optics 与多项式状态机实战（Haskell & TypeScript）

**Haskell 实现**（自由单子与签名余积 `StateF :+: LogF` 的代数效应处理器，以及 `Lens` / `Prism` 统一 Profunctor 编码）：

```haskell
{-# LANGUAGE RankNTypes, DeriveFunctor, TypeOperators #-}

-- 1. 自由单子 F*(a) = mu X. (a + F X) 与签名余积
data Free f a = Pure a | Roll (f (Free f a)) deriving Functor
instance Functor f => Applicative (Free f) where
  pure = Pure
  Pure g <*> x = fmap g x
  Roll h <*> x = Roll (fmap (<*> x) h)
instance Functor f => Monad (Free f) where
  Pure a >>= k = k a
  Roll h >>= k = Roll (fmap (>>= k) h)

data (f :+: g) a = InL (f a) | InR (g a) deriving Functor
data StateF s k  = Get (s -> k) | Put s k deriving Functor
data LogF k      = Tell String k          deriving Functor
type Eff s       = Free (StateF s :+: LogF)

getE :: Eff s s;          getE      = Roll (InL (Get Pure))
putE :: s -> Eff s ();    putE s    = Roll (InL (Put s (Pure ())))
tellE :: String -> Eff s (); tellE m = Roll (InR (Tell m (Pure ())))

-- 代数效应处理器即 F-代数折叠: 解释为 s -> (a, s, [String])
handleStateLog :: Eff s a -> s -> (a, s, [String])
handleStateLog (Pure a) s = (a, s, [])
handleStateLog (Roll (InL (Get k))) s = handleStateLog (k s) s
handleStateLog (Roll (InL (Put s' k))) _ = handleStateLog k s'
handleStateLog (Roll (InR (Tell m k))) s =
  let (a, s', ms) = handleStateLog k s in (a, s', m : ms)

-- 2. Profunctor Optics: Strong (Lens) 与 Choice (Prism)
class Profunctor p where
  dimap :: (c -> a) -> (b -> d) -> p a b -> p c d
instance Profunctor (->) where
  dimap f g h = g . h . f
class Profunctor p => Strong p where
  first' :: p a b -> p (a, c) (b, c)
class Profunctor p => Choice p where
  left'  :: p a b -> p (Either a c) (Either b c)
  right' :: p a b -> p (Either c a) (Either c b)
instance Choice (->) where
  left' f = either (Left . f) Right
  right'  = fmap

type Lens  s t a b = forall p. Strong p => p a b -> p s t
type Prism s t a b = forall p. Choice p => p a b -> p s t
lens :: (s -> a) -> (s -> b -> t) -> Lens s t a b
lens gt st = dimap (\s -> (gt s, s)) (\(b, s) -> st s b) . first'
prism :: (b -> t) -> (s -> Either t a) -> Prism s t a b
prism bt seta = dimap seta (either id bt) . right'
```

  **TypeScript 实现**（$\mathbf{Poly}$ 中的依值透镜复合与 Moore 状态机 $S y^S \to B y^A$ 串联仿真）：

```typescript
// Poly 态射 = 依值透镜 (前向位置 onPos, 反向方向 onDir)
interface DepLens<PPos, PDir, QPos, QDir> {
  onPos: (i: PPos) => QPos;
  onDir: (i: PPos, d: QDir) => PDir;
}
function composeDepLens<P1, D1, P2, D2, P3, D3>(
  phi: DepLens<P1, D1, P2, D2>, psi: DepLens<P2, D2, P3, D3>
): DepLens<P1, D1, P3, D3> {
  return {
    onPos: (i) => psi.onPos(phi.onPos(i)),
    onDir: (i, d3) => phi.onDir(i, psi.onDir(phi.onPos(i), d3))
  };
}

// Moore 状态机即 Poly 态射 (状态 S, 输入 A, 输出 B)
type Moore<S, A, B> = DepLens<S, S, B, A>;
function seriesMoore<S1, S2, A, B, C>(
  m1: Moore<S1, A, B>, m2: Moore<S2, B, C>
): Moore<[S1, S2], A, C> {
  return {
    onPos: ([_, s2]) => m2.onPos(s2),
    onDir: ([s1, s2], a) =>
      [m1.onDir(s1, a), m2.onDir(s2, m1.onPos(s1))]
  };
}
function runMoore<S, A, B>(
  m: Moore<S, A, B>, init: S, inputs: A[]
): B[] {
  let s = init;
  const out: B[] = [];
  for (const a of inputs) {
    out.push(m.onPos(s)); s = m.onDir(s, a);
  }
  return out;
}

// 示例: 累加器接阈值报警器 (经 1 拍 Moore 延迟后在总和 >= 10 报警)
const accum: Moore<number, number, number> = {
  onPos: (s) => s, onDir: (s, x) => s + x
};
const alarm: Moore<number, number, string> = {
  onPos: (s) => (s >= 10 ? "HIGH" : "OK"), onDir: (_, x) => x
};
const pipeline = seriesMoore(accum, alarm);
// runMoore(pipeline, [0,0], [4,7,2,1]) => ["OK","OK","OK","HIGH"]
```

——

## 本章习题

1. **15.1** **[基础]**  **环单子的 Beck 分配律验证**：取自由幺半群单子 $S = \mathrm{Free}_{\mathbf{Mon}}$ 与自由阿贝尔群单子 $T = \mathrm{Free}_{\mathbf{Ab}}$，显式写出分配律 $\lambda : ST \Rightarrow TS$ 的公式，并在 $SST(X)$ 中的二项式元素 $((x + y), (u + v))$ 上验证定义 15.1 中的第一条乘法五边形交换。
2. **15.2** **[基础]**  **单子变换器顺序差异与异常单子分配律**：（1）显式对比 `StateT Int (Either String)` 与 `ExceptT String (State Int)` 在程序“将状态加 1，然后抛出异常 `"err"`”上的不同运行结果；（2）对任意单子 $(M, \eta, \mu)$ 与异常单子 $E(X) = X + 1$，验证自然变换 $\lambda_X : M X + 1 \to M(X + 1)$（将 $\mathrm{inl}(m)$ 映为 $M(\mathrm{inl})(m)$，将 $\mathrm{inr}(*)$ 映为 $\eta(\mathrm{inr}(*))$）满足全部四条 Beck 分配律（从而给出 `ExceptT` 变换器的范畴论本质）。
3. **15.3** **[进阶]**  **自由单子代数即 $F$-代数与余自由余单子**：（1）补全定理 15.4 中 $\mathcal{C}^{F^*} \cong \operatorname{Alg}(F)$ 的同构细节（包括验证态射间的双射）；（2）对偶构造余自由余单子 $F^\infty(A) = \nu X.\, (A \times FX)$ 的余单位 $\varepsilon_A : F^\infty A \to A$ 与余乘法 $\delta_A : F^\infty A \to F^\infty(F^\infty A)$，并给出其在 Haskell 惰性列表流上的具体实例。
4. **15.4** **[进阶]**  **Frobenius 蜘蛛融合与 2D TQFT 的亏格柄**：（1）仅利用定义 15.8 中的公理，分步代数证明两只 $(2,2)$-蜘蛛沿两条中间导线复合后等于一只 $(2,2)$-蜘蛛，即 $s_{2,2} \circ s_{2,2} = s_{2,2}$；（2）若去掉特殊律 $\mu \circ \delta = \mathrm{id}_X$，令“亏格柄”态射为 $h := \mu \circ \delta : X \to X$，证明 $h$ 与乘法满足中心性 $h \circ \mu = \mu \circ (h \otimes \mathrm{id}_X) = \mu \circ (\mathrm{id}_X \otimes h)$，并计算 $s_{2,2} \circ s_{2,2}$ 用 $h$ 与 $s_{2,2}$ 的表达式。
5. **15.5** **[挑战]**  **依值透镜与小范畴即 $\mathbf{Poly}$-余幺半群（Ahman–Uustalu 定理）**：（1）利用米田引理完整证明定义 15.13 中的双射 $\mathbf{Poly}(p, q) \cong \prod_{i \in p(1)} \sum_{j \in q(1)} \mathbf{Set}(q[j], p[i])$，并验证依值透镜的复合公式与多项式自然变换的竖直复合完全一致；（2）证明在幺半范畴 $(\mathbf{Poly}, \triangleleft, y)$ 中，一个余幺半群对象 $(c, \varepsilon : c \to y,\; \delta : c \to c \triangleleft c)$ 精确等价于一个小范畴 $\mathcal{C}$（提示：取 $\operatorname{Ob}(\mathcal{C}) = c(1)$，对每个对象 $i \in c(1)$，令 $c[i]$ 为以 $i$ 为定义域的所有态射集合！）。
6. **15.6** **[编程]**  **代数效应处理器与多项式状态机编程实验**：（1）扩展本章 Haskell 代码，在自由单子签名余积 `StateF s :+: LogF` 中再并入一个异常效应 `AbortF e`，分别编写“异常时回滚状态”与“异常时保留状态与日志”两套处理器并对比测试；（2）用本章 TypeScript 代码的 `DepLens` 与 `Moore` 实现一个三段串联状态机流水线，编写测试验证 `composeDepLens` 满足严格结合律与单位律。
