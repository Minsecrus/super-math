# 第 10 章 大基数层级、基本嵌入与内模型导引

> [!TIP] 以更高强度的无穷公理校准相容性阶梯
> 由 Gödel 第二不完备性定理，ZFC 无法自证其相容性。大基数（large cardinal）公理通过在集合论宇宙顶部假定日益庞大的反射或基本嵌入性质，构建出一座几乎线性有序的相容性强度标尺：强不可达 $\to$ Mahlo $\to$ 弱紧 $\to$ $0^\#$ $\to$ 可测 $\to$ 强基数 / Woodin 基数 $\to$ 超紧基数。自 $0^\#$ 起即有 $V\neq L$；这把标尺在 Kunen 不一致性定理（不存在 $j:V_{\lambda+2}\to V_{\lambda+2}$）处触及 ZFC 的天花板。

## 10.1 不可达、Mahlo 与弱紧基数

### 10.1.1 强不可达基数与 Grothendieck 宇宙

称不可数基数 $\kappa>\omega$ 为**强不可达基数**（strongly inaccessible），若 $\kappa$ 同时满足：(i) **正则**（$\operatorname{cf}(\kappa)=\kappa$）；(ii) **强极限**（$\forall\lambda<\kappa,\; 2^\lambda<\kappa$）。

强不可达基数之所以居于大基数阶梯起点，是因为对任意强不可达基数 $\kappa$，累积层级 $V_\kappa$ 是 ZFC 的集合模型（从而 $\mathrm{ZFC}+\exists\text{强不可达}\vdash\mathrm{Con}(\mathrm{ZFC})$）：

- 外延、基础、对、并、无穷均由 $\kappa>\omega$ 与 $V_\kappa$ 传递性直接成立；
- 幂集：$x\in V_\kappa\implies x\in V_\alpha$（$\alpha<\kappa$）$\implies\mathcal{P}(x)\in V_{\alpha+2}\subseteq V_\kappa$；
- 替换：若 $a\in V_\kappa$ 且 $f:a\to V_\kappa$ 可定义，因 $\kappa$ 强极限有 $|V_\alpha|<\kappa$（超限归纳：$|V_{\alpha+1}|=2^{|V_\alpha|}<\kappa$，极限处由正则性 $\sup_{\beta<\alpha}|V_\beta|<\kappa$），故 $|a|<\kappa$；再由正则性，$\sup_{x\in a}\operatorname{rank}(f(x))<\kappa$，因此像集 $f[a]\in V_\kappa$；
- AC 由 $V$ 中 AC 限制到 $V_\kappa$ 直接继承（选择集秩不超并集秩）。

进一步，在 ZFC 中，**Grothendieck 宇宙**（卷一第 1 章控制“小集合”与“大范畴”的公理化容器）恰好同构地对应于 $\{V_\kappa : \kappa\text{ 为强不可达基数}\}\cup\{V_\omega\}$（含 $\omega$ 的 Grothendieck 宇宙即 $V_\kappa$，其中 $\kappa$ 强不可达）。

### 10.1.2 Mahlo 基数与弱紧基数

称基数 $\kappa$ 为 **Mahlo 基数**，若 $\kappa$ 不可数正则且其下方全体强不可达基数集合 $I_\kappa\coloneqq\{\alpha<\kappa : \alpha\text{ 为强不可达基数}\}$ 是 $\kappa$ 中的**驻留集**。由 $I_\kappa$ 无界知 $\kappa$ 也是强极限，因而强不可达。最小强不可达基数绝非 Mahlo 基数（习题 10.1）。

进一步，称不可数基数 $\kappa$ 为**弱紧基数**（weakly compact），若它满足下列在 ZFC 中两两等价的六项经典刻画之一：

1. **分划性质**：$\kappa\to(\kappa)^2_2$（对 $[\kappa]^2$ 任意 $2$-染色均存在基数为 $\kappa$ 的同色子集）；
2. **树性质**：$\kappa$ 强不可达，且任意 $\kappa$-树（高度为 $\kappa$、每层基数 $<\kappa$）均有长度为 $\kappa$ 的分枝；
3. **无穷语言紧致性**：$\kappa$ 强不可达，且 $\mathcal{L}_{\kappa,\kappa}$ 逻辑（允许 $<\kappa$ 长合取/析取与 $<\kappa$ 串量词）满足基数 $\le\kappa$ 理论的 $\kappa$-紧致性；
4. **$\Pi^1_1$-不可描述性**：对任意 $R\subseteq V_\kappa$ 及任意 $\Pi^1_1$ 句子 $\varphi$，若 $(V_\kappa,\in,R)\models\varphi$，则存在 $\alpha<\kappa$ 使 $(V_\alpha,\in,R\cap V_\alpha)\models\varphi$；
5. **初等扩张性质**：对任意 $R\subseteq V_\kappa$，存在传递集 $M$ 与 $S\subseteq M$ 使 $(V_\kappa,\in,R)\prec (M,\in,S)$ 且 $\kappa\in M$；
6. **滤子扩张性质**：$\kappa$ 强不可达，且在任意由 $\kappa$ 的子集组成、基数 $\le\kappa$ 并对 $<\kappa$ 个交封闭的集代数上，每个 $\kappa$-完备滤子皆可扩张为该代数上的 $\kappa$-完备超滤子。

以下示范 (1) $\implies$ (2) 中的树性质推导（分划推强不可达亦类似：用 $2^\lambda<\kappa$ 的反例染色与正则性检验）：

**$\kappa\to(\kappa)^2_2 \implies \kappa$ 具有树性质.** 设 $(T,<_T)$ 为 $\kappa$-树。先知 $\kappa$ 不可数正则（若 $\kappa$ 为 $\gamma<\kappa$ 个基数 $<\kappa$ 集合之并，给同组染 $0$、跨组染 $1$ 即无 $\kappa$ 大小同色集）。在每层 $T_\alpha$（$\alpha<\kappa$）上固定一个良序 $\prec_\alpha$，在 $T$ 上定义全序 $<_L$：$x<_L y$ 当且仅当 $x<_T y$，或者在两人前驱首次分岔的最小高度 $\beta$ 处有 $x\upharpoonright\beta \prec_\beta y\upharpoonright\beta$（此处 $x\upharpoonright\beta$ 表示 $x$ 在第 $\beta$ 层的唯一祖先或自身）。因 $|T|=\kappa$，取双射将节点编号为 $\kappa$，对任意高度严格递增的一对节点 $x,y$（$\operatorname{ht}(x)<\operatorname{ht}(y)$），染颜色 $0$ 若 $x<_L y$，染颜色 $1$ 若 $y<_L x$（若同层则任意染 $1$）。

  由 $\kappa\to(\kappa)^2_2$，得大小为 $\kappa$ 的同色子集 $H\subseteq T$。因每层基数 $<\kappa$ 且 $\kappa$ 正则，$H$ 的节点高度在 $\kappa$ 中无界（且任意两点高度可取严格递增子集，故不妨假设 $H$ 内节点高度互不相同）。按超限递归对 $\alpha<\kappa$ 断言：存在唯一 $b_\alpha\in T_\alpha$ 及阈值 $\theta_\alpha<\kappa$，使得对一切 $y\in H$（$\operatorname{ht}(y)>\theta_\alpha$）均有 $y\upharpoonright\alpha = b_\alpha$。证明：假设对所有 $\gamma<\alpha$ 成立，因 $\alpha<\kappa$ 且 $\kappa$ 正则，置 $\theta\coloneqq\max(\alpha,\sup_{\gamma<\alpha}\theta_\gamma)<\kappa$。对任意 $y,z\in H$ 满足 $\theta<\operatorname{ht}(y)<\operatorname{ht}(z)$，两者在全部层 $\gamma<\alpha$ 上一致（均等于 $b_\gamma$）。因此第 $\alpha$ 层的投影若不同，其顺序便决定 $y,z$ 的 $<_L$-关系：

- 若 $H$ 同色为 $0$，则 $y<_L z\implies y\upharpoonright\alpha \preceq_\alpha z\upharpoonright\alpha$（弱递增）；因 $(T_\alpha,\prec_\alpha)$ 是基数 $<\kappa$ 的良序而 $\kappa$ 正则，该映射不可能在 $\kappa$ 长的高度序列上不断严格递增，故必自某 $\theta_\alpha\ge\theta$ 起恒等于常元 $b_\alpha$。
- 若 $H$ 同色为 $1$，则 $z<_L y\implies z\upharpoonright\alpha \preceq_\alpha y\upharpoonright\alpha$（弱递减）；因 $\prec_\alpha$ 是良序不存在无穷严格递降链，故亦必自某 $\theta_\alpha\ge\theta$ 起恒等于常元 $b_\alpha$。

  所得 $B\coloneqq\{b_\alpha:\alpha<\kappa\}$ 即构成 $T$ 的一条 $\kappa$-分枝（若 $\gamma<\alpha$，任取 $y\in H$ 高度高于 $\max(\theta_\gamma,\theta_\alpha)$ 得 $b_\gamma=y\upharpoonright\gamma <_T y\upharpoonright\alpha=b_\alpha$）。 $\blacksquare$

## 10.2 可测基数、超幂嵌入与 $0^\#$

### 10.2.1 $\kappa$-完备超滤子与基本嵌入 $j:V\to M$

称集合 $\kappa$ 上的滤子 $\mathcal{U}$ 是 **$\kappa$-完备的**（$\kappa$-complete），若对任意基数 $\gamma<\kappa$ 与 $\{X_\xi\}_{\xi<\gamma}\subseteq\mathcal{U}$ 均有 $\bigcap_{\xi<\gamma} X_\xi\in\mathcal{U}$。不可数基数 $\kappa>\omega$ 称为**可测基数**（measurable cardinal），若 $\kappa$ 上存在一个 $\kappa$-完备的非主超滤子 $\mathcal{U}$（起源于 Ulam 测度问题：是否存在定义在 $\mathcal{P}(\kappa)$ 上、单点测度为 $0$ 且 $<\kappa$-可加的二值概率测度）。可测基数必强不可达（习题 10.3），且事实上是第 $\kappa$ 个强不可达基数乃至第 $\kappa$ 个弱紧基数（习题 10.2）。

给定 $\kappa$ 上 $\kappa$-完备非主超滤子 $\mathcal{U}$，构造类超幂 $\mathrm{Ult}(V,\mathcal{U})$：元素为从 $\kappa$ 到 $V$ 的函数（用 Scott 诡计取最小秩代表元使其成为集合）按 $f\sim_{\mathcal{U}} g \iff \{\alpha<\kappa : f(\alpha)=g(\alpha)\}\in\mathcal{U}$ 划分的等价类 $[f]_{\mathcal{U}}$，隶属关系 $[f]_{\mathcal{U}}\mathrel{E}[g]_{\mathcal{U}} \iff \{\alpha<\kappa : f(\alpha)\in g(\alpha)\}\in\mathcal{U}$。

- 由 $\mathcal{U}$ 是**$\omega_1$-完备**（即对可数交封闭，因 $\kappa>\omega$），关系 $E$ 必**良基**（若存在无穷递降链 $[f_{n+1}]\mathrel{E}[f_n]$，取 $X_n=\{\alpha : f_{n+1}(\alpha)\in f_n(\alpha)\}\in\mathcal{U}$，由可数完备性得 $\bigcap_n X_n\neq\emptyset$，任取 $\alpha$ 在交集中即得 $V$ 内无穷递降 $\in$-链，矛盾）；
- 由 Ł{}oś 定理，$E$ 满足外延性，且常值映射 $d:V\to\mathrm{Ult}(V,\mathcal{U})$（$x\mapsto [c_x]_{\mathcal{U}}$）是初等嵌入。

应用 Mostowski 坍缩定理（定理 8.1 的类版本）得 $\pi:\mathrm{Ult}(V,\mathcal{U})\cong (M,\in)$，复合得非平凡**基本嵌入**（elementary embedding）$j\coloneqq \pi\circ d : V\to M$（其中 $M$ 为传递真类）。

其**临界点**（critical point）$\operatorname{crit}(j)$ 定义为被 $j$ 移动的最小序数：

- 对任意 $\alpha<\kappa$，若 $[f]\mathrel{E}[c_\alpha]$，则 $\{\xi:f(\xi)<\alpha\}=\bigcup_{\beta<\alpha}\{\xi:f(\xi)=\beta\}\in\mathcal{U}$；因 $\alpha<\kappa$ 且 $\mathcal{U}$ 是 $\kappa$-完备，必存在某个 $\beta<\alpha$ 使 $\{\xi:f(\xi)=\beta\}\in\mathcal{U}$，即 $[f]=[c_\beta]$，从而归纳得 $j(\alpha)=\alpha$；
- 考察恒等函数 $[\mathrm{id}]_{\mathcal{U}}$：对每个 $\alpha<\kappa$，因 $\mathcal{U}$ 非主且 $\kappa$-完备，$\{\xi:\xi>\alpha\}\in\mathcal{U}$，故 $\alpha = j(\alpha) < \pi([\mathrm{id}]) < j(\kappa)$。于是 $\operatorname{crit}(j)=\kappa$ 且 $j(\kappa)>\kappa$。当 $\mathcal{U}$ 正规时，$\pi([\mathrm{id}])=\kappa$，且 $\mathcal{U} = \{X\subseteq\kappa : \kappa\in j(X)\}$。

反之，任意非平凡基本嵌入 $j:V\to M$（$M$ 传递）的临界点 $\kappa=\operatorname{crit}(j)$ 必为可测基数（取 $\mathcal{U}=\{X\subseteq\kappa : \kappa\in j(X)\}$ 即可直接验证）。

### 10.2.2 Scott 定理、$0^\#$ 与 Solovay 模型

基本嵌入的刚性在可构造宇宙上引发显著的制约（Scott 定理，完整证明见习题 10.4）：

> [!IMPORTANT] 定理 10.1（Scott 定理）
> 若存在可测基数，则 $V \neq L$。

进一步，Silver 将可测基数下的 $L$ 结构完全刻画：若存在 Ramsey 基数（可测基数皆为 Ramsey 基数），则存在一个包含所有不可数基数的闭无界真类 $I\subseteq\mathrm{Ord}$，其中的序数是 $(L,\in)$ 的**Silver 不可辨识元**（indiscernibles）——即任两递增 $n$-元组在 $L$ 中满足完全相同的一阶公式。这些不可辨识元生成的唯一 Ehrenfeucht–Mostowski 理论可编码为 $\omega$ 的一个子集，记为 **$0^\#$**（zero sharp）。$0^\#$ 的存在等价于存在非平凡基本嵌入 $j:L\to L$（Kunen 定理），它表明 $L$ 与 $V$ 之间隔着一条根本鸿沟：此时每个不可数基数在 $L$ 中都是强不可达的。

在另一端，大基数也直接控制着实数集的可测性：**Solovay 定理**证明，从 $\mathrm{ZFC}+\exists\text{强不可达基数 }\kappa$ 出发，使用 Lévy 坍缩 $\mathrm{Col}(\omega,<\kappa)$ 得到泛型扩张 $V[G]$，在其中包含全部实数的最小内模型 $L({\mathbb{R}})^{V[G]}$（满足 $\mathrm{ZF}+\mathrm{DC}$）内：*每一个实数子集都是 Lebesgue 可测、具有 Baire 性质且具有完美集性质*（同时第 11 章将说明 $\mathrm{ZFC}$ 内无法做到这一点，因为 AC 构造 Vitali 集）。

## 10.3 Woodin 基数、超紧基数与 Kunen 天花板

### 10.3.1 强基数、Woodin 基数与超紧基数

用更高阶的基本嵌入 $j:V\to M$（临界点 $\kappa$）刻画的强公理取决于内模型 $M$ 逼近宇宙 $V$ 的程度：

- **强基数（strong cardinal）**：对每个序数 $\alpha$，存在基本嵌入 $j:V\to M$（$\operatorname{crit}(j)=\kappa$）使得 $j(\kappa)>\alpha$ 且 $V_\alpha\subseteq M$（可通过有穷支撑的**扩展子** extender 编码为集合存在）。
- **Woodin 基数（Woodin cardinal）**：基数 $\kappa$ 称为 Woodin 基数，若对每个函数 $f:\kappa\to\kappa$，均存在 $\alpha<\kappa$ 满足 $f[\alpha]\subseteq\alpha$ 以及一个基本嵌入 $j:V\to M$（$\operatorname{crit}(j)=\alpha$），使得 $V_{j(f)(\alpha)}\subseteq M$。Woodin 基数在现代集合论中居于核心枢纽地位：“存在无穷多个 Woodin 基数”与 $\mathrm{AD}^{L({\mathbb{R}})}$ 等相容，射影决定性（$\mathrm{PD}$）的强度则对应“对每个 $n$ 有 $n$ 个 Woodin 基数”（第 11 章）。
- **超紧基数（supercompact cardinal）**：对每个 $\lambda\ge\kappa$，存在基本嵌入 $j:V\to M$（$\operatorname{crit}(j)=\kappa$）使得 $j(\kappa)>\lambda$ 且 $M$ 对 $\lambda$-序列封闭（$M^\lambda\subseteq M$）。

（强度序列：强不可达 $<$ Mahlo $<$ 弱紧 $<$ $0^\#$ $<$ 可测 $<$ 强基数 $<$ Woodin 基数 $<$ 超紧基数 $<$ 巨大基数。）

### 10.3.2 Kunen 不一致性定理与内模型纲领

很自然地问：能否要求 $M=V$，即存在非平凡基本嵌入 $j:V\to V$？**Kunen 不一致性定理**（1971）在 ZFC 内完全否定了这一可能（甚至否定了其局部版本 $j:V_{\lambda+2}\to V_{\lambda+2}$；证明见习题 10.5）：

> [!IMPORTANT] 定理 10.2（Kunen 不一致性定理）
> 在 ZFC 中，对任意序数 $\lambda$，不存在非平凡基本嵌入 $j:V_{\lambda+2}\to V_{\lambda+2}$。

该证明本质使用了选择公理来构造 $\omega$-Jónsson 函数。非平凡基本嵌入 $j:V\to V$ 的临界点称为 *Reinhardt 基数*，它在 ZF 中能否存在，迄今仍是集合论的重大开放问题。

在 Kunen 天花板之下，**内模型纲领**（inner model program）致力于为每个大基数造出类似 $L$ 的典范精细结构内模型：Kunen 研究了含单一可测基数的内模型 $L[\mu]$（在其中 $V=L[\mu]$ 仍推出 GCH 与 $\Delta^1_3$ 良序）；Dodd–Jensen 建立了核心模型 $K$；Martin–Steel 与 Mitchell–Steel 推进到含多个 Woodin 基数的 $L[E]$ 模型，但构建含超紧基数的典范内模型仍是当代前沿。

## 10.4 代码：有限 Ramsey 界与大基数层级 DAG

下面 Python 脚本展示两个直观计算：(1) 有限分划箭号关系 $R(k,k)$ 的 Erdős 下界与 Erdős–Szekeres 上界对照（反映 $\kappa\to(\kappa)^2_2$ 的有限前身）；(2) 大基数及决定性公理相容性强度有向无环图（DAG）的拓扑排序与传递闭包检验。

```python
import math

# Finite Ramsey bounds: 2 to (k/2) <= R(k,k) <= C(2k-2, k-1)
print("k | Erdos lower (approx) | ES upper C(2k-2,k-1)")
for k in range(3, 9):
    low = 2 ** (k / 2.0)
    up = math.comb(2 * k - 2, k - 1)
    print(f"{k} | {low:20.2f} | {up}")

# Consistency strength DAG of large cardinals and determinacy principles
# Edge direction: weaker -> stronger
edges = [
    ("ZFC", "Inaccessible"),
    ("Inaccessible", "Mahlo"),
    ("Mahlo", "WeaklyCompact"),
    ("WeaklyCompact", "ZeroSharp"),
    ("ZeroSharp", "Measurable"),
    ("Measurable", "Strong"),
    ("Strong", "Woodin"),
    ("Woodin", "PD"),
    ("PD", "InfinitelyManyWoodin"),
    ("InfinitelyManyWoodin", "Supercompact"),
]
# Note: AD in L(R) is equiconsistent with InfinitelyManyWoodin, so it shares that node
nodes = []
for u, v in edges:
    if u not in nodes: nodes.append(u)
    if v not in nodes: nodes.append(v)

adj = {u: set() for u in nodes}
for u, v in edges:
    adj[u].add(v)
# Transitive closure (Floyd-Warshall style)
for mid in nodes:
    for u in nodes:
        if mid in adj[u]:
            adj[u] |= adj[mid]

print("Hierarchy order (weak -> strong):", " < ".join(nodes))
print("Inaccessible < Woodin?", "Woodin" in adj["Inaccessible"])
print("Cycle check passed:", all(u not in adj[u] for u in nodes))
```

## 本章习题

1. **10.1** **[基础]**  证明：最小强不可达基数 $\kappa$ 不是 Mahlo 基数（提示：考察 $\kappa$ 下方强不可达基数的集合）。
2. **10.2** **[基础]**  设 $\kappa$ 为可测基数，$\mathcal{U}$ 为 $\kappa$ 上正规 $\kappa$-完备非主超滤子，$j:V\to M\cong\mathrm{Ult}(V,\mathcal{U})$ 为其超幂嵌入（临界点 $\kappa$）。证明：(a) $j(\kappa)>\kappa$；(b) $\kappa$ 下方强不可达基数属于 $\mathcal{U}$（故 $\kappa$ 下方有 $\kappa$ 个强不可达基数）。
3. **10.3** **[进阶]**  证明：若不可数基数 $\kappa>\omega$ 上存在 $\kappa$-完备非主超滤子 $\mathcal{U}$，则 $\kappa$ 必然是正则且强极限基数（即强不可达基数）。
4. **10.4** **[进阶]**  完整证明 Scott 定理（定理 10.1）：若存在可测基数，则 $V\neq L$（提示：取最小可测基数 $\kappa$，证明若 $V=L$ 则超幂内模型 $M=L=V$，导出 $j(\kappa)$ 与最小性矛盾）。
5. **10.5** **[挑战]**  完整证明 Kunen 不一致性定理（定理 10.2）：在 ZFC 中不存在非平凡基本嵌入 $j:V_{\lambda+2}\to V_{\lambda+2}$。步骤提示：(1) 令 $\kappa=\operatorname{crit}(j)$，$\lambda'=\sup_{n<\omega} j^n(\kappa)$，证明 $\lambda'$ 强极限、$\operatorname{cf}(\lambda')=\omega$ 且 $j(\lambda')=\lambda'$；(2) 利用 $(\lambda')^{\aleph_0}=2^{\lambda'}$ 构造 $\omega$-Jónsson 函数 $f:[\lambda']^\omega\to\lambda'$；(3) 把 $f$ 编码为 $V_{\lambda'+2}$ 的元素后，将 $j(f)$ 应用于 $j[\lambda']$ 并证明 $\kappa\in\operatorname{ran}(j)$ 导矛盾。
6. **10.6** **[编程]**  编写 Python 脚本演示 König 无穷引理在有限高度二元树上的分枝追踪（验证任一可达高度 $h$ 的有限二元树均含长 $h$ 路径），并构造一棵经典有限截断示意说明为何高度为 $\omega$ 的有限分支树必有无限分枝（同时对比 Aronszajn 树：高度为 $\omega_1$、每层可数，却没有长为 $\omega_1$ 的分枝）。
