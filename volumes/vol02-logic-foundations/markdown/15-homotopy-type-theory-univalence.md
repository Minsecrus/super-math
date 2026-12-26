# 第 15 章 同伦类型论（HoTT）、单值公理与高阶归纳类型

> [!TIP] 把类型视为空间、相等视为路径的综合同伦基础
> 第 14 章 Hofmann–Streicher 群胚模型揭示：恒等类型不必塌缩为单元素集，它可以携带丰富的非平凡自等价信息。同伦类型论（Homotopy Type Theory, HoTT）顺势把类型诠释为弱 $\infty$-群胚（拓扑空间/同伦型）、把命题相等 $\mathrm{Id}_A(a,b)$ 诠释为 $a$ 到 $b$ 的路径、把 2-路径诠释为同伦。配以 Voevodsky 单值公理（$\mathrm{UA}$）与高阶归纳类型（HIT），不仅能内生推出函数外延性与结构恒等原则，还能在类型论内部综合证出 $\pi_1(S^1)\simeq{\mathbb{Z}}$ 与 Hopf 纤维化等经典代数拓扑定理（回调卷一第 18 章与卷五第 11 章）。

## 15.1 路径代数、同伦纤维与 $h$-层级

### 15.1.1 路径输运、依赖路径与 Eckmann–Hilton 交换律

以下记命题相等 $\mathrm{Id}_A(x,y)$ 为路径空间 $x =_A y$（简记 $x=y$）。由习题 14.1 的 $J$-消去子可得路径拼接 $p\cdot q : x=z$、逆路径 $p^{-1}:y=x$ 与函数作用 $\mathrm{ap}_f : (x=y)\to(f(x)=f(y))$，构成弱 $\infty$-群胚（各群胚公理如结合律、单位律、逆元律在上一阶路径意义下成立）。

给定类型族 $P:A\to\mathcal{U}$ 与路径 $p:x=_A y$，由 $J$-消去子定义**输运**（transport）与**依赖路径作用**（dependent application）：

$$
\mathrm{transport}^P(p, -) : P(x) \to P(y),\qquad
  \mathrm{apd}_f(p) : \mathrm{transport}^P(p, f(x)) =_{P(y)} f(y) \quad \bigl(f:\Pi_{x:A} P(x)\bigr).
$$

在基点 $a:A$ 处，定义**环路空间** $\Omega(A,a) \coloneqq (a=_A a)$ 与 $n$-阶环路空间 $\Omega^n(A,a) \coloneqq \Omega(\Omega^{n-1}(A,a), \mathrm{refl})$。考察 2-环路空间 $\Omega^2(A,a) = (\mathrm{refl}_a =_{\Omega(A,a)} \mathrm{refl}_a)$：

> [!IMPORTANT] 定理 15.1（Eckmann–Hilton 交换定理）
> 对任意类型 $A$、基点 $a:A$ 以及任意两条 2-环路 $\alpha, \beta \in \Omega^2(A,a)$，均存在 3-路径 $\alpha\cdot\beta = \beta\cdot\alpha$（故高阶同伦群 $\pi_n(A,a)$ 在 $n\ge 2$ 时必然阿贝尔）。

**证明.** 对任意 $r_1,r_2:x=_A y$、$s_1,s_2:y=_A z$ 及 2-路径 $\alpha:r_1=r_2$、$\beta:s_1=s_2$，定义水平拼接 $\alpha\star\beta \coloneqq \mathrm{ap}_{(-\cdot s_1)}(\alpha)\cdot\mathrm{ap}_{(r_2\cdot -)}(\beta)$（左须 whisker 与右须 whisker 之垂直复合）。对 $\alpha,\beta$ 作路径归纳（皆化为 $\mathrm{refl}$）立即得**交换律**：

$$
\mathrm{ap}_{(-\cdot s_1)}(\alpha)\cdot\mathrm{ap}_{(r_2\cdot -)}(\beta)
    \;=\; \mathrm{ap}_{(r_1\cdot -)}(\beta)\cdot\mathrm{ap}_{(-\cdot s_2)}(\alpha).
$$

  特化至 $r_1=r_2=s_1=s_2=\mathrm{refl}_a$，再利用右/左单位律自然性 $\mathrm{ap}_{(-\cdot\mathrm{refl}_a)}(\alpha)=\alpha$ 与 $\mathrm{ap}_{(\mathrm{refl}_a\cdot -)}(\beta)=\beta$，两端即化为 $\alpha\cdot\beta = \beta\cdot\alpha$（见习题 15.6 之 Lean 4 形式化证明）。 $\blacksquare$

### 15.1.2 可缩类型、半伴随等价与 $h$-层级

称类型 $A$ 是**可缩的**（contractible），记 $\mathrm{isContr}(A) \coloneqq \Sigma_{a:A}\,\Pi_{x:A}(a=x)$。对函数 $f:A\to B$ 与 $y:B$，定义其**同伦纤维**：

$$
\mathrm{fib}_f(y) \;\coloneqq\; \Sigma_{x:A}\,(f(x) =_B y).
$$

一个常见陷阱是把等价直接定义为**准逆**（quasi-inverse）$\mathrm{qinv}(f)\coloneqq\Sigma_{g:B\to A}\bigl((f\circ g\sim\mathrm{id}_B)\times(g\circ f\sim\mathrm{id}_A)\bigr)$——但 $\mathrm{qinv}(f)$ 的类型一般不是命题（可能拥有多个本质不同的见证元，从而破坏单值公理中的等价唯一性）。为此 Voevodsky 定义等价为“全部纤维皆可缩”：

$$
\mathrm{isEquiv}(f) \;\coloneqq\; \Pi_{y:B}\,\mathrm{isContr}\bigl(\mathrm{fib}_f(y)\bigr),\qquad
  (A\simeq B) \;\coloneqq\; \Sigma_{f:A\to B}\,\mathrm{isEquiv}(f),
$$

（它与半伴随等价 $\mathrm{ishae}(f)$ 逻辑等价，且 $\mathrm{isEquiv}(f)$ 永远是 $(-1)$-截断命题）。

据此归纳定义同伦层级（**$h$-level**）：

- $(-2)$-类型（可缩）：$\mathrm{isContr}(A)$；
- $(-1)$-类型（**单纯命题**, hProp）：$\mathrm{isProp}(A)\coloneqq\Pi_{x,y:A}(x=y)$（至多一个居民，如空类型与真命题）；
- $0$-类型（**集合**, hSet）：$\mathrm{isSet}(A)\coloneqq\Pi_{x,y:A}\,\mathrm{isProp}(x=y)$（恰满足 UIP/K-公理，如 ${\mathbb{N}},{\mathbb{Z}}$）；
- $1$-类型（群胚）：$\Pi_{x,y:A}\,\mathrm{isSet}(x=y)$（如圆周 $S^1$ 与 $BG$）；一般 $(n+1)$-类型要求其所有路径空间皆为 $n$-类型。

易证层次递增：$\mathrm{isContr}(A)\implies\mathrm{isProp}(A)\implies\mathrm{isSet}(A)$（习题 15.1）。

## 15.2 单值公理（Univalence）与结构恒等原则

由 $J$-消去子对恒等映射作路径归纳，可得规范映射 $\mathrm{idtoeqv} : (A =_{\mathcal{U}} B) \to (A \simeq B)$（把 $\mathrm{refl}_A$ 送为 $\mathrm{id}_A$）。

> [!NOTE] 定义 15.2（Voevodsky 单值公理 UA）
> 对宇宙 $\mathcal{U}$ 中任意两类型 $A, B:\mathcal{U}$，映射 $\mathrm{idtoeqv}_{A,B}$ 是一个等价：
>
> $$
> \mathrm{UA} \;\coloneqq\; \Pi_{A,B:\mathcal{U}}\;\mathrm{isEquiv}(\mathrm{idtoeqv}_{A,B}).
> $$
>
>   特别地，其逆映射记作 $\mathrm{ua} : (A\simeq B)\to(A =_{\mathcal{U}} B)$，满足计算律 $\mathrm{transport}^{\mathrm{id}}(\mathrm{ua}(e), a) = e(a)$。

$\mathrm{UA}$ 带来三项深远推论：

1. **函数外延性（`funext`）**：对任意 $f,g:\Pi_{x:A} B(x)$，逐点同伦 $(\forall x,\,f(x)=g(x))$ 推出 $f=g$（证明核心：由 $\mathrm{UA}$，后复合映射 $(A\to B)\to(A\to C)$ 保等价，从而利用 $\Sigma_{y:B}(x=y)$ 的可缩路径类型把同伦提升为函数相等）。
2. **结构恒等原则（Structure Identity Principle, SIP）**：任意配备满足可缩/命题定律之代数结构（如群、环、偏序、拓扑空间、流形）的两类型 $(A, S_A)$ 与 $(B, S_B)$，只要彼此结构同构，即在类型论意义下**相等**，因此一切关于它们的类型论性质可沿同构自动输运（呼应数学实践中的“同构等同”原则）。
3. **宇宙不是集合，排中律的精确边界**：由 $\mathrm{UA}$ 得 $(\mathrm{Bool}=_{\mathcal{U}}\mathrm{Bool})\simeq(\mathrm{Bool}\simeq\mathrm{Bool})$ 含两个不同路径 $\mathrm{refl}$ 与 $\mathrm{ua}(\mathrm{not})$，故 $\mathcal{U}$ 不是 $0$-类型（习题 15.3）。更引人注目的是，全类型版本的非截断排中律 $\Pi_{A:\mathcal{U}}(A+\neg A)$ 直接与 $\mathrm{UA}$ **矛盾**：记该决定子为 $g$，因 $\mathrm{Bool}$ 非空必有 $g(\mathrm{Bool})=\mathrm{inl}(b)$；沿 $\mathrm{ua}(\mathrm{not}):\mathrm{Bool}=\mathrm{Bool}$ 施加 $\mathrm{apd}_g$ 并输运即得 $\mathrm{inl}(\mathrm{not}\,b)=\mathrm{inl}(b)$，从而 $\mathrm{not}\,b=b$，矛盾。相反，限定在单纯命题上的经典排中律 $\mathrm{LEM}_{\mathrm{Prop}}\coloneqq\Pi_{P:\mathcal{U}}\bigl(\mathrm{isProp}(P)\to P+\neg P\bigr)$ 与 $\mathrm{UA}$ 彼此相容。

在语义相容性方面，Voevodsky 构造了**单纯集 Kan 复形模型**（在 $\mathbf{sSet}$ 中将类型解释为 Kan 纤维化，将宇宙解释为分类小 Kan 纤维化的泛纤维化，回调卷一第 17–18 章），严格证明 $\mathrm{MLTT}+\mathrm{UA}$ 在 $\mathrm{ZFC}+\{\text{不可达基数}\}$ 下相容。

## 15.3 高阶归纳类型（HIT）与综合 $\pi_1(S^1)\simeq{\mathbb{Z}}$

普通归纳类型只允许添加点构造子；**高阶归纳类型**（higher inductive types, HIT）还允许同时添加**路径构造子**（乃至高阶路径构造子）：

- **圆周 $S^1$**：点构造子 $\mathrm{base}:S^1$，路径构造子 $\mathrm{loop}:\mathrm{base}=_{S^1}\mathrm{base}$；其递归原理表明给定任意空间 $X$、点 $b:X$ 与自环路 $\ell:b=_X b$，存在唯一（同伦意义下）映射 $f:S^1\to X$ 使 $f(\mathrm{base})\equiv b$ 且 $\mathrm{ap}_f(\mathrm{loop})=\ell$（习题 15.2）。
- **悬垂 $\Sigma A$**、**推合（Pushout）** $B\sqcup_A C$：分别构造球面 $S^n\coloneqq\Sigma^n S^0$ 与一般粘合空间（如环面与射影空间）。
- **命题截断 $\|A\|_{-1}$**：添加点 $|a|$ 与路径构造子 $\mathrm{squash}(x,y):x=y$，将任意类型压平为 $(-1)$-命题。
- **商类型 $A/R$**：添加点 $[a]$ 与由等价关系给出的路径构造子 $R(a,b)\to [a]=[b]$（及 $0$-截断构造子）。

> [!IMPORTANT] 定理 15.3（综合基本群 $\pi_1(S^1)\simeq{\mathbb{Z}}$）
> 在 $\mathrm{MLTT}+\mathrm{UA}+S^1$ 中，圆周的基点环路空间等价于整数集：$\Omega(S^1,\mathrm{base}) \simeq {\mathbb{Z}}$，从而 $\pi_1(S^1,\mathrm{base}) \simeq {\mathbb{Z}}$。

**编码–解码法（Encode–Decode）.** 在 $S^1$ 上定义通用覆盖丛类型族 $\mathrm{Code}:S^1\to\mathcal{U}$（利用 $S^1$-递归与 $\mathrm{UA}$）：

$$
\mathrm{Code}(\mathrm{base}) \;\coloneqq\; {\mathbb{Z}},\qquad
    \mathrm{ap}_{\mathrm{Code}}(\mathrm{loop}) \;=\; \mathrm{ua}(\mathrm{succEquiv}),
$$

  其中 $\mathrm{succEquiv}:{\mathbb{Z}}\simeq{\mathbb{Z}}$ 为后继自同构 $n\mapsto n+1$（故沿 $\mathrm{loop}$ 输运即加 $1$，沿 $\mathrm{loop}^{-1}$ 输运即减 $1$）。据此构造往返映射：

- **编码** $\mathrm{encode}(x:S^1)(p:\mathrm{base}=x) : \mathrm{Code}(x) \coloneqq \mathrm{transport}^{\mathrm{Code}}(p, 0)$；
- **解码** $\mathrm{decode}(x:S^1) : \mathrm{Code}(x)\to(\mathrm{base}=x)$：由 $S^1$-归纳在基点处定义 $\mathrm{decode}(\mathrm{base}, n)\coloneqq \mathrm{loop}^n$（正负整数次拼接）；沿 $\mathrm{loop}$ 验证相干等式即需证对每个 $n\in{\mathbb{Z}}$ 均有 $\mathrm{loop}^{n-1}\cdot\mathrm{loop}=\mathrm{loop}^n$（由路径逆元与结合律立即成立）。

  双向复合验证见习题 15.4（$\mathrm{decode}\circ\mathrm{encode}=\mathrm{id}$ 由路径归纳 $J$ 一行直接导出，$\mathrm{encode}\circ\mathrm{decode}=\mathrm{id}$ 由整数归纳直接算出）。又因整数次幂满足 $\mathrm{loop}^{m+n}=\mathrm{loop}^m\cdot\mathrm{loop}^n$，解码保持群运算。由 $\mathrm{Code}(\mathrm{base})\equiv{\mathbb{Z}}$ 且 ${\mathbb{Z}}$ 已是 $0$-集合，立得 $\pi_1(S^1,\mathrm{base}) \coloneqq \|\Omega(S^1,\mathrm{base})\|_0 \simeq \|{\mathbb{Z}}\|_0 \simeq {\mathbb{Z}}$。 $\blacksquare$

同一综合路线进一步以纯类型论方式重证了代数拓扑高阶核心定理：Blakers–Massey 连通性定理、**Freudenthal 悬垂定理**、**Hopf 纤维化** $S^1\hookrightarrow S^3\twoheadrightarrow S^2$，以及 Brunerie 构造的第四同伦群 $\pi_4(S^3)\simeq{\mathbb{Z}}/2{\mathbb{Z}}$。

## 15.4 立方体类型论（Cubical TT）与 Lean 4 设计比较

经典 HoTT 把 $\mathrm{UA}$ 与 HIT 路径计算规则作为公理添加，导致**规范性（canonicity）丢失**：一个闭合自然数项可能卡在未化的 `transport (ua e)` 上而无法归约成 numeral。Cohen–Coquand–Huber–Mörtberg（**CCHM**）发明了**立方体类型论**（Cubical Type Theory）完全修复计算性：

- 引入抽象**区间对象** $\mathbb{I}$（含端点 $0,1$ 及 De Morgan 运算 $\land,\lor,\neg$），把路径 $x=_A y$ 重新定义为满足边界条件的函数 $\mathrm{Path}_A(x,y) \coloneqq \{p:\mathbb{I}\to A \mid p(0)\equiv x,\; p(1)\equiv y\}$；
- 添加 **Kan 填充/组合算子** $\mathrm{comp}$ 与 **Glue 类型**，使函数外延性、单值公理 $\mathrm{UA}$ 与 HIT 均成为*可计算定理*而非公理（在 Cubical Agda 中闭项 `encode (loop\textasciicircum 3)` 直接定义归约为 `3`）。

相比之下，**Lean 4**（第 16 章）面向大规模经典数学形式化（Mathlib），主动选择*兼容 K-公理/UIP*（所有 `Eq` 证明均居于非直谓的 `Prop` 宇宙且彼此定义相等），并用 `propext`、`Quot.sound`、`Classical.choice` 三条简洁公理直接获取商类型、函数外延性与经典选择，以换取极低的重写摩擦与高自动化策略效率——二者分别代表“综合同伦构造基础”与“经典代数/分析工程化基础”的两条互补道路。

## 15.5 代码：纯路径代数与 Cubical 风格对照

下面 Lean 4 代码片段显式定义了居于 `Type u` 的证明相关路径类型 `Path`（完全避开 `Prop` 中 `Eq` 的证明无关性与 UIP），完整给出 $\mathrm{isContr}$、$\mathrm{isProp}$、$\mathrm{isSet}$ 层级定义与 `eckmann_hilton` 的零公理证明（已通过 `leanprover/lean4:v4.37.0-rc2` 编译，`#print axioms` 显示无任何公理依赖）。

```lean
-- Pure proof-relevant HoTT path algebra in Lean 4 (Type-valued Path, no Eq/UIP/sorry)
namespace HoTTDemo

inductive Path {A : Type u} : A -> A -> Type u where
  | refl (a : A) : Path a a

def Path.symm {A : Type u} {a b : A} : Path a b -> Path b a
  | .refl _ => .refl _

def Path.trans {A : Type u} {a b c : A} : Path a b -> Path b c -> Path a c
  | .refl _, q => q

def Path.ap {A : Type u} {B : Type v} (f : A -> B) {a b : A} :
    Path a b -> Path (f a) (f b)
  | .refl _ => .refl _

def isContr (A : Type u) : Type u :=
  Sigma (fun a : A => forall x : A, Path a x)

def isProp (A : Type u) : Type u :=
  forall x y : A, Path x y

def isSet (A : Type u) : Type u :=
  forall (x y : A) (p q : Path x y), Path p q

def contr_is_prop {A : Type u} (h : isContr A) : isProp A :=
  fun x y => Path.trans (Path.symm (h.2 x)) (h.2 y)

def runit {A : Type u} {a b : A} : (r : Path a b) -> Path (Path.trans r (.refl b)) r
  | .refl _ => .refl _

def lunit {A : Type u} {a b : A} : (r : Path a b) -> Path (Path.trans (.refl a) r) r
  | .refl _ => .refl _

def nat_r {A : Type u} {a b : A} {r1 r2 : Path a b}
    (p : Path r1 r2) :
    Path (Path.trans (Path.symm (runit r1))
            (Path.trans (Path.ap (fun r => Path.trans r (.refl b)) p) (runit r2))) p := by
  cases p
  cases r1
  exact .refl _

def nat_l {A : Type u} {a b : A} {s1 s2 : Path a b}
    (q : Path s1 s2) :
    Path (Path.trans (Path.symm (lunit s1))
            (Path.trans (Path.ap (fun s => Path.trans (.refl a) s) q) (lunit s2))) q := by
  cases q
  cases s1
  exact .refl _

def interchange {A : Type u} {a b c : A} {r1 r2 : Path a b} {s1 s2 : Path b c}
    (p : Path r1 r2) (q : Path s1 s2) :
    Path (Path.trans (Path.ap (fun r => Path.trans r s1) p) (Path.ap (fun s => Path.trans r2 s) q))
         (Path.trans (Path.ap (fun s => Path.trans r1 s) q) (Path.ap (fun r => Path.trans r s2) p)) := by
  cases p
  cases q
  exact .refl _

def rewrite_comm {A : Type u} {a : A}
    {x1 x2 y1 y2 : Path (Path.refl a) (Path.refl a)}
    (hx : Path x1 x2) (hy : Path y1 y2)
    (h : Path (Path.trans x1 y1) (Path.trans y1 x1)) :
    Path (Path.trans x2 y2) (Path.trans y2 x2) := by
  cases hx
  cases hy
  exact h

-- Eckmann-Hilton commutativity via whisker interchange (no UIP, no axioms!)
def eckmann_hilton {A : Type u} {a : A}
    (alpha beta : Path (Path.refl a) (Path.refl a)) :
    Path (Path.trans alpha beta) (Path.trans beta alpha) :=
  let ha : Path (Path.ap (fun r => Path.trans r (.refl a)) alpha) alpha :=
    Path.trans (Path.symm (runit _)) (nat_r alpha)
  let hb : Path (Path.ap (fun s => Path.trans (.refl a) s) beta) beta :=
    Path.trans (Path.symm (runit _)) (nat_l beta)
  rewrite_comm ha hb (interchange alpha beta)

#print axioms eckmann_hilton

end HoTTDemo
```

## 本章习题

1. **15.1** **[基础]**  在不使用 UIP/K 公理的前提下，证明：(a) $\mathrm{isContr}(A)\implies\mathrm{isProp}(A)$；(b) $\mathrm{isProp}(A)\implies\mathrm{isSet}(A)$（提示：对任意 $h:\mathrm{isProp}(A)$，用 $g(x,y)\coloneqq h(x,x)^{-1}\cdot h(x,y)$ 验证 $\forall p:x=y,\; p = g(x,y)$）。
2. **15.2** **[基础]**  利用圆周 $S^1$ 的非依赖递归与归纳原理，证明对任意类型 $X:\mathcal{U}$ 存在等价 $(S^1\to X)\simeq\Sigma_{x:X}(x=_X x)$（即从圆周出发的连续映射等价于 $X$ 中的自由环路空间）。
3. **15.3** **[进阶]**  利用单值公理 $\mathrm{UA}$ 证明路径空间 $\mathrm{Bool}=_{\mathcal{U}}\mathrm{Bool}$ 恰含两个互不相等的路径 $\mathrm{refl}_{\mathrm{Bool}}$ 与 $\mathrm{ua}(\mathrm{not})$，从而严格否证宇宙 $\mathcal{U}$ 是 $0$-类型（集合）。
4. **15.4** **[进阶]**  完整写出定理 15.3（$\pi_1(S^1)\simeq{\mathbb{Z}}$）的编码–解码往返证明：核验 $\mathrm{decode}$ 沿 $\mathrm{loop}$ 的依赖路径相干条件、$\mathrm{decode}(\mathrm{encode}(p))=p$ 以及 $\mathrm{encode}(\mathrm{decode}(\mathrm{base},n))=n$。
5. **15.5** **[挑战]**  完整证明 **Hedberg 定理**：在无 K-公理的内涵 MLTT 中，若类型 $A$ 具有**可判定相等**（即 $\Pi_{x,y:A}\,\bigl((x=y)+\neg(x=y)\bigr)$），则 $A$ 必然是 $0$-类型（$\mathrm{isSet}(A)$，即 UIP 在 $A$ 上成立）。
6. **15.6** **[编程]**  检查并补全本节 Lean 4 `eckmann_hilton` 证明中 `ha` / `hb` 简化步的严格无 `sorry` 写法（同时附一段 Cubical Agda 风格 `Code`/`encode`/`decode` 对照，展示 `transport` 沿 `ua sucPathInt` 如何直接计算到 `n + 1`）。
