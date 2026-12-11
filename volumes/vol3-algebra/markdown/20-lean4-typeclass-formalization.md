# 第 20 章 代数结构的形式化工程与 Lean 4 类型类架构

> [!TIP] 从“设 $R$ 为交换环”到类型检查器
> 纸面上写“设 $R$ 为交换环”时，读者默认完成了许多工作：$R$ 既指集合也指带运算的结构；关于环的定理立即适用于交换环、域与多项式环；同一个符号 $+$ 在 ${\mathbb{Z}}$、$k[x]$ 与 $M_n(k)$ 中各有所指；${\mathbb{Z}}$ 同时是环、有序环、Euclid 整环与 ${\mathbb{Z}}$-模，而这些结构彼此相容这一点从不需要说明。证明助手必须把这些默认约定逐一写成可检查的形式。本章讨论三个问题。第一，代数结构如何表示为依赖类型论中的记录，继承关系如何组织，记号与一般定理如何经类型类推断分派到具体实例。第二，当同一结构可以沿不同的继承路径得到时，怎样保证所得结构不仅命题相等，而且定义相等；Mathlib 为此采用遗忘继承、输出参数与命题型混入类等设计。第三，展开、合并同类项、通分、数值计算这类常规推理怎样化为自由代数中的范式计算，计算结果又如何交由内核重新检查。
>
>   三个试水宇宙给出这三个问题的典型实例。在算术的 ${\mathbb{Z}}$ 上，整数环可以经“环是自身上的模”与“阿贝尔群是 ${\mathbb{Z}}$-模”两条路径成为 ${\mathbb{Z}}$-模，两种标量乘法在数学上相同，形式化时却必须让它们定义相等，这是第 20.2 节的出发点；理想格中 $(4) \sqcup (6) = (2)$、$(4) \sqcap (6) = (12)$ 说明子对象运算如何统一记号。在几何的多项式环 $k[x_1, \dots, x_n]$ 中，一切交换环中成立的恒等式恰是 ${\mathbb{Z}}[x_1, \dots, x_n]$ 中的等式，这是 `ring` 策略的理论依据；由等式假设推出等式结论则化为理想成员问题，其证书由第 19 章的 Gröbner 基计算给出。在非交换线性的 $M_n(k)$ 上，矩阵类型有环实例与 $k$-代数实例，却没有交换环实例，因此 `ring` 不适用而 `noncomm_ring` 适用；$\mathrm{GL}_n(k)$ 作为矩阵幺半群的单位群，由一个一般实例自动得到群结构。

## 20.1 依赖类型论中的代数层级

### 20.1.1 依赖类型、命题即类型与依赖记录

Lean 4 的逻辑基础是带宇宙层级的依赖类型论。基本判断是 $\Gamma \vdash t : A$：在语境 $\Gamma$ 中项 $t$ 具有类型 $A$。类型本身也是项，属于宇宙 $\mathrm{Sort}\,u$；$\mathrm{Prop} = \mathrm{Sort}\,0$ 是命题的宇宙，$\mathrm{Type}\,u = \mathrm{Sort}\,(u+1)$ 是数据的宇宙。核心构造是**依赖函数类型**（dependent function type）$(x : A) \to B(x)$，其元素把每个 $a : A$ 送到 $B(a)$ 的元素；$B$ 不依赖 $x$ 时就是函数类型 $A \to B$。其余类型由归纳定义给出，如自然数、列表与等式类型 $\mathrm{Eq}\,a\,b$（唯一构造子为 $\mathrm{Eq.refl}\,a : \mathrm{Eq}\,a\,a$，其项常记作 $\mathrm{rfl}$）。按 Curry–Howard 对应（卷一·第 9 章），命题是 $\mathrm{Prop}$ 中的类型，证明是该类型的项：蕴含是函数类型，全称量词是依赖函数类型，合取是积，存在量词是取值于 $\mathrm{Prop}$ 的依赖和；依赖类型的范畴语义见卷一·第 16 章。

形式化中必须区分两种相等。**定义相等**（definitional equality）$t \equiv u$ 是由内核判定的判断，由 $\beta$-归约、定义展开、递归子的计算规则以及函数与结构的 $\eta$ 规则生成；此外 Lean 的 $\mathrm{Prop}$ 满足**定义的证明无关性**（definitional proof irrelevance）：同一命题的任意两个证明定义相等。**命题相等**（propositional equality）$t = u$ 是一个类型，需要给出证明。二者的联系是：$\mathrm{rfl} : t = u$ 通过类型检查当且仅当 $t \equiv u$；若 $h : P(t)$ 且 $t \equiv u$，则 $h$ 也是 $P(u)$ 的项（转换规则），但若只知道 $t = u$，就必须显式改写或传送。后文反复用到这一差别。

> [!NOTE] 定义 20.1（依赖记录与结构）
> 带字段 $x_1 : A_1,\ x_2 : A_2(x_1),\ \dots,\ x_n : A_n(x_1, \dots, x_{n-1})$ 的**结构**（structure）是只有一个构造子 $\mathrm{mk}$ 的归纳类型，配有投影 $s.x_i$ 与 $\eta$ 规则 $s \equiv \mathrm{mk}\,(s.x_1)\cdots(s.x_n)$。它与迭代的依赖和类型（$\Sigma$-类型）$\Sigma_{x_1 : A_1}\Sigma_{x_2 : A_2(x_1)} \cdots A_n(x_1, \dots, x_{n-1})$ 等价，因此也称**依赖记录**（dependent record）。类型属于 $\mathrm{Prop}$ 的字段称为**命题字段**，其余称为**数据字段**。

例如类型 $\alpha$ 上的群结构是这样的记录：数据字段 $\mathrm{mul} : \alpha \to \alpha \to \alpha$、$\mathrm{one} : \alpha$、$\mathrm{inv} : \alpha \to \alpha$，命题字段为结合律、单位律与逆元律。作为对照，子类型 $\{x : \alpha \mid P(x)\}$ 是第二分量为命题的依赖和，正实数类型的元素就是“实数及其为正的证明”；若依赖和的第二分量是数据（如“自然数 $n$ 及 $n$ 维标准单形中的一点”），两个元素相等还要求第二分量沿第一分量的等式传送后相等。

> [!IMPORTANT] 命题 20.2（结构的外延性）
> 设结构 $S$ 的字段分为数据字段 $d_1, \dots, d_k$ 与命题字段 $p_1, \dots, p_m$，且各数据字段的类型不依赖于其他字段（代数类中的运算字段都是如此，这保证下面的等式 $s.d_i = t.d_i$ 有意义）。对 $s, t : S$，$s = t$ 当且仅当 $s.d_i = t.d_i$ 对一切 $i$ 成立。特别地，若 $k = 0$，则 $S$ 的任意两个元素定义相等。

**证明.** 必要性由投影的同余性给出。充分性：对 $s$ 与 $t$ 作结构的情形分析（由 $\eta$ 规则这不损失一般性），可设 $s = \mathrm{mk}\,\vec d\,\vec p$，$t = \mathrm{mk}\,\vec e\,\vec q$，其中各分量是变量，假设成为 $d_i = e_i$。对这 $k$ 个等式依次作等式消去，把 $e_i$ 替换为 $d_i$，于是 $t = \mathrm{mk}\,\vec d\,\vec q$。此时 $p_j$ 与 $q_j$ 是同一命题的证明（命题字段的类型可能依赖前面的字段，但按字段次序归纳，前面的分量已定义相等，故类型也定义相等）。由定义的证明无关性 $p_j \equiv q_j$，于是 $s \equiv t$，$\mathrm{rfl}$ 给出 $s = t$。$k = 0$ 时不需要任何等式假设，直接得到 $s \equiv t$。 $\blacksquare$

> **注 20.3**：
  Lean 的等式类型取值于 $\mathrm{Prop}$，所以同一对元素之间的任意两个等式证明定义相等。这与同伦类型论（卷一·第 18 章）把等式视为可能非平凡的路径的观点不相容：在那里（在单价公理下），同构的代数结构可以被证明相等；在 Lean 中，同构与相等是两回事，同构必须作为数据（如乘法同构 `MulEquiv`）显式携带。

### 20.1.2 类型类与实例搜索

> [!NOTE] 定义 20.4（类型类与实例）
> **类型类**（type class）是标记为可推断的结构，用关键字 `class` 声明。形如 $[C\,\alpha]$ 的**实例隐式参数**（instance-implicit argument）不由用户填写，而由**实例搜索**（instance resolution）合成。用 `instance` 声明并登记在实例库中的项称为**实例**，其类型形如 $\forall \vec x,\ [A_1] \to \cdots \to [A_m] \to C(t)$。

实例搜索可以看作 Horn 子句上的逻辑程序：上述实例即规则 $C(t) \Leftarrow A_1, \dots, A_m$。求解目标 $C(\tau)$ 时，系统挑选结论能与 $C(\tau)$ 合一的实例，递归求解其前提，并缓存已解决的子目标（Lean 4 采用带表格的解析，避免重复搜索与一部分循环）。实例按优先级尝试，优先级相同时后声明者先试，返回找到的第一个解。由此可知：搜索结果由实例库的结构决定，而不是由数学内容决定；若两条路径给出不同的项，用户在某个语境中得到哪一个取决于搜索顺序。第 20.2 节的问题即源于此。

记号同样经类型类分派。表达式 `a * b` 是 `HMul.hMul a b` 的语法，`HMul` $\alpha\ \beta\ \gamma$ 是“$\alpha$ 的元素乘 $\beta$ 的元素得到 $\gamma$ 的元素”的类；默认实例 `instHMul` 由同质乘法类 `Mul` $\alpha$ 给出 `HMul` $\alpha\ \alpha\ \alpha$。因此，只要在 $\alpha$ 上能推出 `Mul` $\alpha$，$*$ 就有意义。一般定理也是如此：对 `[Semigroup G]` 证明一次的结合律，经实例链适用于 ${\mathbb{Z}}$、$k[x]$、$M_n(k)$、置换群以及任何新定义的半群。

#### 例 20.5（三个试水宇宙中的实例链）

  (1) 对 $a, b : {\mathbb{Z}}$，`a * b` 产生目标 `HMul` ${\mathbb{Z}}\ {\mathbb{Z}}\ ?\gamma$，经 `instHMul` 化为 `Mul` ${\mathbb{Z}}$ 并由整数乘法的实例解决；交换律 `mul_comm` 所需的交换性实例经交换环实例的父类投影得到。(2) `Polynomial K` 在 `[Field K]` 下有交换环实例、`K`-代数实例与整环实例，并经 Euclid 整环实例得到主理想环实例，这些都由搜索自动给出（第 20.4 节）。(3) 方阵类型 `Matrix (Fin n) (Fin n) K` 的环实例要求下标类型有限且等号可判定；对一般的 $n$，对它搜索交换环实例会失败，所以依赖交换性的定理与策略不适用。可逆矩阵群定义为该幺半群的单位群，其群实例来自“幺半群的单位构成群”这一个一般实例，无需为矩阵单独证明。

设计层级时还有一条由搜索机制导出的约束：`extends` 中出现的每个父类都必须提及类的全部参数。以模为例，若 `Module R M` 把 `AddCommGroup M` 作为父类，就会生成实例 `[Module R M] -> AddCommGroup M`；此后每次搜索 `AddCommGroup M`，系统都要先为未知的环 $?R$ 求解 `Module ?R M`，等于枚举实例库中所有的环。Lean 4 在声明这样的父类实例时就会报错，指出无法确定前提的合成顺序。因此模写作 `[Ring R] [AddCommGroup M] [Module R M]`，加法群结构是参数而不是父类。

### 20.1.3 代数层级的设计：从半群到代数

Mathlib 的代数层级是一张有向无圈图。下表列出主干，并作了简化（略去 `MulOneClass`、`NonUnitalSemiring` 等中间层与若干冗余字段）；第三列只列本层新增的字段，经父类得到的字段写在括号中。加法版本（`AddMonoid`、`AddGroup`、`AddCommGroup` 等）与乘法版本由属性 `to_additive` 对应起来：多数加法类由它从乘法类机械生成，乘法写法下证明的定理也由它自动翻译为加法版本，所以定理只需证明一次。

| 类 | 直接父类 | 本层新增字段（数据；命题） |
| --- | --- | --- |
| `Semigroup` | `Mul` | ；结合律 |
| `Monoid` | `Semigroup`, `MulOneClass` | `npow`；`npow_zero`, `npow_succ` |
| `Group` | `DivInvMonoid`（含 `inv`, `div`, `zpow`） | ；`inv_mul_cancel` |
| `CommGroup` | `Group`, `CommMonoid` | 无 |
| `Semiring` | `NonUnitalSemiring`, `NonAssocSemiring`, `MonoidWithZero` | 无（`natCast`、分配律等来自父类） |
| `Ring` | `Semiring`, `AddCommGroup`, `AddGroupWithOne` | 无（`sub`, `zsmul`, `intCast` 来自父类） |
| `CommRing` | `Ring`, `CommMonoid` | 无 |
| `Field` | `CommRing`, `DivisionRing` | 无（`inv`, `div`, `qsmul`；`mul_inv_cancel`（需 $a \ne 0$）, `inv_zero` 与非平凡性来自 `DivisionRing`） |

群类只要求左逆律 $a^{-1}a = 1$，理由是下面的命题；第 20.4 节在核心语言中复现了它的证明。

> [!IMPORTANT] 命题 20.6（左逆律蕴含右逆律）
> 设 $M$ 为幺半群，$i : M \to M$ 满足 $i(a)\,a = 1$ 对一切 $a$ 成立。则 $a\,i(a) = 1$ 对一切 $a$ 成立，从而 $M$ 是群，且 $i(a) = a^{-1}$。

**证明.** 令 $b = a\,i(a)$。由结合律与左逆律，$b\,b = a\,(i(a)\,a)\,i(a) = a \cdot 1 \cdot i(a) = b$。于是
  
$$
b = 1\cdot b = \bigl(i(b)\,b\bigr)\,b = i(b)\,(b\,b) = i(b)\,b = 1.
$$

  所以每个元素有两侧逆元，$M$ 是群；逆元唯一，故 $i(a) = a^{-1}$。 $\blacksquare$

> [!NOTE] 定义 20.7（命题型混入类）
> 以某个数据类的实例为参数、自身全部字段都是命题的类称为**命题型混入类**（Prop-valued mixin）。例如在 `[CommRing R]` 之上，`IsDomain R` 断言 $R$ 非平凡且乘法可消去，`IsPrincipalIdealRing R` 断言每个理想是主理想；有序环写作 `[Ring R] [PartialOrder R] [IsStrictOrderedRing R]`，最后一个类只记录序与运算的相容性。

混入类有两个好处。其一，性质可以自由组合，不必为“交换环、整环且主理想环”这样的组合各建一个类。其二，由命题 20.2，命题型类的任意两个实例定义相等，混入类本身不会引起第 20.2 节的问题。需要附加数据的性质不能写成混入类：Euclid 整环需要带余除法函数，所以 `EuclideanDomain` 是扩展 `CommRing` 的数据类，再由一个一般实例推出 `IsPrincipalIdealRing`。

> [!NOTE] 定义 20.8（模与代数的类）
> 设 `[Semiring R] [AddCommMonoid M]`。`Module R M` 的数据是标量乘法 $\bullet : R \to M \to M$，命题字段为 $1 \bullet m = m$、$(rs) \bullet m = r \bullet (s \bullet m)$、$r \bullet (m + n) = r \bullet m + r \bullet n$、$r \bullet 0 = 0$、$(r + s) \bullet m = r \bullet m + s \bullet m$、$0 \bullet m = 0$。设 `[CommSemiring R] [Semiring A]`。`Algebra R A` 的数据是标量乘法与环同态 $\mathrm{algebraMap} : R \to A$，命题字段为 $\mathrm{algebraMap}(r)\,a = a\,\mathrm{algebraMap}(r)$ 与 $r \bullet a = \mathrm{algebraMap}(r)\,a$。

李代数的类按同一模式组织：`LieRing L` 扩展 `AddCommGroup L` 并带括号与双可加性、$[x, x] = 0$、Leibniz 形式的 Jacobi 恒等式；`LieAlgebra R L` 扩展 `Module R L` 并要求括号与标量乘法相容。每个结合环经换位子 $[x, y] = xy - yx$ 成为李环，这是一个一般实例；第 14 章在核心语言中用矩阵换位子计算 ${\mathfrak{sl}}_2$ 的结构常数，所用的正是这一构造。

> [!IMPORTANT] 命题 20.9（代数结构的两种表述）
> 设 $R$ 为交换环，$A$ 为环。以下两类资料之间有互逆的一一对应：(i) 像含于 $A$ 的中心的环同态 $\varphi : R \to A$；(ii) 加法群 $A$ 上的 $R$-模结构 $\bullet$，满足对一切 $r \in R$、$a, b \in A$，
>
> $$
>
>     (r \bullet a)\,b = r \bullet (ab) = a\,(r \bullet b).
> $$
>
>   对应为 $\varphi \mapsto \bigl(r \bullet a = \varphi(r)\,a\bigr)$ 与 $\bullet \mapsto \bigl(\varphi(r) = r \bullet 1\bigr)$。

**证明.** 由 (i) 定义 $r \bullet a = \varphi(r)\,a$：模公理来自 $\varphi$ 保持加法、乘法与幺元以及 $A$ 中的分配律；$(r \bullet a)b = \varphi(r)ab = r \bullet (ab)$，又因 $\varphi(r)$ 居中，$a(r \bullet b) = a\varphi(r)b = \varphi(r)ab$，故 (命题 20.9) 成立。反之，由 (ii) 定义 $\varphi(r) = r \bullet 1$。$\varphi$ 保持加法与幺元由模公理得出；在 (命题 20.9) 的第一个等号中取 $a = 1$，得 $(r \bullet 1)\,b = r \bullet b$，再令 $b = s \bullet 1$，得
  
$$
\varphi(r)\varphi(s) = (r \bullet 1)(s \bullet 1) = r \bullet (s \bullet 1) = (rs) \bullet 1 = \varphi(rs).
$$

  对任意 $a$，$\varphi(r)a = (r \bullet 1)a = r \bullet a$，而 $a\varphi(r) = a(r \bullet 1) = r \bullet (a \cdot 1) = r \bullet a$，所以 $\varphi(r)$ 居中，且由 $\varphi$ 还原出的模结构正是 $\bullet$。从 $\varphi$ 出发构造的模结构给出 $r \bullet 1 = \varphi(r)$，两个构造互逆。 $\blacksquare$

条件 (命题 20.9) 的两个等号在 Mathlib 中分别记为 `IsScalarTower R A A` 与 `SMulCommClass R A A`（第第 20.2.3 节 小节）。`Algebra` 类同时存储标量乘法与结构映射，而不是由后者定义前者，原因见第第 20.2.2 节 小节。

### 20.1.4 打包方式、`extends` 与 Lawvere 代数理论

把“载体与结构”放进类型论有三种做法。**非打包**（unbundled）：运算作为独立参数，性质是谓词，如“$(\mathrm{mul}, \mathrm{one}, \mathrm{inv})$ 满足群公理”；参数繁多，记号无法自动分派。**部分打包**（partially bundled）：载体作为参数，其余打包成一个类，如 `Group G`；这是 Mathlib 中代数类的做法，同一载体可以经不同的类同时携带多种结构，实例搜索以载体为索引。**完全打包**（fully bundled）：载体与结构一起构成依赖对 $\Sigma_{G : \mathrm{Type}}\,\mathrm{Group}(G)$，范畴论部分需要把群当作对象时采用这种形式。态射则一律打包：幺半群同态的类型是由函数、保幺元、保乘法三个字段组成的结构。若把“是同态”写成函数上的类，实例搜索就须在表达式中辨认 $g \circ f$ 之类的复合函数，这是高阶合一问题，一般不可解；连续性之类“函数恰好具有的性质”则作为谓词使用。

`extends` 的语义如下。在 `class Monoid M extends Semigroup M, MulOneClass M` 中两个父类都含乘法字段；Lean 不存储两份乘法，而是把第一个父类作为子对象字段 `toSemigroup`，把第二个父类中不重叠的字段平铺进来，并生成函数 `Monoid.toMulOneClass`，用已有字段重新组装 `MulOneClass` 结构。于是从 `Monoid M` 到 `Mul M` 的两条路径归约到同一个字段，定义相等。若改为手写两个字段 `toSemigroup` 与 `toMulOneClass`，就得到两个毫无关系的乘法。

> [!NOTE] 定义 20.10（Lawvere 代数理论与模型）
> **Lawvere 代数理论**（Lawvere theory）是一个范畴 $\mathbb{T}$，其对象为自然数 $0, 1, 2, \dots$，且对象 $n$ 是 $1$ 的 $n$ 重积（配有选定的投影）。$\mathbb{T}$ 在 ${\mathbf{Set}}$ 中的**模型**是保持有限积的函子 $A : \mathbb{T} \to {\mathbf{Set}}$，它（在自然同构意义下）由载体 $A(1)$ 与每个态射 $n \to 1$ 的解释 $A(1)^n \to A(1)$ 决定；模型间的态射是自然变换。给定运算符号集 $\Sigma$ 与等式集 $E$，理论 $\mathbb{T}_{\Sigma, E}$ 中的 $\operatorname{Hom}(n, 1)$ 是 $n$ 个变量的 $\Sigma$-项在 $E$ 可证相等下的等价类；其模型范畴等价于满足 $E$ 的 $\Sigma$-代数的范畴，后者称为**簇**（variety）。

类声明与代数理论之间有直接的对照（卷一·第 14 章）：类型为 $\alpha \to \cdots \to \alpha$（$n$ 个参数）的数据字段是 $n$ 元运算符号，常数是零元运算；形如 $\forall \vec x,\ s(\vec x) = t(\vec x)$ 的命题字段是等式；类在 $\alpha$ 上的实例是载体为 $\alpha$ 的模型；增加运算与等式的 `extends` 对应理论态射 $\mathbb{T} \to \mathbb{T}'$，它诱导遗忘函子 $\mathrm{Mod}(\mathbb{T}') \to \mathrm{Mod}(\mathbb{T})$，后者有左伴随，即自由代数函子。幺半群、群、环、交换环、固定环 $R$ 上的模（每个 $r \in R$ 给出一元运算 $r \bullet -$）以及 $R$ 上的李代数都是簇。Lean 的类并不限于等式：命题字段可以含蕴含、否定与存在量词。哪些类落在等式片段之外，由下面的定理判定。

> [!IMPORTANT] 定理 20.11（Birkhoff HSP 定理）
> 固定运算符号集 $\Sigma$。$\Sigma$-代数的类 $\mathcal{K}$ 恰为某个等式集的全部模型，当且仅当 $\mathcal{K}$ 对同态像（H）、子代数（S）与直积（P，含空积即单点代数）封闭。

**证明要点.** 必要性：若等式 $s = t$ 在每个 $A_i$ 中成立，则在 $\prod_i A_i$ 中逐分量求值仍成立；子代数中的求值是限制；若 $f : A \to B$ 为满同态，$B$ 中任意取值都可提升为 $A$ 中的取值，再由 $f$ 与项的求值可交换得到 $B$ 中的等式。充分性：令 $E$ 为 $\mathcal{K}$ 中成立的全部等式，$B$ 满足 $E$。取满同态 $F(X) \to B$，其中 $F(X)$ 为集合 $X$ 上的项代数。令 $\equiv$ 为 $F(X)$ 上“在 $\mathcal{K}$ 的一切代数、一切取值下相等”的同余，则 $F(X)/{\equiv}$ 嵌入 $\mathcal{K}$ 中若干成员的积（只需考虑基数不超过 $|F(X)|$ 的成员），故属于 $\mathcal{K}$；又因 $E$ 在 $B$ 中成立，$F(X) \to B$ 经 $F(X)/{\equiv}$ 分解，$B$ 是其同态像。细节从略。 $\blacksquare$

> [!IMPORTANT] 推论 20.12（域与整环不构成簇）
> 在任何包含环运算的符号集中（无论是否把求逆作为全定义的一元运算），域的类与整环的类都不是簇。

**证明.** 簇对空积封闭，故含单点代数，即 $0 = 1$ 的零环，而域与整环都要求 $0 \ne 1$。也可以看积：${\mathbb{Q}} \times {\mathbb{Q}}$ 中 $(1,0)(0,1) = 0$，它不是整环。 $\blacksquare$

因此 `Field` 与 `IsDomain` 处在等式片段之外：前者的逆元公理带条件 $a \ne 0$，二者都含非平凡性 $0 \ne 1$。在 Lean 中这体现为：对 `Prod Rat Rat` 搜索交换环实例成功，搜索域实例失败。Mathlib 约定 $0^{-1} = 0$ 使求逆成为全函数，这是为了让除法处处有定义，并不改变上述结论。

## 20.2 菱形继承与 Mathlib 的解决范式

### 20.2.1 实例菱形与定义相等性

> [!NOTE] 定义 20.13（实例菱形）
> 若目标 $C(\tau)$ 可沿两条不同的实例路径求解，得到项 $i_1, i_2 : C(\tau)$，则称出现**实例菱形**（instance diamond）。若 $i_1 \equiv i_2$（在允许展开实例的透明度下定义相等），称菱形**可交换**；否则称为**坏菱形**（bad diamond）。

由命题 20.2，终点为命题型类的菱形总是可交换的，问题只出在数据上。命题相等不足以修复坏菱形：若定理 $\forall a\,b,\ a \bullet b = a * b$ 是对实例 $i_1$ 陈述的，而目标中的 $\bullet$ 来自 $i_2$，改写在匹配时就会失败；更根本地，项 $h : P(i_1)$ 只有在 $i_1 \equiv i_2$ 时才能直接用作 $P(i_2)$ 的项，否则每次都要沿等式 $i_1 = i_2$ 传送。下图是 ${\mathbb{Z}}$ 上的典型菱形，两条路径分别以 $\mathrm{zsmul}$ 与乘法作为标量乘法。

```mermaid
flowchart LR
    n0_1["\mathttCommRing Z"]
    n1_0["\mathttAddCommGroup Z"]
    n1_2["\mathttSemiring Z"]
    n2_1["\mathttModule Z Z"]
    n0_1 --> n1_0
    n0_1 --> n1_2
    n1_0 -->|"\mathttzsmul"| n2_1
    n1_2 -->|"\mathttmul"| n2_1
```

#### 例 20.14（${\mathbb{N}}$ 在自身上的两种作用）

  任意加法幺半群 $M$ 上有自然数作用的一般定义 $\mathrm{nsmulRec}$：$\mathrm{nsmulRec}\,0\,a = 0$，$\mathrm{nsmulRec}\,(n+1)\,a = \mathrm{nsmulRec}\,n\,a + a$，按第一个变量递归。${\mathbb{N}}$ 又是半环，乘法给出另一个作用 $n \bullet m = n * m$；而 Lean 中自然数乘法按第二个变量递归：$n * 0 = 0$，$n * (m + 1) = n * m + n$。对变量 $n, m$，$\mathrm{nsmulRec}\,n\,m$ 与 $n * m$ 都无法继续归约，二者不定义相等；它们命题相等，但证明要对 $n$ 归纳，并用到同样需要归纳的 $(n+1)m = nm + m$。对具体数字，两边都算到同一个数字，所以问题只在含变量的陈述中暴露。若 ${\mathbb{N}}$ 的加法幺半群实例取 $\mathrm{nsmulRec}$，`SMul` ${\mathbb{N}}\ {\mathbb{N}}$ 就成为坏菱形。

#### 例 20.15（${\mathbb{Z}}$ 作为 ${\mathbb{Z}}$-模的两种方式）

  环 $R$ 是自身上的模，标量乘法即乘法；阿贝尔群 $A$ 是 ${\mathbb{Z}}$-模，标量乘法 $\mathrm{zsmul}$ 按整数的构造子定义：$n \bullet a = \mathrm{nsmul}\,n\,a$，$(-(n+1)) \bullet a = -\bigl((n+1)\bullet a\bigr)$。取 $R = A = {\mathbb{Z}}$，上图两条路径给出 `Module` ${\mathbb{Z}}\ {\mathbb{Z}}$ 的两个实例，对变量它们不定义相等。

> [!IMPORTANT] 命题 20.16（${\mathbb{Z}}$-模结构的唯一性）
> 阿贝尔群 $A$ 上恰有一个 ${\mathbb{Z}}$-模结构，即 $n \bullet a$ 为 $a$ 的 $n$ 倍。同样，交换幺半群上恰有一个 ${\mathbb{N}}$-半模结构。

**证明.** 设 $\bullet$ 为一个 ${\mathbb{Z}}$-模结构。由 $1 \bullet a = a$ 与 $(n+1)\bullet a = n \bullet a + 1 \bullet a$，对 $n \ge 0$ 归纳得 $n \bullet a = \mathrm{nsmulRec}\,n\,a$；由 $(-n)\bullet a + n \bullet a = 0 \bullet a = 0$ 得 $(-n)\bullet a = -(n \bullet a)$，所以 $\bullet$ 被唯一确定。存在性：倍数映射满足 $(m+n)a = ma + na$ 与 $(mn)a = m(na)$（对 $m, n$ 分正负归纳），而 $m(a+b) = ma + mb$ 用到 $A$ 的交换性。${\mathbb{N}}$ 的情形相同，只取非负部分。 $\blacksquare$

所以这两个菱形在数学上无害：两条路径给出的是同一个结构。问题完全在定义层面，只能由库的设计来解决。

### 20.2.2 遗忘继承

> [!NOTE] 定义 20.17（遗忘继承）
> **遗忘继承**（forgetful inheritance）是如下设计原则：从较丰富的结构得到较贫乏的结构时只允许遗忘（取字段的投影），不允许构造新的数据。若较贫乏结构中的某项数据可以由其余数据规范地构造（如由加法得到 $\mathrm{nsmul}$），就把它作为该结构的字段，以规范构造为默认值，并用命题字段刻画它；具体实例可以用定义上更合适的项覆盖默认值，同时证明这些命题字段。

Mathlib 按此原则作为字段存储的导出数据包括：幺半群的幂 `npow`，加法幺半群的倍数 `nsmul`，加法群的减法与 `zsmul`，群的除法与 `zpow`，带幺元的加法幺半群中的自然数嵌入 `natCast`，环的整数嵌入 `intCast`，除环的有理数作用 `qsmul`，以及代数中的标量乘法。分析中的经典例子是度量空间：它把一致结构与拓扑作为字段存储，因而两个度量空间之积上，积度量诱导的拓扑可以被安排为与积拓扑定义相等。对上面两个模菱形，修复办法是：${\mathbb{N}}$ 的加法幺半群实例取 $\mathrm{nsmul} := (n, m) \mapsto n * m$，${\mathbb{Z}}$ 的加法群实例取 $\mathrm{zsmul} := (n, m) \mapsto n * m$，再证明 $\mathrm{nsmul}$ 的递推式等命题字段。此后两条路径的标量乘法都展开为乘法本身，菱形可交换。第 20.4 节的代码给出这一模式的最小版本。

> [!IMPORTANT] 命题 20.18（增加导出运算不改变模型范畴）
> 设 $\mathbb{T}$ 为加法写法的幺半群理论，$\mathbb{T}'$ 由 $\mathbb{T}$ 添加一元运算 $\nu_n$（$n \in {\mathbb{N}}$）与等式 $\nu_0(x) = 0$、$\nu_{n+1}(x) = \nu_n(x) + x$ 得到。则遗忘函子 $U : \mathrm{Mod}(\mathbb{T}') \to \mathrm{Mod}(\mathbb{T})$ 是范畴同构。

**证明.** 对幺半群 $M$，满足两条等式的族 $(\nu_n)$ 由对 $n$ 的递归唯一确定，所以 $U$ 在对象上是双射。设 $f : M \to N$ 为幺半群同态，对 $n$ 归纳：$f(\nu_0 x) = f(0) = 0 = \nu_0(fx)$，$f(\nu_{n+1}x) = f(\nu_n x) + f(x) = \nu_n(fx) + fx = \nu_{n+1}(fx)$。所以 $f$ 自动保持每个 $\nu_n$，$U$ 在态射集上也是双射。 $\blacksquare$

因此在 `AddMonoid` 中加入 `nsmul` 字段不改变数学内容，只改变定义层面的行为：具体实例可以把 $\nu_n$ 取为任何可证等于递归定义的项。

### 20.2.3 输出参数与异构运算

> [!NOTE] 定义 20.19（输出参数）
> 类的参数若标记为 `outParam`，称为**输出参数**（output parameter）：实例搜索开始前该位置被替换为新的元变量，由找到的实例确定其值。未标记的参数是搜索的输入，参与实例的匹配；若其中含有尚未确定的元变量，搜索一般被推迟，最终可能失败。

异构乘法类 `HMul` $\alpha\ \beta\ \gamma$ 中 $\gamma$ 是输出参数：已知两个因子的类型，结果类型由实例决定。乘方 `x \^{} n` 经 `HPow` 分派：指数为自然数时用幺半群的 `npow`，为整数时用群的 `zpow`，底数与指数都是实数时用实幂函数。态射类 `MonoidHomClass F M N` 中 $M, N$ 是输出参数：给定 $f : F$，先由 $F$ 求得 $M, N$，再寻找其上的幺半群实例；若不作标记，向函数的强制转换就要在 $M, N$ 未知时搜索幺半群实例，即枚举实例库中的全部幺半群。

> [!NOTE] 定义 20.20（标量作用类）
> `SMul` $M\ \alpha$ 的数据是作用 $M \to \alpha \to \alpha$，记作 $m \bullet a$（即 `HSMul.hSMul m a`）。设 $M$ 作用于 $N$ 与 $\alpha$，$N$ 作用于 $\alpha$。**标量塔**（scalar tower）条件 `IsScalarTower` $M\ N\ \alpha$ 是 $(m \bullet n) \bullet a = m \bullet (n \bullet a)$；**作用交换**（commuting actions）条件 `SMulCommClass` $M\ N\ \alpha$ 是 $m \bullet (n \bullet a) = n \bullet (m \bullet a)$。二者都是命题型混入类。

典型实例：${\mathbb{N}}$ 与 ${\mathbb{Z}}$ 经倍数作用于任何环 $R$，满足 `IsScalarTower` ${\mathbb{N}}\ R\ R$；$R$-代数 $A$ 满足 `IsScalarTower R A A` 与 `SMulCommClass R A A`，即 (命题 20.9)；$(R, S)$-双模 $M$ 满足 `SMulCommClass` $R\ S^{\mathrm{op}}\ M$（右作用写成反环的左作用）。域的塔 $k \subseteq K \subseteq L$ 写作 `[Algebra k K] [Algebra K L] [Algebra k L] [IsScalarTower k K L]`：三个代数结构各由实例搜索找到，混入类只记录它们相容。第 7 章的塔律与 Galois 对应在形式化时正是这样表述的。

> [!IMPORTANT] 命题 20.21（标量塔与结构映射的复合）
> 设 $R, S$ 为交换环，$A$ 为环，$S$ 是 $R$-代数，$A$ 既是 $S$-代数又是 $R$-代数，结构映射分别为 $\varphi_{RS}$、$\varphi_{SA}$、$\varphi_{RA}$。则标量塔条件 $(r \bullet s) \bullet a = r \bullet (s \bullet a)$（对一切 $r, s, a$）成立，当且仅当 $\varphi_{RA} = \varphi_{SA} \circ \varphi_{RS}$。

**证明.** 设塔条件成立。因 $1_S \bullet 1_A = \varphi_{SA}(1)\,1_A = 1_A$，有 $\varphi_{RA}(r) = r \bullet 1_A = r \bullet (1_S \bullet 1_A) = (r \bullet 1_S) \bullet 1_A = \varphi_{SA}(\varphi_{RS}(r))$。反之，若 $\varphi_{RA} = \varphi_{SA} \circ \varphi_{RS}$，则
  
$$
\begin{aligned}
      (r \bullet s) \bullet a &= \varphi_{SA}\bigl(\varphi_{RS}(r)\,s\bigr)\,a = \varphi_{SA}(\varphi_{RS}(r))\,\varphi_{SA}(s)\,a \\
      &= \varphi_{RA}(r)\,(s \bullet a) = r \bullet (s \bullet a),
    \end{aligned}
$$

  其中第一步用了 $r \bullet s = \varphi_{RS}(r)\,s$ 与 $s' \bullet a = \varphi_{SA}(s')\,a$，第二步用了 $\varphi_{SA}$ 保持乘法。 $\blacksquare$

### 20.2.4 强制转换、`FunLike` 与 `SetLike`

当期望类型与实际类型不符时，繁饰器尝试插入强制转换 $\uparrow$，所用的类有 `Coe`（一般转换）、`CoeFun`（转换为函数）与 `CoeSort`（转换为类型）。数的转换最为常见：${\mathbb{N}} \to R$ 的 `Nat.cast` 对任何带 `NatCast` 实例的 $R$ 有定义，在半环中它是半环同态，故 $\uparrow(m + n) = \uparrow m + \uparrow n$、$\uparrow(mn) = \uparrow m\,\uparrow n$；但自然数减法是截断的，$\uparrow(m - n) = \uparrow m - \uparrow n$ 只在 $n \le m$ 时成立。策略 `push_cast` 与 `norm_cast` 用这类引理把转换推向叶子或消去。

> [!NOTE] 定义 20.22（函数型与集合型的打包对象）
> 类 `FunLike` $F\ \alpha\ \beta$ 断言类型 $F$ 的元素带有到函数类型 $\alpha \to \beta$ 的单射强制转换（$\alpha, \beta$ 为输出参数），用于同态、线性映射、代数同态等打包态射；类 `SetLike` $A\ B$ 断言 $A$ 的元素带有到 $\mathrm{Set}\,B$ 的单射强制转换（$B$ 为输出参数），用于子群、子模、理想、子代数、中间域等子对象，并由此定义成员关系 $x \in H$。

在此之上，态射的性质写成以 `FunLike` 实例为参数的命题型类，如 `MonoidHomClass F M N`；引理 $f(xy) = f(x)f(y)$ 对满足该类的一切 $F$ 证明一次，就同时适用于幺半群同态、环同态、代数同态与乘法同构。由强制转换的单射性，两个同态相等当且仅当它们作为函数相等。子对象类型按包含关系构成完备格：$H \sqcap K$ 的载体是交集，而 $H \sqcup K$ 是由并集生成的子对象，一般不是并集，所以 Mathlib 用格的记号而不用集合的并。

#### 例 20.23（理想格与子对象记号）

  在 ${\mathbb{Z}}$ 中，$(4) \sqcap (6) = (12)$，$(4) \sqcup (6) = (4) + (6) = (2)$，$(4)(6) = (24)$；并集 $4{\mathbb{Z}} \cup 6{\mathbb{Z}}$ 不是理想，因为 $4 + 6 = 10$ 不在其中。在 $k[x]$ 中，$(x) \sqcup (x - 1) = (1)$，两个理想互素，$(x) \sqcap (x-1) = (x^2 - x)$，中国剩余定理给出 $k[x]/(x^2 - x) \cong k \times k$。在 $M_n(k)$ 中，类型 `Ideal R` 定义为 `Submodule R R`，即左理想：当 $n \ge 2$ 时，第一列为零的矩阵构成一个非零的真左理想，而 $M_n(k)$ 没有非平凡的双边理想，双边理想需要另外的类型。

> [!WARNING] 命题相等不等于可替换；截断运算与默认类型
> (1) 两个结构可证相等，并不意味着可以互换使用。若引理对实例 $i_1$ 陈述而目标含 $i_2$，且 $i_1 \not\equiv i_2$，改写失败的报告往往只是“找不到模式”。诊断用的不变量是定义相等而不是命题相等，修复在库的设计层面（遗忘继承），而不在单个证明中。(2) 自然数减法与除法是截断的：$2 - 3 = 0$，$7 / 2 = 3$，$n / 0 = 0$。因此在 ${\mathbb{Z}}$ 中 $\uparrow(2 - 3) = 0$ 而 $\uparrow 2 - \uparrow 3 = -1$，转换引理 `Nat.cast_sub` 必须带假设 $n \le m$。(3) 域上约定 $0^{-1} = 0$，于是 $x / 0 = 0$；$(a/b)\,b = a$ 只在 $b \ne 0$ 时成立，`field_simp` 需要分母非零的假设。这一约定使求逆成为全函数，但域仍不是簇（推论 20.12）。(4) 数字字面量的类型默认为 ${\mathbb{N}}$：写 `(2 : Real) \^{} (1 / 2)` 时，指数被繁饰为自然数 $1 / 2 = 0$，结果是 $1$ 而不是 $\sqrt 2$。

## 20.3 自动化代数策略的原理

### 20.3.1 自由代数中的判定与 `ring`

策略把目标中不再分析的子表达式（变量、函数值等）当作**原子**（atom），记原子集为 $X = \{x_1, \dots, x_n\}$。对簇 $\mathcal{V}$，其语言中以 $X$ 为变量的项 $t$ 在代数 $A \in \mathcal{V}$ 与取值 $\rho : X \to A$ 下有值 $\mathrm{ev}_\rho(t) \in A$。记 $F_{\mathcal{V}}(X)$ 为 $X$ 上的自由 $\mathcal{V}$-代数。

> [!IMPORTANT] 定理 20.24（恒等式等价于自由代数中的等式）
> 对 $\mathcal{V}$ 的语言中的项 $s, t$，以下条件等价：(1) 对一切 $A \in \mathcal{V}$ 与一切 $\rho : X \to A$，$\mathrm{ev}_\rho(s) = \mathrm{ev}_\rho(t)$；(2) $s$ 与 $t$ 在 $F_{\mathcal{V}}(X)$ 中的像相等。特别地，交换环的恒等式即 ${\mathbb{Z}}[x_1, \dots, x_n]$ 中的等式，交换半环的恒等式即 ${\mathbb{N}}[x_1, \dots, x_n]$ 中的等式，阿贝尔群的恒等式即 ${\mathbb{Z}}^{(X)}$ 中的等式，环的恒等式即非交换多项式环 ${\mathbb{Z}}\langle x_1, \dots, x_n\rangle$ 中的等式，群的恒等式即自由群 $F(X)$ 中的等式。

**证明.** (1)$\Rightarrow$(2)：取 $A = F_{\mathcal{V}}(X)$，$\rho$ 为生成元的嵌入，此时 $\mathrm{ev}_\rho(t)$ 就是 $t$ 的像。(2)$\Rightarrow$(1)：由自由代数的泛性质，任给 $\rho : X \to A$，存在唯一同态 $\bar\rho : F_{\mathcal{V}}(X) \to A$ 延拓 $\rho$；对项的结构归纳得 $\mathrm{ev}_\rho(t) = \bar\rho(\bar t)$，其中 $\bar t$ 为 $t$ 的像，所以像相等蕴含取值相等。各特例只需指出相应的自由对象，例如多项式环的泛性质 $\operatorname{Hom}_{{\mathbf{CRing}}}({\mathbb{Z}}[x_1, \dots, x_n], A) \cong A^n$ 说明 ${\mathbb{Z}}[x_1, \dots, x_n]$ 是交换环中的自由对象，其余同理。 $\blacksquare$

于是判定恒等式归结为在自由代数中计算**范式**（normal form）：给自由代数的每个元素选定唯一的语法表示，并给出把项化为该表示的算法。多项式的范式是按单项式序排列、合并同类项后的系数表；自由群中是既约字（第 2 章）；${\mathbb{Z}}^{(X)}$ 中是按原子排序的整系数线性组合。

> [!NOTE] 定义 20.25（稀疏 Horner 形式）
> 设 $C$ 为系数环，$f \in C[x]$ 非常数，写 $f = \sum_{j=0}^m c_j x^{e_j}$，其中 $0 = e_0 < e_1 < \cdots < e_m$，$c_1, \dots, c_m \ne 0$（$c_0$ 可以为零）。令 $k_j = e_j - e_{j-1} \ge 1$，$f$ 的**稀疏 Horner 形式**（sparse Horner form）是
>
> $$
> f = c_0 + x^{k_1}\Bigl(c_1 + x^{k_2}\bigl(c_2 + \cdots + x^{k_m} c_m\bigr)\Bigr).
> $$
>
>   多元情形按变量次序递归：把 ${\mathbb{Z}}[x_1, \dots, x_n]$ 看作 $C[x_1]$，$C = {\mathbb{Z}}[x_2, \dots, x_n]$，各系数 $c_j$ 再取 Horner 形式。

由系数与指数的唯一性，稀疏 Horner 形式唯一，因此可以作为范式；求值只需 $m$ 次乘法（另加乘方），加法与乘法可以在这种形式上递归实现。例如 $x^4 + 4x^3 + 6x^2 + 3x + 1 = 1 + x\bigl(3 + x(6 + x(4 + x))\bigr)$。Mathlib 4 的 `ring` 使用类似的稀疏表示：表达式化为单项式之和，每个单项式是数字系数（在半环中为自然数，在环中为整数，在除环中为有理数）与原子之幂的乘积，原子与次数按固定次序排列；指数本身可以含变量，所以 $2 \cdot 2^n = 2^{n+1}$ 这类陈述也在其范围内。它在一切交换半环中工作，在域中把原子的逆当作新的原子。

策略程序本身不在可信核心之内，可信的只是内核对最终证明项的检查。把范式计算变成证明有两种架构。**反射**（reflection）：在逻辑内部定义表达式的归纳类型 $\mathrm{Expr}$、求值函数 $\mathrm{eval}_\rho$ 与规范化函数 $\mathrm{norm}$，并一次性证明可靠性定理 $\mathrm{eval}_\rho(e) = \mathrm{eval}_\rho(\mathrm{norm}(e))$；证明 $\mathrm{eval}_\rho(e_1) = \mathrm{eval}_\rho(e_2)$ 时，元程序只需把目标两侧翻译为 $e_1, e_2$，剩下的“$\mathrm{norm}(e_1)$ 与 $\mathrm{norm}(e_2)$ 相同”由内核计算验证。证明项与表达式同阶，代价转移到内核的归约。**产生证明的规范化**（proof-producing normalization）：元程序在元层面做规范化，同时为每一步合并、排序、展开构造引理实例，拼成完整的证明项；Mathlib 4 的 `ring` 属于此类。两种架构的共同点是计算由不可信的程序完成，正确性只依赖内核检查，这是第第 20.3.3 节 小节“不可信搜索、可信检查”模式的最简单情形。

### 20.3.2 `abel`、`noncomm_ring` 与 `group`

由定理 20.24，每个判定恒等式的策略都对应一个自由对象及其范式。

- `abel`（交换加法幺半群与交换加法群）：范式为 $\sum_i n_i \bullet a_i$，原子 $a_i$ 按次序排列，系数 $n_i \in {\mathbb{N}}$ 或 ${\mathbb{Z}}$ 非零，即 ${\mathbb{N}}^{(X)}$ 或 ${\mathbb{Z}}^{(X)}$ 中元素的唯一表示。它适用于一切交换加法群，包括没有乘法的模。
- `noncomm_ring`（环）：先用分配律展开、把乘积右结合，把整数系数化为倍数作用，于是两侧成为若干字（原子的有序乘积）的整系数组合，再把每个字当作新原子交给 `abel`；这正是 ${\mathbb{Z}}\langle X\rangle$ 以字为基的范式。
- `group`（群）：用一组由群公理推出的改写规则（思路与例 20.32 的完备化系统相同）把乘积重新结合、把同一原子的相邻幂合并为整数次幂，指数部分交给 `ring_nf`；对应自由群中的既约字。

#### 例 20.26（同一等式在三个宇宙中的成立情况）

  (1) $(a+b)^2 = a^2 + 2ab + b^2$ 在任意交换环中由 `ring` 证明；在 $M_2(k)$ 中不成立：$a = E_{12}$、$b = E_{21}$ 时 $ab = E_{11} \ne E_{22} = ba$。`noncomm_ring` 能证明的是 $(a+b)^2 = a^2 + ab + ba + b^2$。(2) $(a + b)^2 = a^2 + b^2$ 两侧之差在 ${\mathbb{Z}}[a, b]$ 中为 $2ab \ne 0$，由定理 20.24 它不是交换环恒等式，`ring` 不会证明它；它在一切特征为 $2$ 的交换环中成立，证明需要额外假设 $h : 2 = 0$，可写作 `linear_combination (a * b) * h`。(3) $x^3 = x$ 在 ${\mathbb{F}}_3$ 中对一切元素成立（Fermat 小定理），但在特征 $3$ 的环 ${\mathbb{F}}_3[t]$ 中取 $x = t$ 不成立，所以不能由 $3 = 0$ 推出；它依赖 ${\mathbb{F}}_3$ 只有三个元素，可以用 `decide` 穷举验证。

### 20.3.3 `linear_combination` 与 `polyrith`：理想成员证书

设 $R$ 为交换环，目标为 $a = b$，假设为 $h_i : a_i = b_i$（$1 \le i \le m$），各项都是原子 $x_1, \dots, x_n$ 的多项式表达式。令 $g = a - b$，$f_i = a_i - b_i \in {\mathbb{Z}}[x_1, \dots, x_n]$。

> [!IMPORTANT] 命题 20.27（证书的可靠性与完备性）
> (1) 若存在 $c_1, \dots, c_m \in {\mathbb{Z}}[x_1, \dots, x_n]$ 使 $g = \sum_i c_i f_i$，则在任意交换环中、对满足全部假设的任意取值，目标成立。(2) 反之，若“全部假设蕴含目标”在一切交换环、一切取值下成立，则 $g$ 属于理想 $I = (f_1, \dots, f_m) \subseteq {\mathbb{Z}}[x_1, \dots, x_n]$。把 ${\mathbb{Z}}$ 换成 ${\mathbb{Q}}$、把“交换环”换成“交换 ${\mathbb{Q}}$-代数”，结论同样成立。

**证明.** (1) 对取值 $\rho$ 作用求值同态 $\bar\rho$：$\bar\rho(g) = \sum_i \bar\rho(c_i)\bar\rho(f_i) = 0$。(2) 取 $R = {\mathbb{Z}}[x_1, \dots, x_n]/I$，$\rho(x_j) = x_j + I$。全部假设在此成立，因为 $\bar\rho(f_i) = f_i + I = 0$；于是目标成立，即 $g + I = 0$，$g \in I$。${\mathbb{Q}}$ 的情形相同。 $\blacksquare$

`linear_combination e` 是 (1) 的直接实现：`e` 是由假设构成的组合，如 `(x + y + 2) * h1 - 2 * h2`；策略据此得到等式 $\sum c_i a_i = \sum c_i b_i$，把目标化为 $a - b - (\sum c_i a_i - \sum c_i b_i) = 0$，再交给 `ring1` 判定。由 (2)，凡在一切交换环中有效的这类推理都有证书，困难只在于找出系数 $c_i$。这是理想成员问题：计算 $I$ 的 Gröbner 基并记录余因子，$g$ 的约化余式为零当且仅当 $g \in I$，此时余因子给出 $c_i$（第 19 章）。Gröbner 基通常在 ${\mathbb{Q}}[x_1, \dots, x_n]$ 上计算，所得余因子可能含分母；这样的证书适用于交换 ${\mathbb{Q}}$-代数（例如特征 $0$ 的域），在一般交换环中则需要整系数的证书。`polyrith` 把这一计算交给外部计算机代数系统，返回一行 `linear_combination` 调用，再由内核检查，外部系统不需要被信任。若余式非零，则不存在证书，而由 (2) 的 ${\mathbb{Q}}$ 版本，该推理在某个交换 ${\mathbb{Q}}$-代数中失效。

#### 例 20.28（直接除法不足以判定成员）

  由 $h_1 : x + y = 2$ 与 $h_2 : xy = 1$ 推出 $x^2 + y^2 = 2$，证书为 $x^2 + y^2 - 2 = (x + y + 2)(x + y - 2) - 2(xy - 1)$。若在字典序 $x > y$ 下直接用 $f_1 = x + y - 2$、$f_2 = xy - 1$ 作多元除法，余式为 $2y^2 - 4y + 2 \ne 0$，因为 $\{f_1, f_2\}$ 不是 Gröbner 基；其 Gröbner 基为 $\{x + y - 2,\ (y - 1)^2\}$，对它约化余式为零（第 20.4 节的脚本）。同一理想也说明了理想成员与根式成员的差别：$(y-1)^2 = y f_1 - f_2 \in I$，但 $y - 1 \notin I$。事实上在 ${\mathbb{Q}}[\varepsilon]/(\varepsilon^2)$ 中取 $x = 1 - \varepsilon$、$y = 1 + \varepsilon$，两个假设成立而 $y \ne 1$。在整环中可由 $(y-1)^2 = 0$ 推出 $y = 1$，Mathlib 中写作 `linear_combination (exp := 2) y * h1 - h2`：它检查目标两侧之差的平方减去组合为零，并要求环无零因子。

> [!WARNING] 理想成员、根式成员与实数推理
> 由 $h : x^2 = 0$ 推出 $x = 0$ 在一切整环中成立，却没有 `linear_combination` 证书：$x \notin (x^2) \subseteq {\mathbb{Z}}[x]$，由命题 20.27(2) 必有交换环使之失效，例如 ${\mathbb{Z}}/4$ 中的 $x = 2$。度量这种失效的是幂零根 $\operatorname{nil}(R)$；在无零因子的环中改用指数选项检查根式成员即可。更进一步，在 ${\mathbb{R}}$ 上 $x^2 + y^2 = 0$ 蕴含 $x = 0$，但 $x$ 甚至不属于 ${\mathbb{R}}[x, y]$ 中 $(x^2 + y^2)$ 的根式：若 $x^N = c\,(x^2 + y^2)$，在 $(x, y) = (i, 1)$ 处求值得 $i^N = 0$，矛盾。这类推理依赖实数的序，相应的证书是平方和形式的 Positivstellensatz 证书（第 8 章实闭域），对应 Mathlib 的 `nlinarith` 与 `positivity`，而不是理想成员。

### 20.3.4 `field_simp`、`norm_num`、`decide` 与 `simp`

`field_simp` 在域中利用分母非零的假设通分并消去分母：$a/b + c/d = (ad + bc)/(bd)$，$a/b = c/d \iff ad = cb$（$b, d \ne 0$），把目标化为多项式等式后交给 `ring`。`norm_num` 对含数字的封闭表达式求值：有理数以分子、分母表示，每一步运算都生成相应的等式证明，所以 $\tfrac23 + \tfrac16 = \tfrac56$ 与有序域中数字之间的比较都可以自动证明；它的扩展还能判定 $97$ 是素数之类的陈述。

> [!NOTE] 定义 20.29（可判定命题）
> `Decidable p` 是以命题 $p$ 为参数的归纳类型，构造子为 `isTrue`（携带 $p$ 的证明）与 `isFalse`（携带 $\lnot p$ 的证明）；由实例可以算出布尔值 `decide p`，并有定理：`decide p = true` 蕴含 $p$。

策略 `decide` 合成 `Decidable p` 的实例，以“`decide p` 定义相等于 `true`”为证明，由内核归约验证。等号可判定的类型上的等式、有限类型上的量词、自然数上的有界量词以及自然数与整数的算术都有可判定实例，所以有限结构的公理可以穷举验证：$n$ 元乘法表的结合律有 $n^3$ 个情形。该方法要求实例在内核中能有效归约；变体 `native_decide` 用编译后的代码求值，速度更快，但把编译器加入了可信基础。

`simp` 是条件项重写系统：标记为简化引理的等式 $l = r$ 自左向右使用，带前提的引理在前提能被递归化简为真时使用，重写按同余深入子项，直到没有规则适用。为讨论其性质，需要抽象重写的基本概念。

> [!NOTE] 定义 20.30（抽象重写系统）
> 设 $\to$ 为集合 $T$ 上的二元关系，$\to^*$ 为其自反传递闭包。不能再重写的元素称为（$\to$ 的）范式。若不存在无穷链 $t_0 \to t_1 \to \cdots$，称 $\to$ **终止**（terminating）；若 $t \to^* u$、$t \to^* v$ 蕴含存在 $w$ 使 $u \to^* w$、$v \to^* w$（称 $u, v$ **可汇合**，joinable），称 $\to$ **合流**（confluent）；若只对一步重写 $t \to u$、$t \to v$ 要求 $u, v$ 可汇合，称为**局部合流**（locally confluent）。

> [!IMPORTANT] 定理 20.31（Newman 引理）
> 终止且局部合流的重写关系是合流的。因此每个元素有唯一的范式 $\mathrm{nf}(t)$，且 $t$ 与 $u$ 在 $\to$ 生成的等价关系下等价当且仅当 $\mathrm{nf}(t) = \mathrm{nf}(u)$。

**证明.** 终止性允许对 $\to$ 作良基归纳：若由“性质 $P$ 在 $t$ 的一切一步后继上成立”可推出 $P(t)$，则 $P$ 处处成立。取 $P(t)$：凡 $t \to^* u$、$t \to^* v$，$u$ 与 $v$ 可汇合。若 $u = t$ 或 $v = t$，结论直接成立。否则 $t \to u_1 \to^* u$，$t \to v_1 \to^* v$。由局部合流，有 $w$ 使 $u_1 \to^* w$、$v_1 \to^* w$。对 $u_1$ 用归纳假设，$u$ 与 $w$ 汇合于某个 $w'$；于是 $v_1 \to^* w \to^* w'$ 且 $v_1 \to^* v$，对 $v_1$ 用归纳假设，$w'$ 与 $v$ 汇合于某个 $w''$。从而 $u \to^* w' \to^* w''$，$v \to^* w''$。

  由终止性每个元素至少有一个范式；若 $t$ 有两个范式，由合流性它们可汇合，而范式不能再重写，故二者相同。若 $t$ 与 $u$ 由一串正向或反向的一步重写相连，对链长归纳并用合流性，可得 $t$ 与 $u$ 可汇合，从而范式相同；反之显然。 $\blacksquare$

对项重写系统，局部合流可以有限地检查：只需考察两条规则左侧在非变量位置重叠时产生的**临界对**（critical pair），全部临界对可汇合即局部合流（临界对引理）。若某个临界对不可汇合，可先把它的两侧化为范式，再按选定的项序把它定向为新规则加入系统，重复这一过程直到全部临界对可汇合；这称为 Knuth–Bendix 完备化。

#### 例 20.32（群公理的完备化）

  把群公理定向为 $1 \cdot x \to x$、$x^{-1} \cdot x \to 1$、$(x \cdot y)\cdot z \to x \cdot (y \cdot z)$。项 $(x^{-1} \cdot x)\cdot z$ 可以先用第二条规则化为 $1 \cdot z$ 再化为 $z$，也可以先用结合律化为 $x^{-1}\cdot(x \cdot z)$，后者已是范式，所以系统不合流。完备化依次加入规则
  
$$
\begin{gathered}
      x^{-1}(xz) \to z,\quad x \cdot 1 \to x,\quad 1^{-1} \to 1,\quad (x^{-1})^{-1} \to x,\\
      x\,x^{-1} \to 1,\quad x(x^{-1}z) \to z,\quad (xy)^{-1} \to y^{-1}x^{-1},
    \end{gathered}
$$

  得到终止且合流的十条规则系统，其范式恰是自由群中的既约字（习题 20.5）。新增规则正是群论最初的几条推论：右单位律、右逆律、逆的逆与乘积的逆。第 20.4 节在 Lean 中把右单位律取作幺半群公理，再从左逆律推出右逆律、逆的逆与乘积的逆，这条定理链就是其中几条规则的推导。

Lean 的 `simp` 不自动保证终止或合流，Mathlib 用约定来近似维持这两条性质：(i) 简化引理应使项在某种意义下变小，交换律之类的规则不作为普通简化引理；(ii) 若规则两侧只差变量的置换（如交换律），`simp` 把它作为有序重写使用，仅当结果在固定的项序下更小时才改写，从而在结合交换运算下得到确定的排列；(iii) 每条简化引理的左侧应已是其余简化引理下的范式，Mathlib 的检查工具逐条验证这一点，这是临界对检查的实用近似。交换律无法定向为终止的规则，环公理也不能直接构成可用的完备重写系统，所以代数恒等式应交给 `ring`、`abel` 等基于自由对象范式的策略，`simp` 适合做结构性的展开与清理。

## 20.4 形式化镜像

### 20.4.1 核心语言中的层级与定理链

——

#### 数值与代码镜像：Lean 4 核心语言：自建幺半群、群、环的类与定理链

下面的文件只使用 Lean 4 核心语言，不导入 Mathlib。乘法、加法与负号记号来自核心库的 `Mul`、`Add`、`Neg` 类。文件依次定义 `MyMonoid`、`MyGroup`、`MyRing`，证明单位元唯一、左逆等于右逆、右逆律（命题 20.6）、逆元唯一、逆的逆、乘积的逆，以及环中的消去律、$0 \cdot a = 0$、$a \cdot 0 = 0$、$(-a)b = -(ab)$、$(-a)(-b) = ab$；然后在 `Bool` 上以异或构造二元群，在两元素类型上构造 ${\mathbb{F}}_2$ 的环结构，用穷举 `cases` 与 `decide` 验证；最后给出遗忘继承的最小例子。

```lean
class MyMonoid (M : Type) extends Mul M where
  one : M
  mul_assoc : forall a b c : M, a * b * c = a * (b * c)
  one_mul : forall a : M, one * a = a
  mul_one : forall a : M, a * one = a

-- 群只要求左逆元，右逆元作为定理推出
class MyGroup (G : Type) extends MyMonoid G where
  inv : G -> G
  inv_mul : forall a : G, inv a * a = one

namespace MyMonoid
variable {M : Type} [MyMonoid M]

-- 左单位元必等于 one
theorem one_unique (e : M) (h : forall a : M, e * a = a) :
    e = one :=
  calc e = e * one := (mul_one e).symm
    _ = one := h one

-- 左逆元等于右逆元
theorem left_inv_eq_right_inv {a b c : M}
    (hba : b * a = one) (hac : a * c = one) : b = c :=
  calc b = b * one := (mul_one b).symm
    _ = b * (a * c) := by rw [hac]
    _ = b * a * c := (mul_assoc b a c).symm
    _ = one * c := by rw [hba]
    _ = c := one_mul c
end MyMonoid

namespace MyGroup
variable {G : Type} [MyGroup G]
open MyMonoid (one mul_assoc one_mul)

-- 右逆律：先证 a * inv a 是幂等元
theorem mul_inv (a : G) : a * inv a = one := by
  have hb : a * inv a * (a * inv a) = a * inv a := by
    rw [mul_assoc a (inv a) (a * inv a),
      <- mul_assoc (inv a) a (inv a), inv_mul a, one_mul (inv a)]
  calc a * inv a = one * (a * inv a) := (one_mul _).symm
    _ = inv (a * inv a) * (a * inv a) * (a * inv a) := by
        rw [inv_mul (a * inv a)]
    _ = inv (a * inv a) * (a * inv a * (a * inv a)) :=
        mul_assoc _ _ _
    _ = inv (a * inv a) * (a * inv a) := by rw [hb]
    _ = one := inv_mul (a * inv a)

-- 逆元唯一；逆的逆
theorem inv_unique {a b : G} (h : a * b = one) : inv a = b :=
  MyMonoid.left_inv_eq_right_inv (inv_mul a) h
theorem inv_inv (a : G) : inv (inv a) = a := inv_unique (inv_mul a)

-- 乘积的逆等于逆的反序乘积
theorem mul_inv_rev (a b : G) : inv (a * b) = inv b * inv a := by
  apply inv_unique
  rw [mul_assoc a b, <- mul_assoc b (inv b), mul_inv b,
    one_mul (inv a), mul_inv a]
end MyGroup

-- 具体实例：Bool 上的异或构成二元群
def myXor : Bool -> Bool -> Bool
  | false, q => q
  | true, q => !q

instance : MyGroup Bool where
  mul := myXor
  one := false
  inv := fun p => p
  mul_assoc := by
    intro p q r; cases p <;> cases q <;> cases r <;> rfl
  one_mul := by intro p; cases p <;> rfl
  mul_one := by intro p; cases p <;> rfl
  inv_mul := by intro p; cases p <;> rfl

theorem bool_sq (p : Bool) : p * p = MyMonoid.one := by
  cases p <;> rfl
example (p q : Bool) :
    MyGroup.inv (p * q) = MyGroup.inv q * MyGroup.inv p :=
  MyGroup.mul_inv_rev p q
example : true * (false * true) = (false : Bool) := by decide

class MyRing (R : Type) extends Add R, Mul R, Neg R where
  zero : R
  one : R
  add_assoc : forall a b c : R, a + b + c = a + (b + c)
  add_comm : forall a b : R, a + b = b + a
  zero_add : forall a : R, zero + a = a
  neg_add : forall a : R, -a + a = zero
  mul_assoc : forall a b c : R, a * b * c = a * (b * c)
  one_mul : forall a : R, one * a = a
  mul_one : forall a : R, a * one = a
  left_distrib : forall a b c : R, a * (b + c) = a * b + a * c
  right_distrib : forall a b c : R, (a + b) * c = a * c + b * c

namespace MyRing
variable {R : Type} [MyRing R]

theorem add_zero (a : R) : a + zero = a :=
  (add_comm a zero).trans (zero_add a)
theorem add_neg (a : R) : a + -a = zero :=
  (add_comm a (-a)).trans (neg_add a)

-- 加法消去律
theorem add_left_cancel {a b c : R} (h : a + b = a + c) : b = c :=
  calc b = -a + a + b := by rw [neg_add a, zero_add b]
    _ = -a + (a + c) := by rw [add_assoc, h]
    _ = c := by rw [<- add_assoc, neg_add a, zero_add c]
theorem add_right_cancel {a b c : R} (h : b + a = c + a) : b = c :=
  add_left_cancel ((add_comm a b).trans (h.trans (add_comm c a)))

-- 零乘任何元素得零
theorem zero_mul (a : R) : zero * a = zero := by
  apply add_left_cancel (a := zero * a)
  rw [<- right_distrib, zero_add zero, add_zero]
theorem mul_zero (a : R) : a * zero = zero := by
  apply add_left_cancel (a := a * zero)
  rw [<- left_distrib, zero_add zero, add_zero]

-- 负元与乘法；负负得正
theorem neg_mul (a b : R) : -a * b = -(a * b) := by
  apply add_right_cancel (a := a * b)
  rw [<- right_distrib, neg_add, neg_add, zero_mul]
theorem mul_neg (a b : R) : a * -b = -(a * b) := by
  apply add_right_cancel (a := a * b)
  rw [<- left_distrib, neg_add, neg_add, mul_zero]
theorem neg_neg (a : R) : -(-a) = a :=
  add_right_cancel ((neg_add (-a)).trans (add_neg a).symm)
theorem neg_mul_neg (a b : R) : -a * -b = a * b := by
  rw [neg_mul, mul_neg, neg_neg]
end MyRing

-- 两元素类型上的二元域
inductive F2 where
  | o
  | i
  deriving DecidableEq

def F2.add : F2 -> F2 -> F2
  | F2.o, q => q
  | F2.i, F2.o => F2.i
  | F2.i, F2.i => F2.o

def F2.mul : F2 -> F2 -> F2
  | F2.o, _ => F2.o
  | F2.i, q => q

instance : MyRing F2 where
  add := F2.add
  mul := F2.mul
  neg := fun p => p
  zero := F2.o
  one := F2.i
  add_assoc := by
    intro a b c; cases a <;> cases b <;> cases c <;> rfl
  add_comm := by intro a b; cases a <;> cases b <;> rfl
  zero_add := by intro a; cases a <;> rfl
  neg_add := by intro a; cases a <;> rfl
  mul_assoc := by
    intro a b c; cases a <;> cases b <;> cases c <;> rfl
  one_mul := by intro a; cases a <;> rfl
  mul_one := by intro a; cases a <;> rfl
  left_distrib := by
    intro a b c; cases a <;> cases b <;> cases c <;> rfl
  right_distrib := by
    intro a b c; cases a <;> cases b <;> cases c <;> rfl

-- 特征 2 中的 Frobenius 恒等式
theorem f2_frob (a b : F2) : (a + b) * (a + b) = a * a + b * b := by
  cases a <;> cases b <;> rfl
example (a b : F2) : -a * -b = a * b := MyRing.neg_mul_neg a b
example : (F2.i + F2.i) * F2.i = (MyRing.zero : F2) := by decide

-- 遗忘继承的最小例子：倍数作为带默认值的字段
def nsmulRec' {M : Type} [Add M] (z : M) : Nat -> M -> M
  | 0, _ => z
  | n + 1, a => nsmulRec' z n a + a

class AddMonoid' (M : Type) extends Add M where
  zero : M
  nsmul : Nat -> M -> M := nsmulRec' zero
  nsmul_zero : forall a : M, nsmul 0 a = zero := by intros; rfl
  nsmul_succ : forall (n : Nat) (a : M),
    nsmul (n + 1) a = nsmul n a + a := by intros; rfl

-- 自然数实例用乘法覆盖默认值，并证明两条命题字段
instance : AddMonoid' Nat where
  add := Nat.add
  zero := 0
  nsmul := fun n m => n * m
  nsmul_zero := Nat.zero_mul
  nsmul_succ := Nat.succ_mul

-- 两种作用定义相等，故 rfl 成立；若保留默认值，此处失败
example (n m : Nat) : AddMonoid'.nsmul n m = n * m := rfl
```

  **代码说明**：`MyGroup` 只含左逆公理 `inv_mul`，定理 `mul_inv` 按命题 20.6 的路线先证 $b = a\,a^{-1}$ 满足 $bb = b$，再由 $b = (b^{-1}b)b = b^{-1}(bb) = b^{-1}b = 1$ 得到右逆律；`inv_unique` 归结为幺半群中的“左逆等于右逆”，`mul_inv_rev` 用 `apply inv_unique` 把目标化为 $(ab)(b^{-1}a^{-1}) = 1$，再逐条改写。右逆律、逆的逆与乘积的逆三条定理正是例 20.32 中完备化新增的规则 $x\,x^{-1} \to 1$、$(x^{-1})^{-1} \to x$ 与 $(xy)^{-1} \to y^{-1}x^{-1}$。`MyRing` 没有扩展 `MyGroup`，因为 `MyGroup` 的运算记号固定为乘法，加法部分的消去律只好重新证明一遍；Mathlib 用 `to_additive` 由乘法版本自动生成加法版本，避免了这种重复。环中各定理都是“两边同加一项后消去”：如 $0 \cdot a + 0 \cdot a = (0 + 0)a = 0 \cdot a + 0$ 给出 $0 \cdot a = 0$，$(-a)b + ab = (-a + a)b = 0 = -(ab) + ab$ 给出 $(-a)b = -(ab)$。`Bool` 与 `F2` 上的公理以穷举 `cases` 验证，封闭陈述用 `decide` 判定；一般定理 `MyGroup.mul_inv_rev` 与 `MyRing.neg_mul_neg` 无需新证明就适用于具体实例。`f2_frob` 在 `F2` 中成立，却不是交换环恒等式（例 20.26）。最后一段中，`AddMonoid'` 把倍数作为带默认值的字段；自然数实例把它覆盖为乘法并证明两条递推式，于是 `rfl` 能证明含变量的等式 $\mathrm{nsmul}\,n\,m = n * m$，这正是例 20.14 中坏菱形的修复方式。

——

### 20.4.2 Mathlib 中的实例推断与代数策略

——

#### 数值与代码镜像：Lean 4 与 Mathlib：实例推断、菱形检查与代数策略

第二个文件导入 Mathlib，按本章顺序给出实例推断、菱形检查、截断运算与各类策略的最小例子。

```lean
import Mathlib

-- 实例推断：域上多项式环是整环与主理想环，方阵构成环
example (K : Type) [Field K] : IsDomain (Polynomial K) :=
  inferInstance
example (K : Type) [Field K] :
    IsPrincipalIdealRing (Polynomial K) := inferInstance
example (K : Type) [Field K] (n : Nat) :
    Ring (Matrix (Fin n) (Fin n) K) := inferInstance
example : CommRing (Prod Rat Rat) := inferInstance

-- 菱形已按遗忘继承修复：两条路径的标量乘法都是乘法
example (m n : Nat) : HSMul.hSMul m n = m * n := rfl
example (m n : Int) : HSMul.hSMul m n = m * n := rfl

-- 截断减法与除以零的约定
example : ((2 - 3 : Nat) : Int) = 0 := by decide
example (x : Rat) : x / 0 = 0 := div_zero x

-- 自由对象中的范式判定
example {R : Type} [CommRing R] (a b c : R) :
    (a + b + c) ^ 3 = a ^ 3 + b ^ 3 + c ^ 3 +
      3 * (a + b) * (b + c) * (c + a) := by ring
example {A : Type} [AddCommGroup A] (x y z : A) :
    (x + y) - (z - x) + z = x + x + y := by abel
example {R : Type} [Ring R] (a b : R) :
    (a + b) * (a - b) = a * a - a * b + b * a - b * b := by
  noncomm_ring

-- 理想成员证书；第三例在整环中检查根式成员
example {R : Type} [CommRing R] (x y : R)
    (h1 : x + y = 2) (h2 : x * y = 1) : x ^ 2 + y ^ 2 = 2 := by
  linear_combination (x + y + 2) * h1 - 2 * h2
example {R : Type} [CommRing R] (a b : R) (h : (2 : R) = 0) :
    (a + b) ^ 2 = a ^ 2 + b ^ 2 := by
  linear_combination (a * b) * h
example {R : Type} [CommRing R] [IsDomain R] (x y : R)
    (h1 : x + y = 2) (h2 : x * y = 1) : y = 1 := by
  linear_combination (exp := 2) y * h1 - h2

-- 数值计算与有限判定
example : (2 : Rat) / 3 + 1 / 6 = 5 / 6 := by norm_num
example : Nat.Prime 97 := by norm_num
example : (3 : ZMod 7) * 5 = 1 := by decide
```

  **代码说明**：前四个 `example` 全由 `inferInstance` 完成，即由实例搜索构造出所需结构；主理想环实例来自“Euclid 整环是主理想环”的一般实例。${\mathbb{Q}} \times {\mathbb{Q}}$ 有交换环实例而没有域实例，与推论 20.12 一致。两个 `rfl` 断言自然数与整数上的标量乘法与乘法定义相等：Mathlib 在 ${\mathbb{N}}$ 与 ${\mathbb{Z}}$ 的实例中把 `nsmul`、`zsmul` 取为乘法，故无论搜索沿哪条路径得到 `SMul` 实例，结果都展开为乘法。截断减法一例中，$2 - 3$ 先在 ${\mathbb{N}}$ 中算得 $0$ 再转换为整数。`ring` 一例是 $(a+b+c)^3$ 的展开恒等式，`abel` 一例中两侧的范式都是 $2x + y$，`noncomm_ring` 一例保留了 $-ab + ba$ 而不合并。三个 `linear_combination` 依次对应例 20.28 的证书、例 20.26 中特征 $2$ 的情形与根式成员：第三例检查 $(y - 1)^2 - \bigl(y(x + y) - xy - (2y - 1)\bigr) = 0$，再用无零因子从 $(y-1)^2 = 0$ 推出 $y = 1$。最后三行分别由有理数算术、素数判定扩展与有限环 ${\mathbb{Z}}/7$ 中的计算完成。

——

### 20.4.3 SymPy：多项式范式与理想成员证书

——

#### 数值与代码镜像：Python / SymPy：范式判定、Gröbner 约化与有限结构穷举

脚本做四件事。(1) 把多项式展开为“指数元组 $\mapsto$ 系数”的字典，以此为范式判定恒等式，并给出 Horner 形式；同时检查 $(a + b)^2 - a^2 - b^2$ 的范式，以及它在系数模 $2$ 时为零。(2) 检查例 20.28 的证书，对比用原生成元直接除法与用 Gröbner 基约化的余式。(3) 比较理想成员与根式成员：$x$ 与 $x^2$ 对 $(x^2)$ 的余式，${\mathbb{Z}}/4$ 中的幂零元，以及 $x$、$x^2$ 对 $(x^2 + y^2)$ 的余式。(4) 穷举验证二元域的公理与 Frobenius 恒等式，对应 Lean 中 `cases` 与 `decide` 的作用。

```python
from itertools import product
from sympy import symbols, expand, Poly, horner, groebner, reduced

a, b, c, x, y = symbols("a b c x y")

# 1. 以展开后的系数表为范式判定多项式恒等式
def nf(e, gens):
    return Poly(expand(e), *gens).as_dict()

lhs = (a + b + c)**3
rhs = a**3 + b**3 + c**3 + 3*(a + b)*(b + c)*(c + a)
print("cube identity:", nf(lhs - rhs, (a, b, c)) == {})
d = (a + b)**2 - a**2 - b**2
print("(a+b)^2 - a^2 - b^2 ->", nf(d, (a, b)))
print("same mod 2:", Poly(d, a, b, modulus=2).is_zero)
print("Horner:", horner(expand((x + 1)**4 - x)))

# 2. 线性组合证书的检查，以及 Groebner 基上的约化
g = x**2 + y**2 - 2
h1, h2 = x + y - 2, x*y - 1
cert = (x + y + 2)*h1 - 2*h2
print("certificate check:", expand(g - cert) == 0)
q, r = reduced(g, [h1, h2], x, y, order="lex")
print("naive division remainder:", r)
G = groebner([h1, h2], x, y, order="lex")
print("Groebner basis:", list(G.exprs))
print("remainder mod G:", G.reduce(g)[1])

# 3. 理想成员与根式成员的区别
Gx = groebner([x**2], x)
print("x mod (x^2):", Gx.reduce(x)[1],
      "| x^2 mod (x^2):", Gx.reduce(x**2)[1])
print("nilpotents in Z/4:", [t for t in range(4) if t*t % 4 == 0])
Gs = groebner([x**2 + y**2], x, y, order="lex")
print("x mod (x^2+y^2):", Gs.reduce(x)[1],
      "| x^2 mod (x^2+y^2):", Gs.reduce(x**2)[1])

# 4. 二元域公理的穷举检查，对应 Lean 中的 decide
B = [False, True]
add = lambda p, s: p != s
mul = lambda p, s: p and s
assoc = all(add(add(p, s), t) == add(p, add(s, t))
            for p, s, t in product(B, repeat=3))
inv = all(add(p, p) is False for p in B)
dist = all(mul(p, add(s, t)) == add(mul(p, s), mul(p, t))
           for p, s, t in product(B, repeat=3))
frob = all(mul(add(p, s), add(p, s)) == add(mul(p, p), mul(s, s))
           for p, s in product(B, repeat=2))
print("F2: assoc", assoc, "| p+p=0", inv, "| distrib", dist,
      "| Frobenius", frob)
```

  **运行结果**：第一行输出 `cube identity: True`，即 $(a+b+c)^3 = a^3 + b^3 + c^3 + 3(a+b)(b+c)(c+a)$ 两侧范式相同；$(a+b)^2 - a^2 - b^2$ 的范式为 `{(1, 1): 2}`，即 $2ab$，非零，而系数模 $2$ 后为零（`same mod 2: True`），与例 20.26(2) 一致。$(x+1)^4 - x$ 的 Horner 形式打印为 `x*(x*(x*(x + 4) + 6) + 3) + 1`。证书检查输出 `True`；用原生成元直接除法的余式为 `2*y**2 - 4*y + 2`，Gröbner 基为 `[x + y - 2, y**2 - 2*y + 1]`，对它约化的余式为 `0`。$x$ 对 $(x^2)$ 的余式为 `x`，$x^2$ 的余式为 `0`；${\mathbb{Z}}/4$ 中平方为零的元素是 `[0, 2]`；$x$ 与 $x^2$ 对 $(x^2 + y^2)$ 的余式分别为 `x` 与 `-y**2`，都不为零。最后一行四项检查都输出 `True`。

——

> [!NOTE] 分类不变量账本与跨章贯通
> - **完全不变量**：簇的语言中的项，在“于全体模型中恒等”这一等价关系下由其在自由代数中的像完全分类（定理 20.24）：交换环看 ${\mathbb{Z}}[x_1, \dots, x_n]$ 中的范式，阿贝尔群看 ${\mathbb{Z}}^{(X)}$ 中的系数向量，环看 ${\mathbb{Z}}\langle X\rangle$ 中的字展开，群看自由群中的既约字。交换环中“有限个等式假设蕴含等式结论”在一切交换环中有效，当且仅当相应的理想成员关系 $g \in (f_1, \dots, f_m)$ 成立（命题 20.27），判据是 Gröbner 基约化余式为零。终止且局部合流的重写系统中，等价类由范式分类（Newman 引理）。
> - **形式化层面的不变量**：实例菱形是否无害由定义相等而非命题相等判定。命题型类的实例唯一（命题 20.2），${\mathbb{Z}}$-模与 ${\mathbb{N}}$-半模结构唯一（命题 20.16），${\mathbb{Q}}$-代数结构至多一个（习题 20.3）；这些唯一性保证遗忘继承修复后的菱形在数学上没有歧义。
> - **障碍的度量**：不属于理想的推理，其失效由幂零元（根式成员）或实数的序（平方和证书，第 8 章）度量；不能用等式公理化的类（域、整环）由 Birkhoff HSP 定理识别，体现为积上没有相应实例。
> - **跨章与跨卷**：Curry–Howard 对应与依赖类型的语义见卷一·第 9、16 章；Lawvere 理论、算畴与簇见卷一·第 14 章；Lean 的等式证明唯一性与同伦类型论中路径的对照见卷一·第 18 章；Gröbner 基与多元除法见第 19 章；判定过程、SMT 求解与实闭域判定见卷五·第 10 章。本卷前面各章中导入 Mathlib 的 Lean 镜像都使用本章描述的类层级，例如线性映射与张量积（第 1 章）、Sylow 定理（第 2 章）、投射模（第 5 章）、中间域格（第 7 章）与局部化（第 9 章）；另一些章（如第 14 章的 ${\mathfrak{sl}}_2$ 结构常数）在核心语言中自建最小结构，做法与第 20.4 节相同。

## 本章习题

1. **20.1** **[基础]** 
    (a) 设 $S$ 为半群，$e \in S$ 满足 $ea = a$ 对一切 $a$ 成立，且对每个 $a$ 有 $b$ 使 $ba = e$。证明 $S$ 是以 $e$ 为单位元的群：先仿照命题 20.6 证明 $ab = e$，再证 $ae = a$。(b) 在至少有两个元素的集合 $S$ 上定义 $ab = b$。验证 $S$ 是半群，任一元素 $e$ 都满足 $ea = a$，且对每个 $a$ 有 $b$ 使 $ab = e$，但 $S$ 不是群。由此说明：若只假设左单位律，逆元公理必须取左逆而不能取右逆。
2. **20.2** **[基础]** 
    (a) 在 ${\mathbb{N}}$ 上定义 $\mathrm{nsmulRec}\,0\,m = 0$，$\mathrm{nsmulRec}\,(n+1)\,m = \mathrm{nsmulRec}\,n\,m + m$。用归纳法证明 $\mathrm{nsmulRec}\,n\,m = nm$，并说明为什么对 $n = 3$、$m = 5$ 两边定义相等，而对变量 $n, m$ 则不然（例 20.14）。(b) 若环 $R$ 中 $x^2 = x$ 对一切 $x$ 成立，称 $R$ 为 Boolean 环。证明 Boolean 环满足 $2x = 0$ 且是交换环。再求 $(x + y)^2 - x^2 - y^2$ 在 ${\mathbb{Z}}[x, y]$ 中的范式，说明 $(x+y)^2 = x^2 + y^2$ 虽在每个 Boolean 环中成立，却不能由 `ring` 在一般交换环中证明。
3. **20.3** **[进阶]** 
    (a) 设 $A$ 为环。证明 $A$ 上至多有一个 ${\mathbb{Q}}$-代数结构，且它存在当且仅当每个非零整数在 $A$ 中可逆。（提示：环同态 ${\mathbb{Q}} \to A$ 在 ${\mathbb{Z}}$ 上被唯一确定，可逆的中心元素之逆仍在中心。）(b) 证明每个环 $A$ 上恰有一个 ${\mathbb{Z}}$-代数结构，并验证其标量乘法与命题 20.16 中的 ${\mathbb{Z}}$-模结构一致。(c) 设 $A$ 为交换环 $R$ 上的代数，${\mathbb{Z}}$ 经倍数作用于 $R$ 与 $A$。直接证明 $(n \bullet r) \bullet a = n \bullet (r \bullet a)$ 对一切 $n \in {\mathbb{Z}}$、$r \in R$、$a \in A$ 成立，并用命题 20.21 重新解释这一结论。
4. **20.4** **[进阶]** 
    (a) 设 $R$ 为交换环，$h : a + b + c = 0$。写出 `linear_combination` 的证书以证明 $a^3 + b^3 + c^3 = 3abc$，并说明在 ${\mathbb{Z}}[a, b, c]$ 中余因子是唯一的。(b) 证明在 ${\mathbb{R}}$ 上由 $x^2 + y^2 = 0$ 可推出 $x = 0$，但对任何 $N \ge 1$ 都有 $x^N \notin (x^2 + y^2) \subseteq {\mathbb{R}}[x, y]$；由此说明这一推理在任何指数下都没有 `linear_combination` 证书（系数允许取任意实数也是如此）。(c) 在 ${\mathbb{Z}}/4$ 与 ${\mathbb{Q}}[\varepsilon]/(\varepsilon^2)$ 中各给出一个满足 $x^2 = 0$ 而 $x \ne 0$ 的元素，并指出命题 20.27(2) 的证明中所构造的“反例环” ${\mathbb{Z}}[x]/(x^2)$ 与它们的关系。
5. **20.5** **[挑战]** 
    （群的完备重写系统）考虑由字母集 $X$、常数 $1$、二元运算 $\cdot$ 与一元运算 ${}^{-1}$ 构成的项，以及例 20.32 中的十条规则。(a) 验证十条规则都是群中的恒等式，并说明仅由三条原始规则构成的系统中，临界对 $\langle z,\ x^{-1}(xz)\rangle$ 不可汇合。(b) 对每个项 $t$ 递归地定义整数 $w(t)$：$w(a) = 2$（$a \in X$），$w(1) = 2$，$w(u \cdot v) = 2w(u) + w(v)$，$w(u^{-1}) = 2^{w(u)}$。证明 $w(t) \ge 2$，每条规则左侧的 $w$ 值都严格大于右侧（对规则中变量的一切取值），且 $w$ 关于每个参数严格单调，从而重写系统终止。(c) 证明不可再重写的项恰为 $1$ 与右结合的乘积 $a_1^{\epsilon_1}\bigl(a_2^{\epsilon_2}(\cdots a_k^{\epsilon_k})\bigr)$，其中 $a_j \in X$，$\epsilon_j = \pm 1$，且相邻两个因子不互逆。(d) 利用自由群中不同的既约字代表不同元素（第 2 章），证明每个项的范式唯一，从而系统合流，并由此给出判定群恒等式的算法。
6. **20.6** **[编程]** 
    编写 Python 脚本（可用 SymPy 的 `groebner` 与 `reduced`，但范式部分须自行实现）。(a) 把由 $+$、$-$、$\times$ 与非负整数幂构成的表达式树规范化为“单项式指数元组 $\mapsto$ 整系数”的字典，并据此验证 Euler 四平方恒等式 $(a_1^2 + a_2^2 + a_3^2 + a_4^2)(b_1^2 + b_2^2 + b_3^2 + b_4^2) = c_1^2 + c_2^2 + c_3^2 + c_4^2$，其中 $c_1 = a_1b_1 - a_2b_2 - a_3b_3 - a_4b_4$，$c_2 = a_1b_2 + a_2b_1 + a_3b_4 - a_4b_3$，$c_3 = a_1b_3 - a_2b_4 + a_3b_1 + a_4b_2$，$c_4 = a_1b_4 + a_2b_3 - a_3b_2 + a_4b_1$。(b) 实现 `linear_combination` 的检查器：输入目标、假设与系数，判定“目标之差减去组合”的范式是否为零，并用它检查习题 20.4(a) 的证书。(c) 对理想 $I = (x^2 - y,\ xy - 1) \subseteq {\mathbb{Q}}[x, y]$，用 Gröbner 基判定 $y^3 - 1$ 与 $x - 1$ 是否属于 $I$；属于时求出用原生成元表示的余因子，并用 (b) 的检查器复核。
