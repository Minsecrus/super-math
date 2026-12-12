# 附录 A 范畴论核心术语中英对照与“数学–代码”速查词典

本附录按全书五编结构整理了范畴论最核心的术语与记号，并一一给出其在函数式编程（Haskell / TypeScript / Rust / Lean）与类型论中的精确镜像，便于你在阅读文献、推导交换图或设计软件抽象时随时查阅。

## A.1 第一编：范畴基础、泛性质与函子

  
  
  
**表 A.1：第一编核心术语速查表（第 1–3 章）**

  
| 中文术语 | English Term | 数学记号与定义核心 | 编程 / 类型论镜像 |
| --- | --- | --- | --- |
| 范畴 | Category | 对象类 $\operatorname{Ob}(\mathcal{C})$、态射集 $\mathcal{C}(A,B)$、结合复合 $\circ$ 与恒等 $\mathrm{id}_A$ | 类型与纯函数系统（如 $\mathbf{Hask}$、$\mathbf{Type}$）；接口与组合子 |
| 态射 / 箭头 | Morphism / Arrow | $f : A \to B$，仅通过复合关系刻画，无需假定为集合映射 | 纯函数 f :: a -> b 或 (x: A) => B |
| 同构 | Isomorphism | 存在双侧逆 $g : B \to A$ 使 $g \circ f = \mathrm{id}_A, f \circ g = \mathrm{id}_B$ | 无损双向编解码器（如 (a,b) 与 (b,a) 互转） |
| 单态射 / 满态射 | Monomorphism / Epimorphism | 左可消（$fg = fh \Rightarrow g = h$）与右可消（$gf = hf \Rightarrow g = h$） | 单射/子类型嵌入与满射/商映射的纯箭头推广 |
| 反范畴与对偶 | Opposite Category and Duality | $\mathcal{C}^{\mathrm{op}}$ 反转所有态射方向；一切命题与证明皆有对偶版本 | 逆变位置（函数输入参数）与协变位置（返回值）的互换 |
| 始对象 / 终对象 | Initial / Terminal Object | $0$ 到任意对象有唯一态射；任意对象到 $1$ 有唯一态射 | 空类型 Void / never（absurd）与单元类型 () / void |
| 积 / 余积 | Product / Coproduct | $A \times B$ 配投影 $\pi_1,\pi_2$；$A + B$ 配注入 $\iota_1,\iota_2$ | 元组/记录 (a, b) 与标签联合 Either a b（TS 可辨识联合） |
| 等化子 / 余等化子 | Equalizer / Coequalizer | 使 $f \circ e = g \circ e$ 的泛子对象；将 $f, g$ 粘合的泛商对象 | 谓词过滤子类型 $\{x : f(x)=g(x)\}$ 与等价类商类型 |
| 拉回 / 推出 | Pullback / Pushout | 纤维积 $A \times_C B$；沿公共部分粘合 $A \amalg_C B$ | 数据库内连接（INNER JOIN）与接口粘合/类型合并 |
| 函子 | Functor | $F : \mathcal{C} \to \mathcal{D}$，保持恒等与复合的结构映射 | 泛型容器 Functor f（fmap / Array.map） |
| 逆变函子 / 双函子 | Contravariant / Bifunctor | $\mathcal{C}^{\mathrm{op}} \to \mathcal{D}$ 与 $\mathcal{C} \times \mathcal{D} \to \mathcal{E}$ | Contravariant（谓词/比较器）与 Bifunctor（bimap） |
| 忠实 / 满 / 本质满 | Faithful / Full / Ess. Surj. | $\operatorname{Hom}$ 上单射 / 满射 / 对象在同构意义下覆盖 | 嵌入子系统 / 完整封装 / 等价表示 |
| 自然变换 | Natural Transformation | 态射族 $\alpha_A : FA \to GA$ 使 $Gf \circ \alpha_A = \alpha_B \circ Ff$ | 参数多态函数 forall a. f a -> g a（免费定理） |
| 范畴等价 | Equivalence of Categories | $F : \mathcal{C} \rightleftarrows \mathcal{D} : G$ 使 $G \circ F \cong \mathrm{id}_{\mathcal{C}},\; F \circ G \cong \mathrm{id}_{\mathcal{D}}$ | 两种抽象/数据结构在同构意义下具有完全相同的表达力 |

## A.2 第二编：米田引理、极限与伴随函子

  
  
  
**表 A.2：第二编核心术语速查表（第 4–6 章）**

  
| 中文术语 | English Term | 数学记号与定义核心 | 编程 / 类型论镜像 |
| --- | --- | --- | --- |
| 可表函子 | Representable Functor | 自然同构于 $\mathcal{C}(A, -)$ 或 $\mathcal{C}(-, A)$ 的集合值函子 | 可索引/可查表容器 Representable（tabulate / index） |
| 米田嵌入 | Yoneda Embedding | $\mathbf{y} : \mathcal{C} \hookrightarrow [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}],\; A \mapsto \mathcal{C}(-, A)$，满忠实 | 将具体对象嵌入其“一切外部观测视角”的连续延拓 |
| 米田引理 | Yoneda Lemma | $\operatorname{Nat}(\mathcal{C}(A,-), F) \cong FA$，双向自然同构 | CPS 变换 (forall b. (a -> b) -> f b) 与 f a 同构；融合优化 |
| 预层 | Presheaf | 逆变函子 $P : \mathcal{C}^{\mathrm{op}} \to \mathbf{Set}$ | 按模式 $\mathcal{C}$ 组织的关系数据库实例或随上下文变化的数据 |
| 锥 / 余锥 | Cone / Cocone | 从顶点到图 $D : \mathcal{J} \to \mathcal{C}$ 的自然变换 $\Delta X \Rightarrow D$（及对偶） | 一致投影族（聚合读取）与一致注入族（多分支汇聚） |
| 极限 / 余极限 | Limit / Colimit | 终锥 $\lim D$ 与始余锥 $\operatorname{colim} D$；统一积、等化子、拉回 | 通用数据聚合/记录极限与通用联合/商结构余极限 |
| 完备 / 余完备 | Complete / Cocomplete | 存在所有小极限（等价于小积+等化子）/ 所有小余极限 | 支持任意索引产品与约束 / 任意标签联合与商 |
| 极限保持/反映/创造 | Preserve / Reflect / Create | 函子对极限锥的映射、逆推与唯一提升性质 | 遗忘函子创造极限；数据结构同态保持约束 |
| 伴随函子 | Adjunction | $L \dashv R$：自然双射 $\mathcal{D}(LA, B) \cong \mathcal{C}(A, RB)$ | 柯里化 $(-\times A) \dashv (-)^A$、编译器优化与自由/遗忘对偶 |
| 单位与余单位 | Unit and Counit | $\eta : \mathrm{id} \Rightarrow RL$ 与 $\varepsilon : LR \Rightarrow \mathrm{id}$，满足三角等式 | 柯里化构造/求值 ev；return 与 extract 的伴随起源 |
| 右伴随保极限 | RAPL / LAPC | 右伴随保持一切极限，左伴随保持一切余极限 | 函数空间 $(A \times B)^C \cong A^C \times B^C$ 与积对余积分配律 $(A+B)\times C \cong A\times C + B\times C$ |
| Galois 连接 | Galois Connection | 偏序集间的伴随对 $f(a) \le b \iff a \le g(b)$ | 静态程序分析中的抽象解释（抽象化 $\alpha \dashv \gamma$ 具体化） |
| 伴随函子定理 | Adjoint Functor Theorem | Freyd 一般/特殊伴随函子定理（完备 + 保极限 + 解集条件） | 保证自由代数/最优编译表示存在的存在性准则 |

## A.3 第三编：单子、余单子、Kan 扩张与端演算

  
  
  
**表 A.3：第三编核心术语速查表（第 7–8 章）**

  
| 中文术语 | English Term | 数学记号与定义核心 | 编程 / 类型论镜像 |
| --- | --- | --- | --- |
| 单子 | Monad | $(T, \eta : \mathrm{id} \Rightarrow T, \mu : T^2 \Rightarrow T)$，满足结合律与单位律 | Monad 类型类（`return` / `join` / `bind >>=`）；可组合计算效应 |
| Kleisli 范畴 | Kleisli Category | $\mathcal{C}_T$：态射为 $A \to TB$，复合由 $\mu$ 定义 | 效应流水线组合（fish 算子 >=>；async/await 链） |
| Eilenberg–Moore 范畴 | Eilenberg–Moore Category | $\mathcal{C}^T$：$T$-代数 $(A, \alpha : TA \to A)$，终分解伴随 | 代数效应处理器（Effect Handlers）与结构化解释器 |
| Beck 单子性定理 | Beck Monadicity Theorem | $U : \mathcal{D} \to \mathcal{C}$ 具左伴随且创造 $U$-分裂余等化子 $\iff$ 单子性 | 判定某类带约束对象是否完全等价于代数结构 |
| 余单子 | Comonad | $(W, \varepsilon : W \Rightarrow \mathrm{id}, \delta : W \Rightarrow W^2)$，单子的完全对偶 | Comonad（extract / duplicate）；上下文感知计算、Store/Zipper |
| $F$-代数与始代数 | $F$-Algebra and Initial Algebra | 态射 $FA \to A$；Lambek 定理保证始代数 $F\mu F \cong \mu F$ | 递归代数数据类型（List/Tree）与结构递归折叠 fold（catamorphism） |
| $F$-余代数与终余代数 | $F$-Coalgebra and Terminal Coalgebra | 态射 $A \to FA$；状态转移系统的通用模型 | 惰性余归纳流 Stream 与展开 unfold（anamorphism） |
| 左 / 右 Kan 扩张 | Left / Right Kan Extension | $\operatorname{Lan}_K \dashv K^* \dashv \operatorname{Ran}_K$（沿 $K$ 限制的左右伴随） | Yoneda/Coyoneda/Codensity 单子优化；自由与余自由延拓 |
| 逐点 Kan 扩张 | Pointwise Kan Extension | 由余端/端积分公式计算的、被一切 $\operatorname{Hom}$ 保持的 Kan 扩张 | 用余极限/极限显式构造的最优近似与密度单子 |
| 副函子 | Profunctor / Distributor | $P : \mathcal{C}^{\mathrm{op}} \times \mathcal{D} \to \mathbf{Set}$（记作 $\mathcal{C} \nrightarrow \mathcal{D}$） | Profunctor（dimap）；广义有向关系与光学组件基石 |
| 端与余端 | End and Coend | 泛楔 $\int_c P(c,c)$ 与泛余楔 $\int^c P(c,c)$ | 全称量词 forall c. p c c 与存在类型 exists c. p c c |
| 忍者米田引理 | Ninja Yoneda Lemma | $\int^c \mathcal{C}(c, a) \times Fc \cong Fa$ 与 $\int_c [\mathcal{C}(a,c), Fc] \cong Fa$ | 泛型程序中的 CPS/Existential 化简与列表融合 |

## A.4 第四编：类型论、同调代数、Topos 与张量丰富宇宙

  
  
  
**表 A.4：第四编核心术语速查表（第 9–13 章）**

  
| 中文术语 | English Term | 数学记号与定义核心 | 编程 / 类型论镜像 |
| --- | --- | --- | --- |
| 笛卡尔闭范畴（CCC） | Cartesian Closed Category | 有限积 + 指数对象 $B^A$ 使 $-\times A \dashv (-)^A$ | 简单类型 $\lambda$ 演算的完备语义模型（一等高阶函数） |
| Curry–Howard–Lambek 对应 | CHL Correspondence | 命题 $\leftrightarrow$ 类型 $\leftrightarrow$ 对象；证明 $\leftrightarrow$ 程序 $\leftrightarrow$ 态射 | 证明助手（Lean / Coq / Agda）的理论基石 |
| 预加性 / 加性范畴 | Preadditive / Additive Category | $\mathbf{Ab}$-丰富范畴 + 零对象与有限双积 $A \oplus B$ | 线性算子、矩阵代数与可叠加向量空间计算 |
| 核 / 余核 / 像 / 余像 | Kernel / Cokernel / Image / Coimage | $\operatorname{ker}(f)=\mathrm{eq}(f,0)$，$\operatorname{im}(f)=\operatorname{ker}(\operatorname{coker}(f))$ | 线性方程零空间、商空间与秩-零化度分解 |
| 阿贝尔范畴 | Abelian Category | 加性 + 核与余核皆存在 + $\operatorname{coim}(f) \xrightarrow{\cong} \operatorname{im}(f)$ | 可执行正合列、五引理与蛇引理的抽象线性宇宙 |
| 正合列与蛇引理 | Exact Sequence and Snake Lemma | $\operatorname{im}(f) = \operatorname{ker}(g)$；诱导连接态射 $\delta : \operatorname{ker}(\gamma) \to \operatorname{coker}(\alpha)$ | “构造恰好等于检验”的精确匹配与长正合列粘合 |
| 链复形与同调 | Chain Complex and Homology | $d_{n-1} \circ d_n = 0$，$H_n = \operatorname{ker}(d_n)/\operatorname{im}(d_{n+1})$ | 拓扑数据分析（TDA）持续同调与空洞维数 Betti 数计算 |
| 导出函子 $\operatorname{Tor}, \operatorname{Ext}$ | Derived Functors | 借投射/内射分解度量右/左正合函子破坏正合性的高阶不变量 | 导出范畴中沿局部化的 Kan 扩张；障碍理论 |
| 子对象分类子 $\Omega$ | Subobject Classifier | $\mathrm{true} : 1 \to \Omega$ 表出 $\operatorname{Sub}(-) \cong \operatorname{Hom}(-, \Omega)$ | 布尔值 Bool 的广义化（开集真值、筛真值、时序真值） |
| 初等 / Grothendieck Topos | Elementary / Grothendieck Topos | 有限极限 + CCC + $\Omega$；小景上的层范畴 $\mathbf{Sh}(\mathcal{C}, J)$ | 带内生高阶直觉主义逻辑的广义集合/空间/行为类型宇宙 |
| 层与粘合公理 | Sheaf and Gluing Axiom | 局部相容截面族在开覆盖上存在唯一整体粘合（等化子） | 分布式一致性数据粘合与局部-全局时空语义 |
| Heyting 代数 | Heyting Algebra | 笛卡尔闭有底格：$c \le (a \Rightarrow b) \iff a \land c \le b$ | 构造性/直觉主义逻辑语义（$\neg\neg P \neq P$） |
| 幺半范畴与弦图 | Monoidal Category and String Diagrams | $(\mathcal{C}, \otimes, I, \alpha, \lambda, \rho)$ + Mac Lane 相干定理 | 并行计算流水线、量子电路与可视化接线图演算 |
| Lax 幺半函子 | Lax Monoidal Functor | 配备 $\phi_{A,B} : FA \otimes FB \to F(A \otimes B)$ 与 $\phi_0 : I \to FI$ | `Applicative` 应用函子（并行组合，含非单子实例如 `ZipList`） |
| 闭幺半 / 紧闭 / $\dagger$-范畴 | Closed / Compact Closed / Dagger SMC | 线性蕴含 $(-\otimes A)\dashv[A,-]$；对偶对象与蛇形等式 | 线性类型（Rust 所有权 / Linear Haskell）与量子隐形传态协议 |
| 丰富范畴 / Lawvere 度量 | Enriched Category / Lawvere Metric | $\mathcal{C}(x,y) \in \mathcal{V}$；$\mathbf{Cost}$-丰富化即三角不等式 | 热带矩阵最短路径算法（Floyd–Warshall 代数化） |
| $\mathbf{SVect}$-超范畴与超互换律 | Supercategory ($\mathbf{SVect}$-Enriched) | $\mathbb{Z}/2\mathbb{Z}$-分次态射与 Koszul 符号编织 $\sigma(v\otimes w)=(-1)^{\|v\|\|w\|}w\otimes v$ | 带奇偶宇称符号的弦图错位滑动、超迹与 Clifford 超代数 |
| 加权极限与 Day 卷积 | Weighted Limit and Day Convolution | $\lim^W D = \int_j [Wj, Dj]$；预层张量积 $(F \otimes_{\mathrm{Day}} G)(c)$ | 丰富泛性质计算与 `Day` 卷积构造应用函子幺半群 |

## A.5 第五编：现代代数、纤维化、同伦与高阶综合

  
  
  
**表 A.5：第五编核心术语速查表（第 14–18 章）**

  
| 中文术语 | English Term | 数学记号与定义核心 | 编程 / 类型论镜像 |
| --- | --- | --- | --- |
| Lawvere 理论与草图 | Lawvere Theory and Sketches | 对象恒等保有限积函子 $\mathbf{FinSet}_{\mathrm{sk}}^{\mathrm{op}} \to \mathcal{T}$；等价于有限元单子 | 泛代数签名与带等式/约束的规范化数据模型 |
| 多范畴与算畴 | Multicategory and Operad | 多输入态射 $A_1,\dots,A_n \to B$ 及树嫁接复合 $\gamma$ | 抽象语法树（AST）、多参组合子与 $E_n$ 几何拓扑代数 |
| 正交分解与正则范畴 | OFS and Regular / Barr-Exact Category | 唯一对角填充 $(\mathcal{E},\mathcal{M})$；拉回稳定的正则满–单像分解 | 商结构/像分解的通用抽象（统摄阿贝尔范畴与 Topos） |
| 过滤余极限与局部可表示 | Filtered Colimit and LPA Category | $\mathbf{Set}$ 中过滤余极限与有限极限交换；小致密可表示生成元集 | 无限数据的有限逼近与伴随函子存在性的现代判据 |
| Beck 分配律 | Beck Distributive Law | $\lambda : ST \Rightarrow TS$ 使复合 $TS$ 成单子（提升至 $\mathcal{C}^S$） | 单子安全复合准则与 `Traversable` 可遍历容器本质 |
| 自由单子与代数效应 | Free Monad and Algebraic Effects | $F^*(A)=\mu X.(A+FX)$；效应处理器即 Eilenberg–Moore 代数 | 模块化可组合副作用解释器（Koka / OCaml 5 / Haskell） |
| 超图范畴与 Frobenius 蜘蛛 | Hypergraph Category and Frobenius | 特殊交换 Frobenius 幺半群；其单对象自由 PROP 等价于 $\mathbf{Cospan}(\mathbf{FinSet})$ | 开放电路/信号流图/并发网络的乐高式无向拼接 |
| Tambara 模与光学组件 | Tambara Module and Profunctor Optics | $\int^M \mathcal{C}(S,M\bullet A)\times\mathcal{D}(M\bullet B,T) \cong \forall P\in\mathbf{Tamb}.\,P(A,B)\to P(S,T)$ | 无缝可复合的 `Lens` / `Prism` / `Traversal` 统一框架 |
| 多项式函子 $\mathbf{Poly}$ | Polynomial Functor | $p(y)=\sum_{i\in p(1)} y^{p[i]}$；态射即依值透镜，余幺半群即小范畴 | 依值状态机（Moore/Mealy）、容器与动态接口协议 |
| Grothendieck 纤维化与构造 | Grothendieck Fibration and Construction | 笛卡尔提升；2-等价 $\mathbf{Fib}(\mathcal{B}) \simeq \mathbf{PsFun}(\mathcal{B}^{\mathrm{op}},\mathbf{Cat})$ | 索引类型族、GADT 与随上下文变化的结构语义 |
| 超教义与 Beck–Chevalley | Hyperdoctrine and Beck–Chevalley | 纤维化 Heyting 伴随 $\exists_f \dashv f^* \dashv \forall_f$ 与拉回换序 | 一阶谓词逻辑量词语义与 Lawvere 等词 $\exists_\Delta(\top)$ |
| 局部笛卡尔闭范畴与 CwF | LCCC and Category with Families | 切片皆为 CCC $\iff \Sigma_f \dashv f^* \dashv \Pi_f$；严格替换族模型 | Martin-Löf 依值类型论与 Lean 4 / Coq / Agda 核心语义 |
| 局部化与分式演算 | Localization and Calculus of Fractions | 形式求逆 $\mathcal{C}[W^{-1}]$；Ore 屋顶 $X \leftarrow X' \to Y$ 复合 | 拟同构/弱等价求逆与商结构形式化 |
| 导出范畴与三角范畴 | Derived and Triangulated Category | $D(\mathcal{A})=K(\mathcal{A})[\mathrm{Qis}^{-1}]$；映射锥与特异三角形 | 导出函子即 Kan 扩张；长正合列的统一载体 |
| 模型范畴与同伦极限 | Model Category and Homotopy Limit | 两套互锁弱分解系统；$\operatorname{Ho}(\mathcal{M})\simeq \mathcal{M}_{cf}/\!\sim$ | 经（余）纤维替换保持弱等价不变的同伦拉回/推出 |
| 2-范畴与双范畴 | 2-Category and Bicategory | $\mathbf{Cat}$-丰富（中四互换律、配偶演算）与弱 2-范畴 | 形式范畴论与等价不变性（避开“恶”性质） |
| 二重范畴与虚拟装备 | Double Category and Virtual Equipment | 紧（竖直）与松（水平）双方向态射及伴侣/共轭 2-方框 | $\mathbb{S}\mathbf{pan}$/$\mathbb{C}\mathbf{ospan}$/$\mathbb{P}\mathbf{rof}$/$\mathbb{R}\mathbf{ing}$ 与高阶形式范畴论家园 |
| 拟范畴与稳定 $\infty$-范畴 | Quasi-Category and Stable $\infty$-Category | 内号角 $\Lambda^k[n]\to A$ 可填补；拉回=推出修复映射锥函子性 | 模型无关 $\infty$-宇宙与现代同伦代数的最高综合 |
| 同伦类型论与单价公理 | HoTT and Univalence Axiom | 类型即 $\infty$-群胚，路径归纳 $J$，$(A \simeq B) \simeq (A = B)$ | 等价结构自动等同的新一代构造性数学基础 |
