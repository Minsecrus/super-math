# 附录 B 原著文献定位索引与“百家之长”溯源表

本书在编纂过程中坚持“以原典为骨、取百家之长、明晰溯源”的准则：全书正文十八章的核心定义、动机比喻、核心证明、经典例题、代码镜像与精选习题，既直接研读并综合自以下**十三部官方开放获取（Open Access）的范畴论经典原著与权威讲义**，亦在第 12–18 章的深度扩写中广泛吸收了丰富范畴、超范畴、算畴、正则与局部可表示范畴、代数效应、纤维化依值类型、模型范畴与高阶范畴领域的奠基文献。本附录给出完整的原典目录、逐章精确溯源定位矩阵，以及面向不同方向的进阶延伸书单，方便读者顺藤摸瓜直探原著。

## B.1 本书直接综合的十三部开放获取原典清单

1. **[Leinster BCT]** Tom Leinster，*Basic Category Theory*，Cambridge University Press，2014（官方开放获取版：`arXiv:1612.09375`）。——全书最精炼明快的骨架来源，贡献第 1–6 章核心证明、泛性质开篇、伴随弦图直觉、米田引理与一般伴随函子定理（GAFT）。
2. **[Leinster Topos]** Tom Leinster，*An Informal Introduction to Topos Theory*，2011（`arXiv:1012.5647`）。——贡献第 11 章初等 Topos 定义、子对象分类子、Paré 有限余极限策略、Lawvere ETCS、无点拓扑（Locale）与分类 Topos。
3. **[Riehl]** Emily Riehl，*Category Theory in Context*，Dover Publications，2016（作者官网官方开放获取 PDF）。——贡献贯穿全书的现代工作数学语境实例、第 1–6 章核心定理、第 7 章 Beck 单子性定理、第 8 章 Kan 扩张大一统（含导出函子即 Kan 扩张），以及尾声（Epilogue §E.2、§E.4、§E.5）中的相干定理、Giraud 定理与 Freyd–Mitchell 嵌入定理。
4. **[Riehl–Verity]** Emily Riehl & Dominic Verity，*Elements of $\infty$-Category Theory*，Cambridge University Press，2022（作者官方开放获取 PDF）。——贡献第 13 章（附录 A 丰富范畴）、第 17 章（附录 C 抽象同伦论与模型范畴）以及第 18 章（附录 B 2-范畴与配偶演算、第 1 章与第 9 章拟范畴、虚拟装备与 $\infty$-宇宙）。
5. **[Perrone]** Paolo Perrone，*Notes on Category Theory with examples from basic mathematics*，2019（`arXiv:1912.10642`，后正式出版为 *Starting Category Theory*，World Scientific，2024）。——贡献第 1–6 章大量亲切的基础数学实例（群、偏序、度量、线性代数）以及第 7 章单子作为“空间扩张/形式运算”与余单子作为“附加信息/空间过程”的几何直觉。
6. **[Milewski]** Bartosz Milewski，*Category Theory for Programmers*，2019（CC BY-SA 4.0 开源版）。——贡献全书 Haskell 函数式编程镜像、代数数据类型、米田融合与 CPS 变换、Kleisli 范畴与状态/列表单子、Store 余单子与透镜（§25.4）、$F$-代数与折叠、端/余端与副函子（Ch. 26）以及幺半范畴与单子（Ch. 22）。
7. **[Fong–Spivak]** Brendan Fong & David I. Spivak，*Seven Sketches in Compositionality: An Invitation to Applied Category Theory*，Cambridge University Press，2019（`arXiv:1803.05316`）。——贡献第 11 章的层粘合、Heyting 真值与行为类型 Topos，第 12–13 章的对称幺半预序与 Lawvere 度量空间（§2.3），以及第 15 章的信号流图 PROP（Ch. 5）与 Frobenius 蜘蛛/超图范畴（Ch. 6）。
8. **[Barr–Wells CTCS]** Michael Barr & Charles Wells，*Category Theory for Computing Science*，Reprints in Theory and Applications of Categories（TAC Reprint），No. 22，2012。——贡献第 9 章演绎系统范畴化、笛卡尔闭范畴（§6.1–6.2）、简单类型 $\lambda$-演算与 Lambek 等价（§6.3–6.5）及 $\omega$-CPO 不动点理论（§6.6）。
9. **[Barr–Wells TTT]** Michael Barr & Charles Wells，*Toposes, Triples and Theories*，TAC Reprint，No. 12，2005。——贡献第 7 章单子（三元组）理论及第 11 章幂对象定义、预层 Topos 与层 Topos 严格证明（§2.1–2.2）、$\Omega$ 上 Heyting 代数结构定理（§5.6）以及 Lawvere–Tierney 拓扑与 Grothendieck 筛拓扑（§6.1、§6.7）。
10. **[Loregian]** Fosco Loregian，*Coend Calculus*，Cambridge University Press，2021（`arXiv:1501.02503`）。——贡献第 8 章端与余端积分演算、Fubini 换序定理、“忍者米田引理（Ninja Yoneda Lemma）”及 Kan 扩张的（余）端计算公式。
11. **[Stacks Project]** The Stacks Project Authors，*The Stacks Project*，Chapter 12: Homological Algebra（`stacks.math.columbia.edu`，`homology.tex`）。——贡献第 10 章预加性与加性范畴（§12.3）、双积刻画、滤过向量空间反例、阿贝尔范畴公理与平衡性（§12.5）、无元素蛇引理与四/五引理完整证明、Yoneda $\operatorname{Ext}$ 与 Baer 和（§12.6）、加性与左/右正合函子（§12.7）、链复形同调长正合列（§12.13）及投射/内射对象（§12.27–12.28）。
12. **[Eskenazi et al.]** Andy Eskenazi，Kevin You，Will Vauclain & Robin Murugadoss，*A Beginner's Guide to Homological Algebra: A Comprehensive Introduction for Students*，2022（`arXiv:2208.11199`）。——贡献第 10 章“构造与检验”直觉心智模型、空洞几何与同调、链同伦、投射分解实例（$\mathbb{Z}/3\mathbb{Z}$ 投射性、有限与无穷分解）以及 $\operatorname{Tor}$ 挠积显式计算（Prop. 6.2–6.3）。
13. **[Freyd]** Peter J. Freyd，*Abelian Categories: An Introduction to the Theory of Functors*，TAC Reprint，No. 3，2003（原版 Harper & Row，1964）。——贡献第 10 章阿贝尔范畴发展史、公理独立性与正规分解注记、非凝聚环反例，以及 Freyd–Mitchell 满嵌入定理与非具体大阿贝尔范畴背景。

## B.2 全书第 1–18 章“百家之长”精确溯源矩阵

下表逐章列出了全书每一章的核心数学主干、精确原著章节定位以及对应的编程/应用视角来源，便于读者按章对照精读原著。

  
  
  
**表 B.1：第 1–6 章（第一、二编）原著溯源定位表**

  
| 本书章节 | 主要数学原著定位 | 代码 / 应用与直觉来源 | 核心合成亮点 |
| --- | --- | --- | --- |
| 第 1 章 范畴与外部关系 | Leinster BCT §1.1；Riehl §1.1–1.2；Perrone §1.1–1.2 | Milewski Ch. 1–3；Barr–Wells CTCS §2.1–2.2 | 群即单对象群胚、$\mathbf{Mat}_R$/$\mathbf{Htpy}$、同构与单/满态射、$\mathbf{Hask}$ 范畴与底值警示 |
| 第 2 章 泛性质 | Leinster BCT Ch. 0；Riehl §1.6、§2.3；Perrone §2.3、§3.2 | Milewski Ch. 5–6（ADT 代数数据类型） | 唯一同构下唯一性、始/终对象与积/余积、ADT 算术与自然数对象 |
| 第 3 章 函子、自然变换与等价 | Leinster BCT §1.2–1.3；Riehl §1.3–1.5；Perrone §1.3–1.4 | Milewski Ch. 7–8、Ch. 10 | 相同性四级阶梯、$\det$ 自然性、$\pi_1$ 证 Brouwer 不动点、全忠实+本质满等价判定、参数多态免费定理 |
| 第 4 章 可表函子与米田引理 | Leinster BCT Ch. 4；Riehl Ch. 2；Perrone Ch. 2 | Milewski Ch. 15–16（Yoneda/Coyoneda 融合） | 广义元素与视角哲学、双边自然性全证明、元素范畴 $\int F$、CPS 变换与流融合优化 |
| 第 5 章 极限与余极限 | Leinster BCT Ch. 5、§6.1–6.2；Riehl Ch. 3；Perrone Ch. 3 | Milewski Ch. 12；Fong–Spivak §3.5 | 锥与表示视角、积+等化子构造一切极限、保持/反映/创造极限、函子范畴逐点极限 |
| 第 6 章 伴随函子 | Leinster BCT Ch. 2、§6.3 与附录；Riehl Ch. 4；Perrone Ch. 4 | Milewski Ch. 18；Fong–Spivak §1.4 | 伴随三种等价定义、三角等式、RAPL 四行米田证明、Freyd GAFT、Galois 连接与一阶量词伴随 |

  
  
  
**表 B.2：第 7–13 章（第三、四编）原著溯源定位表**

  
| 本书章节 | 主要数学原著定位 | 代码 / 应用与直觉来源 | 核心合成亮点 |
| --- | --- | --- | --- |
| 第 7 章 单子、余单子与代数 | Riehl Ch. 5；Perrone Ch. 5；Barr–Wells TTT Ch. 3 | Milewski Ch. 4、Ch. 20–25（Kleisli/Comonad/F-代数） | Kleisli 与 Eilenberg–Moore 极值分解、Beck 单子性定理、Lambek 始代数定理与递归折叠/展开 |
| 第 8 章 Kan 扩张与端/余端 | Riehl Ch. 6（§6.1–6.5）；Loregian Ch. 1–2 | Milewski Ch. 26–27（Profunctor、End/Coend、Codensity） | 逐点 Kan 扩张公式、Fubini 与忍者米田引理、“所有概念都是 Kan 扩张”、Codensity 列表优化 |
| 第 9 章 CCC 与 CHL 对应 | Barr–Wells CTCS §5.6、Ch. 6（§6.1–6.6）；Leinster BCT §2.1 | Milewski Ch. 9（函数类型）；Awodey Ch. 6 视角 | 演绎系统范畴化、指数律、简单类型 $\lambda$-演算与 Lambek 等价、箭矢与项辨析、$\omega$-CPO 不动点 |
| 第 10 章 阿贝尔范畴与同调代数 | Stacks Project Ch. 12；Freyd Foreword；Riehl §4.5、§E.5 | Eskenazi et al. §1–6；线性链复形 Betti 数程序实现 | 双积五等式、滤过空间反例、无元素蛇引理与五引理全证明、Freyd–Mitchell 嵌入定理、$\operatorname{Tor}/\operatorname{Ext}$ |
| 第 11 章 Topos 理论导引 | Leinster Topos §1–4；Barr–Wells TTT Ch. 2, 5, 6；Riehl §E.4 | Fong–Spivak Ch. 7；有限拓扑 Heyting 与粘合代码 | 子对象分类子与筛、Paré 有限余极限、层粘合与 Giraud 定理、Heyting 直觉主义逻辑、ETCS 与行为 Topos |
| 第 12 章 幺半、线性与量子过程 | Riehl §E.2；Mac Lane Ch. VII, XI；Selinger 弦图；Coecke–Kissinger | Milewski Ch. 22；Applicative/Validation 与量子隐形传态仿真 | 相干定理、Lax 幺半函子即 `Applicative`、Fox 定理、线性逻辑与 Rust 所有权、紧闭范畴迹与量子弦图 |
| 第 13 章 丰富范畴与 $\mathbf{SVect}$-超范畴 | Kelly *Enriched CT*；Riehl–Verity App. A；Brundan–Ellis *Monoidal Supercategories* | Fong–Spivak §2.3；Loregian Day 卷积；超矩阵与 Haskell `Day` | 基变换、Lawvere 度量与热带矩阵、$\mathbf{SVect}$-超范畴与 Koszul 超互换律、加权极限与 Day 卷积 |

  
  
  
**表 B.3：第 14–18 章（第五编）原著溯源定位表**

  
| 本书章节 | 主要数学原著定位 | 代码 / 应用与直觉来源 | 核心合成亮点 |
| --- | --- | --- | --- |
| 第 14 章 代数理论、算畴与 LPA | Barr–Wells CTCS §2.10, Ch. 7；TTT §1.10；Leinster *Higher Operads*；Adámek–Rosický | 算畴表达式树（Haskell）与正则像分解/过滤余极限（TS） | Lawvere 理论与有限元单子、多范畴与 $E_n$ 算畴、OFS 与正则/Barr-正合范畴、过滤余极限与局部可表示范畴 |
| 第 15 章 单子复合、效应与 $\mathbf{Poly}$ | Beck (1969)；Plotkin–Power / Pretnar；Fong–Spivak Ch. 5–6；Clarke et al.；Niu–Spivak *Poly* | 自由单子代数效应处理器（Haskell）与依值透镜/Moore 机（TS） | Beck 分配律与 `Traversable`、单子变换器与代数效应、Frobenius 蜘蛛与超图、Tambara 模与 $\mathbf{Poly}$ |
| 第 16 章 纤维化与依值类型论 | Jacobs *Categorical Logic and Type Theory*；Streicher *Fibered Categories*；Dybjer CwF | Haskell GADT 索引向量/$\Sigma$ 对与 TS 超教义/BC 检验器 | 笛卡尔提升与 Grothendieck 构造、超教义与 Lawvere 等词、LCCC 三联伴随 $\Sigma_f\dashv f^*\dashv \Pi_f$ 与 CwF |
| 第 17 章 局部化、导出与模型范畴 | Gabriel–Zisman；Weibel Ch. 10；Stacks Project Ch. 13；Riehl–Verity App. C；Hovey *Model Categories* | TS 链复形映射锥与拟同构检测器；Haskell Ore 屋顶分式 | 分式演算、导出范畴 $D(\mathcal{A})$ 与三角范畴缺陷、Quillen 模型范畴与弱分解系统、同伦拉回/推出与 Quillen 伴随 |
| 第 18 章 高阶范畴与同伦类型论 | Riehl–Verity Ch. 1, 9, App. B；Shulman *Framed Bicategories*；Lurie *HTT/HA*；HoTT Book | TS 神经与内外号角分类器；Haskell 路径归纳 $J$ 与输运 | 2-范畴配偶演算与 Eckmann–Hilton、二重范畴与虚拟装备、拟范畴与拉直定理、稳定 $\infty$-范畴与单价公理 |

## B.3 进阶延伸经典书单与研究路线图

若你希望在合上本书之后，向某一专门方向纵深突破，以下是学术界公认的五大延伸阅读灯塔：

- **经典总论与直觉启蒙**：Saunders Mac Lane，*Categories for the Working Mathematician*（第 2 版，Springer GTM 5）——永恒的百科全书级权威参考；Steve Awodey，*Category Theory*（第 2 版，Oxford）——逻辑、类型论与范畴论交汇的典范；Eugenia Cheng，*The Joy of Abstraction*（Cambridge，2022）与 F. William Lawvere & Stephen H. Schanuel，*Conceptual Mathematics*（Cambridge）——培养高阶概念直觉的绝佳读物；Francis Borceux，*Handbook of Categorical Algebra*（三卷本，Cambridge）——严谨完备的工具书。
- **同调代数与代数几何**：Charles A. Weibel，*An Introduction to Homological Algebra*（Cambridge）——阿贝尔范畴、导出函子、谱序列与导出范畴的黄金教材；Sergei I. Gelfand & Yuri I. Manin，*Methods of Homological Algebra*（Springer）——直入三角范畴与导出范畴；Ravi Vakil，*The Rising Sea: Foundations of Algebraic Geometry*（Stanford 开放获取讲义）——以泛性质和层论贯穿现代代数几何。
- **Topos 理论与范畴逻辑**：Saunders Mac Lane & Ieke Moerdijk，*Sheaves in Geometry and Logic: A First Introduction to Topos Theory*（Springer）——最优雅的 Topos 标准教科书；Peter T. Johnstone，*Sketches of an Elephant: A Topos Theory Compendium*（Oxford）——Topos 领域的终极百科；Joachim Lambek & Philip J. Scott，*Introduction to Higher Order Categorical Logic*（Cambridge）与 Bart Jacobs，*Categorical Logic and Type Theory*（Elsevier）——打通依赖类型论、纤维化范畴与逻辑语义。
- **丰富范畴、超范畴、量子图形与应用范畴论**：G. Max Kelly，*Basic Concepts of Enriched Category Theory*（TAC Reprint No. 10，官方开放获取）——丰富范畴论与加权极限的奠基名著；Jonathan Brundan & Alexander P. Ellis，*Monoidal Supercategories*（*Comm. Math. Phys.*，2017）——$\mathbf{SVect}$-丰富超范畴与奇偶弦图演算的现代权威文献；Bob Coecke & Aleks Kissinger，*Picturing Quantum Processes*（Cambridge）——以对称幺半范畴与弦图重构量子力学；Nelson Niu & David I. Spivak，*Polynomial Functors: A Mathematical Theory of Interaction*（Cambridge，开放获取）——$\mathbf{Poly}$ 与交互式组合系统专著；Jiří Adámek & Jiří Rosický，*Locally Presentable and Accessible Categories*（Cambridge）——局部可表示与可及范畴的经典参考。
- **同伦代数、高阶范畴与同伦类型论（HoTT）**：Emily Riehl，*Categorical Homotopy Theory*（Cambridge）与 Mark Hovey，*Model Categories*（AMS）——模型范畴与同伦极限的现代经典；Michael Shulman，*Framed Bicategories and Monoidal Fibrations*（TAC）——二重范畴与装备的奠基论文；Jacob Lurie，*Higher Topos Theory* 与 *Higher Algebra*（官方开放获取）——$(\infty,1)$-范畴与稳定 $\infty$-范畴的丰碑；Denis-Charles Cisinski，*Higher Categories and Homotopical Algebra*（Cambridge，官方开放获取）；The Univalent Foundations Program，*Homotopy Type Theory: Univalent Foundations of Mathematics*（IAS 开放获取，“HoTT 书”）。
