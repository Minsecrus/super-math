# 附录 A 数学物理核心术语速查词典

本附录按编章脉络收录第八卷全部五编（第 1–19 章）的核心术语中英对照、数学定义、关键结论与数值验证/反例提示。

## 分析力学与可积系统（第 1–3 章）




**表 A.1：分析力学、经典可积系统与量子可积系统核心术语速查表（第 1–3 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python 速查与反例提示 |
| --- | --- | --- | --- |
| Hamilton 原理与 Noether 定理 | Hamilton Principle / Noether Theorem | 作用量驻定导出坐标协变 Euler–Lagrange 方程；每个单参数连续拟对称性给出一个守恒荷，平移、旋转与时间平移依次给出动量、角动量与能量 | 非完整约束不可先代入拉格朗日量再变分，须用 d'Alembert 原理 |
| Legendre 变换与李–Poisson 括号 | Legendre Transform / Lie–Poisson | 超正则拉格朗日量对偶至辛相空间 $T^*Q$；Liouville 定理保相体积；${\mathfrak{so}}(3)^*$ 约化得刚体 Euler–Poinsot 方程 | 刚体中间主轴失稳（Dzhanibekov 翻转）；RK4 长期漂移而辛 Verlet 保角动量 |
| Hamilton–Jacobi 与作用量–角变量 | Hamilton–Jacobi / Liouville–Arnold | Jacobi 完备积分将运动线性化；$n$ 个独立对合守恒量的紧连通水平集微分同胚于 ${\mathbb{T}}^n$ 并诱导作用量–角变量 $(I,\theta)$ | 双摆高能混沌区无全局作用量–角叶状分解 |
| Lax 对、双哈密顿与 AKNS | Lax Pair / Bi-Hamiltonian / AKNS | $\dot{L}=[B,L]$ 保证谱守恒；Lenard–Magri 递推生成无穷对合守恒律；AKNS 零曲率统一 KdV、NLS 与 sine-Gordon | 仅有一族等谱流未必自动推出完全可积，须证守恒量对合独立 |
| 反散射法、Toda 与 KP/有限隙 | IST–GLM / Toda / Sato KP / Finite-Gap | GLM 积分方程由散射数据反演无反射多孤子与相移；Toda 格化为对称三对角 QR 等谱流；Sato 定理以 Plücker 关系刻画 KP $\tau$-函数 | 碰撞后孤子波形与速度不变，但存在精确对数相移 |
| Yang–Baxter 与 RTT/转让矩阵 | Yang–Baxter / RTT / Transfer Matrix | 带谱参数 YBE 保证六顶点转让矩阵 $t(u)=\operatorname{Tr}_a T_a(u)$ 对任意谱参数两两对易，编码无穷守恒量 | 忽略谱参数平移常导致六顶点权重与 XXX 链哈密顿量失配 |
| Bethe 拟设与 Yangian 代数 | Bethe Ansatz / Baxter $T$–$Q$ / Yangian | 坐标/代数 Bethe 拟设给出 XXX 链精确谱与 Hulthén 基态能量；Baxter $T$–$Q$ 关系与 Yangian $Y({\mathfrak{gl}}_2)$ 揭示高阶对称性 | 奇异根须正则化，最高权态的后代对应无穷远根，朴素 Bethe 方程会漏掉这两类态 |

## 流体力学、连续介质与动理学（第 4–6 章）




**表 A.2：流体力学、弹性连续介质与动理学理论核心术语速查表（第 4–6 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python 速查与反例提示 |
| --- | --- | --- | --- |
| Euler 方程、Yudovich 与 BKM | Incompressible Euler / Yudovich / BKM | Leray 投影消去压力；Kelvin 环量守恒；二维 $\omega_0\in L^1\cap L^\infty$ 整体唯一（Yudovich），三维爆破由 $\int\\|\omega\\|_\infty\,\mathrm{d} t=\infty$ 控制（BKM） | 二维无涡旋拉伸项，不可直接类推三维光滑性 |
| Arnold 几何、边界层与 Onsager | $\mathrm{SDiff}(M)$ / Prandtl / Onsager | Euler 方程为 $\mathrm{SDiff}(M)$ 右不变测地线；Kato 判准刻画无滑移零粘极限；Onsager 临界 Hölder 指数 $1/3$ 分隔能量守恒与凸积分反常耗散 | 自由界面涡片具高频线性增长率（Kelvin–Helmholtz 不适定性） |
| 形变梯度、应力与客观性 | Deformation / Cauchy–PK / Objectivity | Cauchy 定理给出面力 $Tn$，无偶力时角动量平衡给出 $T=T^\top$；材质客观性要求 $W(QF)=W(F)$（$Q\in\mathrm{SO}(3)$） | 凸势能 $W(F)$ 与 $\mathrm{SO}(3)$ 客观性及 $\det F\to 0^+$ 吹爆条件不可兼得 |
| Korn、多凸性与几何刚性 | Korn / Polyconvexity / FJM Rigidity | Korn 不等式用 $e(u)$ 控制扣除刚性运动后的梯度；多凸性与适当增长条件给出极小解；FJM 刚性用于板模型 $\Gamma$-极限 | 低阶 P1 有限元在薄梁/不可压极限下出现严重剪切闭锁与体积闭锁 |
| BBGKY、Boltzmann 与 H-定理 | BBGKY / Boltzmann / Lanford / H-Theorem | 硬球气体低密度极限由 Lanford 短时定理导出 Boltzmann 方程；熵泛函 $H(f)$ 单调不增，熵产生为零当且仅当 $f$ 为局部 Maxwellian | 分子混沌仅在统计极限前向成立，并非微逆动力学恒等式 |
| Landau 方程、Fisher 信息与亚热化 | Landau / Fisher Info / Hypocoercivity | 放牧碰撞极限得 Landau 扩散算子；三维空间齐次库仑方程的 Fisher 信息单调不增，适当初值下有整体光滑解；Villani 亚热化结合输运与耗散给出指数返衡 | Chapman–Enskog 展开在强非平衡高 Knudsen 数区域失效 |
| Vlasov–Poisson 与 Landau 阻尼 | Vlasov–Poisson / Landau Damping | 长程平均场无碰撞动力学；即使无耗散与熵增，在线性稳定的均匀平衡附近，相混合仍使解析小扰动的电场指数衰减（线性与 Mouhot–Villani 非线性 Landau 阻尼） | 低正则 Sobolev 扰动可被等离子体回波放大，非线性阻尼需解析/Gevrey 正则性 |

## 严格量子力学与量子统计（第 7–10 章）




**表 A.3：严格量子力学、散射理论与半经典渐近核心术语速查表（第 7–8 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python 速查与反例提示 |
| --- | --- | --- | --- |
| POVM、Weyl 关系与 Stone–von Neumann | POVM / Gleason / Stone–von Neumann | 密度算子为迹一正算子；Gleason 定理在 $\dim{\mathcal{H}}\ge 3$ 锁定概率测度；有限自由度正则不可约 Weyl 表示唯一酉等价于 Schrödinger 表示 | 无限自由度场论中 Stone–von Neumann 失效，出现非等价表示 |
| Kato–Rellich、KLMN 与 HVZ | Kato–Rellich / KLMN / HVZ | 相对界 $<1$ 保自伴性（涵盖库仑氢原子）；KLMN 用二次型处理更奇异势；HVZ 锁定多体本质谱起于最低双团簇阈值 | 仅对称算子不自动自伴，亏指数不等时无自伴扩张 |
| 解析微扰、Borel 求和与绝热相位 | Kato Analytic / Borel Sum / Berry Phase | A 型解析族的孤立单本征值局部解析；非谐振子级数发散但满足 Watson–Nevanlinna Borel 可和性；绝热演化积累 Berry 相位，实 Berry 曲率在闭曲面上的积分除以 $2\pi$ 给出 Chern 数 | 双井对称势中瞬子隧穿劈裂 $O(e^{-S/\hbar})$ 超越所有微扰幂级数 |
| Feynman–Kac 与 M\o ller 波算子 | Feynman–Kac / M\o ller / RAGE | Trotter–Kato 与 Wiener 测度严格实现虚时路径积分；RAGE 将连续谱刻画为时间平均逃逸态；波算子 $\Omega_\pm$ 交织 $H$ 与 $H_0$ | 长程库仑势普通波算子不存在，须引入对数相位 Dollard 修正 |
| Enss/Mourre、S-矩阵与 Levinson | Enss / Mourre / Jost / Levinson | Kato–Birman、Enss 几何法与 Mourre 正交换子证渐近完备；Jost 函数零点对应束缚态与复极点共振；Levinson 定理连结相移与束缚态个数 | 零能半束缚共振使 Levinson 计数出现额外 $\pi/2$ 偏移 |
| Egorov、Gutzwiller 与量子遍历性 | Egorov / Gutzwiller / Quantum Ergodicity | 半经典演化逼近经典 Hamilton 流；周期轨道迹公式关联态密度振荡；经典遍历流形上几乎全部特征态按 Liouville 测度均匀分布 | 球面/矩形可积台球存在强局域化，体育场台球可出现孤立疤痕态 |




**表 A.4：量子多体理论、DFT 与代数统计力学核心术语速查表（第 9–10 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python 速查与反例提示 |
| --- | --- | --- | --- |
| Fock 空间、Lieb–Thirring 与物质稳定 | Fock / Lieb–Thirring / Stability | 费米子 Pauli 不相容导出动能下界 $T_\Psi\ge c\int\rho^{5/3}$ 与 Dyson–Lenard/Lieb–Thirring 线性广延下界 $E_0\ge -C(N+M)$ | 正负电荷均为等质量玻色子的中性系统按 $-cN^{7/5}$ 坍缩 |
| Thomas–Fermi 与 Hartree–Fock | Thomas–Fermi / Hartree–Fock | TF 泛函严格凸却具 Teller 无成键定理；HF 限制在单 Slater 行列式并满足 Lieb 变分原理 | 解离极限下限制性 RHF 失真，须破缺自旋对称（UHF）或引入多参考 |
| BEC、Gross–Pitaevskii 与 Bogoliubov | BEC / Gross–Pitaevskii / Bogoliubov | 稀薄玻色气 GP 极限实现 $100\%$ 凝聚（Lieb–Seiringer 定理）；Bogoliubov 变换导出线性声子谱与 Landau 临界超流速度 | 理想玻色气体在热力学极限下的 Landau 临界速度为零，并非真正超流体 |
| Hohenberg–Kohn、Lieb 与 Kohn–Sham | HK / Lieb Duality / Kohn–Sham / SCE | 基态密度在相差常数的意义下决定外势；Levy–Lieb 约束搜索与 Lieb 凸对偶补齐 $v$-可表示性漏洞；强关联 SCE-DFT 等价于多边缘最优传输 | LDA/GGA 近似存在自相互作用误差与带隙低估 |
| 准局域代数与 Lieb–Robinson 界 | Quasilocal $C^*$ / Lieb–Robinson | 有限程格点相互作用诱导热力学自同构流与有效光锥速度 $v_{\mathrm{LR}}$；有一致能隙的唯一基态服从 Hastings 指数聚类与一维面积律 | 幂律长程衰减势可突破严格指数光锥，产生代数拖尾 |
| KMS 态、模流与 GKSL 开放系统 | $\beta$-KMS / Tomita–Takesaki / GKSL | KMS 条件刻画无穷体热平衡，蕴含 Pusz–Woronowicz 完全被动性，模流 $\sigma_t^\omega=\alpha_{-\beta t}$；有限维连续 CPTP 半群生成元有 GKSL 形式，表示不唯一 | 仅正映射不足以保证与辅助系统复合仍正，必须满足完全正性（CP） |

## 统计力学、相变与量子场论（第 11–15 章）




**表 A.5：经典统计力学、Ising/Potts 精确解、反射正性与重正化群核心术语（第 11–12 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python 速查与反例提示 |
| --- | --- | --- | --- |
| Gibbs 测度、DLR 与变分原理 | Gibbs Measure / DLR / Variational | 相容条件概率规格定义无限体 Gibbs 态，组成 Choquet 单纯形；Lanford–Ruelle 定理将平移不变 Gibbs 态刻画为压强变分公式的取极测度 | 相变即同一规格下存在多个不同极端 Gibbs 测度 |
| Dobrushin 唯一性、团簇展开与 Peierls | Dobrushin / Cluster Expansion / Peierls | Dobrushin 收缩保证唯一性；高温团簇展开的一致收敛给出压强解析性；二维 Ising 低温由 Peierls 轮廓计数证自发磁化 | 局域 Metropolis 在临界点附近遭遇临界慢化，需 Swendsen–Wang 团簇翻转 |
| Mermin–Wagner、BKT 与 Lee–Yang | Mermin–Wagner / BKT / Lee–Yang | $d\le 2$ 短程模型正温下无连续对称性自发破缺；二维 XY 呈涡旋解绑 BKT 拓扑相变；铁磁 Ising 配分函数零点全落于复逸度单位圆 | Mermin–Wagner 排除常规长程序，却允许幂律衰减的 BKT 准长程序 |
| Kramers–Wannier、Kac–Ward 与 Onsager | KW Duality / Kac–Ward / Onsager | 正方格单位耦合下由对偶与临界点唯一性得 $\sinh(2\beta_c)=1$；Kac–Ward 行列式导出 Onsager 精确自由能与比热对数发散（$\alpha=0$） | 一维短程 Ising 在任意正温无相变，不可套用平均场 $\beta_c=1/2$ |
| 关联不等式、反射正性与红外界 | GKS–GHS / Reflection Positivity / FSS | GKS/FKG/GHS 与随机电流切换控制关联单调性；格点反射正性导出 Fröhlich–Simon–Spencer 红外界与 $d\ge 3$ 连续对称破缺 | 反射正性取决于跨反射面的耦合结构，部分长程模型也满足 |
| Wilson RG、$\varepsilon$-展开与 Potts 二分 | Wilson RG / Wilson–Fisher / Potts | 粗粒化与重标度将算符分为相关、边缘、无关；$\varepsilon=4-d$ 给非平凡不动点；二维 Potts 在 $q\le 4$ 连续、$q>4$ 一级相变 | 短程 $\phi^4$ 模型在 $d_c=4$ 处可有对数修正 |




**表 A.6：公理化 QFT、微扰重正化、构造场论与二维 CFT/VOA 核心术语（第 13–15 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python 速查与反例提示 |
| --- | --- | --- | --- |
| Wigner 分类、Wightman 与 CPT | Wigner / Wightman / CPT / Spin–Stat | 正能有质量与无质量有限螺旋度表示按质量与自旋或螺旋度分类；Wightman 公理经复 Lorentz 延拓导出 CPT 与自旋–统计定理 | Haag 无相互作用定理：在 Wightman 假设下，与自由场等时酉等价的标量场必为自由场 |
| OS 欧氏公理与 AQFT 局域网 | Osterwalder–Schrader / Haag–Kastler | OS 公理将欧氏关联函数重构为 Minkowski 场论；Reeh–Schlieder 示真空全空间纠缠，Bisognano–Wichmann 给 Unruh 热流 | 有质量自由场的类空两点函数有指数拖尾，微观因果性靠对易子为零保障 |
| Wick 正规序、BPHZ 与 Hopf 代数 | Wick / Power Counting / BPHZ / CK Hopf | 表面发散度区分超可重正/可重正/非可重正；BPHZ 森林公式与 Connes–Kreimer Hopf 代数反极递归抵消全部子图发散 | 重正化微扰级数一般只是渐近级数；Borel–Padé 重求和可用于超可重正模型，某些四维理论可受重正子奇点阻碍 |
| Callan–Symanzik 与 $P(\phi)_2$ 构造 | Callan–Symanzik / Hypercontractivity | $\beta$-函数刻画跑动耦合；Nelson 超收缩性与 Wick 抵消给出二维半有界多项式相互作用 $P(\phi)_2$ 的严格概率测度 | 三维 $\phi^4_3$ 需对数发散质量抵消项，远超纯 Wick 正规序 |
| Virasoro、OPE、Kac 与最小模型 | Virasoro / OPE / Kac Det / Minimal Model | 中心扩张与 Schwarzian 反常定柱面 Casimir 能量；Kac 行列式与 FQS 定理锁定 $c<1$ 幺正最小模型；Verlinde 公式对角化融合环 | $c\ne0$ 时 $T(z)$ 是准主场，局部变换有 Schwarzian 附加项 |
| 仿射 Kac–Moody、WZW 与 VOA | Sugawara / KZ / VOA / Zhu Algebra | 仿射流代数经 Sugawara 构造生成 Virasoro；手征共形块满足 KZ 平坦联络；VOA 及其 Zhu 代数代数化手征 CFT 与 MTC | 临界能级 $k=-h^\vee$ 处 Sugawara 归一化分母为零（Feigin–Frenkel 中心） |

## 几何与拓扑物理（第 16–19 章）




**表 A.7：规范场论几何与超对称 Witten–Morse 理论核心术语速查表（第 16–17 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python 速查与反例提示 |
| --- | --- | --- | --- |
| Gribov 阻碍、FP 与 BRST/BV | Gribov–Singer / FP / BRST / BV | 非阿贝尔规范轨道丛无全局光滑截面；Faddeev–Popov 鬼场提升为幂零 BRST 算子 $Q_B^2=0$（Chevalley–Eilenberg 上同调）及 BV 主方程 | 仅凭经典约束消元在开代数/可约规范下失效，须上升至 BV 反括号 |
| BPST 瞬子、ADHM 与磁单极子 | BPST / ADHM / 't Hooft–Polyakov | 自对偶方程 $F=\pm *F$ 饱和 Bogomolny 界 $8\pi^2\|k\|/g^2$；ADHM 以线性代数参数化瞬子模空间；Higgs 破缺给出磁单极子与 ANO 涡旋 | 仅局部微扰无法看到 $\theta$-真空与瞬子非微扰隧穿效应 |
| ABJ 手征反常与格点规范 | Fujikawa / Descent / Elitzur | 路径积分费米测度不具手征不变性，Fujikawa 雅可比等价于 Atiyah–Singer 指标与 Stora–Zumino 下降链；Elitzur 定理排斥局域规范自发破缺 | 手征规范反常若在全体费米子间未抵消将破坏幺正性与规范不变性 |
| SUSY QM 与 Witten 指标 | SUSY QM / Witten Index | $H=\{Q,Q^*\}$ 致正能态玻色–费米严格配对，热算子迹类时指标与 $\beta$ 无关，对连续 Fredholm 形变不变 | 仅有谱隙不能保证热算子迹类，连续谱下需另行讨论正则化迹 |
| Witten 形变、IMS 与 Morse 不等式 | Witten Laplacian / IMS / Morse–Witten | 共轭微分 $d_t=e^{-tf}de^{tf}$ 在大 $t$ 借 IMS 局域化至临界点谐振子，证弱/强 Morse 不等式；梯度流瞬子给出 MSW 边界算子 | 临界点退化（非 Morse 函数）或非横截梯度流破坏 MSW 复形构造 |
| 等变上同调与 DH 局域化 | Equivariant Cohomology / ABBV / DH | Cartan 微分 $d_X=d-\iota_X$ 将 $S^1$-等变积分局域化至不动点集（ABBV）；哈密顿圆周作用诱导 Duistermaat–Heckman 驻相精确性 | 一般振荡积分的驻相展开有高阶渐近余项，哈密顿圆周作用的动量映射使其全部消失 |




**表 A.8：Chern–Simons、TQFT、配边假说与同调镜像对称核心术语速查表（第 18–19 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python 速查与反例提示 |
| --- | --- | --- | --- |
| Atiyah–Segal 公理与 2D TQFT | TQFT / Frobenius Algebra / State-Sum | 2D 定向配边对称幺半函子等价于交换 Frobenius 代数；强可分对称 Frobenius 代数经三角剖分给出二维态和 TQFT | 缺少交换性或非退化配对仅给出开弦/缺边界的弱结构 |
| Chern–Simons、能级与 Wilson 圈 | Chern–Simons / Level / Wilson / Jones | 大规范变换迫使 $\mathrm{SU}(N)$ 能级 $k\in{\mathbb{Z}}$；$S^3$ 中 $\mathrm{SU}(2)_k$ 基础表示的 Wilson 圈给出框化 Jones 多项式与绞结关系 | 三维 Chern–Simons 具框化反常，变更 2-框化带来相位 $e^{2\pi i c_-/24}$ |
| MTC、RT 不变量与配边假说 | MTC / Reshetikhin–Turaev / Cobordism | 幺正 MTC 的 $S,T,F,R$ 数据由手术公式构造 RT 三维流形不变量；配边假说以全可对偶对象分类完全扩展框化 TQFT；凝聚态实现任意子拓扑序 | $\mathrm{SU}(2)_2$ 与 Ising 共享融合环与 $S$-矩阵，但拓扑自旋与手征中心荷不同 |
| 稳定映射与 GW 不变量 | Stable Map / Virtual Class / GW | Kontsevich 模空间 $\overline{\mathcal{M}}_{g,n}(X,\beta)$ 携虚基本类，积分上同调拉回定义有理 GW 不变量与零亏格势函数 $F_0$ | 因自同构与多覆叠贡献，GW 不变量一般为有理数，非直接曲线整数计数 |
| 量子上同调、WDVV 与 Frobenius 流形 | Quantum Cohomology / WDVV / Frobenius | 三点 GW 定义 Novikov 环上的结合量子积 $\star$；WDVV 方程等价于 Dubrovin 平坦变形联络，递归锁定 $\mathbb{P}^2$ 全部有理曲线数 $N_d$ | 小量子上同调仅取二阶上同调参数，大势函数方体现完整 WDVV 对称 |
| 镜像对称、Picard–Fuchs、SYZ 与 HMS | CY3 Mirror / Picard–Fuchs / SYZ / HMS | 五次镜像族周期 Picard–Fuchs 方程与 Yukawa 耦合预言 $2875, 609250, \dots$；SYZ 猜想以对偶特殊拉格朗日环面纤维化解释镜像，HMS 猜想给出 $D^\pi\mathcal{F}(X)\simeq D^b\mathrm{Coh}(X^\vee)$ | Yukawa 耦合的 $q$-展开须扣除 Aspinwall–Morrison 多覆叠方得整数 BPS 不变量 |
