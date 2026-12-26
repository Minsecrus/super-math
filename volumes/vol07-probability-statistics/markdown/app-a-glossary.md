# 附录 A 概率统计核心术语速查词典

本附录按编章脉络收录第七卷全部五编（第 1–19 章）的核心术语中英对照、数学定义、关键结论与数值验证/反例提示。

## 测度概率、鞅论与随机分析（第 1–3 章）




**表 A.1：测度概率、遍历论、鞅论与随机分析核心术语速查表（第 1–3 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python 速查与反例提示 |
| --- | --- | --- | --- |
| 极限定理谱与 Cramér LDP | SLLN / CLT / Berry–Esseen / Cramér LDP | SLLN 给几乎必然收敛，有限三阶绝对矩下 Berry–Esseen 给 $O(n^{-1/2})$ 正态逼近，Cramér 给 $e^{-nI(x)}$ 指数尾与 Legendre 速率函数 | 重尾分布无有限 MGF 时 Cramér 失效，能否用稳定律取决于吸引域 |
| 保测系统与遍历定理 | Ergodic System / Birkhoff / KS Entropy | Poincaré 复现，遍历情形下两种遍历定理将时间平均等同于空间平均；KS 熵与 SMB 定理刻画渐近等分 | 无理旋转遍历却不混合；混合强于弱混合强于遍历 |
| Feller 半群与 Lévy–Khintchine | Feller Semigroup / Lévy–Khintchine | Markov 转移半群由 Hille–Yosida 生成元刻画；无穷可分特征指数由漂移、高斯方差与 Lévy 跳跃测度唯一分解 | 无穷变差的小跳和不绝对收敛 |
| 条件期望、鞅与 Doob 收敛 | Conditional Expectation / Martingale / Doob | Radon–Nikodym 定义 $\mathbb{E}[X\mid\mathcal{G}]$；Doob 上穿引理推 $L^1$ 有界鞅 a.s. 收敛；UI 鞅等价于 $L^1$ 收敛与闭鞅 | 独立同分布、非恒定的正因子均值为 $1$ 时，$M_n=\prod_{k=1}^n\xi_k$几乎必然趋于 $0$，示非 UI 质量逃逸 |
| 停时、可选停时与 Doob–Meyer | Stopping Time / OST / Doob–Meyer | 停时 $\{\tau\le t\}\in\mathcal{F}_t$；有界或 UI 条件下 $\mathbb{E}[M_\tau]=\mathbb{E}[M_0]$；右连左极 D 类下鞅唯一分解为局部鞅加可预测增过程 | 无界停时倍投策略与一维布朗首达时破坏可选停时等式 |
| 布朗运动与二次变差 | Brownian Motion / Quadratic Variation | Kolmogorov–Chentsov 给连续修正，Donsker 定理给弱收敛；轨道 $\alpha<1/2$ Hölder 连续、处处不可微且 $[B]_t=t$ | 路径无穷全变差使经典 Riemann–Stieltjes 积分失效 |
| Itô 积分、Girsanov 与 Malliavin | Itô Calculus / Girsanov / Malliavin | Itô 等距与 Itô 公式含二阶修正项；Novikov 条件下 Girsanov 消去漂移；Malliavin 分部积分证 Hörmander 次椭圆光滑密度 | Itô 积分保鞅性但非坐标不变，Stratonovich 反之 |
| 随机滤波、HJB 与粗糙路径 | Kalman–Bucy / HJB / Rough Path | Kallianpur–Striebel 与 Riccati 方程解线性滤波；动态规划导 HJB 粘性解；Lyons 粗糙路径借二阶迭代积分与 Signature 处理 $H\in(1/3,1/2]$ 驱动 | 仅凭原始路径无法定义低正则路径积分，须补齐 Lévy 面积提升 |

## 高维概率、随机矩阵与现代统计理论（第 4–6 章）




**表 A.2：高维集中、随机矩阵基础、统计推断与极小极大理论速查表（第 4–6 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python 速查与反例提示 |
| --- | --- | --- | --- |
| 亚高斯集中与矩阵 Bernstein | Sub-Gaussian / Matrix Bernstein / JL | MGF 导出 Hoeffding/Bernstein/McDiarmid 尾界；Lieb 凹性推矩阵 Bernstein；JL 保持 $N$ 点距离仅需 $k=O(\varepsilon^{-2}\ln N)$ | 高维球面质量集中于赤道；重尾分布缺乏指数尾界 |
| Wigner 半圆与 MP 律 | Wigner Semicircle / Marchenko–Pastur | 标准化 Wigner 阵的经验谱收敛于 $\frac{1}{2\pi}\sqrt{4-x^2}$；高维样本协方差（$d/n\to c$）谱服从 MP 律；Stieltjes 变换与 Catalan 配对定体谱 | 经验谱弱收敛不能排除少量离群特征值 |
| 指数族与信息几何 | Exponential Family / Info Geometry | 对数配分 $A(\theta)$ 凸共轭连接自然与均值参数；Fisher–Rao 度规与 $\alpha$-联络诱导 Bregman 对偶与自然梯度 | 奇异模型与可变支集分布使 Fisher 信息阵退化或失效 |
| UMVUE、三大检验与 GLM | UMVUE / LRT–Wald–Score / GLM | Rao–Blackwell 与 Lehmann–Scheffé 唯一定 UMVUE；NP 引理给最强检验，正则零假设下三大统计量均渐近服从 $\chi^2_r$；GLM 典范连接使对数似然凹 | Wald 检验不具重参数化不变性；重尾噪声下 OLS 远逊稳健 M-估计 |
| 高维 Lasso 与 James–Stein | Lasso / RE Condition / James–Stein | 限制特征值（RE）条件下 Lasso 达 $O(\sigma\sqrt{s\log d/n})$ 误差界；$d\ge 3$ 时 James–Stein 压缩在全空间严格占优 MLE | 相关性过高破坏 RE 条件；Lasso 估计存在软阈值偏倚 |
| Le Cam、Fano 与 Assouad | Le Cam / Fano / Assouad Lower Bounds | $f$-散度、Pinsker 与数据处理不等式导出两点/多假设/超立方体极小极大下界；高斯均值估计下界 $\Omega(\sigma^2 d/n)$ | 非参数 $d$ 维 $\beta$-光滑类率 $\Theta(n^{-2\beta/(2\beta+d)})$ 遭维数灾难 |
| Dudley 链化与局部复杂度 | Dudley Chaining / Donsker / Local Rad. | 覆盖数熵积分控经验过程上确界；VC/Sauer–Shelah 与 PAC–Bayes 给泛化界；局部 Rademacher 与 Bernstein 条件可改善速率 | 单尺度 $\varepsilon$-网损失对数因子；过参数化时一致界可能无信息 |
| 算法稳定性与低次硬度 | Algorithmic Stability / Low-Degree | Bousquet–Elisseeff 一致稳定性 $\beta_n$ 直接控泛化；低次多项式似然比刻画植入团与稀疏 PCA 计算–统计间隙 | 正则化与早停赋予的稳定性可脱离假设类容量解释泛化 |

## 大偏差、随机过程进阶与随机几何（第 7–10 章）




**表 A.3：大偏差、分枝合并、Cutoff 截断、Lévy/Dirichlet 型、SPDE 与随机几何（第 7–10 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python 速查与反例提示 |
| --- | --- | --- | --- |
| 抽象 LDP、收缩原理与 Varadhan | Abstract LDP / Contraction / Varadhan | 优良速率函数 $I$ 控制闭集上界与开集下界；连续映射经收缩原理传递 LDP；Varadhan 引理与 Bryc 逆定理建立指数积分等价性 | 缺乏指数紧性时弱 LDP 不能自动提升为全空间强 LDP |
| Gärtner–Ellis、Sanov 与 DV | Gärtner–Ellis / Sanov / Donsker–Varadhan | 本性光滑标度对数 MGF 的 Legendre 变换给相依过程 LDP；Sanov 以相对熵 $\mathrm{KL}(\nu\\|\mu)$ 刻画经验测度；DV 给 Markov 占据测度 LDP | 非暴露点处 Gärtner–Ellis 下界可能与上界分离 |
| Schilder 与 Freidlin–Wentzell | Schilder / Freidlin–Wentzell / Quasipotential | 单位扩散系数时作用量 $S_T(\phi)=\frac{1}{2}\int\|\dot\phi-b(\phi)\|^2\,\mathrm{d} t$；准势 $V(x,y)$ 控制亚稳态逃逸时间与 Eyring–Kramers 定律 | 非梯度流的最可能逃逸路径未必沿反向漂移，可用 gMAM 求解 |
| 分枝过程与连续随机树 | Galton–Watson / Kesten–Stigum / CRT | 有限正方差临界分枝的存续概率为 $\Theta(1/n)$，条件极限服从 Yaglom 指数律；超临界 Kesten–Stigum 判据为 $\mathbb{E}[L\log L]<\infty$；重标度临界树收敛至 Aldous CRT | 仅 $\mathbb{E}[L]<\infty$ 不足以保证超临界极限非退化 |
| Kingman 合并与 Ewens 抽样 | Kingman Coalescent / Ewens / CRP | 两两速率 $1$ 合并具备“从无穷坠落”性质；Watterson 树长 $\mathbb{E}[L_n]=2H_{n-1}$；突变诱导 Ewens 抽样、中国餐馆过程与 Poisson–Dirichlet 分布 | 单组多重合并用 $\Lambda$，多组同时合并用 $\Xi$ |
| 路径耦合与 Cutoff 截断 | Path Coupling / Strong Stationary / Cutoff | Bubley–Dyer 由邻接收缩推全局耦合；强平稳停时给全变差上界；超立方体与鸽尾洗牌呈现 Cutoff，后者截断时刻约为 $\frac32\log_2 n$ | 乘积条件 $t_{\mathrm{rel}}=o(t_{\mathrm{mix}})$ 仅为 Cutoff 必要非充分条件 |
| Lévy、Dirichlet 型与正则性结构 | Lévy–Itô / Dirichlet Form / Regularity Struct. | Lévy–Itô 路径分解与 Wiener–Hopf 因子分解；Beurling–Deny 与 Fukushima 分解连通 Dirichlet 型与 Hunt 过程；Da Prato–Debussche 与正则性结构经 Wick 重正化求解奇异 SPDE（$\Phi^4_2$） | 二维 $\Phi^4_2$ 朴素离散不加 Wick 反项 $C_N$ 会坍缩至平凡解 |
| 点过程、DPP 与随机几何 | Palm / DPP / Hyperuniformity / Boolean | Slivnyak–Mecke 刻画 Poisson Palm 测度；Macchi–Soshnikov 给 DPP 存在唯一性，Ginibre 点过程的计数方差呈周长标度；平面 Poisson–Voronoi 典型胞腔平均 $6$ 边，Cauchy–Crofton 与布尔模型刻画连续渗流 | 独立稀疏化会破坏超均匀性；DPP 核特征值须落于 $[0,1]$ |

## 临界相变、随机矩阵进阶与统计物理概率（第 11–14 章）




**表 A.4：随机矩阵进阶、渗流、SLE/GFF/LQG、KPZ 与自旋玻璃核心术语（第 11–14 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python 速查与反例提示 |
| --- | --- | --- | --- |
| 正交多项式与 Tracy–Widom | Christoffel–Darboux / Fredholm / TW | Gaudin–Mehta 行列式核在体/边缘缩放收敛至正弦核与 Airy 核；$F_2(s)=\det(I-K_{\mathrm{Ai}})$ 由 Painlevé II 刻画，边缘涨落 $O(n^{-2/3})$ | Bornemann Nyström 求积高精度算 $F_2$；四阶矩不匹配会致有限样本偏移 |
| BBP 相变与最优奇异值收缩 | BBP Transition / Gavish–Donoho | 尖峰 Wishart 阵当 $\theta>\sqrt{c}$ 时主特征值跃出 MP 体谱呈高斯涨落，特征向量与真信号的极限重叠非零；Gavish–Donoho 给最优非线收缩 | $\theta\le\sqrt{c}$ 时极限重叠为零；超临界涨落失去普适性 |
| 局部半圆律、DBM 与自由 $S$-变换 | Local Law / Dyson BM / $S$-Transform | 局部半圆律给特征值刚性，Dyson 布朗运动短时局域平衡配合四阶矩比较证普适性；Voiculescu $S$-变换将自由乘性卷积化为逐点乘法 | 自由独立阵之和用 $R$-变换，之积用 $S$-变换 |
| 渗流 FKG/BK 与锋利相变 | FKG / BK / Margulis–Russo / Sharpness | 递增事件满足 Harris–FKG 正关联，互斥发生服从 BK/Reimer 不等式；Margulis–Russo 与 OSSS 证锋利相变 $p_T=p_c$ 与亚临界指数衰减 | 仅单调递增事件方能套用原始 BK，一般事件需 Reimer 定理 |
| RSW、Kesten、Cardy 与 FK 簇 | RSW / Kesten $p_c=1/2$ / Cardy / FK | RSW 穿越界配合平面自对偶证 $p_c({\mathbb{Z}}^2)=1/2$；Smirnov 证三角格 Cardy 共形公式；Edwards–Sokal 将 FK 随机簇耦合 Potts 模型 | 方格 FK 模型在 $1\le q\le 4$ 连续相变，在 $q>4$ 呈现一级不连续相变 |
| $\mathrm{SLE}_\kappa$ 相图与虚几何 | $\mathrm{SLE}_\kappa$ / Rohde–Schramm / Imaginary Geom. | Loewner 链由 $\sqrt{\kappa}B_t$ 驱动；$\kappa\le 4$ 简单曲线、$4<\kappa<8$ 自触、$\kappa\ge 8$ 填满空间，Beffara 维数 $2\wedge(1+\kappa/8)$；$\mathrm{SLE}_4$ 为 GFF 等高线 | $\kappa=6$ 具局域性（渗流界面），$\kappa=8/3$ 具共形限制性（SAW） |
| 二维 GFF、GMC 与 LQG | 2D GFF / GMC / LQG / Mating of Trees | 对数关联广义随机场，圆平均为布朗运动；重正化指数测度 GMC 在 $\gamma<2$ 非退化，满足 LQG 共形协变、KPZ 关系与配对树等价 | 临界 $\gamma=2$ 需额外导数重正化，$\gamma>2$ 测度坍缩为零 |
| KPZ 固定点与 SK 自旋玻璃 | KPZ / TASEP / Airy Line / SK / Parisi | Cole–Hopf 解 KPZ 方程，TASEP/LPP 呈 $t^{1/3}$ 涨落与 Airy 线系综；Guerra 插值、Ruelle 概率级联与 Ghirlanda–Guerra 恒等式导出 Parisi 公式与 Panchenko 超度量性 | 形式化 KPZ 非线性项 $(\partial_x h)^2$ 逐点无定义；退火自由能低温严格高于淬火值 |

## 现代数理统计扩展（第 15–19 章）




**表 A.5：因果推断、实验设计、多重检验、随时有效推断与时间序列核心术语（第 15–17 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python 速查与反例提示 |
| --- | --- | --- | --- |
| 潜在结果、倾向得分与 AIPW | Potential Outcomes / Propensity / AIPW | SUTVA、可忽略性与重叠性下 Rosenbaum–Rubin 降维至 $e(X)$；AIPW 具双重稳健性；工具变量识别局部平均处理效应（LATE） | 弱工具变量放大偏倚；DID 依赖平行趋势假设 |
| 结构因果模型与 $do$-演算 | SCM / $d$-Separation / $do$-Calculus | DAG 截断因子分解定义干预分布；Pearl 三条 $do$-演算规则完备判定因果可识别性，导出后门与前门调整公式 | 控制碰撞节点或 M-结构反会引入 Berkson 虚假相关 |
| 半参数有效界、DML 与 ICP | EIF / Cross-Fitted DML / ICP | 有效影响函数定半参数方差下界；在余项速率条件下，正交得分加交叉拟合可使 DML 达根 $n$ 收敛；多环境不变预测（ICP）给出因果父集的置信子集 | 忽略交叉拟合的高维机器学习插值会破坏 $\sqrt{n}$-渐近正态性 |
| 随机化与最优实验设计 | Randomization / D-G-A-E Optimal / KW | Neyman 有限总体方差估计；信息阵最优准则下 Kiefer–Wolfowitz 定理证明 D-最优与 G-最优等价 | 精确离散分配与连续近似设计在小样本下存在舍入差 |
| FDR、BH–BY 与 Knockoff | FWER / FDR / BH–BY / Knockoff | BH 过程在独立或 PRDS 下控 $\mathrm{FDR}\le q$，BY 修正适用任意相依；Model-X Knockoff+ 借成对交换性控制高维变量选择 FDR | 负相关下未修正 BH 可能超标；Model-X 构造依赖协变量分布 |
| e-过程、随时有效与保形预测 | e-Process / Anytime-Valid / Conformal | Ville 不等式使检验超鞅在任意数据依赖停时保第一类错误；分裂保形借可交换性给有限样本无分布覆盖 $\ge 1-\alpha$ | 传统固定样本 $p$-值在可选窥探下假阳性剧增；保形默认仅保边缘而非条件覆盖 |
| 谱表示、ARMA/GARCH 与 Kalman | Herglotz–Wold / ARMA–GARCH / Kalman | Herglotz 谱表示与 Wold 分解，Szegő–Kolmogorov 定一步预测误差；GARCH 刻画波动聚集；Kalman–RTS 给线性高斯状态最优滤波平滑 | 原始周期图方差不随 $n$ 衰减（不一致）；独立随机游走回归产生虚假高 $R^2$ |




**表 A.6：生存分析、非参数贝叶斯、代数统计与奇异学习理论核心术语（第 18–19 章）**


| 中文术语 | English Term | 数学定义 / 关键结论 | Python 速查与反例提示 |
| --- | --- | --- | --- |
| 计数过程、KM 与 Cox 偏似然 | Counting Process / Kaplan–Meier / Cox | 独立右删失下 Nelson–Aalen 与 KM 满足 Duhamel 鞅表示；Rebolledo 鞅 CLT 推 Greenwood 方差与 Log-rank 检验；Andersen–Gill 证 Cox 偏似然渐近正态 | 直接丢弃右删失样本严重偏低；风险曲线交叉时 Log-rank 功效崩塌 |
| Dirichlet 过程与断棍构造 | Dirichlet Process / Stick-Breaking / CRP | Ferguson $\mathrm{DP}(\alpha,G_0)$ 可由完全随机测度归一化与 Sethuraman 断棍显式构造且几乎必然离散；边际化得 Pólya 坛、CRP 与 Pitman–Yor 推广 | 离散样本支撑使直接用于连续密度估计须套核混合（DPMM） |
| Schwartz 一致性与 GGV 收缩率 | Schwartz Consistency / GGV Contraction | KL 邻域正先验质量与一致检验推后验弱/强一致；GGV 以筛选集熵与先验质量平衡定量刻画非参数后验收缩率 $\varepsilon_n$ | 无限维中 Bernstein–von Mises 可能失效，贝叶斯可信球未必具有频率覆盖 |
| 环面模型、Birch 与 Markov 基 | Toric Model / Birch / Markov Basis | 离散指数族对应整数矩阵 $A$ 与环面理想 $I_A$；Birch 定理证内部 MLE 唯一；Diaconis–Sturmfels 定理将连通列联表纤维的 Markov 基等同于 $I_A$ 生成元 | 格基仅生成 Laurent 理想，可能令非负整数纤维不连通 |
| 图模型与潜变量可识别性 | Hammersley–Clifford / GGM / Kruskal | 正分布上全局 Markov 性等价于团势能因子分解；高斯图条件独立对应精度阵零元；Kruskal 三阶张量唯一分解判定潜变量可识别 | 含零概率单元格时 Hammersley–Clifford 可失效 |
| 奇点消解、RLCT 与 WAIC/WBIC | Hironaka Resolution / RLCT / WAIC–WBIC | Hironaka 奇点消解将 KL 零点化为法正交叉单项式，状态 Zeta 极点定实对数正则阈值 $\lambda$；Watanabe 主定理给自由能 $nS_n+\lambda\log n-(m-1)\log\log n+O_{{\mathbb{P}}}(1)$，WAIC/WBIC 免先知 $\lambda$ | 奇异模型（如尖点 $(w_1^2-w_2^3)^2$ 之 $\lambda=5/12$、神经网络）上常规 AIC/BIC 的正则推导失效 |
