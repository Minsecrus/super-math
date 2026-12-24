# 第五卷《超级几何学：流形、曲率、同伦与规范场》

> **Super Geometry: Manifolds, Curvature, Homotopy, and Gauge Fields**  
> 规格：**六编 22 章**（全卷完稿，含 132 道习题及全解） · 镜像语言：**Python**（`NumPy` / `SciPy` 自包含实现测地线、单纯同调、DEC、持续同调、Fukaya $A_\infty$-运算与非交换环面谱三元组；可对接 `PyDEC` · `Ripser`/`Gudhi` · `Geomstats`） · 状态：**全卷完稿**

## 前言与定制教学组件
- 几何学原著蓝本与结构骨架；外微分与曲率符号约定；三套阅读路线。
- **定制四色卡片**：无坐标 vs 局部坐标双栏卡 / 低维标本卡 / 局部→整体障碍诊断卡 / Python 离散几何与拓扑代码镜像。
- **四大试水标本**：$S^1, S^2, T^2, \mathbb{RP}^n$。

## 完整编章细目

### 第一编 光滑流形、外微积分与 de Rham 理论
- **第 1 章 光滑流形、切丛与横截性**：1.1 微分流形、光滑图卡转移、单位分解与 Whitney 嵌入掠影；1.2 切空间、切丛、向量场与浸入/淹没定理；1.3 横截性（Transversality）、Sard 测度零定理、Brouwer 映射度与 Poincaré–Hopf 向量场指标定理；1.4 几何镜像：曲面参数图卡雅可比与数值计算球面映射度（Python / NumPy）· 本章习题。
- **第 2 章 向量场流、Lie 导数与 Frobenius 可积性**：2.1 单参数微分同胚流、Lie 括号与李代数结构（直连卷三 Ch.14）；2.2 Lie 导数、张量场与分布（Distributions）；2.3 Frobenius 可积性定理（向量场对合版本与微分理想版本）；2.4 几何镜像：非完整约束（如平行泊车分布）与 Lie 括号生成新方向可视化（Python）· 本章习题。
- **第 3 章 外微分形式、Stokes 定理与 de Rham 上同调**：3.1 微分 $k$-形式、拉回 $f^*$、外微分 $d^2=0$、Cartan 魔术公式 $\mathcal{L}_X = d\iota_X + \iota_X d$ 与李群 Maurer–Cartan 形式；3.2 流形定向、流形积分与广义 Stokes 定理（呼应卷一 Ch.8 余楔刻画）；3.3 de Rham 上同调、同伦不变性与 Poincaré 引理（局部闭 $\Rightarrow$ 局部恰当的整体障碍）；3.4 几何镜像：穿孔平面闭而不恰当 1-形式的环路积分数值检验（Python / SciPy）· 本章习题。

### 第二编 Riemann 几何、度量曲率、伪 Riemann 与辛拓扑
- **第 4 章 仿射联络、Levi-Civita 联络与 Cartan 活动标架**：4.1 黎曼度规、仿射联络、协变导数与挠率张量；4.2 黎曼几何基本定理（Levi-Civita 联络存在唯一性与 Koszul 公式）与 Cartan 活动标架结构方程（为 Ch.15 主丛曲率铺路）；4.3 测地线方程、沿曲线平行移动与完整群（Holonomy Group）；4.4 几何镜像：球面与环面测地线求解及三角形平行移动角亏仿真（Python / Geomstats）· 本章习题。
- **第 5 章 曲率张量、变分公式、极小曲面与比较定理**：5.1 Riemann/Ricci/标量曲率张量、子流形第二基本形式（Gauss–Codazzi 方程）与面积第一/二变分及极小曲面；5.2 指数映射、Gauss 引理、测地线第一/二变分与 Jacobi 场；5.3 Hopf–Rinow 完备性定理、Bonnet–Myers 直径界与 Bishop–Gromov 体积比较定理；5.4 几何镜像：Jacobi 场共轭点追踪、极小悬链面与常曲率模型空间（$S^n, \mathbb{R}^n, \mathbb{H}^n$）体积增长对比（Python）· 本章习题。
- **第 6 章 几何流与伪 Riemann 时空导引**：6.1 Ricci 流方程 $\partial_t g = -2\mathrm{Ric}$、短时存在性、二维均匀化与 Perelman 熵/三维手术鸟瞰（呼应 Ch.13 几何化）及平均曲率流（MCF）；6.2 伪 Riemann 流形与 Lorentz 度规（类时/类光/类空因果结构）；6.3 Einstein 场方程、Schwarzschild 真空解与测地偏离；6.4 几何镜像：二维离散曲面 Ricci 流共形均匀化与 Schwarzschild 光线偏折数值追踪（Python / SciPy）· 本章习题。
- **第 7 章 度量几何、Gromov–Hausdorff 收敛与综合曲率**：7.1 长度空间、测地空间与 Alexandrov / $\mathrm{CAT}(k)$ 非光滑截面曲率比较几何；7.2 Gromov–Hausdorff 距离、Gromov 预紧性定理与流形塌缩直觉；7.3 Lott–Sturm–Villani 综合 Ricci 曲率界 $\mathrm{CD}(K,N)$：通过熵在 Wasserstein 测地线上的位移凸性定义非光滑曲率（直连卷六 Ch.17 最优传输）；7.4 几何镜像：离散点集/图度量空间的 Gromov–Hausdorff 近似与树空间 $\mathrm{CAT}(0)$ 三角形细瘦检验（Python / NumPy）· 本章习题。
- **第 8 章 辛流形、Poisson 几何、接触几何与现代辛拓扑**：8.1 辛形式、Darboux 局部标准型、Hamilton 向量场、Poisson 流形（辛叶分解与李群胚直觉）与 Liouville–Arnold 完全可积系统；8.2 群作用的动量映射、Marsden–Weinstein 辛约化与接触几何（Contact Form）；8.3 现代辛拓扑前沿：拉格朗日子流形、Gromov 非挤压定理（辛容量）、伪全纯曲线与 Arnold 猜想 / Floer 同调导引（呼应 Ch.17 Morse 理论）；8.4 几何镜像：刚体自由旋转的相空间约化、辛相流守恒与非挤压相体积投影可视化（Python）· 本章习题。

### 第三编 代数拓扑、同伦论与低维拓扑
- **第 9 章 基本群、覆叠空间与 Seifert–van Kampen 定理**：9.1 道路同伦、基本群 $\pi_1(X,x_0)$ 与函子性（呼应卷一 Ch.3 Brouwer 定理）；9.2 覆叠空间分类、万有覆叠与拓扑 Galois 对应（呼应卷一 Ch.7 余单子）；9.3 Seifert–van Kampen 定理（调用卷三 Ch.2 自由群与群自由融积）与曲面基本群计算；9.4 拓扑镜像：有限图覆叠空间与多边形粘合曲面基本群关系约化（Python）· 本章习题。
- **第 10 章 同调、上同调环与 Poincaré 对偶**：10.1 CW 复形、奇异与胞腔同调、切除公理、Mayer–Vietoris 长正合列（调用卷一 Ch.10）与 Lefschetz 不动点定理；10.2 上同调群、杯积（Cup Product）环结构、万有系数定理与 Künneth 公式；10.3 定向流形基本类、Poincaré 对偶与向量丛 Thom 同构；10.4 拓扑镜像：单纯复形边界矩阵求 Betti 数与上同调杯积矩阵计算（延续卷一 Ch.10 代码，Python）· 本章习题。
- **第 11 章 高阶同伦群、纤维化、谱序列与有理同伦论**：11.1 高阶同伦群 $\pi_n$、Serre 纤维化长正合列、Hurewicz 与 Whitehead 定理（调用卷一 Ch.17 模型范畴）；11.2 Eilenberg–MacLane 空间 $K(G,n)$ 与 Serre 谱序列计算范例；11.3 有理同伦论导引：从微分形式到 Sullivan 极小模型（连接 Ch.3 de Rham 上同调与卷三 Ch.17 DGA）；11.4 拓扑镜像：Hopf 纤维化 $S^1 \to S^3 \to S^2$ 的立体投影渲染与球面同伦群查表（Python）· 本章习题。
- **第 12 章 广义上同调、Steenrod 运算、$K$-理论与配边理论**：12.1 上同调运算：Steenrod 平方 $Sq^i$、Steenrod 代数与 Adams 谱序列掠影；12.2 稳定同伦论与谱（Spectra，呼应卷一 Ch.18 稳定 $\infty$-范畴）及拓扑 $K$-理论与 Bott 周期性；12.3 Thom 配边理论（Pontryagin–Thom 构造）与高维流形手术：h-配边定理与 Milnor 怪球 $S^7$ 掠影；12.4 拓扑镜像：射影空间上同调环 Steenrod 运算验证与向量丛 $K$-群稳定等价算例（Python）· 本章习题。
- **第 13 章 低维拓扑：双曲几何、纽结不变量与三/四维流形**：13.1 闭曲面分类、双曲几何模型（$\mathbb{H}^2, \mathbb{H}^3$）、Fuchsian 群与 Teichmüller 空间直觉；13.2 纽结与链环理论：Reidemeister 移动、纽结群、Alexander 多项式与 Kauffman 括号 / Jones 多项式（直连卷一 Ch.12 辫幺半范畴与卷三 Ch.16 量子群 $R$-矩阵）；13.3 三维流形拓扑（Heegaard 分裂、Dehn 手术与 Thurston 八大几何化）与四维流形奇异世界（交截形式、Donaldson 瞬子定理与 Seiberg–Witten 不变量鸟瞰，呼应 Ch.15–16）；13.4 拓扑镜像：用 Kauffman 状态和自动计算三叶结与 8 字结 Jones 多项式及双曲圆盘测地线绘图（Python）· 本章习题。

### 第四编 纤维丛、规范场与示性类
- **第 14 章 向量丛、主 $G$-丛与分类空间**：14.1 纤维丛、向量丛、过渡函数（1-上循环）与拉回丛（调用卷一 Ch.16 Grothendieck 纤维化与拉回构造）；14.2 主 $G$-丛、伴随丛构造与底流形丛结构群约化；14.3 万有丛 $EG \to BG$ 与同伦分类定理 $[M, BG] \cong \mathrm{Prin}_G(M)$；14.4 几何镜像：Möbius 带与实射影丛的过渡函数和截面不可全局非零验证（Python）· 本章习题。
- **第 15 章 主丛联络、曲率与 Yang–Mills 规范理论**：15.1 Ehresmann 联络、水平分布与 $\mathfrak{g}$-值联络 1-形式；15.2 曲率 2-形式 $F = dA + \frac{1}{2}[A, A]$、结构方程（衔 Ch.4.2 活动标架）与 Bianchi 恒等式；15.3 规范变换群、Yang–Mills 作用量与瞬子（自对偶 $F = \pm *F$，呼应 Ch.13.3 Donaldson 模空间）；15.4 几何镜像：二维格点规范场（Lattice Gauge）Wilson 圈与非阿贝尔完整计算（Python / NumPy）· 本章习题。
- **第 16 章 示性类、Spin 旋量丛与 Dirac 算子**：16.1 Chern–Weil 同态：从曲率不变多项式导出示性类；16.2 四大示性类谱系（Euler、Chern、Pontryagin、Stiefel–Whitney 类与分裂原理）；16.3 调用卷三 Ch.1 Clifford 代数：$\mathrm{Spin}(n)$ 双覆叠、Spin/$\mathrm{Spin}^c$ 结构、旋量丛与 Dirac 算子；16.4 几何镜像：Chern 数在二维布里渊区（网格 Berry 曲率积分）的数值计算（Python）· 本章习题。

### 第五编 整体几何综合与计算几何拓扑
- **第 17 章 Hodge 理论与 Morse 理论**：17.1 Hodge 星算子 $*$、余微分 $d^*$、Hodge–Laplacian $\Delta$ 与紧流形 Hodge 分解定理（调用卷二 Ch.16 椭圆正则性）；17.2 Morse 函数、非退化临界点指标与 Morse 引理；17.3 句柄附着（Handle Attachment）、CW 胞腔重构与 Morse 不等式（呼应 Ch.8 Floer 与 Ch.12 h-配边）；17.4 几何镜像：倾斜环面高度函数的临界点指标追踪与 Betti 数验证（Python）· 本章习题。
- **第 18 章 复流形、Kähler 几何与 Calabi–Yau 流形**：18.1 复结构、全纯切丛、$\bar{\partial}$ 算子（衔卷二 Ch.8 多复变）与 Dolbeault 上同调 $H^{p,q}_{\bar{\partial}}(M)$；18.2 Hermite 度规、Kähler 条件（$d\omega = 0$）、Kähler 恒等式与紧 Kähler 流形 Hodge 分解、Hodge 菱形及 Lefschetz 硬定理；18.3 Kodaira 消没与射影嵌入定理及 Ricci 平坦 Kähler 度规：Calabi 猜想与 Yau 存在性定理鸟瞰；18.4 几何镜像：$\mathbb{CP}^1$ 上 Fubini–Study 度规与 Kähler 形式数值验证（Python）· 本章习题。
- **第 19 章 整体几何的终极合流：Atiyah–Singer 指标定理**：19.1 椭圆微分算子的 Fredholm 解析指标 $\mathrm{ind}(D) = \dim\ker D - \dim\mathrm{coker} D$（调用卷二 Ch.12）；19.2 四大经典特例统一：Chern–Gauss–Bonnet、Hirzebruch 符号差、Hirzebruch–Riemann–Roch 与 Dirac 算子 $\hat{A}$-亏格；19.3 热核渐近展开（McKean–Singer 超迹公式，呼应卷一 Ch.13 超范畴与卷二 Ch.16.3 热核）与 Atiyah–Singer 指标定理鸟瞰；19.4 几何镜像：二维曲面 Gauss–Bonnet 积分与离散示性数误差收敛实测（Python）· 本章习题。
- **第 20 章 离散微分几何、计算几何与拓扑数据分析**：20.1 计算几何地基：凸包、Voronoi 图、Delaunay 三角剖分对偶与 Alpha 复形；20.2 单纯网格上的离散外微积分（DEC）：原始/对偶网格、离散外微分、Hodge 星、余切 Laplacian、离散 Gauss 角亏与测地线热方法；20.3 Vietoris–Rips / Alpha 滤过复形、持续同调（Persistent Homology）与条形码/瓶颈距离稳定性定理；20.4 几何拓扑镜像：Delaunay 网格余切 Laplacian 特征模态与点云持续同调求解（Python：`PyDEC` / `Ripser` / `Gudhi`）· 本章习题。

### 第六编 现代辛拓扑与非交换几何
- **第 21 章 现代辛拓扑深入：Floer 同调、Lagrangian 交截与 Fukaya $A_\infty$-范畴**：21.1 伪全纯曲线、能量恒等式与 Gromov 紧性（单调性引理、奇点移去、Fredholm 指标与横截性）；21.2 Hamiltonian 与 Lagrangian Floer 同调及障碍曲率（作用泛函、PSS 同构、Arnold 猜想、Maslov 指标与 $\CP^1$ 赤道/纬圆对比）；21.3 Fukaya $A_\infty$-范畴、正合三角与环面 $T^2$ 显式算例（Stasheff 多面体、扭曲复形、Seidel 正合三角、Jacobi $\theta$-函数与镜像对称）；21.4 代码镜像：环面 $T^2$ 上 $\mu^2$ 矩阵、$\theta$-函数与 $A_\infty$-结合恒等式验证（Python / NumPy）· 本章习题。
- **第 22 章 Connes 非交换几何：谱三元组、循环上同调与 Baum–Connes 鸟瞰**：22.1 谱三元组、非交换环面与 Connes 重构定理（$A_\theta$ 典范迹与导子、换位子范数与测地距离证明）；22.2 非交换积分、Dixmier 迹与循环上同调（$(b, B)$-双复形、SBI 长正合列、Chern--Connes 配对与 Powers--Rieffel 投射）；22.3 局部指标公式、$KK$-理论、Baum--Connes 与物理接口（Connes--Moscovici 公式、Kadison--Kaplansky 猜想、Bellissard IQHE/TKNN 与谱作用量）；22.4 代码镜像：两点距离、Powers--Rieffel 投射与 Harper 算子 TKNN 不变量（Python / NumPy）· 本章习题。

### 书末附录
- **附录 A**：几何拓扑核心术语中英对照与“无坐标—坐标—DEC”速查词典
- **附录 B**：原著蓝本定位与跨卷接口溯源表 · **名词索引**

## 跨卷衔接与原典
- 向上调用：**卷一**（Brouwer 函子性、万有覆叠余单子、余楔 Stokes、阿贝尔同调、辫幺半、超迹、Grothendieck 纤维化、模型范畴与稳定 $\infty$-范畴）、**卷二**（多复变 $\bar\partial$、Fredholm 算子、Sobolev/椭圆正则性与热核）、**卷三**（Clifford 代数、自由群融积、李代数、量子群 $R$-矩阵与 DGA）。
- 向下输出：**卷六**（黎曼流形优化与信息几何度规、综合曲率 $\mathrm{CD}(K,N)$ 与最优传输、Hamilton 辛积分器）。
- 原典入库清单见 [`sources/MANIFEST.md`](./sources/MANIFEST.md)。
