# 附录 B 原著蓝本与跨卷接口

本附录汇集第八卷全部五编（第 1–19 章）所依托的开放获取原典书单（含本卷归档的 14 部专属原典及复用自第三卷的 2 部公共原典）、逐章原著溯源定位与跨卷接口矩阵。

## 全卷开放获取原典书单

### 一、本卷专属归档开放获取原典（`vol08/sources/MANIFEST.md`）

1. **[Tong Classical]** David Tong，*Classical Dynamics*（Cambridge，`davidtong.org` OA）——第 1 章 Lagrange/Hamilton 力学、Noether 对称性、刚体 Euler 方程、正则变换与 Hamilton–Jacobi 理论。
2. **[Dunajski]** Maciej Dunajski，*Integrable Systems*（`arXiv:2601.04077`）——第 2–3 章 Lax 对、反散射法、Bäcklund 变换、Toda 格、Painlevé 性质、Hirota $\tau$-函数与量子可积系统导引。
3. **[Tong Solitons]** David Tong，*TASI Lectures on Solitons*（`arXiv:hep-th/0509216`）——第 2、16–17 章拓扑孤子、Bogomolny 界、BPST 瞬子、ADHM 构造、ANO 涡旋、't Hooft–Polyakov 磁单极子与超对称模空间。
4. **[Tong Fluids]** David Tong，*Fluid Mechanics*（Cambridge，`davidtong.org` OA）——第 4–5 章 Euler/Navier–Stokes 方程、涡量动力学、Kelvin 环量、Prandtl 边界层、Kelvin–Helmholtz 不稳定性与连续介质应力张量。
5. **[Tong Kinetic]** David Tong，*Kinetic Theory*（Cambridge，`davidtong.org` OA）——第 6 章 BBGKY 层级、Boltzmann 方程、H-定理、Chapman–Enskog 流体极限、Vlasov 方程与线性 Landau 阻尼。
6. **[Villani Fisher]** Cédric Villani，*Fisher Information in Kinetic Theory*（`arXiv:2501.00925`）——第 6 章 Landau 碰撞算子、动理学 Fisher 信息单调性、亚热化（Hypocoercivity）与非线性 Landau 阻尼。
7. **[Tong StatPhys]** David Tong，*Statistical Physics*（Cambridge，`davidtong.org` OA）——第 9–11 章全同粒子统计、玻色–爱因斯坦凝聚、热力学极限、团簇展开与经典格点相变基础。
8. **[Tong SFT]** David Tong，*Statistical Field Theory*（Cambridge，`davidtong.org` OA）——第 11–12、14 章平均场与 Landau–Ginzburg 理论、Kramers–Wannier 对偶、Wilson 重正化群与 $\varepsilon = 4 - d$ 展开。
9. **[Tong QFT]** David Tong，*Quantum Field Theory*（Cambridge，`davidtong.org` OA）——第 13–14、16 章 Poincaré 表示、自由量子场、Wick 定理、LSZ 约化、Feynman 图微扰展开与正则量子化。
10. **[Kac VOA]** Victor G. Kac，*Introduction to Vertex Algebras, Poisson Vertex Algebras, and Integrable Hamiltonian PDE*（`arXiv:1512.00821`）——第 2、15 章双哈密顿 Lenard–Magri 递推、KdV 层级、形式分布、顶点算子代数（VOA）与 Zhu 代数。
11. **[Tong Gauge]** David Tong，*Gauge Theory*（Cambridge，`davidtong.org` OA）——第 16、18 章非阿贝尔 Yang–Mills 量子化、Faddeev–Popov/BRST、瞬子与 $\theta$-真空、手征反常、格点规范场与三维 Chern–Simons 理论。
12. **[Carqueville TQFT]** Nils Carqueville，*Introductory Lectures on Topological Quantum Field Theory*（`arXiv:1705.05734`）——第 18 章 Atiyah–Segal 对称幺半配边公理、一/二维 Frobenius 代数分类、态和构造与三维 TQFT 降维。
13. **[FHLT]** Daniel S. Freed, Michael J. Hopkins, Jacob Lurie & Constantin Teleman，*Topological Quantum Field Theories from Compact Lie Groups*（`arXiv:0906.5491`）——第 18 章扩展 TQFT、配边假说与紧李群规范理论的扭曲等变 $K$-理论重构。
14. **[Hori–Vafa]** Kentaro Hori & Cumrun Vafa，*Mirror Symmetry*（`arXiv:hep-th/0002222`）——第 17、19 章超对称量子力学与二维 T-对偶、Landau–Ginzburg 超势镜像构造、Calabi–Yau 周期与同调镜像对称。

### 二、复用第三卷开放获取原典

1. **[Teschl QM]** Gerald Teschl，*Mathematical Methods in Quantum Mechanics*（2nd ed.，维也纳大学作者主页 AMS 授权 OA，复用卷三 `teschl_quantum_mechanics.pdf`）——第 7–9 章量子公理、Stone–von Neumann、Kato–Rellich 与 KLMN、HVZ 本质谱、M\o ller 波算子、RAGE 定理、Jost 函数与多体谱分析。
2. **[Tao NS]** Terence Tao，*Finite Time Blowup for an Averaged Three-Dimensional Navier–Stokes Equation*（`arXiv:1402.0290`，复用卷三 `tao_ns_blowup.pdf`）——第 4 章三维不可压 Navier–Stokes 能量超临界结构、双线性项能量级串机制与爆破障碍分析。

## 全卷逐章原著溯源与跨卷接口矩阵




**表 B.1：第一、二编（第 1–6 章）原著溯源与跨卷接口矩阵**


| 本卷章节 | 主要数学原著定位 | 数值镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 第 1 章 Lagrange 与 Hamilton 力学、Noether 定理与 Hamilton–Jacobi 理论 | Tong Classical Ch. 1–4；经典 Arnold 力学与辛约化体系 | Python：Kepler 辛 Verlet vs RK4、双摆 Poincaré 截面与刚体 Dzhanibekov 翻转；非完整约束误代入陷阱 | 调用卷三·第 14–15、19 章、卷五·第 2、8 章与卷六·第 9 章；输出至本卷第 2、7、16–17、19 章 |
| 第 2 章 经典可积系统：Lax 对、反散射法与孤子方程 | Dunajski Ch. 1–6；Tong Solitons；Kac VOA Lect. 5–6 | Python：KdV 双孤子伪谱碰撞相移与有限 Toda 格 QR 等谱流；孤子相移与非可积色散对比 | 调用卷七·第 11 章与本卷第 1 章；衔接本卷第 3、8、15、19 章 |
| 第 3 章 量子可积系统：Bethe 拟设、转让矩阵与 Yangian 代数 | Dunajski；经典 Faddeev QISM、Baxter 与 Yangian 体系 | Python：XXX 链精确对角化与 Bethe 根比对、六顶点转移矩阵与 ASEP；奇异根与 MTV 完备性陷阱 | 调用卷四·第 15 章与卷七·第 14 章；衔接本卷第 12、15、18 章 |
| 第 4 章 理想与粘性流体：Euler/Navier–Stokes 方程、涡量与 Onsager 猜想 | Tong Fluids Ch. 1–4；Tao NS；Arnold 流体几何与 Onsager 凸积分 | Python：二维周期环面伪谱求解器、涡旋合并与拟能级串；二维与三维涡量机制、奇异无粘极限陷阱 | 调用卷三·第 20 章；对接本卷第 5–6 章连续介质与流体极限 |
| 第 5 章 连续介质力学与弹性理论：应力张量、本构律与守恒律 | Tong Fluids；经典 Ciarlet/Ball 非线性弹性与 FJM 几何刚性 | Python：平面应变 P1/P2 有限元悬臂梁与 Neo-Hookean 大形变求解器；剪切闭锁、体积闭锁与凸性客观性冲突 | 调用卷三·第 15–16、20 章；对接本卷第 4、6 章 |
| 第 6 章 动理学理论：Boltzmann/Landau/Vlasov 方程与 H-定理 | Tong Kinetic Ch. 1–4；Villani Fisher Ch. 1–6 | Python：0D 硬球 DSMC 弛豫 H-泛函监控与 1D1V Vlasov–Poisson 半拉格朗日 Landau 阻尼；微逆性与等离子体回波陷阱 | 调用卷十·第 15–16 章；对接本卷第 4、10–11 章 |




**表 B.2：第三、四编前段（第 7–12 章）原著溯源与跨卷接口矩阵**


| 本卷章节 | 主要数学原著定位 | 数值镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 第 7 章 严格量子力学公理、Weyl 关系与 Kato–Rellich 微扰理论 | Teschl QM Ch. 1–9；Kato 算子微扰与 Simon 路径积分体系 | Python：Sinc-DVR 双井瞬子隧穿劈裂与非谐振子 Borel–Padé 重求和；对称与自伴混淆、非微扰隧穿陷阱 | 调用卷三·第 12 章、卷五·第 16 章、卷七·第 3 章与本卷第 1 章；支撑第 8–10、13、17 章 |
| 第 8 章 量子散射理论：波算子、S-矩阵与半经典渐近 | Teschl QM Ch. 10–14；Enss/Mourre 散射与半经典量子遍历框架 | Python：双势垒复极点共振与圆形/体育场台球量子遍历性对比；长程库仑 Dollard 修正与疤痕态陷阱 | 调用卷三·第 18、21 章与卷六·第 11、13 章；对接本卷第 2、13、17 章 |
| 第 9 章 量子多体系统、Hartree–Fock 近似与密度泛函理论（DFT） | Teschl QM；Tong StatPhys；Lieb–Seiringer 物质稳定性与 DFT 凸对偶 | Python：STO-3G $\mathrm{He}/\mathrm{H}_2$ RHF/UHF 与 1D 软库仑 Kohn–Sham LDA；玻色子坍缩与 Coulson–Fischer 破缺 | 调用卷三·第 12 章与卷十·第 11、16 章；对接本卷第 10、14 章 |
| 第 10 章 量子统计力学、$C^*$-代数表述与 KMS 平衡态 | Tong StatPhys；Bratteli–Robinson 代数统计力学与 GKSL 理论 | Python：TFIM 局域光锥模拟与量子比特 Davies–KMS 返衡；完全正性缺失与长程势突破指数光锥陷阱 | 调用卷三·第 13、22 章、卷九·第 15 章与卷十·第 15 章；衔接本卷第 6、11、13 章 |
| 第 11 章 经典统计力学：Gibbs 测度、DLR 方程与相变存在性 | Tong StatPhys；Tong SFT Ch. 1–2；Friedli–Velenik 格点相变体系 | Python：2D Ising Swendsen–Wang 团簇模拟与 $4\times 4$ Lee–Yang 单位圆复零点；临界慢化与二维连续对称误判 | 调用卷七·第 7、12 章；直接输出至本卷第 12、14 章 |
| 第 12 章 Ising/Potts 格点模型、反射正性与重正化群（RG） | Tong SFT Ch. 2–4；Onsager/Kac–Ward 精确解与 FSS 反射正性框架 | Python：Onsager 精确自由能/比热与 Migdal–Kadanoff 实空间 RG 校验；一维无相变与 $q>4$ Potts 一级相变陷阱 | 调用卷七·第 12 章与本卷第 3 章；直接支撑本卷第 13–15 章 |




**表 B.3：第四编后段与第五编（第 13–19 章）原著溯源与跨卷接口矩阵**


| 本卷章节 | 主要数学原著定位 | 数值镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 第 13 章 公理化量子场论：Wightman 公理、Osterwalder–Schrader 重构与散射 | Tong QFT Ch. 1–4；Streater–Wightman、OS 重构与 Haag AQFT 体系 | Python：二维环面 OS 反射正性检验与 $1+1$ 维 Klein–Gordon 类空指数尾；Haag 定理与类空因果误解陷阱 | 调用卷三·第 9、13、22 章；衔接本卷第 10、12、14–16 章 |
| 第 14 章 微扰量子场论、重正化与构造场论（$\phi^4_2 / \phi^4_3$）导引 | Tong QFT Ch. 3–6；Tong SFT Ch. 3–4；Glimm–Jaffe 与 Connes–Kreimer | Python：格点单圈自能发散、Wick 正交矩阵元与零维 $\phi^4$ Padé–Borel 求和；重正子发散与三维非 Wick 抵消陷阱 | 调用卷四·第 15 章与卷七·第 4、9 章；衔接本卷第 12–13、16 章 |
| 第 15 章 二维共形场论（CFT）、Virasoro 表示与顶点算子代数（VOA） | Kac VOA Lect. 1–4；Di Francesco–Mathieu–Sénéchal 与 Zhu 代数框架 | Python：Virasoro Kac 行列式、奇异向量与 Ising 融合规则符号核验；主场与准主场、局部与全局共形混淆 | 调用卷一·第 12 章与卷四·第 4、6、13–15 章；支撑本卷第 18–19 章 |
| 第 16 章 规范场论几何：Yang–Mills 量子化、BRST 上同调与手征反常 | Tong Gauge Ch. 1–5；Tong Solitons；Tong QFT Ch. 6 | Python：二维格点规范场 Creutz 比率与标准模型手征反常抵消符号验算；Gribov 拷贝、反常破坏幺正性与 Elitzur 定理 | 调用卷四·第 6、13 章与卷五·第 15–16、19 章；衔接本卷第 17–18 章 |
| 第 17 章 超对称量子力学与 Witten–Morse 理论 | Hori–Vafa Ch. 10；Tong Solitons；Witten 1982 与 ABBV 等变局域化框架 | Python：Witten 拉普拉斯谱隙分离与 $S^1/T^2$ 瞬子隧穿数值验证；非 Morse 临界点与连续谱指标漂移陷阱 | 调用卷一·第 13 章与卷五·第 8、17、19 章；对接本卷第 7、16、19 章 |
| 第 18 章 Chern–Simons 理论、拓扑量子场论（TQFT）与配边假说 | Carqueville TQFT；FHLT；Tong Gauge Ch. 5；Reshetikhin–Turaev 框架 | Python：$\mathrm{SU}(2)_k$ 与 Ising/Fibonacci MTC、$F/R$-符号、透镜空间 RT 不变量与三叶结 Jones 多项式；框化反常与 $\mathrm{SU}(2)_2$ vs Ising 区分 | 调用卷一·第 12、18 章、卷五·第 12–13、15–16 章与卷九·第 15 章；衔接第 15、19 章 |
| 第 19 章 Gromov–Witten 不变量、量子上同调与同调镜像对称 | Hori–Vafa Mirror Symmetry；Kontsevich GW/HMS 与 SYZ 理论体系 | Python：Kontsevich $\mathbb{P}^2$ 曲线递推与五次 CY3 Picard–Fuchs 周期（2875, 609250）验算；GW 有理多覆叠 vs BPS 整数不变量 | 调用卷一·第 17 章、卷四·第 21 章与卷五·第 18、21 章；收束全卷几何拓扑物理 |
