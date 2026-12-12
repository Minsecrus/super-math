# 附录 A 分析学核心术语中英对照与“不等式–代码”速查词典

本附录按全卷六编结构系统汇总现代分析学核心术语、关键定量不等式与 Python（`NumPy`/`SciPy`/`JAX`）数值镜像及典型反例，便于阅读文献、核查标度条件或编写数值仿真时随时速查。

## A.1 第一编：完备性、拓扑与非线性分析地基（第 1–3 章）

  
  
  
**表 A.1：第一编核心术语与分析–数值速查表（第 1–3 章）**

  
| 中文术语 | English Term | 数学定义 / 关键定量核心 | 数值镜像与反例提示 |
| --- | --- | --- | --- |
| 选择公理 / Zorn 引理 | Axiom of Choice / Zorn's Lemma | 非空偏序集每条链有上界 $\implies$ 存在极大元；等价于良序定理 | 软分析非构造引擎；须防空集与仅检可数链陷阱 |
| Archimedean 性质 | Archimedean Property | $\forall x \in F,\,\exists n\in\mathbb{N},\, n>x$；实数七大完备等价环的前提 | 非 Archimedean 域 $\mathbb{R}((t))$ 打破 Cauchy 与序完备等价 |
| Cantor 三分集 | Cantor Ternary Set | $\mathcal{C}=\{\sum a_j 3^{-j}\mid a_j\in\{0,2\}\}$；紧致无处稠密、零长不可数 | 三进制递归构造；`cantor_devil` 检验 $\alpha=\ln 2/\ln 3$ |
| 网与超滤子 | Net / Ultrafilter | 有向集索引网与极大滤子；完全刻画非可度量化拓扑收敛 | $\{0,1\}^{[0,1]}$ 中序列失灵；$\mathbf{cHaus} \simeq \mathbf{Set}^\beta$（卷一） |
| 一致空间 | Uniform Space | $X\times X$ 上近邻滤子 $\mathcal{U}$；定义一致连续与 Cauchy 网完备化 | 拓扑群与局部凸空间（如 $\mathcal{S}(\mathbb{R}^n)$）的天然一致骨架 |
| Tychonoff 定理 | Tychonoff's Theorem | 任意紧致空间族的乘积在乘积拓扑下紧致（超滤子八行证明） | Banach–Alaoglu 弱$^*$ 紧性（第 11 章）的直接源头 |
| Stone–Čech 紧化 | Stone–Čech Compactification | 泛紧化 $\beta X$；左伴随反射子 $\beta \dashv U : \mathbf{cHaus} \hookrightarrow \mathbf{Top}$ | 与 Alexandroff 一点紧化分居最大/最小紧化两端 |
| Baire 纲定理 | Baire Category Theorem | 完备度量空间中可数个稠密开集之交仍稠密 | 证 $C([0,1])$ 中处处不可微函数构成残差稠密集 |
| Arzelà–Ascoli 定理 | Arzelà–Ascoli Theorem | 紧度量空间上 $\mathcal{F}\subseteq C(K)$ 相对紧 $\iff$ 一致有界且等度连续 | 反例 $\sin(2^n\pi x)$；紧积分算子具有平滑紧化效应 |
| Stone–Weierstrass | Stone–Weierstrass Theorem | 紧 Hausdorff 空间上含常、分点（复情形自共轭）子代数一致稠密 | Bernstein / Chebyshev 逼近；复圆盘 $\bar{z}$ 反例 |
| Banach 压缩映射 | Banach Contraction Principle | $d(Tx,Ty)\le q d(x,y)$（$q<1$）$\implies$ 唯一不动点与几何收敛界 | 须严格 $q<1$；Bielecki 加权范数证 ODE/Volterra 适定 |
| Schauder / Leray–Schauder | Schauder / Leray–Schauder | 紧凸自映射有不动点；紧算子一致先验界 $\implies$ 解存在 | Schauder 有限维投影化归 Brouwer；非线性 PDE 核心 |
| Fréchet / G\^ateaux 导数 | Fréchet / G\^ateaux Derivative | 一致线性逼近 $DF(x)\in\mathcal{B}(X,Y)$ vs 方向极限 $\delta F(x;h)$ | 变分泛函 $DJ(u), D^2J(u)$；$x^2y/(x^4+y^2)$ 警示 |
| 反 / 隐函数定理 | Inverse / Implicit Function Thm. | $DF(x_0)\in\mathrm{GL} \implies$ 局部 $C^1$ 微分同胚；$Dg=-(D_y F)^{-1}D_x F$ | Neumann 级数 + 压缩迭代；Newton–Kantorovich 与伴随求导 |

## A.2 第二编：测度论、几何测度论与 $L^p$ 几何（第 4–6 章）

  
  
  
**表 A.2：第二编核心术语与分析–数值速查表（第 4–6 章）**

  
| 中文术语 | English Term | 数学定义 / 关键定量核心 | 数值镜像与反例提示 |  |
| --- | --- | --- | --- | --- |
| Carathéodory 外测度扩张 | Carathéodory Extension | 切分准则 $\mu^*(A)=\mu^*(A\cap E)+\mu^*(A\setminus E)$ 筛出完备测度空间 | Vitali 集证明不可将平移不变可数可加测度扩至 $\mathcal{P}(\mathbb{R})$ |  |
| 三大收敛定理 | MCT / Fatou / DCT | 单调递增保极限、非负下极限不等式、$L^1$ 控制保证极限与积分交换 | $n\mathbf{1}_{(0,1/n)}$ 给出 Fatou 严格不等号 $0 < 1$ |  |
| Egorov 与 Lusin 定理 | Egorov \ | Lusin Theorems | 有限测度下逐点收敛近乎一致、可测函数近乎紧集连续 | 无限测度 $\mathbf{1}_{[n,n+1]}$ 破坏 Egorov；Dirichlet 挖 $\mathbb{Q}$ 后连续 |
| Fubini–Tonelli 定理 | Fubini–Tonelli Theorem | $\sigma$-有限乘积空间上非负或 $L^1$ 函数可交换累次积分 | $(x^2-y^2)/(x^2+y^2)^2$ 在 $[0,1]^2$ 换序给出 $\pm\pi/4$（$L^1$ 发散） |  |
| Hahn–Jordan 分解 | Hahn–Jordan Decomposition | 符号测度切分正负集 $\nu=\nu^+-\nu^-$，全变差 $\|\nu\|=\nu^++\nu^-$ | 离散经验测度与连续测度全变差恒为 $2$，须用弱收敛 |  |
| Radon–Nikodym 分解 | Radon–Nikodym–Lebesgue | $\nu=\nu_a+\nu_s$（$\nu_a\ll\mu,\nu_s\perp\mu$），由 Hilbert 正交投影导出密度 | Cantor 魔鬼测度 $\mu_\varphi$ 是无原子的纯奇异连续测度 |  |
| Hausdorff 测度与维数 | Hausdorff Measure \ | Dim. | $\delta$-直径覆盖极限 $\mathcal{H}^s$ 精确度量分形与低维曲面 | Cantor 集维数 $\ln 2/\ln 3$；Sierpi\'nski 垫片 $\ln 3/\ln 2$ |
| 面积与余面积公式 | Area \ | Coarea Formulas | Lipschitz 映射 $n\le m$ Jacobian 求面积、$n\ge m$ 沿水平集切片求积 | 取 $f(x)=\|x\|$ 即极坐标公式；BV 余面积打通等周与 $L^1$ Sobolev |
| 有限周长集（Caccioppoli） | Set of Finite Perimeter | 分布梯度全变差 $P(E;\Omega)=\|D\mathbf{1}_E\|(\Omega)=\mathcal{H}^{n-1}(\partial^*E\cap\Omega)$ | 等周不等式 $m^n(E)^{(n-1)/n}\le (n\omega_n^{1/n})^{-1}P(E;\mathbb{R}^n)$ 球体取等 |  |
| Riesz–Markov–Kakutani | Riesz–Markov–Kakutani | 局部紧 Hausdorff 空间上等距对偶 $C_0(X)^*\cong \mathcal{M}(X)$ | 非紧空间 $\delta_n \xrightarrow{w^*} 0$ 于 $C_0(\mathbb{R})^*$，但并非概率弱收敛 |  |
| Portmanteau 与 Prokhorov | Portmanteau \ | Prokhorov | 概率弱收敛五等价判准；Polish 空间上弱相对紧 $\iff$ 胎紧 | 经验分布 $W_1(\hat{\mu}_N,\mu)=O(N^{-1/2})$ |
| Young 卷积不等式 | Young's Convolution Ineq. | $\frac{1}{p}+\frac{1}{q}=1+\frac{1}{r}$ 时 $\\|f*g\\|_r \le \\|f\\|_p\\|g\\|_q$ | 标度伸缩扫描仅在临界 $r^*$ 比值恒定，偏离则随 $\lambda$ 爆破 |  |
| Riesz–Fischer 与 $L^p$ 对偶 | Riesz–Fischer \ | $L^p$ Duality | $1\le p\le\infty$ 完备；$1\le p<\infty$ 有 $(L^p)^*\cong L^{p'}$ | $L^\infty([0,1])$ 不可分；Dirac 泛函证 $L^1\subsetneq (L^\infty)^*$ 非自反 |
| 弱 $L^{p,\infty}$ 与层蛋糕公式 | Weak $L^{p,\infty}$ \ | Layer-Cake | $\int\|f\|^p=p\int_0^\infty\alpha^{p-1}\lambda_f(\alpha)\,\mathrm{d}\alpha$；$\\|f\\|_{L^{p,\infty}}=\sup \alpha\lambda_f^{1/p}$ | $\|x\|^{-d/p}\in L^{p,\infty}(\mathbb{R}^d)\setminus L^p(\mathbb{R}^d)$；$p<1$ 单位球非凸 |
| Riesz–Thorin 与 Marcinkiewicz | Riesz–Thorin \ | Marcinkiewicz | 复插值借三线引理保常数；实插值借截断将弱型端点升强型 | 实插值常数逼近端点时按 $(p-p_0)^{-1/p}$ 爆破；DFT 验复插值 |

## A.3 第三编：复分析、多复变与现代调和分析（第 7–10 章）

  
  
  
**表 A.3：第三编前半核心术语与分析–数值速查表（第 7–8 章）**

  
| 中文术语 | English Term | 数学定义 / 关键定量核心 | 数值镜像与反例提示 |  |
| --- | --- | --- | --- | --- |
| Cauchy–Riemann 方程 | Cauchy–Riemann Equations | $\partial_{\bar z} f=0 \iff u_x=v_y, u_y=-v_x$；实 Jacobian 即伸缩+旋转 | 反例 $\bar{z}^2$ 仅在 $0$ 复可微不全纯；$\sqrt{\|xy\|}$ 满足 CR 却不可微 |  |
| Cauchy 积分公式 | Cauchy Integral Formula | $f^{(n)}(z)=\frac{n!}{2\pi i}\oint \frac{f(\zeta)}{(\zeta-z)^{n+1}}\,\mathrm{d}\zeta$；触发解析性、Cauchy 估计与 Liouville | 复圆周梯形求积对解析函数呈 $O(\rho^{-N})$ 指数收敛 |  |
| 留数与 Rouché 定理 | Residue \ | Rouché's Thm. | $\oint_\gamma f\,\mathrm{d} z = 2\pi i\sum \operatorname{Res}$；$\|f\|>\|g\|$ 于 $\gamma \implies Z(f+g)=Z(f)$ | 辐角原理数值零点计数与 Delves–Lyness 围道求根法 |
| Schwarz 引理与 $\operatorname{Aut}(\mathbb{D})$ | Schwarz Lemma \ | $\operatorname{Aut}(\mathbb{D})$ | $f:\mathbb{D}\to\mathbb{D}, f(0)=0 \implies \|f(z)\|\le\|z\|$；自同构 $e^{i\theta}\frac{z-a}{1-\bar{a}z}$ | Schwarz–Pick 双曲压缩；双曲圆盘等距群 $\mathrm{PSU}(1,1)$ |
| Riemann 映射定理 | Riemann Mapping Theorem | 单连通真开域 $\Omega\subsetneq\mathbb{C}$ 唯一规范双全纯同构于 $\mathbb{D}$ | $\mathbb{C}^2$ 失效：单位球 $\mathbb{B}^2$ 与双圆盘 $\mathbb{D}^2$ 不双全纯等价 |  |
| Poisson 核与 Harnack 界 | Poisson Kernel \ | Harnack | $P_r(\theta)=\frac{1-r^2}{1-2r\cos\theta+r^2}$；$\frac{1-r}{1+r}u(0)\le u\le\frac{1+r}{1-r}u(0)$ | 阶跃边值近边界层 $r\to 1^-$ 误差激增；去心圆盘无解反例 |
| Weierstrass / Hadamard 分解 | Weierstrass / Hadamard Fact. | $f(z)=e^{g(z)}z^m\prod E_{p_n}(z/a_n)$；有限阶 $\rho \implies \deg g \le \lfloor\rho\rfloor$ | $\sin(\pi z)$ 有限乘积 $O(1/N)$ 收敛；Mittag–Leffler 对偶指定极点 |  |
| Euler $\Gamma$ 与 Riemann $\zeta$ | Euler Gamma \ | Riemann Zeta | $\Gamma(s)\Gamma(1-s)=\pi/\sin(\pi s)$；$\xi(s)=\pi^{-s/2}\Gamma(s/2)\zeta(s)=\xi(1-s)$ | Borwein 加速 $\eta(s)$ 追踪临界线前 5 零点；$1/\Gamma$ 为整函数 |
| Newman 陶伯定理与 PNT | Newman Tauberian \ | PNT | $\zeta(1+it)\neq 0$（$3+4\cos\theta+\cos 2\theta\ge 0$）+ 围道权因子 $\implies \pi(x)\sim x/\ln x$ | $x=10^6$ 处 $\operatorname{Li}(x)$ 相对误差仅 $-0.164\%$ |
| Weierstrass $\wp$ 函数 | Weierstrass $\wp$-Function | 双周期偶亚纯函数满足 $(\wp')^2=4\wp^3-g_2\wp-g_3$，嵌入 $\mathbb{C}/\Lambda \hookrightarrow \mathbb{CP}^2$ | 对称格截断消去奇次尾项达 $O(M^{-2})$ 残差；直连卷三·第 18 章 |  |
| Hartogs 延拓现象 | Hartogs Extension Phenom. | $n\ge 2$ 时多圆盘特征边界维数仅 $n$；孤立奇点与紧洞自动全纯可去 | 由 Hartogs 图 Cauchy 积分及紧支 $\bar\partial$-方程两种路径证毕 |  |
| Levi 伪凸与 $\bar\partial$-问题 | Levi Pseudoconvexity \ | $\bar\partial$ | 全纯域 $\iff$ 边界 Levi 形式半正定 $\iff H^{0,q}_{\bar\partial}(\Omega)=0$（$q\ge 1$） | 紧支 $\bar\partial$ 解在 $n\ge 2$ 自动紧支；直连卷四·第 18 章 |

  
  
  
**表 A.4：第三编后半核心术语与分析–数值速查表（第 9–10 章）**

  
| 中文术语 | English Term | 数学定义 / 关键定量核心 | 数值镜像与反例提示 |  |
| --- | --- | --- | --- | --- |
| Dirichlet 核与 Fejér 核 | Dirichlet \ | Fejér Kernels | $\\|D_N\\|_{L^1(\mathbb{T})} = \frac{4}{\pi^2}\ln N + O(1)$ 变号发散；$F_N \ge 0 \implies \sigma_N f \to f$ | 方波 Gibbs 过冲 $8.95\%$ vs Fejér 零过冲；$C(\mathbb{T})$ 残差发散 |
| Schwartz 空间与 Plancherel | Schwartz Space \ | Plancherel | $\widehat{f}(\xi)=\int f(x)e^{-2\pi i x\cdot\xi}\,\mathrm{d} x$ 下 $\\|\widehat{f}\\|_{L^2}=\\|f\\|_{L^2}$、$\mathcal{F}^4=\mathrm{id}$ | 反例 $e^{-x^2}\sin(e^{x^2})\notin\mathcal{S}$；FFT 守恒精度 $10^{-16}$ |
| Poisson 求和公式 | Poisson Summation Formula | $\sum_{k\in\mathbb{Z}^n} f(x+k)=\sum_{m\in\mathbb{Z}^n}\widehat{f}(m)e^{2\pi i m\cdot x}$ | 导出 $\theta$ 变换与 $\zeta(s)$ 方程；小 $t$ 频域求和指数加速 |  |
| 缓增分布与基本解 | Tempered Dist. \ | Green Fn. | $-\Delta G=\delta$：$n\ge 3$ 为 $\frac{\|x\|^{2-n}}{(n-2)\omega_{n-1}}$，$n=2$ 为 $-\frac{1}{2\pi}\ln\|x\|$ | $e^x\cos(e^x)\in\mathcal{S}'$ vs $e^{\|x\|^2}\notin\mathcal{S}'$；主值 $\widehat{\operatorname{p.v.}(1/x)}=-i\pi\operatorname{sgn}\xi$ |
| Paley–Wiener 与不确定性 | Paley–Wiener \ | Heisenberg | $\\|x f\\|_{L^2}\\|\xi\widehat{f}\\|_{L^2}\ge\frac{1}{4\pi}\\|f\\|_{L^2}^2$；紧支 $\iff$ 指数型整函数 | 高斯波包唯一取等（比值 $1.0000$）；非零函数与变换不可同紧支 |
| Vitali 覆盖与极大函数 | Vitali \ | HL Maximal Fn. | 贪心 $3B$ 抽不交子族；$Mf$ 弱 $(1,1)$ 界 $3^n/\lambda$ 及 $1<p\le\infty$ 强有界 | $Mf\ge c\|x\|^{-n}\notin L^1(\mathbb{R}^n)$；直接导出 Lebesgue 微分定理 |
| Calder\'on–Zygmund 分解 | Calder\'on–Zygmund Decomp. | 停时二等分立方体将 $f\in L^1$ 拆为有界好部与零均值坏部 | 奇异积分弱 $(1,1)$ 与 John–Nirenberg 指数衰减核心引擎 |  |
| C–Z 奇异积分算子 | Calder\'on–Zygmund Operator | $L^2$ 有界 + Hörmander 核条件 $\implies$ 弱 $(1,1)$ 与强 $L^p$（$1<p<\infty$） | 借 Marcinkiewicz 插值 + $T^*$ 对偶；端点 $p=1,\infty$ 失效 |  |
| Hilbert 与 Riesz 变换 | Hilbert \ | Riesz Transforms | $\widehat{Hf}=-i\operatorname{sgn}(\xi)\widehat{f}$，$\widehat{R_j f}=-i\frac{\xi_j}{\|\xi\|}\widehat{f}$；$\partial_j\partial_k u=-R_j R_k\Delta u$ | 交错半网格主值卷积误差 $6.5\times 10^{-6}$；2D Riesz 验 Hessian 等距 |
| Littlewood–Paley 分解 | Littlewood–Paley Decomp. | 光滑二进单位分解；平方函数 $Sf=(\sum_j\|P_j f\|^2)^{1/2} \asymp \\|f\\|_{L^p}$ | Rademacher 乘子 + Khintchine 证法；1D 重构误差 $8.9\times 10^{-16}$ |  |
| Hardy $H^1$ 与 $\mathrm{BMO}$ 对偶 | Real $H^1$ \ | $\mathrm{BMO}$ Duality | $\\|f\\|_{\mathrm{BMO}}=\sup_Q \frac{1}{\|Q\|}\int_Q\|f-f_Q\|$；John–Nirenberg 指数尾；$(H^1)^*\cong\mathrm{BMO}$ | $\ln\|x\|\in\mathrm{BMO}\setminus L^\infty$，而 $\operatorname{sgn}(x)\ln\|x\|\notin\mathrm{BMO}$ |
| van der Corput 与稳相法 | van der Corput \ | Stat. Phase | $\|\phi^{(k)}\|\ge 1 \implies O(\lambda^{-1/k})$；非退化驻点主项 $O(\lambda^{-n/2})$ | 数值斜率 $-0.5036$ 与 Airy $R^{-1/4}$ 包络验证；直推色散衰减 |

## A.4 第四编：泛函分析、谱理论与算子代数（第 11–13 章）

  
  
  
**表 A.5：第四编核心术语与分析–数值速查表（第 11–13 章）**

  
| 中文术语 | English Term | 数学定义 / 关键定量核心 | 数值镜像与反例提示 |  |
| --- | --- | --- | --- | --- |
| Hahn–Banach 延拓与分离 | Hahn–Banach Theorem | 次线性支配延拓（实/复）与凸集超平面严格分离；$J:X\hookrightarrow X^{**}$ 等距 | Hamel 基构造无穷维不连续泛函反例；Banach 广义极限 |  |
| 一致有界性 / 开映射 / 闭图像 | UBP / Open Mapping / CGT | Baire 纲三大推论：逐点有界 $\Rightarrow$ 一致有界；满射开映射；闭图像 $\iff$ 有界 | $\\|D_N\\|_{L^1}\sim\ln N$ 致 Fourier 发散；Hellinger–Toeplitz 定理 |  |
| Banach–Alaoglu 与自反性 | Banach–Alaoglu / Kakutani | $B_{X^*}$ 在弱$^*$ 拓扑下紧（Tychonoff）；$X$ 自反 $\iff B_X$ 弱紧 | $e_n=\sqrt{2}\sin(n\pi x)$ 弱趋零但 $\\|e_n\\|_2\equiv 1$；Mazur 强收敛 |  |
| Krein–Milman 极点定理 | Krein–Milman Theorem | 局部凸空间中紧凸集 $K=\overline{\operatorname{conv}}(\operatorname{ext} K)$ | $B_{\ell^1}$ 极点稀疏重构；$\operatorname{ext}(B_{c_0})=\emptyset$ 证 $c_0$ 非对偶 |  |
| Fréchet 空间与 Schwartz 核 | Fréchet / Schwartz Kernel | 可数半范数完备空间；$\mathcal{B}(\mathcal{S}(\mathbb{R}^n),\mathcal{S}'(\mathbb{R}^m))\cong \mathcal{S}'(\mathbb{R}^{m+n})$ | 微分算子核 $\sum a_\alpha D^\alpha \delta(x-y)$；直连第 9、18 章 |  |
| 正交投影与 Riesz 表示 | Orthog. Proj. \ | Riesz Rep. | 平行四边形法则给出闭凸集唯一最佳逼近；$H^*\cong H$ 共轭等距 | $C([0,1])$ 与 $\ell^p$（$p\neq 2$）违背平行四边形法则 |
| 紧算子谱与 Fredholm 指标 | Compact Spectral / Fredholm | $Kx=\sum\lambda_n\langle e_n,x\rangle e_n$；$\operatorname{ind}(T)=\dim\ker T-\dim\operatorname{coker} T$ | 单边移位 $\operatorname{ind}(S^k)=-k$；直供卷四·第 19 章指标定理 |  |
| 无界自伴与亏指数 | Unbounded Self-Adjoint | $T=T^*$ 须定义域严等；$n_\pm=\dim\ker(T^*\mp iI)$ 分类自伴扩张 | $-i\frac{\mathrm{d}}{\mathrm{d} x}$ 四种边条件陷阱：半轴无自伴扩张 |  |
| 谱测度与 Stone 酉群 | Spectral Thm. \ | Stone's Thm. | $T=\int\lambda\,\mathrm{d} E(\lambda)$（Cayley 变换）；强连续酉群 $U(t)=e^{-itH}$ | 非正规 Toeplitz 伪谱剧烈敏感（$10^{15}$）vs 谐振子酉演化守恒 |
| Gelfand–Mazur 与谱半径 | Gelfand–Mazur / Spec. Rad. | 复 Banach 除环 $\cong \mathbb{C}$；$r(a)=\lim\\|a^n\\|^{1/n}$ | 交换 $\ell^1(\mathbb{Z})$ 极大理想空间 $S^1$ 推出 Wiener $1/f$ 定理 |  |
| 交换 Gelfand–Naimark | Comm. Gelfand–Naimark | 交换幺 $C^*$-代数 $A\cong C(\Delta(A))$；$\mathbf{CommC^*_1}^{\mathrm{op}} \simeq \mathbf{cHaus}$ | 连续函数演算 $C(\sigma(a))\cong C^*(1,a)$；调用卷一·第 3 章 |  |
| 态与 GNS 表示构造 | State \ | GNS Construction | 商去左核 $N_\omega=\{a\mid\omega(a^*a)=0\}$ 得循环表示 $\omega(a)=\langle\Omega,\pi(a)\Omega\rangle$ | $M_3(\mathbb{C})$ 数值 GNS 验证 $\dim\mathcal{H}_\omega=3\operatorname{rank}(\rho)$ 与态纯化 |
| 算子拓扑与双交换子 | SOT/WOT \ | Double Comm. | 含 $I$ 之 $*$-代数 $M=M'' \iff$ SOT/WOT 闭；Kaplansky 单位球稠密 | $(S^*)^n\to 0$（SOT）而 $S^n\not\to 0$（SOT）警示对合不连续 |
| Murray–von Neumann 因子 | Factor Classification | 中心 $Z(M)=\mathbb{C} I$ 按投影等价与迹分 $\mathrm{I}_n/\mathrm{I}_\infty/\mathrm{II}_1/\mathrm{II}_\infty/\mathrm{III}$ | CAR 闭包得 $\mathrm{II}_1$ 连续维数 $[0,1]$（连卷四·第 13 章） |  |

## A.5 第五编：动力系统、变分法、PDE 与微局部分析（第 14–18 章）

  
  
  
**表 A.6：第五编前半核心术语与分析–数值速查表（第 14–16 章）**

  
| 中文术语 | English Term | 数学定义 / 关键定量核心 | 数值镜像与反例提示 |  |
| --- | --- | --- | --- | --- |
| Liouville 与 Floquet 定理 | Liouville \ | Floquet Thms. | $\det\Phi(t)=\det\Phi(t_0)\exp(\int\operatorname{tr} A)$；周期阵 $\Phi(t)=P(t)e^{tB}$ | 冻结特征值全负反例仍指数爆破；Mathieu 单值阵判稳 |
| 正则 Sturm–Liouville 谱 | Sturm–Liouville Theory | $-(pu')'+qu=\lambda wu$ 借 Green 核化为紧自伴算子得完备正交谱 | 衔接第 12 章紧算子谱，预告高维椭圆特征值展开 |  |
| Hartman–Grobman 与不变流形 | Hartman–Grobman / Manifolds | 双曲平衡点局部流拓扑共轭于 $e^{tA}$；切空间劈裂 $W^s, W^u, W^c$ | $x'=-x^2, y'=-y$ 展现无穷多 $C^\infty$ 中心流形 |  |
| Lyapunov、P–B 与 Hopf | Lyapunov / P–B / Hopf | 正定 $V$ 与 $\dot{V}\le 0$ 证稳定；平面 P–B 排 2D 混沌；Hopf 生极限环 | Van der Pol 极限环振幅 $2.0086$；吸引不等于 Lyapunov 稳定 |  |
| Smale 马蹄、Anosov 与 KAM | Horseshoe / Anosov / KAM | 移位 $(\Sigma_2,\sigma)$ 共轭混沌；猫映射 $\chi=\ln\frac{3+\sqrt{5}}{2}$；Diophantine 保环面 | Lorenz Benettin QR 算得 $\chi_1\approx 0.903$；呼应卷四·第 8 章 |  |
| 弱导数与 Sobolev 迹 | Weak Deriv. \ | Trace Thm. | $\int u D^\alpha\varphi=(-1)^{\|\alpha\|}\int (D^\alpha u)\varphi$；$T:W^{1,p}\to L^p(\partial\Omega)$ | $\|x\|\in W^{1,\infty}$ 而阶跃不可弱微；$L^1$ 边界赋值无界反例 |
| GNS 与 Morrey 嵌入 | GNS \ | Morrey Embeddings | 标度锁定 $p^*=\frac{np}{n-p}$；$p<n\Rightarrow W^{1,p}\hookrightarrow L^{p^*}$；$p>n\Rightarrow C^{0,1-n/p}$ | 临界 $W^{1,n}\not\hookrightarrow L^\infty$（$\ln\ln(1+1/\|x\|)$ 反例） |
| Poincaré 与 Rellich–Kondrachov | Poincaré \ | Rellich–Kondr. | 有界域 $W^{1,p}(\Omega)\subset\subset L^q(\Omega)$（$q<p^*$）；$\\|u\\|_p\le C\\|\nabla u\\|_p$ | 3D 临界泡 $k^{1/2}\varphi(kx)$ 在 $L^6$ 守恒而弱趋零，紧性失效 |
| 变分直接法与山路引理 | Direct Method \ | Mountain Pass | 自反+强制+弱下半连续 $\Rightarrow$ 极小元；$(\mathrm{PS})_c$+山路几何 $\Rightarrow$ 鞍点 | Bolza 非凸锯齿反例；2D FEM 极小元与双井势 NEB 搜鞍 |
| Lax–Milgram 与椭圆正则 | Lax–Milgram \ | DGNM Reg. | 强制双线性型唯一弱解；差分商 $H^2$、Schauder $C^{2,\alpha}$、DGNM $C^\alpha$ | 间断系数 $a\in\{1,4\}$ 弱解 $u'$ 跳 4 倍却保持连续 |
| 双曲有限传播与 Huygens | Finite Speed \ | Huygens | 光锥局部能量 $e'(t)\le 0$ 证有限速度 $c$；3D 无尾迹 vs 2D 有尾迹 | 1D 跳蛙 $\nu=1$ 精配光锥，$\nu=1.05$ 违背 CFL 指数失稳 |
| 热核与 Hille–Yosida 半群 | Heat Kernel \ | Hille–Yosida | $K_t=(4\pi t)^{-n/2}e^{-\|x\|^2/(4t)}$ 瞬时平滑；$\\|(\lambda I-A)^{-1}\\|\le\lambda^{-1}$ | 逆热方程 $k=20$ 误差放大 $7.2\times 10^6$ 倍；连第 19 章 Feller |

  
  
  
**表 A.7：第五编后半核心术语与分析–数值速查表（第 17–18 章）**

  
| 中文术语 | English Term | 数学定义 / 关键定量核心 | 数值镜像与反例提示 |  |
| --- | --- | --- | --- | --- |
| Rankine–Hugoniot 与熵解 | Rankine–Hugoniot / Kruzhkov | $s[u]=[f(u)]$；Kruzhkov $\eta_k=\|u-k\|$ 熵不等式导出 $L^1$ 压缩唯一性 | 仅 RH 允许膨胀激波；Godunov 格式收敛至唯一熵解（卷六·第 8 章） |  |
| Crandall–Lions 粘性解 | Viscosity Solution | 在 $u-\varphi$ 局部极值点处用 $D\varphi$ 代 $Du$ 检验；双变量加倍证比较原理 | 淘汰程函方程倒尖角 $\|x\|-1$ 伪解；Hopf–Lax 连第 21 章控制 |  |
| Strichartz 估计与 Leray–Hopf | Strichartz / Leray–Hopf | 可容许对 $\frac{2}{q}+\frac{n}{r}=\frac{n}{2}$ 混合时空估计；3D NS 全局能量弱解 | 分裂步长 Fourier 保模求解 NLS 孤子；3D NS 能量超临界 |  |
| Hörmander 符号类 | Hörmander Symbol $S^m_{\rho,\delta}$ | $\|\partial_x^\beta\partial_\xi^\alpha a\|\le C_{\alpha\beta}\langle\xi\rangle^{m-\rho\|\alpha\|+\delta\|\beta\|}$ | 临界角落 $S^0_{1,1}$ 中 Calder\'on–Vaillancourt $L^2$ 有界失效 |  |
| Weyl 量子化与复合演算 | Weyl Quant. \ | Kohn–Nirenberg | $a\# b\sim\sum\frac{1}{\alpha!}(\partial_\xi^\alpha a)(D_x^\alpha b)$；交换子主符号 $\frac{1}{2\pi i}\{a,b\}$ | Weyl 实符号严格自伴（偏差 $0.00$）；半经典误差严格 $O(h)$ |
| 拟局部性与椭圆参量 | Pseudolocality \ | Parametrix | $\operatorname{sing\,supp}(Au)\subseteq\operatorname{sing\,supp}(u)$；$BA=I+R$（$R\in\Psi^{-\infty}$） | Borel 渐近求和递归消误差，一步推出任意阶椭圆正则性 |
| 波前集与奇性传播 | Wavefront Set \ | Propagation | $\pi(\operatorname{WF}(u))=\operatorname{sing\,supp}(u)$；$\operatorname{WF}(u)+\operatorname{WF}(v)\not\ni 0$ 可乘；沿 $H_{p_m}$ 不变 | $(x-i0)^{-1}$ 单侧波前集；STFT 与 Wigner 分布追踪相空间轨道 |

## A.6 第六编：概率论、遍历论、随机分析与控制（第 19–21 章）

  
  
  
**表 A.8：第六编核心术语与分析–数值速查表（第 19–21 章）**

  
| 中文术语 | English Term | 数学定义 / 关键定量核心 | 数值镜像与反例提示 |  |
| --- | --- | --- | --- | --- |
| Borel–Cantelli 与 0–1 律 | Borel–Cantelli \ | 0–1 Law | $\sum\mathbb{P}(A_n)<\infty \Rightarrow \mathbb{P}(\text{i.o.})=0$；独立发散则概率 $1$；尾事件概率 $0/1$ | 第二引理不可省独立性；$\mathrm{Exp}(1)$ 极值 $\limsup X_n/\ln n=1$ |
| 特征函数与 CLT / Cramér | Char. Fn. / CLT / Cramér LDP | $\mu_n\Rightarrow\mu \iff \varphi_n\to\varphi$；$\frac{1}{n}\ln\mathbb{P}(\bar{X}_n\ge a)\to -I(a)$ | 指数倾移重要抽样精准估计 $10^{-7}$ 尾；Cauchy 分布破 LLN |  |
| Birkhoff 与 von Neumann 遍历 | Pointwise \ | Mean Ergodic | $\frac{1}{n}\sum f\circ T^k \to \mathbb{E}[f\mid\mathcal{I}]$ a.e. 与 $L^1$；$L^2$ 正交劈裂 | 无理旋转 $O(N^{-1})$ 遍历不混合；Arnold 猫映射指数强混合 |
| Feller 半群与 Lévy–Khintchine | Feller \ | Lévy–Khintchine | $\psi(u)=ibu-\frac{1}{2}\sigma^2 u^2+\int(e^{iuy}-1-iuy\mathbf{1}_{\|y\|<1})\nu(\mathrm{d} y)$ | CMS 模拟 $\alpha$-稳定重尾跳跃（max/med $>10^3$）对比高斯 |
| 条件期望与滤子 | Cond. Expectation \ | Filtration | $L^2$ 正交投影与 $L^1$ Radon–Nikodym 存在唯一；塔性质与条件 Jensen | 全方差公式即勾股定理；非线性滤波 $\pi_t(f)=\mathbb{E}[f(X_t)\mid\mathcal{Y}_t]$ |
| Doob 极大与鞅收敛定理 | Doob Maximal \ | Convergence | $\\|X_n^*\\|_{L^p}\le \frac{p}{p-1}\\|X_n\\|_{L^p}$；上穿引理证 $L^1$ 有界下鞅 a.s. 收敛 | 乘性随机游走 $\mathbb{E}[M_n]\equiv 1$ 却 $M_n\to 0$ a.s.（非 UI 质量逃逸） |
| 可选停时与 Doob–Meyer | Optional Stopping / Doob–Meyer | 有界停时或 UI 鞅保 $\mathbb{E}[M_\tau]=\mathbb{E}[M_0]$；类 $(\mathrm{DL})$ 拆为局部鞅+可预测 $A_t$ | 对称游走首达 $+1$ 得 $\mathbb{E}[S_\tau]=1\neq 0$；$\langle M\rangle_t$ 为可预测二次变差 |  |
| 布朗运动与二次变差 | Brownian Motion \ | Quad. Var. | Haar/Schauder 小波一致收敛构造；$C^{1/2-\varepsilon}$ 处处不可微；$[B]_t=t$ | 加密网格验证 $Q_\Pi\to 1$ 而全变差按 $\sqrt{2N/\pi}$ 增长 |
| It\^o 积分与 It\^o 公式 | It\^o Integral \ | It\^o Formula | $\mathbb{E}[(\int H\,\mathrm{d} B)^2]=\mathbb{E}[\int H^2\,\mathrm{d} s]$；二阶漂移修正 $\frac{1}{2}\sigma^2 f''\,\mathrm{d} t$ | GBM 上 Milstein ($O(\Delta t)$) 胜 Euler–Maruyama ($O(\Delta t^{1/2})$) |
| Girsanov 与 Feynman–Kac | Girsanov \ | Feynman–Kac | Novikov 指数鞅消除漂移；后向 PDE $\partial_t u+\mathcal{L}u-Vu=0$ 对偶 Fokker–Planck | 衔接第 16 章抛物 PDE 并直供卷六扩散生成模型 |
| Kalman–Bucy 与 HJB 验证 | Kalman–Bucy \ | HJB Verif. | Kallianpur–Striebel 线性高斯化为 Riccati ODE；HJB 光滑解给出全局最优反馈 | OU 隐信号追踪验稳态根 $P_\infty$；1D LQR 逆时 RK4 校验 |
| 粗糙路径、Signature 与 SPDE | Rough Paths / Signature / SPDE | Chen 恒等式 $\mathbb{X}_{s,t}-\mathbb{X}_{s,u}-\mathbb{X}_{u,t}=X_{s,u}\otimes X_{u,t}$；洗牌积与重构算子 $\mathcal{R}$ | 2D 布朗二阶 Signature 验 Chen/洗牌至 $10^{-16}$；Lévy 面积不变 |  |
