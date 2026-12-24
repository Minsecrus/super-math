# 前言

{}

 {}

>
    计算理论研究有限符号、离散结构与资源受限过程所能表达、构造、验证与隐藏的数学边界：同一个组合对象，在生成函数下显露渐近奇点，在谱图与布尔 Fourier 下显露扩张与敏感性，在可计算性与复杂性下划出可判定、可高效求证与可加密的界线（一阶逻辑与不完备性已按 ADR-0001 迁入卷二，数论分解与格基约简已迁入卷六）。本卷沿“**计数与解析组合 $\to$ 极值概率与谱分析 $\to$ 组合优化与博弈 $\to$ 形式语言与可计算性 $\to$ 复杂度与量子信息 $\to$ 代数编码与现代密码 $\to$ 算术电路与张量复杂度**”组织七编 20 章，综合 29 部开放获取原著，并为每章配以零外部依赖的 Rust 2021 与 Python（NumPy / SciPy）可运行算法镜像。作为《超级数学》第九卷，本书向上调用前卷的类型半环、复分析留数、群环有限域、数论算法与谱理论；全部原典出处与跨卷接口集中于附录 B。

### 一、原著蓝本与结构骨架

- **计数组合与解析组合（第 1–2 章）**：综合 **Richard P. Stanley**（*Enumerative Combinatorics I*）、**Herbert S. Wilf**（*generatingfunctionology*）与 **Philippe Flajolet–Robert Sedgewick**（*Analytic Combinatorics*），贯通形式幂级数、Möbius 反演、P\'olya 计数与主奇点/鞍点渐近。
- **极值、概率、加性与谱图论（第 3–6 章）**：依托 **Yufei Zhao**（图论与加性组合）、**Ryan O'Donnell**（布尔函数分析）、**Oded Goldreich**（性质检测）、**Daniel A. Spielman**（谱图论）、**Hoory–Linial–Wigderson**（扩图综述）与 **Salil P. Vadhan**（伪随机性）。
- **组合优化、近似与博弈（第 7–9 章）**：融合 **Jeff Erickson**（算法）、**Alexander Schrijver**（组合优化）、**Williamson–Shmoys**（近似算法）与 **Nisan et al.**/**Tim Roughgarden**（算法博弈与机制设计）。
- **形式语言与可计算性（第 10 章）**：以 **Boaz Barak**（计算理论导论）为主线（一阶逻辑与 Gödel 不完备定理已迁入卷二·第 1 章）。
- **复杂度谱系与量子信息（第 11–15 章）**：以 **Arora–Barak**（计算复杂性）、**Shpilka–Yehudayoff**（算术电路）、**Justin Thaler**（交互证明与零知识）、**Ronald de Wolf**、**John Watrous** 与 **Daniel Gottesman**（量子计算、量子信息与纠错）为骨架。
- **代数算法、编码与密码（第 16–19 章）**：综合 **Guruswami–Rudra–Sudan**（编码理论）、**Boneh–Shoup**（应用密码学）、**Evans–Kolesnikov–Rosulek**（安全多方计算）与 **Oded Regev**/**Chris Peikert**（LWE 与 FHE；素性/分解/Minkowski/LLL 已迁入卷六）。
- **算术电路与张量复杂度（第 20 章）**：依托 **Shpilka–Yehudayoff**（算术电路）与算术复杂性分离前沿文献，贯通深度约化、边界秩、矩阵乘法指数 $\omega$ 与 $\mathsf{VP}\neq\mathsf{VNP}$ 严格缩短路线。

### 二、四色卡片与每章结构

1. **墨绿卡片（直观动机卡）**：以核心离散问题与小规模试水标本切入，揭示后续形式化的算法与结构动机。
2. **藏青卡片（定义、定理与证明）**：主干定理均给完整证明；篇幅浩繁的定理精确陈述并标明“证明要点”。
3. **灰底卡片**（Rust / Python 算法镜像）：全部代码自包含且可离线实跑，含关键不变量断言与真实运行输出表。
4. **琥珀卡片（反例与边界陷阱）**：辨析看似合理的直觉误区（发散级数、相对化障碍、重用随机数、噪声越界等）。
5. **藏靛卡片（多维视角与跨卷贯通）**：显式连通组合、代数、分析、算法与安全证明的统一脉络。
6. **分层习题与全解**：每章 6 题（**[基础]** 、**[进阶]** 、**[挑战]** 、**[编程]** ），完整解答独立成册《**超级计算理论·习题全解**》。

### 三、记号与约定

- **渐近与组合**：采用标准 Bachmann–Landau 记号 $O, \Omega, \Theta, o, \omega$；$[n]=\{1,\dots,n\}$；$[z^n]A(z)$ 表示形式级数 $A(z)$ 中 $z^n$ 的系数；$\log$ 无下标时默认以 $2$ 为底（形式幂级数中的 $\log$ 表形式自然对数），$\ln$ 为自然对数。
- **概率与图**：$\mathbb{P}[\cdot], \mathbb{E}[\cdot], \operatorname{Var}[\cdot]$ 表概率、期望与方差；无向简单图 $G=(V,E)$ 的邻接矩阵为 $A$，未归一化与归一化 Laplacian 分别为 $L=D-A$ 与 $\mathcal{L}=I-D^{-1/2}AD^{-1/2}$。
- **复杂度与电路**：复杂度类统一用无衬线体（如 $\mathsf{P}$, $\mathsf{NP}$, $\mathsf{PSPACE}$, $\mathsf{BPP}$, $\mathsf{IP}$, $\mathsf{BQP}$, $\sharpP$, $\mathsf{VP}$, $\mathsf{VNP}$, $\mathsf{P}/\mathsf{poly}$）；$\operatorname{negl}(\lambda)$ 表安全参数 $\lambda$ 的可忽略函数。
- **量子与有限域**：$\ket{\psi}, \bra{\psi}, \braket{\phi}{\psi}$ 为 Dirac 记号，密度矩阵 $\rho$ 满足 $\rho\succeq 0$ 与 $\operatorname{Tr}(\rho)=1$；$\mathbb{F}_q$ 表 $q$ 元有限域；欧氏格 $\Lambda=\mathcal{L}(B)\subset{\mathbb{R}}^n$ 的基本体积记为 $\det(\Lambda)$。
- **跨卷调用**：调用前四卷结论时正文径记“卷三·第 $X$ 章”等，具体接口对照见附录 B。

### 四、贯穿全卷的四大试水标本



| **标本** | **离散骨架** | **标志性现象** |
| --- | --- | --- |
| 超立方体 $Q_n$ | $\{0,1\}^n$ 布尔格与群 $({\mathbb{Z}}/2)^n$ | Sperner 反链、Walsh–Hadamard 谱、超压缩与 KKL 影响力 |
| 正则图与扩图 | $d$-正则谱隙 $\lambda_2$ 与随机游走 | Cheeger 扫面割、Alon–Boppana 界、Zig-Zag 与去随机化 |
| 匹配与 3-SAT | 二分图流网络与布尔子句系统 | 最大流最小割、积和式 $\sharpP$-完全、CDCL 与 PCP 不可近似 |
| $\mathbb{F}_q[x]$ 与整格 $\Lambda$ | 多项式求值域与离散加法子群 | NTT 卷积、RS 纠错、R1CS/QAP、LLL 约简与 LWE 格密码 |

### 五、版式与跨卷输出

  本卷同步输出 **LaTeX 双栏/单栏矢量 PDF** 与 **Markdown 电子书**，全部 Rust 2021 与 Python 代码经统一验证脚本离线编译实跑通过；向下与卷十的高维集中、MCMC 采样、优化对偶与统计学习深度互补。

 {}

### 三套推荐阅读路线



| **读者定位** | **推荐路径** | **核心收获** |
| --- | --- | --- |
| 组合、随机与图论 | 第 1–6 章 $\to$ 第 7–8 章 | 生成函数与奇点渐近、极值与概率相变、布尔 Fourier、谱图扩图、网络流与拟阵 |
| 逻辑、算法与复杂度 | 第 7–11 章 $\to$ 第 12–15、20 章 | 近似与博弈均衡、自动机与可计算性、图灵机、$\mathsf{NP}/\mathsf{PSPACE}/\sharpP$、算术电路与 PCP |
| 量子、编码与密码 | 第 1、5、15 章 $\to$ 第 16–19 章 | 量子算法与稳定子纠错、NTT 与多项式算法、RS/LDPC/Polar 码、零知识证明与格密码 |

> [!NOTE] 研习计算理论的三个核心追问
> 面对任意一个离散算法、逻辑系统或密码协议，建议先做三项追问：**(1) 证书与对偶检验**：最优解或判定“是/否”实例是否具备短证书（最小割、拟阵截、归结反驳、交互证明）？**(2) 模型与边界检验**：下界或不可能定理依赖哪一条计算假设（查询模型、非一致电路、异步通信、单向函数或 LWE）？**(3) 小尺度实证检验**：在 $Q_n$、小素域 $\mathbb{F}_p$ 或小维格上用程序实算一遍，验证渐近界、相变阈值与噪声演化是否与定理结论相符。
