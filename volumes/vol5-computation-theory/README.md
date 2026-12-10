# 第五卷《超级计算理论：组合、逻辑、复杂度与现代密码》

> **Super Theory of Computation: Combinatorics, Logic, Complexity, and Cryptography**  
> 规格：**六编 20 章**（完备精装版 · 约 132 页 · 配独立《习题全解》） · 镜像语言：**Rust / Python**（`arkworks-rs` · `petgraph` · `fpylll` · `Z3`） · 状态：细目定稿

## 前言与定制教学组件
- 离散与计算理论原著蓝本；渐近记号与模型约定；三套阅读路线。
- **定制四色卡片**：归约与构造链路卡 / 复杂度与信息下界账本 / 极端图与反例博物馆 / Rust + Python 镜像。

## 完整编章细目

### 第一编 计数组合与解析组合学
- **第 1 章 生成函数、反演与对称计数**：1.1 形式幂级数环、普通生成函数（OGF）与指数生成函数（EGF）（呼应卷一 Ch.2 类型半环）；1.2 容斥原理、偏序集上的 Möbius 反演与 Dilworth/Sperner 极值定理；1.3 群作用与 Pólya 计数定理（调用卷三 Ch.2 轨道-稳定子）；1.4 算法镜像：Rust 形式幂级数算术与 Pólya 颈链计数生成器 · 本章习题。
- **第 2 章 解析组合学：奇点分析与渐近估计**：2.1 组合类的符号方法（序列、集合、循环与树）；2.2 调用卷二 Ch.7 复分析：主奇点定位、指数增长阶与亚指数多项式因子；2.3 鞍点法、留数定理与 Catalan 数 / 整数分拆渐近公式推导；2.4 代码镜像：Python 复平面奇点定位与精确计数 vs 解析渐近误差对比 · 本章习题。

### 第二编 极值图论、加性组合、布尔分析与谱图论
- **第 3 章 极值图论、图结构与线性代数/熵方法**：3.1 Ramsey 定理上下界、Turán 极值图定理与 Erdős–Stone 定理；3.2 Szemerédi 正则性引理、三角形移除引理与图结构基石（图着色 Brooks/Vizing、平面图 Kuratowski 与树宽/图子式直觉）；3.3 线性代数方法（多项式法 / 奇偶城问题）与 Shearer 信息熵计数法；3.4 算法镜像：小规模 Ramsey 图局部搜索与多项式法矩阵秩验证（Rust / Python）· 本章习题。
- **第 4 章 概率方法与随机图相变**：4.1 期望存在性、删除法与一阶/二阶矩方法；4.2 Lovász 局部引理（LLL）与 Moser–Tardos 算法化构造；4.3 Erdős–Rényi 随机图 $G(n,p)$ 的连通性、巨分支与临界相变阈值；4.4 代码镜像：Moser–Tardos 随机 $k$-SAT 重采样与 $G(n,p)$ 巨分支相变仿真（Rust）· 本章习题。
- **第 5 章 加性组合、布尔函数 Fourier 分析与性质检测**：5.1 加性组合核心：$\mathbb{Z}/N\mathbb{Z}$ 离散 Fourier 分析、Roth 三项等差数列定理、Freiman 结构定理与有限域多项式法（Cap Set）；5.2 布尔超立方体 $\{-1,1\}^n$ 上的 Walsh–Hadamard Fourier 展开、噪声稳定性、Bonami–Beckner 超压缩性与 KKL 影响定理（为 Ch.15 PCP 与不可近似性提供核心引擎）；5.3 亚线性性质检测（Property Testing）：BLR 线性测试、图性质测试（呼应 Ch.3.2 正则性引理）与 Arrow 不可能定理的 Fourier 证法；5.4 代码镜像：Rust/Python 快速 Walsh–Hadamard 变换（FWHT）、布尔变量影响力计算与 BLR 线性测试仿真 · 本章习题。
- **第 6 章 谱图论与扩图构造**：6.1 邻接矩阵、图 Laplacian、Courant–Fischer 变分刻画与代数连通度；6.2 Cheeger 离散等周不等式与随机游走谱间隙；6.3 扩图（Expander Graphs）、Alon–Boppana 谱界、Ramanujan 图与 Zig-Zag 组合构造；6.4 代码镜像：正则图第二大特征值谱间隙计算与随机游走混合实验（Python）· 本章习题。

### 第三编 组合优化、近似算法与算法博弈论
- **第 7 章 图论算法、网络流与匹配对偶**：7.1 最短路势能重权与负环判别（Dijkstra / Bellman–Ford）；7.2 最大流最小割定理、增广路与线性规划对偶视角；7.3 二分图匹配（König / Hall 定理）与一般图 Tutte–Berge 公式 / Edmonds 带花树；7.4 算法镜像：Rust 实现 Dinic 最大流与二分图最小点覆盖对偶证书检验 · 本章习题。
- **第 8 章 拟阵、次模优化、近似算法与在线竞争**：8.1 拟阵公理（独立集 / 基 / 秩）、贪心算法充要条件与 Edmonds 拟阵交定理；8.2 次模函数（Submodular Function）性质、Lovász 延拓与次模极小化；8.3 LP/SDP 舍入与原始-对偶近似算法（呼应卷六 Ch.11 Max-Cut SDP）、唯一博弈猜想（UGC）与在线竞争分析（滑雪租借 / 分页 / $k$-服务器）；8.4 算法镜像：拟阵交、次模覆盖贪心近似率与在线 LRU 竞争比实测（Rust / Python）· 本章习题。
- **第 9 章 算法博弈论、机制设计与分布式共识导引**：9.1 策略博弈、Nash 均衡存在性与 $\mathrm{PPAD}$-完全性、无政府代价（PoA / Braess 悖论）与无悔学习收敛至粗相关均衡；9.2 算法机制设计：激励相容（IC）、VCG 通用机制、Myerson 最优拍卖与双边稳定匹配；9.3 分布式计算与共识理论：同步/异步消息模型、FLP 异步共识不可能性定理与拜占庭容错（BFT）门槛界；9.4 算法镜像：Python/Rust 实现 VCG 拍卖、路由自私均衡 PoA 仿真与乘法权重无悔博弈收敛 · 本章习题。

### 第四编 数理逻辑、证明论与可计算性
- **第 10 章 一阶逻辑、证明论、SMT 与 Gödel 不完备定理**：10.1 一阶逻辑语法/语义、Gödel 完备性定理、紧致性与 Löwenheim–Skolem 定理；10.2 证明论与可判定理论：Gentzen 矢列演算与切消定理、量词消去（Presburger 算术 / 实闭域 Tarski 定理，衔卷三 Ch.8）及 SMT 求解架构 `DPLL(T)`；10.3 Peano 算术（PA）、Gödel 编码、对角引理与 Gödel 第一/二不完备定理（呼应卷一 Ch.9 Lawvere 不动点）；10.4 代码镜像：Python / Z3 一阶与线性/实算术 SMT 求解及非标准算术模型演示 · 本章习题。
- **第 11 章 形式语言、时序逻辑、可计算性与 Kolmogorov 复杂度**：11.1 有限自动机、上下文无关文法、Chomsky 谱系及模态/时序逻辑（LTL/CTL）与 Büchi 自动机模型检验；11.2 图灵机、通用图灵机及其与 $\lambda$-演算的等价性（调用卷一 Ch.9）；11.3 归约、对角线法、停机不可判定性、Rice 定理与 Kolmogorov 不可压缩复杂度；11.4 代码镜像：Rust 极简图灵机模拟器、迷你 LTL 有限状态验证与不可压缩性实验 · 本章习题。

### 第五编 计算复杂度谱系与量子信息
- **第 12 章 经典时间空间复杂度与描述复杂度**：12.1 时间/空间层级定理、$\mathrm{P}$、$\mathrm{NP}$ 与多项式时间归约；12.2 Cook–Levin 定理（$\mathrm{SAT}$ 的 $\mathrm{NP}$-完全性）、经典归约网络与描述复杂度（Fagin 定理 $\mathrm{NP}=\exists\mathrm{SO}$）；12.3 空间复杂度：$\mathrm{L}, \mathrm{NL}, \mathrm{PSPACE}$、Savitch 定理、Immerman–Szelepcsényi 定理与多项式层级 $\mathrm{PH}$；12.4 代码镜像：Rust 精简 DPLL/CDCL SAT 求解器核心循环 · 本章习题。
- **第 13 章 电路、通信、证明复杂度与细粒度/参数化硬度**：13.1 布尔电路、$\mathrm{P/poly}$、Karp–Lipton、$\mathrm{AC}^0$ 下界（Håstad 切换引理）与命题证明复杂度（归结 Resolution 与 Haken 鸽笼原理下界）；13.2 双人通信复杂度、秩下界与愚弄集方法；13.3 细粒度复杂度（ETH / SETH 与条件二次下界）与参数化复杂度（$\mathrm{FPT}$、$\mathrm{W}$-层级、核化与树宽动态规划）；13.4 代码镜像：随机限制下 CNF 坍缩实验、通信矩阵秩下界与小树宽图独立集 FPT 求解（Python）· 本章习题。
- **第 14 章 计数复杂度（$\#\mathrm{P}$）与代数复杂度（$\mathrm{VP}/\mathrm{VNP}$）**：14.1 计数复杂度类 $\#\mathrm{P}$、Valiant 积和式（Permanent）完全性定理与 Toda 定理（$\mathrm{PH}\subseteq\mathrm{P}^{\#\mathrm{P}}$）；14.2 近似计数（FPRAS）、自归约与随机采样等价性（Jerrum–Sinclair，直连卷六 Ch.16 MCMC）；14.3 代数/算术电路复杂度：多项式恒等检验（PIT / Schwartz–Zippel 引理，直供 Ch.15 Sum-Check 与 Ch.19 ZK-SNARK）、行列式 vs 积和式与 Valiant $\mathrm{VP}$ vs $\mathrm{VNP}$ 猜想；14.4 代码镜像：Rust/Python 基于 Schwartz–Zippel 的二分图完美匹配随机检测与 Ryser 积和式计算 · 本章习题。
- **第 15 章 随机复杂度、交互证明与 PCP 定理**：15.1 随机复杂度类 $\mathrm{BPP}, \mathrm{RP}, \mathrm{ZPP}, \mathrm{RL}$ 与困难度—随机性权衡（去随机化 / Nisan–Wigderson 生成器）；15.2 交互式证明系统、和检验协议（Sum-Check，调用 Ch.14 Schwartz–Zippel）与 Shamir 定理 $\mathrm{IP}=\mathrm{PSPACE}$；15.3 PCP 定理陈述、局部可检验证明（调用 Ch.5 布尔 Fourier 与线性测试）与不可近似性硬度；15.4 代码镜像：有限域多项式 Sum-Check 交互验证协议实现（Python）· 本章习题。
- **第 16 章 量子计算、量子信息论与量子纠错**：16.1 量子信息基础：量子比特、密度矩阵、量子信道（Kraus 表示）、纠缠与 Bell/CHSH 非局域博弈、von Neumann 熵与 Holevo 界（呼应卷一 Ch.12 匕首紧闭范畴与 ZX-演算）；16.2 量子算法与复杂度：QFT、Shor 周期寻找/分解、Grover 搜索、查询下界与 $\mathrm{BQP}/\mathrm{QMA}$ 边界；16.3 量子纠错码：Stabilizer 稳定子形式化、Shor/Steane 码与二维表面码（Surface Code）拓扑直觉；16.4 代码镜像：Python/NumPy 态矢量模拟器跑通 QFT、Grover 与 3/7-量子比特纠错仿真 · 本章习题。

### 第六编 代数算法、编码理论与现代密码学
- **第 17 章 代数与数论算法引擎**：17.1 快速傅里叶变换（FFT）与有限域原根数论变换（NTT）多项式卷积（调用卷三 Ch.7，与卷六 Ch.6 连续 NUFFT 互补）；17.2 模幂、二次剩余与素性测试（Miller–Rabin 随机测试与 AKS 确定性多项式思路）；17.3 整数分解（Pollard-$\rho$ / 二次筛）与离散对数算法；17.4 算法镜像：Rust 零开销原根 NTT 多项式乘法与 Miller–Rabin 素性测试 · 本章习题。
- **第 18 章 信息论、信源/信道编码与现代纠错码**：18.1 Shannon 信源熵压缩与离散无记忆信道编码容量极限；18.2 线性码、Hamming/Singleton 界、Reed–Solomon 代数码（调用卷三有限域）、Guruswami–Sudan 列表译码与代数几何（AG）码（呼应卷三 Ch.13 代数曲线）；18.3 LDPC 稀疏图码（Tanner 图信念传播）、Polar 极化码与局部可译码（LDC）；18.4 代码镜像：有限域 Reed–Solomon 编码与 Berlekamp–Welch 纠错解码（Python / Rust）· 本章习题。
- **第 19 章 现代密码学基石、安全多方计算与零知识证明**：19.1 密码学原语谱系：单向函数（OWF）、PRG/PRF、Goldreich–Levin 硬核谓词、抗碰撞哈希、语义安全（IND-CPA/CCA）与数字签名/双线性配对；19.2 交互式零知识证明、Fiat–Shamir 变换、算术电路 R1CS/QAP、多项式承诺（KZG）与简洁零知识证明（ZK-SNARK 与基于 FRI 的 STARK 骨架）；19.3 安全多方计算（MPC）：Shamir 门限秘密共享、不经意传输（OT）与 Yao 混淆电路；19.4 代码镜像：Python/Rust 实现 Schnorr 零知识认证、Shamir 秘密共享与迷你 QAP 约束验证 · 本章习题。
- **第 20 章 格几何算法、后量子密码与全同态加密**：20.1 欧氏格、最短向量问题（SVP）、Minkowski 凸体定理与 Gram–Schmidt 正交化；20.2 LLL（Lenstra–Lenstra–Lovász）格基约简多项式算法与近似因子；20.3 容错学习问题（LWE / Ring-LWE）、Regev 最坏到平均归约与基于 LWE 的全同态加密（FHE：分层同态与自举 Bootstrapping 原理）；20.4 代码镜像：Python/Rust 实现 LLL 格基约简与玩具级 LWE 加法/乘法同态演示 · 本章习题。

### 书末附录
- **附录 A**：离散与计算理论术语中英对照与“复杂度类—定理”全景图
- **附录 B**：原著蓝本定位与跨卷接口溯源表 · **名词索引**

## 跨卷衔接与原典
- 向上调用：**卷一**（类型半环、CCC/$\lambda$-演算、Lawvere 不动点、ZX-演算）、**卷二**（复分析奇点与鞍点法）、**卷三**（轨道-稳定子、有限域、实闭域 Tarski 可判定性、代数曲线 AG 码）。
- 向下输出：**卷六**（谱图 Cheeger 间隙与 `#P` 采样等价直连 MCMC；LP/SDP 对偶与概率方法）。
- 原典入库清单见 [`sources/MANIFEST.md`](./sources/MANIFEST.md)。
