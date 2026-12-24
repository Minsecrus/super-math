# 第九卷《超级计算理论：组合、逻辑、复杂度与现代密码》

> **Super Theory of Computation: Combinatorics, Logic, Complexity, and Cryptography**  
> 规格：**七编 20 章**（前 19 章迁留完稿，含 105 道习题及全解；第 20 章为 ADR-0001 扩充 TODO 蓝图骨架） · 镜像语言：**Rust 2021 (`std`) / Python (`NumPy` / `SciPy`)** · 状态：**迁移完成（待重编校验）**

[主书 PDF](./超级计算理论.pdf)　·　[全解 PDF](./超级计算理论_习题全解.pdf)　·　[分卷前言](./markdown/00-preface.md)　·　[阅读目录](./markdown/SUMMARY.md)　·　[习题全解](./markdown/solutions.md)

## 前言与定制教学组件
- 综合 **29 部开放获取原著**（[原典归档清单](./sources/MANIFEST.md)），正文与全解严格保持纯粹数学论述，全部文献溯源与跨卷接口矩阵集中于《前言》与《附录 B》。
- **定制五色卡片**：直观动机卡 / 定义定理证明卡 / Rust 与 Python 算法镜像卡 / 反例与边界陷阱卡 / 多维视角与跨卷贯通卡。
- **四大试水标本**：超立方体 $Q_n$、正则图与扩图族、二分图匹配与 3-SAT 实例、有限域多项式 $\mathbb{F}_q[x]$ 与欧氏整格 $\Lambda\subset\mathbb{R}^n$。

## 完整编章细目

### 第一编 计数组合与解析组合学
- **[第 1 章 生成函数、反演与对称计数](./markdown/01-series.md)**：形式幂级数环与牛顿倍增求逆、OGF/EGF 与指数公式、偏序集关联代数与 Möbius 反演、Sperner/Dilworth 定理、Burnside 与 Pólya 计数定理 · Rust 形式幂级数与 Pólya 镜像。
- **[第 2 章 解析组合学：奇点分析与渐近估计](./markdown/02-asymptotics.md)**：组合类符号方法、Pringsheim 主奇点与 Flajolet–Odlyzko 迁移定理、Hankel 围道、鞍点法与 Hayman 可容许性 · Python 复平面 Cauchy 围道数值积分镜像。

### 第二编 极值、概率、加性组合与谱图论
- **[第 3 章 极值图论、图结构与线性代数/熵方法](./markdown/03-extremal.md)**：Ramsey 数、Turán 与 Erdős–Stone–Simonovits 定理、Szemerédi 正则性引理与三角形移除引理、平面图五色与树宽、奇偶城线性代数法与 Shearer 熵不等式 · Rust/Python 镜像。
- **[第 4 章 概率方法与随机图相变](./markdown/04-random.md)**：期望存在性与删除法、一/二阶矩阈值、非对称 Lovász 局部引理与 Moser–Tardos 算法化重采样、Erdős–Rényi 随机图 $G(n,p)$ 连通性与巨分支相变 · Rust 镜像。
- **[第 5 章 加性组合、布尔函数 Fourier 分析与性质检测](./markdown/05-fourier.md)**：有限阿贝尔群 Fourier 分析、Roth 3-AP 与 Cap Set 切片秩、Walsh–Hadamard 展开、超压缩与 KKL 定理、BLR 线性测试与 Arrow 不可能定理 · Rust/Python 镜像。
- **[第 6 章 谱图论与扩图构造](./markdown/06-spectral.md)**：邻接矩阵与图 Laplacian、Courant–Fischer、离散 Cheeger 不等式与扫面割、Expander Mixing 与随机游走混合时间、Alon–Boppana 界与 Zig-Zag 组合扩图构造 · Python 镜像。

### 第三编 组合优化、近似算法与算法博弈论
- **[第 7 章 图论算法、网络流与匹配对偶](./markdown/07-flow.md)**：最短路与 Johnson 势能重权、最大流最小割整性对偶与 Dinic 复杂度、Hall/König 二分匹配与 Tutte–Berge/Edmonds 带花树一般图匹配 · Rust 镜像。
- **[第 8 章 拟阵、次模优化、近似算法与在线竞争](./markdown/08-greedy.md)**：拟阵公理、Rado–Edmonds 贪心与 Edmonds 拟阵交极小极大定理、次模函数与 Lovász 延拓、LP/SDP 舍入与原始-对偶法、在线分页与滑雪竞争分析 · Rust/Python 镜像。
- **[第 9 章 算法博弈论、机制设计与分布式共识导引](./markdown/09-games.md)**：Nash 均衡、$(\lambda,\mu)$-平滑性 PoA、乘法权重无悔收敛至 CCE、VCG 与 Myerson 最优拍卖、Gale–Shapley 稳定匹配、FLP 异步不可能性与 BFT $3f+1$ 下界 · Python 镜像。

### 第四编 数理逻辑、证明论与可计算性
- **[第 10 章 一阶逻辑、证明论、SMT 与 Gödel 不完备定理](./markdown/10-logic.md)**：一阶语法语义、Henkin 完备性、紧致性与 Löwenheim–Skolem、Gentzen 矢列演算切消与 `DPLL(T)` SMT、对角引理、Gödel–Rosser 不完备定理与 Tarski 定理 · Python 镜像。
- **[第 11 章 形式语言、时序逻辑、可计算性与 Kolmogorov 复杂度](./markdown/11-machines.md)**：Myhill–Nerode 最小自动机、CFG/PDA、LTL/Büchi 模型检验、通用图灵机与 $\lambda$-演算等价性、停机不可判定、Rice 定理与 Kolmogorov 复杂度 · Rust 镜像。

### 第五编 计算复杂度谱系与量子信息
- **[第 12 章 经典时间空间复杂度与描述复杂度](./markdown/12-classes.md)**：时间/空间层级定理、Cook–Levin 与 Fagin 定理、Savitch 定理、Immerman–Szelepcsényi 定理、多项式层级 $\mathsf{PH}$ 与相对化障碍 · Rust CDCL SAT 求解器镜像。
- **[第 13 章 电路、通信、证明复杂度与细粒度/参数化硬度](./markdown/13-lower.md)**：Shannon 电路下界、Karp–Lipton、Håstad 切换引理与归结鸽笼下界、双人通信矩阵秩与愚弄集、$\mathsf{ETH}/\mathsf{SETH}$ 与树宽 $\mathsf{FPT}$ 动态规划 · Python 镜像。
- **[第 14 章 计数复杂度与代数复杂度](./markdown/14-counting.md)**：$\#\mathsf{P}$ 与 Valiant 积和式完全性、Toda 定理、FPRAS 近似计数与采样等价、算术电路、Schwartz–Zippel 引理与 $\mathsf{VP}/\mathsf{VNP}$ · Rust/Python 镜像。
- **[第 15 章 随机复杂度、交互证明与 PCP 定理](./markdown/15-proofs.md)**：$\mathsf{BPP}$ 误差放大、Sipser–Gács–Lautemann 与 Nisan–Wigderson 去随机化、多线性扩张与 Sum-Check、Shamir 定理 $\mathsf{IP}=\mathsf{PSPACE}$ 与 PCP 不可近似性 · Python 镜像。
- **[第 16 章 量子计算、量子信息论与量子纠错](./markdown/16-quantum.md)**：密度矩阵与 Kraus 信道、CHSH Tsirelson 界与 Holevo 界、QFT/Shor/Grover 与 BBBV 查询下界、不可克隆、Knill–Laflamme 条件与 Steane 稳定子纠错码 · Python 镜像。

### 第六编 代数算法、编码理论与现代密码学
- **[第 17 章 代数与数论算法引擎](./markdown/17-ntt.md)**：Cooley–Tukey FFT 与有限域原根 NTT、负包裹卷积与 CRT、Tonelli–Shanks、Miller–Rabin 与 AKS 思路、Pollard-$\rho$ 与离散对数 BSGS/Pohlig–Hellman · Rust 镜像。
- **[第 18 章 信息论、信源/信道编码与现代纠错码](./markdown/18-coding.md)**：Shannon 熵与信道编码定理、线性码 Hamming/Singleton/GV 界、Reed–Solomon 码 Berlekamp–Welch 与 Sudan 列表译码、LDPC 和积译码与 Polar 极化码 · Python 镜像。
- **[第 19 章 现代密码学基石、安全多方计算与零知识证明](./markdown/19-privacy.md)**：OWF/PRG/PRF 与 IND-CPA、Goldreich–Levin、交互零知识、Schnorr $\Sigma$-协议、R1CS/QAP 与 KZG/SNARK 骨架、Shamir 门限共享、不经意传输与 Yao 混淆电路 · Python 镜像。
- **[第 20 章 格几何算法、后量子密码与全同态加密](./markdown/20-lattices.md)**：欧氏格与 Minkowski 凸体定理、LLL 格基约简与多项式终止性、LWE/Ring-LWE、对偶格与高斯平滑参数、GSW 分层全同态加密与自举 · Python 镜像。

### 第七编 算术电路与张量复杂度（ADR-0001 扩充骨架）
- **第 20 章** `20_arithmetic_circuits_tensor_complexity.tex` — 算术电路下界、矩阵乘法指数与 $\mathsf{VP}$ vs $\mathsf{VNP}$（骨架，联动卷六·第 17–20 章）

### 书末附录与索引
- **[附录 A 核心术语中英对照与“定义—复杂度—代码”速查词典](./markdown/app-a-glossary.md)**
- **[附录 B 原著蓝本定位与跨卷接口溯源表](./markdown/app-b-reading-guide.md)**
- **[名词索引（英中对照，391 条）](./markdown/app-d-index.md)**

## 复现构建与真机校验
从仓库根目录运行以下命令即可完整重编本卷双册 PDF、同步全套 Markdown 并真机实跑全部 40 段 Rust / Python 代码：

```powershell
.\build.ps1 -Volume vol09
python shared/tools/check_examples.py --volume 9
```
