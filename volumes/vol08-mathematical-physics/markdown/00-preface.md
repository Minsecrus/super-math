# 前言

{}

 {}

>
    数学物理研究自然律如何在变分极值、守恒对称、算子谱论、统计涨落与拓扑不变量中凝结为严密数学结构：同一组物理系统，在分析力学与可积系统中显露辛几何与无穷守恒律，在流体、弹性与动理学中显露涡量几何、多凸变分与熵单调性，在量子力学与多体统计中显露自伴谱分析、物质稳定性与 KMS 平衡态，在格点相变、公理/构造场论与几何拓扑物理中化为反射正性、手征反常、模张量范畴与镜像对称。本卷为 ADR-0001 十卷本架构之《超级数学物理》，共**五编 19 章**全部完稿，配齐 **114 道分层习题与独立《习题全解》**及 Python（NumPy / SciPy / SymPy）可复现代码镜像。全卷原典出处与跨卷接口集中于附录 B。

### 一、五编蓝本与结构脉络

- **第一编：分析力学与可积系统（第 1–3 章）**：综合 **D. Tong**（*Classical Dynamics* / *Solitons*）、**M. Dunajski** 与 **V. G. Kac**，贯通 Lagrange/Hamilton 力学、Noether 定理与作用量–角变量，Lax 对、反散射法、Toda 格与 KP/有限隙解，以及 Yang–Baxter 方程、Bethe 拟设与 Yangian 代数。
- **第二编：流体力学、连续介质与动理学（第 4–6 章）**：依托 **D. Tong**（*Fluid Mechanics* / *Kinetic Theory*）、**T. Tao** 与 **C. Villani**，系统展开 Euler/Navier–Stokes 方程、Arnold 几何、Prandtl 边界层与 Onsager 猜想，弹性应力、Korn 不等式、多凸性与薄板降维，以及 Boltzmann/Landau/Vlasov 方程、Fisher 信息单调性与 Landau 阻尼。
- **第三编：严格量子力学与量子统计（第 7–10 章）**：综合 **G. Teschl** 与 **D. Tong**（*Statistical Physics*），深入量子公理、Stone–von Neumann、Kato–Rellich 与 Feynman–Kac，波算子、Jost/Levinson 与量子遍历性，Lieb–Thirring 物质稳定性、Hartree–Fock、BEC 与 DFT 凸对偶，以及 Lieb–Robinson 光锥、KMS 平衡态与 GKSL 开放系统。
- **第四编：统计力学、相变与量子场论（第 11–15 章）**：依托 **D. Tong**（*StatPhys* / *SFT* / *QFT*）与 **V. G. Kac**，贯通 Gibbs 测度、DLR 与 Peierls/Lee–Yang，Onsager 精确解、反射正性与 Wilson RG，Wightman/OS 公理与 AQFT，BPHZ/Connes–Kreimer 与 $P(\phi)_2$ 构造场论，以及二维 CFT、WZW 与顶点算子代数。
- **第五编：几何与拓扑物理（第 16–19 章）**：综合 **D. Tong**（*Gauge Theory* / *Solitons*）、**N. Carqueville**、**FHLT** 与 **K. Hori–C. Vafa**，建立 Yang–Mills 量子化、BRST/BV、瞬子与手征反常，SUSY QM 与 Witten–Morse/等变局域化，Chern–Simons、MTC 与配边假说，以及 Gromov–Witten 理论与同调镜像对称。

### 二、四色卡片与每章结构

1. **墨绿卡片（直观动机卡）**：以刚体翻转、涡旋合并、物质稳定、临界相变或镜像计数破题。
2. **藏青卡片（定义、定理与证明）**：主干定理均给完整证明；跨卷或前沿长定理明示证明主干与接口去向。
3. **灰底卡片（Python 代码镜像）**：基于 NumPy、SciPy 与 SymPy 实现辛积分、伪谱流体、RHF/DFT、Onsager 与 MTC 核验，全卷脚本均经实跑通过。
4. **琥珀卡片（反例与边界陷阱）**：辨析非完整约束误用、零粘性边界层爆破、玻色子坍缩、Haag 定理、Gribov 拷贝与框化反常。
5. **藏靛卡片（多维视角与跨卷贯通）**：显式连通泛函分析、微分几何、代数拓扑、概率论与算法计算。
6. **分层习题与全解**：全卷 19 章每章 6 题（**[基础]** 、**[进阶]** 、**[挑战]** 、**[编程]** ），完整证明与代码独立成册《**超级数学物理·习题全解**》（114 题）。

### 三、记号与约定

- **力学、流体与动理学**：作用量 $S[q]$、Poisson 括号 $\{f,g\}$、Lax 对 $(L,B)$ 与传递矩阵 $T(u)$；速度与涡量 $(u,\omega)$、形变梯度 $F=\nabla\varphi$、Cauchy/Piola–Kirchhoff 应力 $(T,P)$ 及相空间分布 $f(t,x,v)$。
- **量子、多体与统计**：Hilbert 空间 ${\mathcal{H}}$、Fock 空间 ${\mathcal{F}}_\pm$、波算子 $\Omega_\pm$、散射矩阵 $S$ 与单粒子密度矩阵 $\gamma$；准局域代数 ${\mathcal{A}}$、$\beta$-KMS 态、Gibbs 规格 $\gamma_\Lambda$ 与配分函数 ${\mathcal{Z}}$。
- **场论、规范与拓扑**：定义等号 $\coloneqq$；Wightman/OS 关联函数、Wick 正规序 $:\cdot:$、Virasoro 生成元 $L_n$ 与中心荷 $c$；规范联络与曲率 $(A,F_A)$、BRST 算子 $Q_B$、配边范畴 ${\mathbf{Cob}}_n$ 与量子上同调积 $\star$。
- **跨卷调用**：正文径记“卷一·第 $X$ 章”、“卷三·第 $X$ 章”、“卷五·第 $X$ 章”或“卷七·第 $X$ 章”等，明细见附录 B。

### 四、贯穿全卷的六大核心标本



| **标本** | **数学物理对象** | **标志性现象** |
| --- | --- | --- |
| Kepler 与 KdV | 刚体进动与双孤子 | 辛积分保角动量、Dzhanibekov 翻转与孤子相移 |
| 2D Euler / 气体 | 涡旋级串与 H-定理 | Onsager $1/3$ 阈值、Fisher 信息单调与 Landau 阻尼 |
| 氢原子与多体 | Kato–Rellich / LT 界 | 自伴本质谱、费米子物质稳定性与 DFT 凸对偶 |
| 2D Ising / TFIM | Onsager $T_c$ 与 KMS 态 | 反射正性、Wilson–Fisher RG 与 Lieb–Robinson 光锥 |
| 瞬子、CFT / CS | 手征反常与 $\mathrm{SU}(2)_k$ | Fujikawa 指标、Verlinde 融合环与 Jones/RT 不变量 |
| 五次 CY3 流形 | Picard–Fuchs 周期 | WDVV 量子上同调、$2875$ 条直线与 HMS 等价 |

### 五、版式与可复现验证

  本卷同步输出 **LaTeX 双栏/单栏矢量 PDF** 与 **Markdown 电子书**，全卷 19 章正文与 114 题解答全部通过 6 项排版门禁与 39 份 Python 脚本实跑核验，术语词典、原典接口与 190 项英中索引均已完整对齐。

 {}

### 四套推荐阅读路线（覆盖全卷第 1–19 章）



| **读者定位** | **推荐路径** | **核心收获** |
| --- | --- | --- |
| 力学、流体与动理学 | 第 1–6 章 | Lagrange/Hamilton 与可积孤子、Bethe 拟设、Euler/NS 与 Onsager 猜想、非线性弹性多凸性、Boltzmann/Landau 与 Landau 阻尼 |
| 严格量子与多体统计 | 第 7–10 章 | Stone–von Neumann 与 Kato–Rellich、波算子与量子遍历性、Lieb–Thirring/HF/BEC/DFT、Lieb–Robinson 光锥、KMS 与 GKSL |
| 统计相变与量子场论 | 第 3、10 章 $\to$ 第 11–15 章 | Gibbs/DLR 与 Peierls/Lee–Yang、Onsager 解与反射正性/RG、Wightman/OS 与 AQFT、BPHZ/Hopf 与 $P(\phi)_2$、CFT/WZW 与 VOA |
| 规范场、拓扑与镜像 | 第 1、15 章 $\to$ 第 16–19 章 | Yang–Mills 与 BRST/BV/瞬子/反常、SUSY QM 与 Witten–Morse/等变局域化、Chern–Simons/MTC/配边假说、GW 理论与 HMS |

> [!NOTE] 研习数学物理的三个核心追问
> 面对任意物理模型或场论构造，建议先做三项追问：**(1) 对称与标度检验**：系统由何种对称性或变分原理主导（辛群、保体积微分同胚、Poincaré/共形群还是规范群），其在短距（紫外）、长距（红外）或热力学极限下呈现何种标度与临界律？**(2) 数学适定性与谱结构检验**：哈密顿量是否本质自伴、弱解是否唯一或存在反常耗散、路径积分测度能否借反射正性或 Wick 重正化严格落地？**(3) 经典标本与代码实证**：在 Kepler/KdV、2D 涡旋、$\mathrm{H}_2$ RHF/UHF、2D Ising、$\mathrm{SU}(2)_k$ MTC 或五次流形周期上实跑代码，逐项核对精确解析公式与离散陷阱。
