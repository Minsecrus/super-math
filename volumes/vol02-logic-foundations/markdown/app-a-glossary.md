# 附录 A 术语速查词典

本附录汇集第二卷《超级逻辑与数学基础》五编 16 章的核心术语、数学刻画、复杂度/结构性质及代码要点。为保持排版与 Markdown 转换一致，全表分为三张独立专题表格呈现。

## 一阶/命题/模态/亚结构逻辑与模型论（第 1–7 章）




**表 A.1：核心术语速查表（一）：形式逻辑、证明演算与模型论**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Python / Lean 4 要点 |
| --- | --- | --- | --- |
| 一阶完备性与紧致性 Completeness / Compactness | $T\models\varphi \iff T\vdash\varphi$（Henkin 构造）；有限子集皆可满足 $\Rightarrow T$ 可满足 | Löwenheim–Skolem 定理：可数语言的理论若有无限模型，则有每一无限基数的模型 | 二阶逻辑丧失紧致性与完备性；语义完备 $\neq$ 理论可判定 |
| 矢列演算与切消定理 Sequent / Cut Elimination | Gentzen $\mathbf{LK}/\mathbf{LJ}$ 中含 Cut 推导可消去为无 Cut 推导（保持子公式性质） | 导出 Craig 插值定理、Herbrand 析取定理与命题系统相容性 | Python 递归切消重写器；归结完备性与 Tseitin 线性 CNF |
| Kripke 语义与互模拟 Kripke / Bisimulation | 模态公式在 $(W,R,V)$ 上赋值；$\mathbf{S4}/\mathbf{S5}/\mathbf{GL}$ 对应特定框架类 | 互模拟不变性；直觉主义 Heyting 代数与 MLL Danos–Regnier 证明网 | Python 典范框架校验、互模拟最小化与证明网开关环检查 |
| DPLL(T) 与 Gödel 不完备 DPLL(T) / Incompleteness | 布尔 SAT 求解器耦合理论决策过程；对角引理导出第一/二不完备、Rosser 与 Löb 定理 | $\mathbf{GL}$ 精确刻画 PA 可证性逻辑；Tarski 定理排除内部真理谓词 | Python 迷你 DPLL(T)（差分逻辑负环 + 同余闭包 EUF） |
| EF 博弈与量词消去 EF Games / QE | 有限关系语言中 $r$ 轮复制者必胜 $\iff$ 量词深度 $\le r$ 初等等价；Tarski–Vaught 判据与子结构嵌入刻画 QE | $\mathrm{DLO}, \mathrm{ACF}_p, \mathrm{RCF}$ 具备 QE；Ryll–Nardzewski 刻画 $\aleph_0$-范畴 | Python Fourier–Motzkin 实线性 QE 与有限线性序 EF 阈值 |
| Morley 范畴与分叉稳定性 Morley / Stability / Forking | 可数语言中某不可数基数范畴 $\Rightarrow$ 一切不可数基数范畴；$\kappa$-稳定性控制类型空间基数 | Morley 秩、强极小集与非分叉独立关系满足对称/传递/基性公理 | Python ${\mathbb{F}}_2$ 空间 `acl` 交换律与 Paley 图 $k$-扩张检验 |
| o-极小性、NIP 与模型论群 o-Minimality / NIP / Groups | 稠密无端点线性序扩张中，一元可定义集皆为有限点与开区间之并；NIP 排除独立性质（有限 VC 维） | 胞腔分解、Sauer–Shelah 引理与 Pila–Wilkie 超越曲线有理点稀疏界 | Python 二维圆环 CAD 欧拉特征数与 $y=e^x$ vs $y=x^2$ 计数 |
| 超积、Ł{}oś 与 Loeb 测度 Ultraproduct / Loeb Measure | 超积真值 $\iff$ $\mathcal{U}$-大集逐点真值；超实数 ${}^*{\mathbb{R}}$ 的 $\aleph_1$-饱和性与溢出原理 | 导出 Lefschetz/Ax–Kochen 迁移与超有限随机游走之标准布朗运动 | NumPy 大样本随机游走极大值验证反射原理 $\operatorname{erfc}(a/\sqrt{2})$ |

## 公理集合论、力迫法、大基数与描述集合论（第 8–11 章）




**表 A.2：核心术语速查表（二）：ZFC、力迫扩张、大基数与描述集合论**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Python / 反例要点 |
| --- | --- | --- | --- |
| Mostowski 坍缩与反射原理 Mostowski / Reflection | 良基外延关系 $(A,E)$ 唯一同构于传递集 $(M,\in)$；有限组公式被某些 $V_\alpha$ 反射 | 推论：若 ZF 相容，则 ZF 不可有限公理化 | Python 拓扑序 DAG 坍缩与 $V_\omega$ Ackermann 编码 |
| 共尾性、König 与 Fodor Cofinality / Fodor Lemma | $\kappa<\kappa^{\operatorname{cf}(\kappa)}$；回归函数在驻留集某驻留子集上取常值 | $\operatorname{cf}(2^{\aleph_0})>\omega$ 排除 $2^{\aleph_0}=\aleph_\omega$；Club 对对角交封闭 | Python CNF 序数算术核验右分配律反例 |
| 可构造宇宙 $L$ 与凝聚引理 Constructible $L$ / Condensation | $L_{\alpha+1}=\operatorname{Def}(L_\alpha)$；$M\prec L_\theta$ 的坍缩必为某 $L_\alpha$ | $L\models\mathrm{ZF}+V=L\implies\mathrm{AC}+\mathrm{GCH}+\diamondsuit$（构造 Suslin 树） | $\mathrm{Con}(\mathrm{ZF})\implies\mathrm{Con}(\mathrm{ZFC}+\mathrm{GCH}+\diamondsuit)$ |
| Cohen 力迫与 c.c.c. Forcing / c.c.c. / MA | $\mathbb{P}$-名字赋值生成 $M[G]\models\mathrm{ZFC}$；真理引理与最大原理控制扩张真理 | c.c.c. 保共尾性与基数；从 GCH 出发加 $\aleph_2$ 个 Cohen 实数得 $2^{\aleph_0}=\aleph_2$ | Python 有限偏序正则开集 $\mathrm{RO}(\mathbb{P})$ 与 $\Delta$-系统查找 |
| 大基数与 Kunen 矛盾 Large Cardinals / Kunen | 强不可达 $\to$ Mahlo $\to$ 弱紧 $\to 0^\#$ $\to$ 可测 $\to$ 强/Woodin/超紧 | Scott 定理证可测基数迫使 $V\neq L$；ZFC 中不存在非平凡基本嵌入 $j:V_{\lambda+2}\to V_{\lambda+2}$ | Python 有限 Ramsey 界与大基数相容性 DAG |
| Borel/射影层级与决定性 Analytic / Determinacy (AD) | Lusin 第一分离与 Suslin 定理 $\boldsymbol{\Delta}^1_1=\mathbf{B}$；Martin 证 ZFC 中 Borel 集皆决定 | 无穷多 Woodin 基数与 $\mathrm{ZF}+\mathrm{AD}$ 等相容；AD 下 ${\mathbb{R}}$ 上无自由超滤子与不可测集 | Python 有限博弈树逆向归纳与 Kleene–Brouwer 序环检测 |

## 序数分析、逆向数学、类型论与 Lean 4（第 12–16 章）




**表 A.3：核心术语速查表（三）：序数分析、可计算性、类型论与形式化工程**


| 术语（中文 / English） | 数学定义与核心定理 | 结构与复杂度刻画 | Python / Lean 4 要点 |
| --- | --- | --- | --- |
| 序数分析与 $\omega$-切消 Ordinal Analysis / $\varepsilon_0$ | Schütte $\omega$-规则单步降割秩令高度 $\alpha\mapsto\omega^\alpha$；$\mathrm{PRA}+\mathrm{TI}(\varepsilon_0)\vdash\mathrm{Con}(\mathrm{PA})$ | Goodstein/Paris–Harrington 独立于 PA；快增长 $f_\omega$ 支配原始递归 | Python $G(3)$ 6 项轨迹、$f_0$–$f_3$ 与证明树高度核验 |
| Dialectica 与证明挖掘 Dialectica / Metastability | 系统 $T$ 高阶泛函解释一阶证明；亚稳态界独立于空间维数与算子 | Avigad–Gerhardy–Towsner $L^2$ 平均遍历定理一致有效亚稳态界 | Python 正交旋转矩阵 $L^2$ 遍历稳定窗 $[N,2N]$ 数值核验 |
| 优先法与低基定理 Priority Method / Low Basis | Friedberg–Muchnik 有限伤害构造不可比 c.e. 度；低路径满足 $P'\le_T\emptyset'$ | 需求 $R_k$ 至多受伤 $2^k-1$ 次、行动 $2^k$ 次；低基定理给出 $\mathrm{WKL}_0\not\vdash\mathrm{ACA}_0$ | Python 有限伤害模拟器与 Kleene 树有限截断的最左路径 |
| 逆向数学五大系统 Reverse Mathematics | $\mathrm{RCA}_0 < \mathrm{WKL}_0 < \mathrm{ACA}_0 < \mathrm{ATR}_0 < \Pi^1_1\text{-}\mathrm{CA}_0$；$\mathrm{RT}^2_2$ 与 $\mathrm{WKL}_0$ 不可比较 | 素理想/EVT/Heine–Borel $\iff\mathrm{WKL}_0$；极大理想/BW $\iff\mathrm{ACA}_0$ | $\mathrm{WKL}_0$ 对 $\Pi^1_1$ 保守于 $\mathrm{RCA}_0$（Harrington 定理） |
| 依值类型论与 UIP 独立 MLTT / CIC / Groupoid | Barendregt $\lambda$-立方体、$\Pi/\Sigma/W$、$J$-消去子与严格正性约束 | Hofmann–Streicher 群胚模型 $B({\mathbb{Z}}/2{\mathbb{Z}})$ 否证 K-公理/UIP；CwF 解决替换相干 | Python 自包含 NbE 双向类型检查器检验 `add_comm` |
| HoTT、单值公理与 HIT Univalence / HIT / Cubical | $\mathrm{idtoeqv}:(A=B)\simeq(A\simeq B)$；编码–解码证 $\pi_1(S^1)\simeq{\mathbb{Z}}$ | 导出 `funext` 与 SIP；CCHM 立方体类型论恢复规范性计算归约 | Lean 4 纯路径归纳 Eckmann–Hilton；Hedberg 定理 |
| Lean 4 内核与 Spec Drift TCB / MetaM / Audit | 公理仅 `propext`、`Quot.sound`、`Classical.choice`；外部检查器重验导出项 | `simp`/`omega`/`linarith`（Farkas 证书）与 `lean-smt` 证明重构 | Python 导出 JSON 与多文件调用链公理白名单审计器 |
