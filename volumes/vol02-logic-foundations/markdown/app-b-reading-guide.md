# 附录 B 原著蓝本与跨卷接口

本附录汇总第二卷《超级逻辑与数学基础》所依据的开放获取核心原典清单，并给出全部 16 章的原著溯源与十卷本跨卷接口矩阵。

## 开放获取核心原典清单

1. **[OLP Full]** The Open Logic Project，*The Open Logic Text (Complete)*（CC BY 4.0，1121 页）——一阶逻辑、模型论、证明论、模态/直觉主义逻辑、集合论与不完备性。
2. **[OLP IC]** The Open Logic Project，*Incompleteness and Computability*（CC BY 4.0）——Ch. 1–5 一阶语义、Henkin 完备性、矢列演算、递归函数与 Gödel 不完备定理。
3. **[OLP SPT]** The Open Logic Project，*Sequents, Proofs, and Types*（CC BY 4.0，365 页）——矢列演算 $\mathbf{LK}/\mathbf{LJ}$、切消定理、自然演绎与类型系统。
4. **[OLP ST]** The Open Logic Project，*Set Theory: An Open Introduction*（CC BY 4.0，264 页）——ZFC 公理、序数/基数算术、良基归纳与可构造宇宙基础。
5. **[Smith IGT]** Peter Smith，*An Introduction to Gödel's Theorems*（2nd ed.，`logicmatters.net`）——Robinson $Q$、PA、Gödel 编码、对角引理、第一/二不完备定理、Rosser 技巧与 Tarski 定理。
6. **[Pillay MTG]** Anand Pillay，*Model Theory and Groups*（`arXiv:2109.03911`，61 页）——稳定理论、o-极小性、NIP 与模型论群。
7. **[Chow F]** Timothy Y. Chow，*A Beginner's Guide to Forcing*（`arXiv:0712.1320`，16 页）——CTM、$\mathbb{P}$-名字、真理引理与 Cohen $\neg\mathrm{CH}$ 入门路线。
8. **[HL MLF]** Joel David Hamkins & Benedikt Löwe，*The Modal Logic of Forcing*（`arXiv:math/0509616`，31 页）——力迫模态逻辑与 $\mathbf{S4.2}$ 完备性。
9. **[HoTT]** The Univalent Foundations Program，*Homotopy Type Theory: Univalent Foundations of Mathematics*（CC BY-SA 3.0，502 页）——MLTT、单值公理、$h$-层级与高阶归纳类型。
10. **[MIL]** Jeremy Avigad & Patrick Massot，*Mathematics in Lean*（复用卷四归档）——Lean 4 策略体系与 Mathlib 形式化工程实践。

## 全卷 16 章原著溯源与跨卷接口矩阵




**表 B.1：第二卷第 1–8 章原著溯源与跨卷接口矩阵**


| 本卷章节 | 主要参考定位 | 代码镜像要点 | 跨卷接口 |
| --- | --- | --- | --- |
| 第 1 章 一阶逻辑、SMT 与不完备定理 | OLP IC Ch. 1–5；Smith IGT Ch. 12–34 | Python：迷你 DPLL(T)（差分逻辑 + EUF） | 承卷一·第 11 章 Topos；启卷九·第 10–11 章 |
| 第 2 章 命题矢列演算与切消 | OLP SPT；OLP Full | Python：$\mathbf{LK}$ 切消与归结器；Lean 4 构造 ND | 启第 12 章 $\omega$-切消与第 14 章类型系统 |
| 第 3 章 模态、直觉主义与线性逻辑 | OLP Full；OLP SPT | Python：Kripke 互模拟最小化与证明网检验 | 承卷一·第 11–12 章；启第 9 章力迫模态 |
| 第 4 章 模型论与量词消去 | OLP Full | Python：Fourier–Motzkin QE 与 EF 阈值 | 承卷四·第 7–8 章 $\mathrm{ACF}/\mathrm{RCF}$；启第 5 章 |
| 第 5 章 稳定性、分叉与 Morley | Pillay MTG | Python：${\mathbb{F}}_2$ `acl` 交换律与 Paley 图 | 承卷四·第 7 章代数闭包；启第 6 章 |
| 第 6 章 o-极小性、NIP 与模型论群 | Pillay MTG | Python：CAD 欧拉特征、VC 维与 Pila–Wilkie | 承卷四·第 17 章 CAD；卷七·第 6 章学习理论 |
| 第 7 章 超积、Ł{}o\'s 与非标准分析 | OLP Full | NumPy：随机游走极大值反射原理检验 | 承卷三·第 4 章测度；卷六·第 1 章；卷七·第 3 章 |
| 第 8 章 ZFC 与可构造宇宙 $L$ | OLP ST | Python：CNF 算术、Ackermann 与 Mostowski 坍缩 | 承卷三·第 1 章；启第 9–10 章 |




**表 B.2：第二卷第 9–16 章原著溯源与跨卷接口矩阵**


| 本卷章节 | 主要参考定位 | 代码镜像要点 | 跨卷接口 |
| --- | --- | --- | --- |
| 第 9 章 力迫法与 Martin 公理 | Chow F；HL MLF | Python：正则开集 $\mathrm{RO}(\mathbb{P})$ 与 $\Delta$-系统 | 承第 3、8 章；启第 10 章大基数坍缩 |
| 第 10 章 大基数与内模型 | OLP ST（延伸） | Python：Ramsey 界、DAG 与 König 树追踪 | 承卷一·第 1 章宇宙；启第 11 章 AD |
| 第 11 章 描述集合论与决定性 | 经典专题综述 | Python：Gale–Stewart 博弈与 KB 序环检测 | 承卷三·第 2、4、19 章拓扑/测度/遍历 |
| 第 12 章 序数分析与证明挖掘 | OLP SPT（延伸） | Python：Goodstein、$f_0$–$f_3$ 与亚稳态窗 | 承第 2、8 章；卷三·第 19 章遍历定理 |
| 第 13 章 图灵度与逆向数学 | OLP IC（延伸） | Python：优先法伤害模拟器与 Kleene 树 | 承卷九·第 10 章；卷三·第 14 章 Peano ODE |
| 第 14 章 依值类型论与 CIC | OLP SPT；HoTT | Python：自包含 NbE 双向检查器（`add_comm`） | 承卷一·第 9、16 章 CCC/纤维化；启第 15 章 |
| 第 15 章 同伦类型论与单值公理 | HoTT | Lean 4：纯路径 Eckmann–Hilton 与 Cubical 对照 | 承卷一·第 17–18 章；卷五·第 11 章同伦 |
| 第 16 章 Lean 4 元理论与 AI 核验 | MIL；内核工程专题 | Python：导出 JSON 与调用链公理审计器 | 接卷四·第 18 章；卷六·第 20 章 ATG 工程 |
