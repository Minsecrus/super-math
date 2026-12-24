# 第 12 章 序数分析、Gentzen 相容性证明与证明挖掘

> [!TIP] 用可构造序数精确度量形式理论的证明论强度
> 本章将 Gödel 第二不完备性定理从“无法自证”推进到“精确校准所需超限归纳高度”：以 $\omega$-规则无穷证明树切消完整证明 Gentzen 定理 $\mathrm{Con}(\mathrm{PA})$（证明论序数 $\varepsilon_0$），建立快增长层级与 Goodstein/Paris–Harrington 独立性，最后呈现 Gödel Dialectica 解释与 Kohlenbach 证明挖掘如何从非构造分析证明中抽出显式定量收敛界。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 12.1 序数记号系统、快增长层级与组合独立性

- TODO：Cantor 范式、$\varepsilon_0$、Veblen 层级 $\varphi_\alpha(\beta)$、Feferman–Schütte 序数 $\Gamma_0$（直谓极限）与 Bachmann–Howard 坍缩序数 $\psi(\varepsilon_{\Omega+1})$。
- TODO：基本序列、Hardy 与快增长层级 $f_\alpha$（对照 Ackermann 函数 $\sim f_\omega$ 与 TREE(3)）；Goodstein 定理（Kirby–Paris）与 Paris–Harrington 强化 Ramsey 定理在 $\mathrm{PA}$ 中不可证的证明。

## 12.2 Gentzen 相容性证明与无穷 $\omega$-规则切消

- TODO：将 Peano 算术有限证明嵌入高至 $\omega + k$ 的 $\omega$-证明树（Schütte 风格）。
- TODO：证明切消定理每降一次割秩导致高度指数增长 $\alpha \mapsto \omega^\alpha$，最终导出 $\mathrm{PRA} + \mathrm{TI}(\varepsilon_0) \vdash \mathrm{Con}(\mathrm{PA})$ 及 $\mathrm{PA}$ 的可证全递归函数恰为 $< \varepsilon_0$ 快增长层级函数。

## 12.3 Gödel Dialectica 翻译与证明挖掘

- TODO：Gödel 高阶原始递归系统 $T$、Dialectica（*Functional Interpretation*）翻译与 Kreisel 无反例解释。
- TODO：Kohlenbach 元定理（亚稳态 Metastability）：如何从非构造遍历定理（回调卷三·第 19 章）与 Banach/CAT(0) 不动点定理证明中提取与空间维度无关的一致有效界（例：Avigad–Gerhardy–Towsner 对 $L^2$ 平均遍历定理的有效亚稳态界）。

## 12.4 代码镜像与习题规划（待补）

- TODO（代码）：Python 实现 (a) Cantor 范式树结构与遗传基底提升演算（完整追踪 Goodstein 序列 $G(n)$ 前期爆炸增长及 $G(3)$ 归零步骤）；(b) 快增长函数 $f_0, f_1, f_2, f_3$ 小输入比对；(c) 数值验证 $L^2$ 平均遍历定理的亚稳态界（无需知道收敛速率即可找到稳定窗）。
- TODO（习题，对应 `_sol_12.tex`）：(1) 易：证明 Goodstein 序列每步在序数 $\varepsilon_0$ 上严格下降；(2) 易：手算 $G(3)$ 完整轨迹（长 6 项归零）；(3) 中：验证 $f_\omega(n)$ 渐近支配任意原始递归函数；(4) 中：用 Dialectica 翻译写出 $\forall x\,\exists y\, A(x,y) \Rightarrow \forall u\,\exists v\, B(u,v)$ 的函数见证变换；(5) 难：完成 Schütte $\omega$-证明树降一阶割秩的归纳引理；(6) 编：编写无误差 $\omega$-算术序列自动切消小验证器检查 $\mathrm{TI}(\omega^2)$ 节点高度变换。
