# 第 15 章 二维共形场论（CFT）、Virasoro 表示与顶点算子代数（VOA）

> [!TIP] 无限维局部共形对称性锁死关联函数并催生顶点算子代数与模张量范畴
> 本章将二维平面共形几何、Witt/Virasoro 中心扩张、最小模型与 Kac 严格顶点算子代数（VOA）统一为一条主线，同时连接共形块与 Verlinde 公式及卷一·第 12 章辫幺半范畴。待补齐完整证明、Python 符号计算与 6 道分层习题及解答。

## 15.1 共形群、能动量张量与 Virasoro 代数

- TODO：二维局部共形变换的无限维性（全纯/反全纯分解）与全局 Möbius 群 $\mathrm{PSL}_2({\mathbb{C}})$。
- TODO：算符乘积展开（OPE）、正则序乘积、共形 Ward 恒等式与中心荷 $c$ 的 Schwarzian 导数反常。
- TODO：Witt 代数的 2-上循环唯一性（$H^2(\mathrm{Witt}, {\mathbb{C}}) \cong {\mathbb{C}}$，衔卷四·第 6 章）推出 Virasoro 代数。

## 15.2 Verma 模、Kac 行列式与最小模型分类

- TODO：最高权表示 $|h\rangle$、奇异向量（Null Vectors）、Kac 行列式零点公式与么正性判准（Friedan–Qiu–Shenker：$c \ge 1$ 或 $c = 1 - \frac{6}{m(m+1)}$）。
- TODO：BPZ 微分方程解析求解 2D 临界 Ising 模型（$c = 1/2$）四点关联函数；三临界 Ising（$c=7/10$）与 Potts（$c=4/5$）。

## 15.3 模不变性、环面配分函数与 Cardy / Verlinde 公式

- TODO：$\mathrm{SL}_2({\mathbb{Z}})$ 作用在环面特征标 $\chi_{r,s}(\tau)$ 上、ADE 模不变分类（Cappelli–Itzykson–Zuber，呼应卷四·第 4、13 章）。
- TODO：融合规则（Fusion Rules）、$S$-矩阵对角化与 Verlinde 公式；边界 CFT 与 Cardy 条件。

## 15.4 仿射 Kac–Moody 代数与 WZW 模型

- TODO：中心扩张流代数 $\widehat{\mathfrak{g}}_k$、Sugawara 构造（中心荷 $c = \frac{k\dim\mathfrak{g}}{k+h^\vee}$）。
- TODO：Knizhnik–Zamolodchikov（KZ）方程与单值群表示（连接第 3 章可积系统与第 18 章 Chern–Simons）。

## 15.5 顶点算子代数（VOA）公理化与模张量范畴

- TODO：形式分布、局域性（Dong 引理）、状态–场对应 $Y(a, z)$ 与 Borcherds/Jacobi 恒等式（严格推导）。
- TODO：海森堡（自由玻色）、格点 VOA（含 $E_8$ 与 Moonshine 模 $V^\natural$ 掠影）、Zhu 代数与 Huang–Lepowsky–Zhang 模张量范畴定理概述。

## 15.6 代码镜像与习题规划（待补）

- TODO（代码）：Python/SymPy 计算低级 Virasoro Gram 矩阵验证 Kac 行列式因子（定位 $c=1/2, h=1/16$ 2 级奇异向量）及验证 Ising 模型 $3\times 3$ 模 $S$-矩阵的 Verlinde 融合系数。
- TODO（习题，对应 `_sol_15.tex`）：(1) 易：证 Möbius 不变性锁死二/三点函数形式；(2) 易：Sugawara 中心荷 $\widehat{\mathfrak{su}(2)}_k$ 显式核验；(3) 中：计算 $c=1/2$ 2 级奇异向量并推导 $h \in \{0, 1/2, 1/16\}$；(4) 中：用 Dong 引理证明两形式分布局域性在正规序乘积下封闭；(5) 难：环面 $Z_{\mathrm{Ising}} = |\chi_0|^2 + |\chi_{1/2}|^2 + |\chi_{1/16}|^2$ 的 $T, S$ 模不变性检验；(6) 编：任意整数 $m \ge 3$ 最小模型 $S$-矩阵与融合规则自动生成。
