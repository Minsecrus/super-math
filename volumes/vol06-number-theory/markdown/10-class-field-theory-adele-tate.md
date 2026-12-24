# 第 10 章 类域论证明主干、Adèle/Idèle 环与 Tate 学位论文

> [!TIP] 用全局局部调和分析与群上同调完全刻画数域的阿贝尔扩张
> 本章补齐卷六·第 1 章留下的类域论证明主干：先建立 Adèle/Idèle 限制直积拓扑与 Haar 测度，完整呈现 Tate 1950 博士论文用 Adèle Poisson 求和一口气证明所有 Hecke $L$-函数解析延拓与函数方程的杰作；再借群上同调（回调卷四·第 6 章）与 Brauer 群建立局部类域论（含 Lubin–Tate 显式构造）、整体 Artin 互反律、Hilbert 类域及 Chebotarev 密度定理。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 10.1 Adèle 环、Idèle 群与 Tate 学位论文

- TODO：限制直积 ${\mathbb{A}}_K$ 与 Idèle 群 $\mathbb{I}_K$ 局部紧拓扑；证明 $K \hookrightarrow {\mathbb{A}}_K$ 离散余紧、乘积公式 $\prod_v |x|_v = 1$ 与强逼近定理（Strong Approximation）。
- TODO：Tate 论文局部部分：局部分析（${\mathbb{Q}}_p$ 上局部傅里叶变换、局部 $\zeta$-积分、局部函数方程 $\gamma$-因子）。
- TODO：Tate 论文全局部分：Adèle Poisson 求和公式 $\sum_{x\in K} f(x) = \sum_{x\in K} \widehat{f}(x)$、Iwasawa–Tate $\zeta$-积分拆分完整推出全部 Dedekind/Hecke $L$-函数的亚纯延拓与函数方程（为第 19 章 ATG Adèle 比较奠基！）。

## 10.2 局部类域论与 Brauer 群不变量

- TODO：非分歧扩张的 Frobenius 生成元与相对 Brauer 群 $\mathrm{Br}(L/K) \cong H^2(\operatorname{Gal}(L/K), L^\times)$；局部不变量同构 $\mathrm{inv}_K : \mathrm{Br}(K) \xrightarrow{\sim} {\mathbb{Q}}/{\mathbb{Z}}$。
- TODO：局部互反映射 $\mathrm{rec}_K : K^\times \to \operatorname{Gal}(K^{\mathrm{ab}}/K)$（含 Tate–Nakayama 定理证明主干）、存在定理与局部 Kronecker–Weber 定理。
- TODO：Lubin–Tate 形式群模构造显式生成局部域最大阿贝尔扩张 $K^{\mathrm{ab}}$（对比全局 Hilbert 第十二问题“青春之梦”）。

## 10.3 整体类域论、Artin 互反律与 Chebotarev 密度

- TODO：第一不等式（Herbrand 商）与第二不等式（局部–整体）主干；整体 Idèle 互反律 $\mathrm{rec}_K : \mathbb{I}_K/K^\times \to \operatorname{Gal}(K^{\mathrm{ab}}/K)$ 与古典射类群（Ray Class Group）对应。
- TODO：Hilbert 类域（最大非分歧阿贝尔扩张 $\operatorname{Gal}(H/K) \cong \operatorname{Cl}(K)$）与主理想定理（Principal Ideal Theorem）；Albert–Brauer–Hasse–Noether（ABHN）正合列与全局 Kronecker–Weber。
- TODO：Hecke/Artin $L$-函数、Brauer 诱导定理与 Chebotarev 素理想密度定理。

## 10.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (a) 验证 ${\mathbb{Q}}(\sqrt{-23})$（类数 3）的 Hilbert 类域 $x^3 - x - 1 = 0$ 在素数 $p \le 500$ 上的分裂类型（惯性、完全分裂、惰性）严格匹配素理想是否为主理想；(b) 在非阿贝尔扩张 $S_3$ 分裂域 ${\mathbb{Q}}(\sqrt[3]{2}, \omega)$ 上数值统计 Chebotarev 密度 $1/6 : 1/2 : 1/3$。
- TODO（习题，对应 `_sol_10.tex`）：(1) 易：验证 ${\mathbb{A}}_{\mathbb{Q}} = {\mathbb{Q}} + ({\mathbb{R}} \times \widehat{{\mathbb{Z}}})$ 并算基本域体积 $1$；(2) 易：计算 ${\mathbb{Q}}_p$ 上示性函数 $\mathbf{1}_{{\mathbb{Z}}_p}$ 的局部傅里叶变换与局部 $\zeta$-积分 $(1 - p^{-s})^{-1}$；(3) 中：验证由局部 Kronecker–Weber 与无分歧性推出全局 Kronecker–Weber 定理；(4) 中：证明 ${\mathbb{Q}}(\sqrt{-5})$ 的 Hilbert 类域为 ${\mathbb{Q}}(\sqrt{-5}, i)$ 并检验素数 $p=2,3,7,23$ 分裂行为；(5) 难：证明 ${\mathbb{Q}}_p^\times / ({\mathbb{Q}}_p^\times)^n$ 的阶与 Hilbert 符号核（局部类域论 $n=2$ 显式验证）；(6) 编：数值计算二次域 $L(s, \chi_D)$ 在 $s=1$ 值验证 Dirichlet 解析类数公式。
