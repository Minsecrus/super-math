# 第 16 章 $p$-进 $L$-函数、$p$-进 Hodge 理论、类完美空间与 Shimura 簇

> [!TIP] 以 Fontaine 周期环与倾斜等价贯通特征 0 与特征 $p$ 算术几何
> 本章衔接第 3 章 $\ell$-进表示与第 15 章 Iwasawa 理论，进入当代算术几何核心基础设施：以 Mahler 基/Iwasawa 测度构造 Kubota–Leopoldt 与模符号 $p$-进 $L$-函数；建立 Fontaine 周期环体系（$\mathbf{B}_{\mathrm{HT}}, \mathbf{B}_{\mathrm{dR}}, \mathbf{B}_{\mathrm{cris}}, \mathbf{B}_{\mathrm{st}}$）与四级比较定理；进而展开 Scholze 类完美空间（Perfectoid Spaces）、倾斜等价、pro-étale 拓扑与钻石（Diamonds），并收束于 Shimura 簇 Hodge–Tate 周期映射与 Fargues–Scholze 局部 Langlands 几何化鸟瞰。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 16.1 $p$-进插值测度、Kummer 同余与 $p$-进 $L$-函数

- TODO：Mahler 连续函数正交基、$p$-进测度空间 $\mathcal{D}({\mathbb{Z}}_p, {\mathbb{Z}}_p) \cong {\mathbb{Z}}_p[[T]]$ 与 Amice 变换（连通第 15 章 Iwasawa 代数）。
- TODO：Kummer 同余与 Mazur 测度构造 Kubota–Leopoldt $p$-进 $\zeta_p(s)$（插值 $(1-p^{k-1})\zeta(1-k)$）。
- TODO：Manin 模符号（Modular Symbols）、Mellin 变换与常/超奇异约化椭圆曲线的 Mazur–Swinnerton-Dyer $p$-进 $L$-函数。

## 16.2 Fontaine 周期环与 $p$-进 Hodge 理论

- TODO：${\mathbb{C}}_p$ Galois 上同调（Tate–Sen 理论）、倾斜环 $\mathcal{O}_{{\mathbb{C}}_p}^\flat = \varprojlim_{x\mapsto x^p} \mathcal{O}_{{\mathbb{C}}_p}/p$ 与 Fontaine $\theta : W(\mathcal{O}_{{\mathbb{C}}_p}^\flat) \twoheadrightarrow \mathcal{O}_{{\mathbb{C}}_p}$。
- TODO：周期环塔 $\mathbf{B}_{\mathrm{HT}} \subset \mathbf{B}_{\mathrm{dR}}$, $\mathbf{B}_{\mathrm{cris}} \subset \mathbf{B}_{\mathrm{st}} \subset \mathbf{B}_{\mathrm{dR}}$ 及其带 Frobenius $\varphi$/单值算子 $N$/滤过结构。
- TODO：可容许（Admissible）表示层级（Hodge–Tate $\Leftarrow$ de Rham $\Leftarrow$ 半稳定 $\Leftarrow$ 晶态）、$C_{\mathrm{dR}}$/$C_{\mathrm{cris}}$ 比较定理与 Bhatt–Morrow–Scholze 棱镜上同调（Prismatic Cohomology）概览（衔接卷四·第 21 章 THH/TC）。

## 16.3 类完美空间、钻石与 Shimura 簇

- TODO：类完美域（非离散秩 1 赋值、Frobenius 满射）与 Fontaine–Wintenberger 倾斜等价 $\mathrm{Gal}(\overline{K}/K) \cong \mathrm{Gal}(\overline{K^\flat}/K^\flat)$。
- TODO：Huber 随伴空间（Adic Spaces）、Scholze 类完美空间与 pro-étale 拓扑（应用：证明高维权–单值猜想特殊情形与几乎纯度定理）。
- TODO：钻石（Diamonds，v-拓扑层商）、Fargues–Fontaine 曲线、Shimura 簇无限层 Hodge–Tate 周期映射及 Fargues–Scholze 局部 Langlands 对应鸟瞰。

## 16.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (a) 检验 $p=5, 7, 11$ 的广义 Bernoulli Kummer 同余并用 Mazur 测度部分和逼近 $\zeta_p(1-k)$ 与 $L_p(1, \chi)$；(b) 实现截断 $\mathcal{O}_{{\mathbb{C}}_p}^\flat$ 倾斜乘法（$\lim (x_n + y_n)^{p^n} \bmod p$）演示特征 $0 \to p$ 运算转换；(c) 在 $\mathrm{SL}_2({\mathbb{Z}})$ 上计算权重 $k=2, 4$ 模符号验证 Manin 关系。
- TODO（习题，对应 `_sol_16.tex`）：(1) 易：验证 $p=5$ 时 $\frac{B_2}{2} \equiv \frac{B_6}{6} \pmod 5$ 并在一般素数下写明 $(1-p^{k-1})\zeta(1-k)$ 同余条件；(2) 易：证 $x^{(n)} \mapsto x^{(n)} + y^{(n)}$ 在 $\mathcal{O}_{{\mathbb{C}}_p}^\flat$ 逆极限定义下恰为特征 $p$ 加法；(3) 中：验证 Mahler 展开 $f(x) = \sum \Delta^n f(0)\binom{x}{n}$ 对 $p$-进多项式的终止性与等距性；(4) 中：说明分圆特征 $\chi_{\mathrm{cyc}}$ 为晶态表示并计算其 Hodge–Tate 权与 Fontaine 元素 $t = \ln[\varepsilon] \in \mathbf{B}_{\mathrm{cris}}$ 的作用；(5) 难：证明 $p$-进域 ${\mathbb{Q}}_p(\zeta_{p^\infty})^\wedge$ 是类完美域并显式写出其倾斜 ${\mathbb{F}}_p((t))^{\mathrm{perf}\wedge}$；(6) 编：编写 $p=5$ 下 $p$-进对数 $\log_5(1+5x)$ 与 Kubota–Leopoldt 插值表检验 $L_5(1, \omega^2)$。
