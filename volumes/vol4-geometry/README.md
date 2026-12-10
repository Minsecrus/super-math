# 第四卷《超级几何学》（规划骨架）

> **Super Geometry: Manifolds, Riemannian & Symplectic, Algebraic Topology, Gauge & Index Theory**  
> 镜像语言：**Python / Julia**（`PyDEC` · `Ripser`/`Gudhi` · `Geomstats`） · 状态：骨架就绪

## 五大核心模块

1. **光滑流形与外微积分**：微分流形、图卡转移与单位分解、切丛与向量场、浸入/淹没与横截性、Sard 定理与映射度、Lie 导数与 Frobenius 可积定理；张量场与外微分形式、拉回、Cartan 魔术公式、定向与流形积分、广义 Stokes 定理、de Rham 上同调与 Poincaré 引理。
2. **Riemann 几何、伪 Riemann 与辛几何**：仿射联络与 Levi-Civita 联络、协变导数、挠率与度规相容、平行移动与完整群、曲率张量与子流形 Gauss–Codazzi 方程、指数映射与 Jacobi 场、Hopf–Rinow 完备性、Bonnet–Myers 与 Bishop–Gromov 比较定理、Ricci 流与 Lorentz 时空度规导引；辛流形与 Darboux 定理、Hamilton 向量场、Poisson 括号、动量映射与 Marsden–Weinstein 辛约化、接触几何初探。
3. **代数拓扑骨架**：基本群、覆叠空间与 Seifert–van Kampen 定理；CW 复形、奇异与胞腔同调/上同调、切除公理与 Mayer–Vietoris 序列、杯积环结构、Künneth 与万有系数定理、Poincaré 对偶与 Thom 同构；同伦群、纤维化长正合列、Hurewicz 与 Whitehead 定理、Eilenberg–MacLane 空间、Serre 谱序列、拓扑 $K$-理论与配边导引。
4. **纤维丛、规范场与示性类**：向量丛、主 $G$-丛与伴随丛、过渡函数与分类空间 $BG$、Ehresmann 联络与曲率 2-形式、Bianchi 恒等式与 Yang–Mills 规范理论、Chern–Weil 理论与 Euler/Chern/Pontryagin/Stiefel–Whitney 示性类、Spin 旋量丛与 Dirac 算子。
5. **整体几何综合与计算几何拓扑**：Hodge 理论与调和形式、Hodge–Laplacian 椭圆算子、Morse 理论/柄分解与 Morse 不等式、复流形/Dolbeault 上同调/Kähler 几何与 Hodge 分解、Chern–Gauss–Bonnet 定理、Hirzebruch–Riemann–Roch 与 Atiyah–Singer 指标定理；离散外微积分 DEC、三角网格曲率计算与持续同调 TDA。

## 跨卷衔接

- 向上调用：**卷一**（纤维化、层、模型范畴与同伦骨架）、**卷二**（Sobolev/椭圆正则性与热核）、**卷三**（Clifford 代数直连 Spin 旋量丛与 Dirac 算子）。
- 向下输出：**卷六**（黎曼流形优化与 Hamilton 辛积分器）。
- 原典入库清单见 [`sources/MANIFEST.md`](./sources/MANIFEST.md)。
