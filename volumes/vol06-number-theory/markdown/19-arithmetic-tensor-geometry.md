# 第 19 章 算术张量几何（ATG）：Adèle 比较与 Hodge 滤过

> [!TIP] 将阿基米德与非阿基米德张量定价整合入统一的 Adèle 高度框架
> 本章将第 10 章 Adèle 环乘积公式、第 15 章 Arakelov 几何（Hermite 向量丛与斜率）、第 16 章 $p$-进 Hodge 滤过，以及第 17–18 章 Strassen 张量渐近谱与平面平均宽度几何定价汇入统一的**算术张量几何**（Arithmetic Tensor Geometry, ATG）体系，展开四条相互啮合的主线：
>
> 1. **Adèle 张量格与斜率滤过**：在数域张量空间上同时配齐无穷位 Hermite 度规与有限位超度量 ${\mathcal{O}}_K$-格，建立 Arakelov 算术度数、Harder–Narasimhan（HN）典范滤过与平面置位张量泛函公理；
> 2. **Adèle 比较与 Hodge 滤过相容**：将标量乘积公式与矩阵 Smith 因子比较推广至高阶置位张量，建立双误差线容量下界、张量 Adèle 比较定理、复与 $p$-进 Hodge 滤过的算术传输相容性，以及跨尺度跨张量的同时 Adèle 比较框架；
> 3. **算术张量不变量与下界传递**：证明秩加强的张量斜率不等式与张量 Siegel 引理，构筑向第 20 章 Schanuel/Vojta/$abc$ 丢番图高度问题与卷九·第 20 章代数电路复杂度的标准传递接口；
> 4. **计算镜像与分层训练**：在 ${\mathbb{Q}}$ 上数值检验 Hermite 格的 HN 多边形、张量积斜率与逐位 Adèle 损耗平衡。

## 19.1 数域张量格、Adèle 度量与斜率滤过

要在一套几何框架内同时比较一个代数张量在无穷位（复嵌入）与有限位（$p$-进整除性）上的尺度与退化行为，第一步是将第 15 章的 Hermite 线丛升级为高维 Adèle Hermite 向量丛及其张量积，并在第 18 章平面平均宽度定价的基础上公理化“置位张量泛函”。

### 19.1.1 数域张量空间的 Adèle 化、算术度数与 HN 滤过

设 $K$ 为数域，${\mathcal{O}}_K$ 为其整数环，$M_K = M_K^\infty \sqcup M_K^0$ 为 $K$ 的全体位（阿基米德位与有限素理想位）。对每个位 $v \in M_K$（位于 ${\mathbb{Q}}$ 的位 $v_0$ 之上），赋予归一化局部次数权 $n_v \coloneqq [K_v : {\mathbb{Q}}_{v_0}]/[K : {\mathbb{Q}}]$，满足对任意固定位 $v_0 \in M_{\mathbb{Q}}$ 均有 $\sum_{v \mid v_0} n_v = 1$。在有限位 $v = {\mathfrak{p}} \in M_K^0$ 处采用常规绝对值 $|x|_{\mathfrak{p}} \coloneqq \operatorname{N}({\mathfrak{p}})^{-v_{\mathfrak{p}}(x)}$，使第 10 章的乘积公式写作

$$
\sum_{{\mathfrak{p}} \in M_K^0} \ln |a|_{\mathfrak{p}}
  + \sum_{\sigma\colon K \hookrightarrow {\mathbb{C}}} \ln |\sigma(a)|
  = 0 \qquad (\forall\, a \in K^\times). \tag{19.1}
$$

> [!NOTE] 定义 19.1（Adèle Hermite 向量丛、张量积格与算术斜率）
> 1. 设 $\mathcal{E}$ 为有限生成无挠 ${\mathcal{O}}_K$-模（秩 $r \coloneqq \dim_K \mathcal{E}_K$，其中 $\mathcal{E}_K \coloneqq \mathcal{E}\otimes_{{\mathcal{O}}_K} K$）。为每个复嵌入 $\sigma\colon K \hookrightarrow {\mathbb{C}}$ 在复向量空间 $\mathcal{E}_\sigma \coloneqq \mathcal{E}\otimes_{{\mathcal{O}}_K,\sigma}{\mathbb{C}}$ 上赋予复共轭不变的 Hermite 内积 $\langle\cdot, \cdot\rangle_\sigma$（诱导欧氏范数 $\|\cdot\|_\sigma$），并在每个有限位 ${\mathfrak{p}} \in M_K^0$ 上由 ${\mathcal{O}}_{K_{\mathfrak{p}}}$-格 $\mathcal{E}_{\mathfrak{p}} \coloneqq \mathcal{E}\otimes_{{\mathcal{O}}_K}{\mathcal{O}}_{K_{\mathfrak{p}}}$ 诱导非阿基米德超度量范数
>
> $$
> \|x\|_{\mathfrak{p}} \coloneqq \inf\bigl\{|\alpha|_{\mathfrak{p}} : \alpha \in K_{\mathfrak{p}}^\times,\ x \in \alpha\mathcal{E}_{\mathfrak{p}}\bigr\}
>       \qquad (x \in \mathcal{E}\otimes_{{\mathcal{O}}_K} K_{\mathfrak{p}}).
> $$
>
>     称配齐全部位度量的二元组 $\overline{\mathcal{E}} = (\mathcal{E}, \{\|\cdot\|_\sigma\})$ 为 $\operatorname{Spec}{\mathcal{O}}_K$ 上的 **Adèle Hermite 向量丛**（adelic Hermitian vector bundle）。
> 2. 对 $k$ 个 Hermite 向量丛 $\overline{\mathcal{E}}_1, \dots, \overline{\mathcal{E}}_k$，其**张量积丛** $\overline{\mathcal{E}}_1 \otimes \cdots \otimes \overline{\mathcal{E}}_k$ 在有限位取 ${\mathcal{O}}_{K_{\mathfrak{p}}}$-格张量积 $\mathcal{E}_{1,{\mathfrak{p}}} \otimes_{{\mathcal{O}}_{K_{\mathfrak{p}}}} \cdots \otimes_{{\mathcal{O}}_{K_{\mathfrak{p}}}} \mathcal{E}_{k,{\mathfrak{p}}}$（整模 $\mathcal{E}_1 \otimes_{{\mathcal{O}}_K} \cdots \otimes_{{\mathcal{O}}_K} \mathcal{E}_k$），在无穷位 $\sigma$ 取正交张量积（Hilbert–Schmidt / Frobenius）内积 $\langle u_1\otimes\cdots\otimes u_k,\, v_1\otimes\cdots\otimes v_k\rangle_\sigma = \prod_{j=1}^k \langle u_j, v_j\rangle_\sigma$。
> 3. 设 $r = \operatorname{rank}(\mathcal{E}) \ge 1$，任取 $K$-基 $s_1, \dots, s_r \in \mathcal{E}$，定义 $\overline{\mathcal{E}}$ 的 **Arakelov 算术度数**（arithmetic degree）、**归一化算术度数**与**算术斜率**（arithmetic slope）分别为
>
> $$
> \begin{align*}
> \widehat{\deg}(\overline{\mathcal{E}})
>       &\coloneqq \ln\#\Bigl(\mathcal{E} \Big/ \bigoplus_{i=1}^r {\mathcal{O}}_K s_i\Bigr)
>       - \sum_{\sigma\colon K \hookrightarrow {\mathbb{C}}} \ln\|s_1 \wedge \cdots \wedge s_r\|_\sigma, \tag{19.2} \\
>       \widehat{\deg}_n(\overline{\mathcal{E}})
>       &\coloneqq \frac{\widehat{\deg}(\overline{\mathcal{E}})}{[K : {\mathbb{Q}}]},
>       \qquad
>       \widehat{\mu}(\overline{\mathcal{E}})
>       \coloneqq \frac{\widehat{\deg}(\overline{\mathcal{E}})}{\operatorname{rank}(\mathcal{E})},
>       \qquad
>       \widehat{\mu}_n(\overline{\mathcal{E}})
>       \coloneqq \frac{\widehat{\deg}_n(\overline{\mathcal{E}})}{\operatorname{rank}(\mathcal{E})}, \tag{19.3}
> \end{align*}
> $$
>
>     其中 $\det\mathcal{E} = \bigwedge^r \mathcal{E}$ 在无穷位取外积诱导 Hermite 范数（当 $r = 0$ 时约定 $\widehat{\deg}(0) = 0$）。

对任意非零 $K$-子空间 $F \subseteq \mathcal{E}_K$，令饱和子模 $\mathcal{F} \coloneqq F \cap \mathcal{E}$ 继承限制 Hermite 度量，记为 $\overline{\mathcal{F}}$；商模 $\mathcal{Q} \coloneqq \mathcal{E}/\mathcal{F}$ 无挠，在无穷位由正交补 $\mathcal{F}_\sigma^\perp \cong \mathcal{Q}_\sigma$ 赋予商 Hermite 度量，记为 $\overline{\mathcal{Q}}$。

> [!IMPORTANT] 命题 19.2（算术度数的良定性、正合可加性与张量积恒等式）
> 设 $\overline{\mathcal{E}}, \overline{\mathcal{F}}$ 为 $\operatorname{Spec}{\mathcal{O}}_K$ 上非零 Hermite 向量丛，秩分别为 $r, s$。则：
>
> 1. **（基变换不变性）** 定义式 (19.2) 不依赖 $K$-基 $s_1, \dots, s_r \in \mathcal{E}$ 的选取，且 $\widehat{\deg}(\overline{\mathcal{E}}) = \widehat{\deg}(\det\overline{\mathcal{E}})$。特别地，当 $K = {\mathbb{Q}}$ 且 $\mathcal{E} = {\mathbb{Z}}^r$ 配备 Gram 矩阵 $G = (\langle e_i, e_j\rangle)$ 时，有 $\widehat{\deg}(\overline{\mathcal{E}}) = -\frac{1}{2}\ln\det G$。
> 2. **（短正合列可加性）** 对带诱导子度量与商度量的饱和短正合列 $0 \to \overline{\mathcal{E}}' \to \overline{\mathcal{E}} \to \overline{\mathcal{E}}'' \to 0$，成立
>
> $$
> \widehat{\deg}(\overline{\mathcal{E}}) = \widehat{\deg}(\overline{\mathcal{E}}') + \widehat{\deg}(\overline{\mathcal{E}}'').
> $$
> 3. **（张量积度数与斜率公式）** 在正交张量积度量下成立
>
> $$
> \widehat{\deg}(\overline{\mathcal{E}} \otimes \overline{\mathcal{F}})
>       = s\,\widehat{\deg}(\overline{\mathcal{E}}) + r\,\widehat{\deg}(\overline{\mathcal{F}}),
>       \qquad
>       \widehat{\mu}(\overline{\mathcal{E}} \otimes \overline{\mathcal{F}})
>       = \widehat{\mu}(\overline{\mathcal{E}}) + \widehat{\mu}(\overline{\mathcal{F}}). \tag{19.4}
> $$

**证明.** (1) 若将基 $(s_i)$ 经 $A \in \mathrm{GL}_r(K)$ 变换为 $(s_i')$（仍在 $\mathcal{E}$ 内），则 $\det\mathcal{E}$ 中外积截面乘以 $a \coloneqq \det A \in K^\times$。有限商指数增量与无穷位对数范数增量之和恰为 $\sum_{\mathfrak{p}} v_{\mathfrak{p}}(a)\ln\operatorname{N}({\mathfrak{p}}) - \sum_\sigma \ln|\sigma(a)| = -\sum_{\mathfrak{p}}\ln|a|_{\mathfrak{p}} - \sum_\sigma\ln|\sigma(a)| = 0$（由乘积公式 (19.1)），故良定。当 $K={\mathbb{Q}}, \mathcal{E}={\mathbb{Z}}^r$ 时取标准基得 $\|e_1\wedge\cdots\wedge e_r\| = \sqrt{\det G}$，即证。

  (2) 先将 $s_1, \dots, s_{r'} \in \mathcal{E}'$ 扩充为 $\mathcal{E}$ 中 $K$-基 $s_1, \dots, s_{r'}, t_1, \dots, t_{r''}$，其像 $\bar t_j \in \mathcal{E}''$ 构成 $\mathcal{E}''_K$ 的基。由蛇引理，有限商模构成短正合列，其阶数相乘取对数即为相加；在无穷位 $\sigma$ 上，因 $\mathcal{E}''_\sigma \cong (\mathcal{E}'_\sigma)^\perp$ 为正交分解，对 $t_j$ 沿 $\mathcal{E}'_\sigma$ 作正交投影不改变外积，故 $\|s_1\wedge\cdots\wedge s_{r'}\wedge t_1\wedge\cdots\wedge t_{r''}\|_\sigma = \|s_1\wedge\cdots\wedge s_{r'}\|_\sigma \cdot \|\bar t_1\wedge\cdots\wedge \bar t_{r''}\|_\sigma$，取对数求和即得可加性。

  (3) 局部化与无穷位规范正交基逐位检验即可见典范同构 $\det(\mathcal{E}\otimes\mathcal{F}) \cong (\det\mathcal{E})^{\otimes s}\otimes(\det\mathcal{F})^{\otimes r}$ 为全位等距同构（细节见习题 19.3），再由 (1) 与线丛张量积度数可加性立得 (19.4)。 $\blacksquare$

为刻画高维格的“最密子格”与各向异性失衡，定义非零 Hermite 向量丛 $\overline{\mathcal{E}}$ 的**最大斜率**与**最小斜率**分别为

$$
\widehat{\mu}_{\max}(\overline{\mathcal{E}}) \coloneqq \sup_{0 \ne \mathcal{F} \subseteq \mathcal{E}} \widehat{\mu}(\overline{\mathcal{F}}),
  \qquad
  \widehat{\mu}_{\min}(\overline{\mathcal{E}}) \coloneqq \inf_{\mathcal{E} \twoheadrightarrow \mathcal{Q} \ne 0} \widehat{\mu}(\overline{\mathcal{Q}}),
$$

其中 $\mathcal{F}$ 遍取非零饱和子模，$\mathcal{Q}$ 遍取非零无挠商模。若 $\widehat{\mu}_{\max}(\overline{\mathcal{E}}) = \widehat{\mu}(\overline{\mathcal{E}})$（等价于 $\widehat{\mu}_{\min}(\overline{\mathcal{E}}) = \widehat{\mu}(\overline{\mathcal{E}})$），称 $\overline{\mathcal{E}}$ 是**半稳定**（semistable）的。

> [!IMPORTANT] 定理 19.3（Harder–Narasimhan 典范滤过与斜率多边形）
> 对任意非零 Adèle Hermite 向量丛 $\overline{\mathcal{E}}$，存在唯一的饱和子丛递增旗（称为 **Harder–Narasimhan 滤过**，简称 HN 滤过）
>
> $$
> 0 = \mathcal{E}_0 \subsetneq \mathcal{E}_1 \subsetneq \cdots \subsetneq \mathcal{E}_m = \mathcal{E},
> $$
>
>   满足：(1) 每个相继商 $\overline{\mathcal{E}}_i / \overline{\mathcal{E}}_{i-1}$（配诱导子商度量）均半稳定；(2) 斜率严格递减：
>
> $$
> \widehat{\mu}_{\max}(\overline{\mathcal{E}})
>     = \widehat{\mu}(\overline{\mathcal{E}}_1/\overline{\mathcal{E}}_0)
>     > \widehat{\mu}(\overline{\mathcal{E}}_2/\overline{\mathcal{E}}_1)
>     > \cdots
>     > \widehat{\mu}(\overline{\mathcal{E}}_m/\overline{\mathcal{E}}_{m-1})
>     = \widehat{\mu}_{\min}(\overline{\mathcal{E}}).
> $$
>
>   将折线顶点 $(\operatorname{rank}\mathcal{E}_i, \widehat{\deg}\overline{\mathcal{E}}_i)$（$0 \le i \le m$）顺次相连，所得上凸折线称为 $\overline{\mathcal{E}}$ 的 **Harder–Narasimhan 多边形**（HN polygon），它是全体点 $\{(\operatorname{rank}\mathcal{F}, \widehat{\deg}\overline{\mathcal{F}}) : \mathcal{F} \subseteq \mathcal{E}\}$ 的上凸包。

**证明.** 分三步完成。

  *第一步（子丛度数有上界与最大斜率可达）*：对给定秩 $1 \le k \le r$，任意秩 $k$ 饱和子丛 $\mathcal{F} \subseteq \mathcal{E}$ 对应外幂格 $\bigwedge^k\mathcal{E}$ 中的非零整线 $\det\mathcal{F} \subseteq \bigwedge^k\mathcal{E}$。因 $\bigwedge^k\mathcal{E}$ 经 Minkowski 嵌入成为 ${\mathbb{R}}^{[K:{\mathbb{Q}}]\binom{r}{k}}$ 中的离散格，其非零元素之无穷位范数乘积存在严格正下界（且 ${\mathcal{O}}_K$ 类群有限），故集合 $\{\widehat{\deg}(\overline{\mathcal{F}}) : \operatorname{rank}\mathcal{F} = k\}$ 在 ${\mathbb{R}}$ 中离散且上有界。于是 $\widehat{\mu}_{\max}(\overline{\mathcal{E}}) < \infty$ 必被某个非零饱和子丛达到。

  *第二步（唯一最大去稳定子丛）*：在达到 $\widehat{\mu}(\overline{\mathcal{F}}) = \widehat{\mu}_{\max}(\overline{\mathcal{E}})$ 的全体饱和子丛中，取秩最大者记为 $\mathcal{E}_1$。下证其唯一性：若另有饱和子丛 $\mathcal{F}$ 使 $\widehat{\mu}(\overline{\mathcal{F}}) = \widehat{\mu}_{\max}(\overline{\mathcal{E}})$，考察由自然映射 $\mathcal{E}_1 \oplus \mathcal{F} \to \mathcal{E}_1 + \mathcal{F} \subseteq (\mathcal{E}_1 + \mathcal{F})^{\mathrm{sat}}$ 诱导的格比较。在每个无穷位，由平行四边形/外积投影易证对交与和饱和化成立**度数次模性**：

$$
\widehat{\deg}(\overline{\mathcal{E}}_1) + \widehat{\deg}(\overline{\mathcal{F}})
    \le \widehat{\deg}(\overline{\mathcal{E}_1 \cap \mathcal{F}})
      + \widehat{\deg}\bigl(\overline{(\mathcal{E}_1 + \mathcal{F})^{\mathrm{sat}}}\bigr). \tag{19.5}
$$

  （事实上，由正合列 $0 \to \mathcal{E}_1 \cap \mathcal{F} \to \mathcal{E}_1 \to \mathcal{E}_1/(\mathcal{E}_1\cap\mathcal{F}) \to 0$ 与 $0 \to \mathcal{F} \to (\mathcal{E}_1+\mathcal{F})^{\mathrm{sat}} \to (\mathcal{E}_1+\mathcal{F})^{\mathrm{sat}}/\mathcal{F} \to 0$，诱导的有限核单射 $\mathcal{E}_1/(\mathcal{E}_1\cap\mathcal{F}) \hookrightarrow (\mathcal{E}_1+\mathcal{F})^{\mathrm{sat}}/\mathcal{F}$ 在有限位非负、无穷位为算子范数 $\le 1$ 的正交投影，故后者算术度数不小于前者，结合命题 19.2(2) 即得 (19.5)。）将 $\widehat{\deg}(\overline{\mathcal{E}_1\cap\mathcal{F}}) \le \operatorname{rank}(\mathcal{E}_1\cap\mathcal{F})\widehat{\mu}_{\max}$ 与 $\widehat{\deg}(\overline{(\mathcal{E}_1+\mathcal{F})^{\mathrm{sat}}}) \le \operatorname{rank}(\mathcal{E}_1+\mathcal{F})\widehat{\mu}_{\max}$ 代入 (19.5)，迫使等号全成立，于是 $(\mathcal{E}_1+\mathcal{F})^{\mathrm{sat}}$ 亦达最大斜率；由 $\mathcal{E}_1$ 秩最大知 $\mathcal{F} \subseteq \mathcal{E}_1$，故 $\mathcal{E}_1$ 唯一且显然半稳定。

  *第三步（对秩归纳与斜率严格递减）*：若 $\mathcal{E}_1 = \mathcal{E}$ 则已半稳定，定理成立。否则对商丛 $\overline{\mathcal{E}}/\overline{\mathcal{E}}_1$ 归纳得 HN 滤过，拉回即得 $\mathcal{E}$ 的旗 $0 = \mathcal{E}_0 \subsetneq \mathcal{E}_1 \subsetneq \cdots \subsetneq \mathcal{E}_m = \mathcal{E}$。由命题 19.2(2)，$\widehat{\deg}(\overline{\mathcal{E}}_2) = \widehat{\deg}(\overline{\mathcal{E}}_1) + \widehat{\deg}(\overline{\mathcal{E}}_2/\overline{\mathcal{E}}_1)$。因 $\mathcal{E}_2 \supsetneq \mathcal{E}_1$ 且 $\mathcal{E}_1$ 为秩最大的最大斜率子丛，必有 $\widehat{\mu}(\overline{\mathcal{E}}_2) < \widehat{\mu}(\overline{\mathcal{E}}_1)$，从而 $\widehat{\mu}(\overline{\mathcal{E}}_2/\overline{\mathcal{E}}_1) < \widehat{\mu}(\overline{\mathcal{E}}_1)$。其余相邻斜率由归纳假设严格递减；对任意子丛 $\mathcal{F} \subseteq \mathcal{E}$，利用 $\mathcal{F}$ 在 HN 旗上的截断滤过与正合可加性即证 $(\operatorname{rank}\mathcal{F}, \widehat{\deg}\overline{\mathcal{F}})$ 恒位于该上凸折线之下，最后由极小斜率与最大商对偶知末段斜率恰为 $\widehat{\mu}_{\min}(\overline{\mathcal{E}})$。 $\blacksquare$

> [!IMPORTANT] 引理 19.4（对偶丛的算术度数与 HN 斜率反演）
> 设 $\overline{\mathcal{E}}$ 为 $\operatorname{Spec}{\mathcal{O}}_K$ 上非零 Hermite 向量丛，其对偶丛 $\overline{\mathcal{E}}^\vee \coloneqq \operatorname{Hom}_{{\mathcal{O}}_K}(\mathcal{E}, {\mathcal{O}}_K)$ 在每个无穷位 $\sigma$ 配备对偶 Hermite 范数 $\|\xi\|_\sigma \coloneqq \sup_{\|v\|_\sigma = 1} |\xi(v)|$。则对任意非零饱和子丛 $\mathcal{F} \subseteq \mathcal{E}$ 与对应商 $\mathcal{Q} = \mathcal{E}/\mathcal{F}$，商丛的对偶 $\overline{\mathcal{Q}}^\vee$ 等距同构于饱和子丛 $\mathcal{F}^\perp \coloneqq \{\xi \in \mathcal{E}^\vee : \xi|_{\mathcal{F}} = 0\} \subseteq \overline{\mathcal{E}}^\vee$，并且成立
>
> $$
> \widehat{\deg}(\overline{\mathcal{E}}^\vee) = -\widehat{\deg}(\overline{\mathcal{E}}),
>     \qquad
>     \widehat{\mu}_{\max}(\overline{\mathcal{E}}^\vee) = -\widehat{\mu}_{\min}(\overline{\mathcal{E}}),
>     \qquad
>     \widehat{\mu}_{\min}(\overline{\mathcal{E}}^\vee) = -\widehat{\mu}_{\max}(\overline{\mathcal{E}}).
> $$
>
>   相应地，若 $0 = \mathcal{E}_0 \subsetneq \mathcal{E}_1 \subsetneq \cdots \subsetneq \mathcal{E}_m = \mathcal{E}$ 为 $\overline{\mathcal{E}}$ 的 HN 滤过，则正交零化子旗 $0 = \mathcal{E}_m^\perp \subsetneq \mathcal{E}_{m-1}^\perp \subsetneq \cdots \subsetneq \mathcal{E}_0^\perp = \mathcal{E}^\vee$ 恰为 $\overline{\mathcal{E}}^\vee$ 的 HN 滤过。

**证明.** 对每个有限素理想 ${\mathfrak{p}}$，若 $\{e_i\}$ 为自由 ${\mathcal{O}}_{K_{\mathfrak{p}}}$-模 $\mathcal{E}_{\mathfrak{p}}$ 的基，则对偶基 $\{e_i^*\}$ 为 $\mathcal{E}_{\mathfrak{p}}^\vee$ 的基；在无穷位 $\sigma$ 上，若 $\{u_i\}$ 为 $\mathcal{E}_\sigma$ 的规范正交基，则 $\{u_i^*\}$ 为 $\mathcal{E}_\sigma^\vee$ 的规范正交基。于是典范配对诱导全位等距同构 $\det(\overline{\mathcal{E}}^\vee) \cong (\det\overline{\mathcal{E}})^{-1}$，立得 $\widehat{\deg}(\overline{\mathcal{E}}^\vee) = -\widehat{\deg}(\overline{\mathcal{E}})$。又因商范数由正交补 $\mathcal{F}_\sigma^\perp \cong \mathcal{Q}_\sigma$ 给出，任一零化 $\mathcal{F}_\sigma$ 的线性泛函之对偶范数恰等于其诱导于 $\mathcal{Q}_\sigma$ 上的对偶范数，故 $\overline{\mathcal{Q}}^\vee \cong \overline{\mathcal{F}^\perp}$ 全位等距。由此在饱和子丛与无挠商丛的反转双射下，$\widehat{\mu}(\overline{\mathcal{F}^\perp}) = -\widehat{\mu}(\overline{\mathcal{Q}})$，取上确界与下确界即得斜率反演与对偶 HN 滤过。 $\blacksquare$

#### 例 19.5（二维非标准 Hermite 格的 HN 多边形）

  在 ${\mathbb{Q}}$ 上取 $\mathcal{E} = {\mathbb{Z}}^2$，赋予对称正定 Gram 矩阵 $G = \operatorname{diag}(e^{-2a}, e^{2a})$（$a > 0$）。此时 $\det G = 1$，故 $\widehat{\deg}(\overline{\mathcal{E}}) = 0$。标准基向量 $e_1$ 的范数为 $e^{-a}$，生成饱和子丛 $\overline{{\mathbb{Z}} e_1}$ 满足 $\widehat{\deg}(\overline{{\mathbb{Z}} e_1}) = -\ln(e^{-a}) = a > 0$；对任意 $b \ne 0$，向量 $(m, b)$ 范数至少为 $e^a > e^{-a}$。因此 $\overline{\mathcal{E}}$ 不半稳定，其唯一 HN 滤过为 $0 \subsetneq {\mathbb{Z}} e_1 \subsetneq {\mathbb{Z}}^2$，HN 多边形顶点为 $(0, 0),\ (1, a),\ (2, 0)$，两段斜率为 $\widehat{\mu}_1 = a > \widehat{\mu}_2 = -a$。若再令 $G$ 在 $p$-进位对应子格 ${\mathbb{Z}} \oplus p{\mathbb{Z}}$（等价于在 $p$ 处缩紧第二坐标），有限商指标 $\ln p$ 与无穷位度数合并，即显露阿基米德与 $p$-进失衡的统一记账方式。

### 19.1.2 平面置位张量、平均宽度与张量泛函

为将第 17–18 章的张量渐近谱与欧氏平均宽度定价接入多地方位数论比较，我们在欧氏平面 ${\mathbb{R}}^2$ 上显式标定每条张量指标腿的几何位置。

> [!NOTE] 定义 19.6（置位张量、平均宽度与张量泛函）
> 设域 $k$ 配备非阿基米德实加法赋值 $\operatorname{val}\colon k \to {\mathbb{R}} \cup \{+\infty\}$（允许平凡赋值，约定 $\operatorname{val}(0) = +\infty$；称 $c \in k$ 局部整若 $\operatorname{val}(c) \ge 0$）。
>
> 1. **置位张量**（placed tensor）$T; x$ 是有限维带标准基向量空间张量积 $\bigotimes_j V_j$ 中的数组，其每条指标（称**腿**，leg）被指派一个平面位置 $x_j \in {\mathbb{R}}^2$。同一位置上的多条腿可按乘积基合并，并可自由增删一维平凡腿；纯量视为无腿张量。
> 2. 设 $S \subset {\mathbb{R}}^2$ 为有限非空点集。在 $S$ 上对 $T \in \bigotimes_{p \in S} V_p$ 施加**张量限制**（tensor restriction）是指对每个点 $p \in S$ 独立施加线性映射 $f_p\colon V_p \to W_p$ 得 $(\bigotimes_{p \in S} f_p) T$（若各 $f_p$ 矩阵元素均局部整，称**整限制**）；$S$ 上张量族的**直和** $\bigoplus_S T_j$ 指在每个点 $p \in S$ 取空间直和使各加项占据互不相交的坐标分块。
> 3. 对单位方向 $n = (\cos\theta, \sin\theta) \in S^1$，定义支集 $S$ 的支撑函数与归一化**平均宽度**（normalized mean width）为
>
> $$
> h_S(n) \coloneqq \max_{x \in S} n \cdot x, \qquad
>       W(S) \coloneqq \frac{1}{2}\int_0^{2\pi} h_S(\cos\theta, \sin\theta)\,\mathrm{d}\theta. \tag{19.6}
> $$
>
>     对 $w > 0$ 与 $a_1, \dots, a_m \in {\mathbb{R}} \cup \{-\infty\}$ 定义对数和指数合成律
>
> $$
> \operatorname{soft}_w(a_1, \dots, a_m)
>       \coloneqq w\ln\sum_{j=1}^m e^{a_j/w},
>       \qquad
>       \operatorname{soft}_0(a_1, \dots, a_m) \coloneqq \max_j a_j.
> $$
> 4. **张量泛函**（tensor functional）$\Pi$ 将 $k$ 上每个非零置位张量映为实数、零张量映为 $-\infty$，并满足三条公理：
>
> - *（张量积可加与纯量归一化）* $\Pi(T \otimes U) = \Pi(T) + \Pi(U)$，且对纯量 $c \in k$ 有 $\Pi(c) = -\operatorname{val}(c)$；
> - *（局部整限制单调）* 单点上的局部整线性映射不增大 $\Pi$；
> - *（直和合成律）* 对 $S$ 上有限直和有 $\Pi\bigl(\bigoplus_S T_j\bigr) = \operatorname{soft}_{W(S)}\bigl(\Pi(T_1), \dots, \Pi(T_m)\bigr)$。
>
>     若 $\operatorname{val}$ 为平凡赋值且 $\Pi$ 关于平面位置正缩放一次齐次（$\Pi(T; \alpha x) = \alpha\Pi(T; x)$，$\alpha > 0$），称 $\Pi$ 为**几何张量泛函**（geometric tensor functional）。对无穷位 $v \mid \infty$ 与尺度 $\lambda > 0$，相应局部张量泛函将局部整映射替换为算子范数 $\le 1$ 的线性映射，纯量取 $\lambda\ln|c|_v$，并将直和参数取为 $W(S) + \lambda/2$。

按 Cauchy 平面凸体周长公式，将凸包 $\operatorname{conv}(S)$ 边界投影至方向 $n$ 的总变差恰为 $2(h_S(n) + h_S(-n))$，而每条长为 $d$ 的边对其积分贡献 $4d$，故 $W(S)$ 精确等于 $\operatorname{conv}(S)$ 的**半周长**（线段计为两倍边长，从而 $W(\{x, y\}) = \|x - y\|_2$，单点 $W(\{x\}) = 0$）。对共享指标对角张量

$$
D_S(q) \coloneqq \sum_{j=1}^q \bigotimes_{x \in S} e_j
$$

（当 $|S| = 2$ 时称为**连线**，wire），由于它是 $q$ 份纯量 $1$ 在 $S$ 上的直和，任意几何或有限位张量泛函必自动满足 $\Pi(D_S(q)) = W(S)\ln q$；特别地，单位距双点上的 $q\times q$ 单位矩阵取值恰为对数秩 $\ln q$。

## 19.2 Adèle 比较定理、Hodge 滤过与同时比较框架

经典乘积公式仅约束标量（$0$ 阶张量）；对一般矩阵（$2$ 阶张量），行列式虽可接入乘积公式，但矩形矩阵与高阶张量不再存在全局行列式或 Smith 标准型。本节展示算术张量几何如何借助置位张量泛函，将乘积公式系统推广为高阶张量的 Adèle 比较、Hodge 滤过算术传输与同时全尺度比较。

### 19.2.1 矩阵基准、双误差线容量界与张量 Adèle 比较定理

先从最透明的 $2$ 阶整矩阵情形洞察机制。设 $T \in {\mathbb{Z}}^{m \times n}$ 为秩 $q > 0$ 的非零整数矩阵，其非零 Smith 不变因子为 $d_1, \dots, d_q \in {\mathbb{Z}}\setminus\{0\}$。将两指标腿置于平面上相距 $1$ 的两点。因 unimodular 行列变换及其逆在所有素数 $p$ 处皆局部整，且零行列的投射与补回皆局部整，任何尺度 $\lambda > 0$ 的 $p$-进张量泛函 $P_p$（采用赋值 $-\lambda\ln|\cdot|_p$，$|p|_p = p^{-1}$）必满足

$$
H(T) = \ln q, \qquad
  P_p(T) = \operatorname{soft}_1\bigl(\lambda\ln|d_1|_p, \dots, \lambda\ln|d_q|_p\bigr)
  = \ln\sum_{j=1}^q |d_j|_p^\lambda.
$$

当 $\lambda \to \infty$ 时，$e^{P_p(T)}$ 趋近 $T \bmod p$ 的秩；而在有限尺度 $\lambda$ 下，它定量记录各 Smith 因子的 $p$-进整除深度。由算术–几何平均不等式与乘积公式立得一条基准比较不等式：记 $D \coloneqq \prod_{j=1}^q |d_j| \in {\mathbb{Z}}_{\ge 1}$，因 $D$ 整除 $T$ 的一切 $q\times q$ 子式且至少存在一个非零 $q\times q$ 子式，故 $D$ 不超过 $T$ 的 $q$ 个非零奇异值之积 $\sigma_1\cdots\sigma_q$；再对 $\sigma_1^2, \dots, \sigma_q^2$ 施用 AM–GM 得 $D \le (\|T\|_F^2 / q)^{q/2} = q^{-q/2}\|T\|_F^q$。另一方面，对每个素数 $p$ 应用 AM–GM 有 $\frac{1}{q}\sum_{j=1}^q |d_j|_p^\lambda \ge |D|_p^{\lambda/q}$，取负对数并对全体素数求和即得

$$
\sum_p \ln\frac{q}{\sum_{j=1}^q |d_j|_p^\lambda}
  \le \frac{\lambda}{q}\sum_p \ln|D|_p^{-1}
  = \frac{\lambda}{q}\ln D
  \le \lambda\ln\|T\|_F - \frac{\lambda}{2}\ln q
  \le \lambda\ln\|T\|_F. \tag{19.7}
$$

在标量情形（$q=1$）下，式 (19.7) 的前半段即为绝对值乘积公式。

对于三阶及更高阶张量，不再有单点分解的 Smith 标准型，但“同时容忍欧氏小误差与 $2^q$-进同余误差”的线容量稳定下界提供了跨越阿基米德位与有限位的第一座桥梁。

> [!IMPORTANT] 定理 19.7（平面谱泛函与双误差线容量下界）
> 在欧氏平面 ${\mathbb{R}}^2$ 上存在与直和、张量积、限制及增添平凡腿均相容的复谱泛函族 $H$，对任意有限非空点集 $I \subseteq S$ 满足 $H(D_I(d)) = \Delta(I)\log_2 d$（其中 $\Delta(I) \coloneqq W(I)$ 为 $\operatorname{conv}(I)$ 半周长）。记 $P(T)$ 为全体此类全平面相容复谱泛函在 $T$ 处的逐点上确界。设 $Y = \bigotimes_\nu D_{I_\nu}(d_\nu)$ 为共享指标张量积（总加权成本 $w(Y) \coloneqq \sum_\nu \Delta(I_\nu)\log_2 d_\nu$，元素总数记为 $D_Y$）。若对整数 $b \ge 0,\ q \ge 1$ 存在分解 $Y = Z + G + L$，使 $Z$ 逐项落入二进有理格 $2^{-b}{\mathbb{Z}}$ 且 $G$ 逐项被 $2^q$ 整除，记 $\alpha \coloneqq \log_2(1 + 3\|L\|_F / \|Y\|_F)$ 与 $\beta \coloneqq b/(b+q)$，则当 $\alpha + \beta < 1$ 时成立
>
> $$
> (1 - \alpha - \beta)\bigl(P(Y) - P(Z)\bigr)
>     \le (\alpha + \beta)\operatorname{diam}(S)\log_2 D_Y + \Delta(S)\log_2 3. \tag{19.8}
> $$
>
>   特别地，若 $Y^{\otimes n} = Z_n + G_n + L_n$ 满足 $b_n/q_n \to 0$ 与 $\|L_n\|_F/\|Y\|_F^n \to 0$，且 $Z_n$ 为 $2^{o(n)}$ 个线张量积的局部限制之和，则至少有一个加项的加权线长不低于 $n w(Y) - o(n)$。

**证明要点.** 单次二部切割（把 $S$ 分为两团压扁为矩阵）虽可用行列式子式被 $2^q$ 整除与奇异值上界推出矩阵秩双误差界，但无法给出多点共享指标所需的周长和律（见例 19.17）。完整证明分三步：(1) 将张量比较预序推广为允许相对欧氏误差与 $2^q$-进同余误差的**模双误差比较**，构造携带相容模谱泛函的欧氏平直空间（Euclidean flats）；(2) 在该欧氏平直空间内把大量张量拷贝平铺于高维格盒中并收缩至格盒边界：随铺块数增大，体量（共享指标总成本）按体积增长而外部边界比特仅按表面积增长，且内部双误差在边界解码中被压缩，从而迫使至少一条线乘积达到 $w(Y)$ 临界阈值；(3) 借助维数归纳确立高维模谱平直空间的存在性——若某维实现失败，则可在前一步维数中用带标签置换门压缩恒等线网络，严格控制二进分母与绝对误差后导出与低维下界的矛盾。最后对 $Y^{\otimes n}$ 将 (19.8) 除以 $n$，并利用 $m$ 项直和至多增加 $\Delta(S)\log_2 m = o(n)$，即得按拷贝渐近下界。 $\blacksquare$

在此基础上，将矩阵基准不等式 (19.7) 完整推广至任意阶置位张量，便得到全位平衡的张量 Adèle 比较定理。

> [!IMPORTANT] 定理 19.8（张量 Adèle 比较定理）
> 设 $K$ 为全虚数域，对每个有限位 $v \mid p$ 取满足 $|p|_v = p^{-1}$ 的标准延拓绝对值（使全位加权乘积公式写作 $\sum_{v \in M_K} n_v\ln|a|_v = 0$）。对 $K$ 上非零置位张量 $T$，记 $F_v(T)$ 为无穷位 $v \mid \infty$ 的系数 Frobenius 范数 $\|T\|_{F,v}$ 与有限位 $v \in M_K^0$ 的系数极大非阿基米德范数 $\max_\alpha |T_\alpha|_v$。存在全局几何张量泛函 $H$，且对每个尺度 $\lambda > 0$ 与每位 $v \in M_K$ 存在 $K_v$ 上局部张量泛函 $P_v$ 上的平移不变 Borel 概率分布，满足：
>
> 1. $H$ 在非零纯量缩放下不变、关于位置正膨胀一次齐次、张量积可加、限制单调非增，并按 $\operatorname{soft}_{W(S)}$ 合成直和；
> 2. 分布支集上每个 $P_v$ 均满足定义 19.6(4) 的相应公理（无穷位直和参数 $W(S)+\lambda/2$，且 $e^{P_v}$ 关于系数连续、$P_v$ 在无穷位多重次调和），且任意移动一条 $q$ 维腿距离 $d$ 至多使 $H$ 或 $P_v$ 增加 $d\ln q$；
> 3. 对 $K$ 上一切非零置位张量 $T$，在各分布支集上逐点成立局部上界与全局期望比较不等式：
>
> $$
> P_v(T) \le H(T) + \lambda\ln F_v(T),
>       \qquad
>       \sum_{v \in M_K} n_v\bigl(\mathbb{E}[P_v(T)] - H(T)\bigr) \ge 0. \tag{19.9}
> $$

**证明要点.** 由 (19.9) 的两式相减立见：对非零张量 $T$，每个局部缺口 $\Delta_v(T) \coloneqq H(T) + \lambda\ln F_v(T) - \mathbb{E}[P_v(T)] \ge 0$ 非负，其全位加权和受 $\lambda$ 倍对数高度一致控制：

$$
\sum_{v \in M_K} n_v\,\Delta_v(T) \le \lambda \sum_{v \in M_K} n_v\ln F_v(T) = \lambda\, h_{\mathrm{F}}(T).
$$

  定理构造分四步推进：(a) 对带界分块结构的置位张量建立张量积不等式与块限制谱比较；(b) 在平面正方形网格上作张量幂放大，把局部高损失位上的分块误差孤立到保留点集上，并把局部限制映射提升为 $K$-线性映射后取域迹，调用类似定理 19.7 的双误差控制导出单张量高度估计；(c) 在全体局部张量泛函紧空间上，借极大极小分离定理（Hahn–Banach / Sion 凸包络）将单张量比较提升为与 $T$ 无关的固定 Borel 概率分布族；(d) 对无穷位平移平均与复插值（Frobenius 桥接不等式）确立分布的平移不变性、连续性与多重次调和性。 $\blacksquare$

下面的交换图概括了局部几何定价、有限位格结构与全局算术高度之间的桥接脉络：

```mermaid
flowchart LR
    n0_0["置位整张量  (T;  x)"]
    n0_1["H(T) \in R"]
    n1_0["\bigl\(P_v(T),  F_v(T))\bigr\_v \in M_K"]
    n1_1["\sum_v n_vΔ_v(T) ≤ λ h_F(T)"]
    n0_0 -->|"几何谱定价"| n0_1
    n0_0 -->|"逐位局部化  v \in M_K"| n1_0
    n0_1 -->|"全位加权求和  \sum n_v"| n1_1
    n1_0 -->|"Ad\`ele 比较  \eqrefeq:ch19-atg-adelic-ineq"| n1_1
```

### 19.2.2 Hodge 滤过、$p$-进 Hodge 滤过与算术传输相容性

比较数域上几何对象在两个不同复嵌入 $\sigma_1, \sigma_2\colon K \hookrightarrow {\mathbb{C}}$ 处的 Hodge 滤过是算术几何的核心难题：Hodge 滤过本质上定义在复向量空间上，而跨嵌入的算术粘合仅存于有限位（例如 $p$-进或 $2$-进整局部系）与代数方程中。借助 Adèle 比较泛函，可以在“张量表示的格空间”上建立非正曲率度量，从而将系数高度不等式直接翻译为 Hodge 旗位移的定量比较。

> [!NOTE] 定义 19.9（张量表示的归一化对数体积与滤过度量）
> 1. **（张量表示与归一化对数体积）** 固定正整数 $B$ 与无穷位尺度 $\lambda = B^{-1/2}$。一个**生成张量**（generator）$T$ 将行指标腿（称**寄存器** $V$，$d = \dim V$，要求行线性无关）置于远端枢轴 $(h, 0)$，其余**云端腿**置于纵轴温度坐标 $(0, t/\sqrt{B})$。定义该张量表示的**归一化对数体积**（normalized log volume）为
>
> $$
> v(T) \coloneqq \lim_{h \to +\infty} \frac{P(T) - (h + \lambda/2)\ln d}{d}.
> $$
>
>     记由线性张量表示诱导的格族上两表示 $L_1, L_2$ 的相对缩放并体积增量为 $v(L_1 \vee e^s L_2) - v(L_2)$；对缩放参数 $s$ 积分其二阶矩构造距离 $d(L_1, L_2)$，构成一个**非正曲率**（$\mathrm{CAT}(0)$）度量空间。对单个降滤过 $F^\bullet V$，若基变换 $e \mapsto e + f$ 将第 $p$ 层基元混合第 $q$ 层基元，当 $q \ge p$ 时滤过不动（位移为 $0$），当 $q < p$ 时在标准归一化下位移平方严格记录跨层步数 $2(p - q)$。
> 2. **（双边 Hodge 滤过与张量相容结构）** 在复嵌入处，偏振整系数零权 Hodge 变分 $(V_{\mathbb{Z}}, F^\bullet V_{\mathbb{C}}, Q)$ 随基点变化形成水平周期映射。在非阿基米德位 $v \mid p$ 处，回调第 16 章 Fontaine 周期环 $\mathbf{B}_{\mathrm{dR}}$ 与 $\mathbf{B}_{\mathrm{cris}}$：对 $p$-进 de Rham 表示 $V$，其滤波模 $D_{\mathrm{dR}}(V) \coloneqq (V \otimes_{{\mathbb{Q}}_p} \mathbf{B}_{\mathrm{dR}})^{G_{K_v}}$ 携带由 $\mathrm{Fil}^i \mathbf{B}_{\mathrm{dR}} = t^i \mathbf{B}_{\mathrm{dR}}^+$ 诱导的 $p$-进 Hodge 滤过 $\mathrm{Fil}^i D_{\mathrm{dR}}(V)$；对晶态表示，$D_{\mathrm{cris}}(V) = (V \otimes_{{\mathbb{Q}}_p}\mathbf{B}_{\mathrm{cris}})^{G_{K_v}}$ 同时装备 Frobenius 作用 $\varphi$（决定 Newton 多边形）与扩展至 $K_v$ 后的 Hodge 滤过（决定 Hodge 多边形），其弱可容许条件精确要求 Newton 多边形恒居 Hodge 多边形之上且终点重合。

> [!IMPORTANT] 定理 19.10（Hodge 滤过的算术传输比较与 $p$-进滤过张量相容性）
> 1. **（偏振 Hodge 变分的跨嵌入算术传输）** 设在数域基上穿孔曲线族给定偏振整系数零权 Hodge 变分，并配以兼容复 Betti 比较的算术 ${\mathbb{Z}}_2$ 局部系。固定两组复嵌入包与有界列可容许检验操作 $\{g\}$。在相应基点高度与传输能量界下，可在每个尺度同时从两侧各选定一个嵌入、热数据与网格，使所有检验 $g$ 沿固定非主超滤子同时满足：
>
> - 编码滤过 $y$ 的归一化位移平方 $d(y, gy)^2$ 在两侧具有**完全相同的极限**；
> - 若在参考侧对全部连线赋予联合均匀标签并令 $E$ 读取非负位数字，则该共同极限位移平方满足 Shannon 条件熵下界：
>
> $$
> \lim d(y, gy)^2 \;\ge\; 2\lim \frac{H(gE \mid E)}{r}. \tag{19.10}
> $$
> 2. **（张量积与限制下的双边滤过相容性）** 在复 Hodge 滤过、$p$-进 de Rham/晶态滤过与张量表示度量三侧，张量积均保持滤过诱导公式 $\mathrm{Fil}^m(V \otimes W) = \sum_{a+b=m} \mathrm{Fil}^a V \otimes \mathrm{Fil}^b W$：特别地，对 $p$-进 de Rham 表示 $V_1, V_2$ 成立典范滤波同构 $D_{\mathrm{dR}}(V_1 \otimes V_2) \cong D_{\mathrm{dR}}(V_1) \otimes_{K_v} D_{\mathrm{dR}}(V_2)$，对晶态表示（弱可容许滤波 $\varphi$-模）其张量积仍弱可容许，且在局部整限制态射下滤过度数与传输能量均单调不增。

**证明要点.** (1) 先在同一寄存器上编码两个滤过（利用实基变换到有限格商的逐级逼近与低能量椭圆曲线 theta 函数场构造），使滤过在穿孔曲面上具小**传输能量**（transport energy）；再借复曲面上的亚纯截面插值定理，以每叶传输能量控制接收圆盘处的归一化对数体积增量。最后对两组嵌入包保留正比例子集并随机抽样嵌入与局部泛函：由定理 19.8 的高度界，单个测量偏离公共值的坏样本比例任意小，对有限列检验取并界即保证存在同一对嵌入与热数据同时满足全部检验的极限位移等式；条件熵下界 (19.10) 则由热力学锚点间距与有限比特读数比较导出。

  (2) 复情形的张量滤过相容为线性代数直接验证；$p$-进 de Rham 情形由 Fontaine 周期环 $\mathbf{B}_{\mathrm{dR}}$ 为域及自然单射 $D_{\mathrm{dR}}(V_1)\otimes_{K_v} D_{\mathrm{dR}}(V_2) \hookrightarrow D_{\mathrm{dR}}(V_1\otimes V_2)$ 的维数相等推得同构，且 $\mathrm{Fil}^a \mathbf{B}_{\mathrm{dR}}\cdot\mathrm{Fil}^b \mathbf{B}_{\mathrm{dR}} = \mathrm{Fil}^{a+b}\mathbf{B}_{\mathrm{dR}}$ 保证滤过严格相容；晶态表示张量积的弱可容许性则归结为双滤过（Hodge 滤过与 Frobenius 斜率滤过）空间张量积的半稳定性（其有限维线性代数核心即习题 19.5 的 Faltings–Bost 引理）。 $\blacksquare$

> **注 19.11（三类斜率与多边形结构的几何统一）**：
  纵观前两节，算术张量几何中反复出现三类凸包/折线不变量：(1) Arakelov Hermite 丛的 Harder–Narasimhan 上凸多边形（由全体饱和子丛的 $(\operatorname{rank}, \widehat{\deg})$ 取上凸包而成）；(2) $p$-进 Hodge 理论中滤波 $\varphi$-模的 Newton 多边形与 Hodge 多边形（弱可容许条件表现为两折线间的序关系）；(3) 平面置位张量的支集凸包 $\operatorname{conv}(S)$ 及其平均宽度 $W(S)$（控制直和合成律 $\operatorname{soft}_{W(S)}$ 与共享标签的渐近容量）。三者在张量积下均遵循斜率可加性，在局部限制或子商映射下均遵循单调性，从而为定理 19.12 与定理 19.14 提供了统一的几何底座。

### 19.2.3 同时 Adèle 比较与 Newton 截断高度不等式

定理 19.8 在固定数域 $K$ 与固定尺度 $\lambda$ 下给出局部泛函分布；但在丢番图多步构造或多项式电路评估中，往往需要同时处理多个不同张量、多个尺度 $\lambda$ 与不同有限位上的差异化截断。若对每个张量分别取局部上确界再逐项累加，常数会呈指数恶化。以下**同时 Adèle 比较定理**把测度一次性提升至代数闭包 ${\overline{\mathbb{Q}}}$ 并统一全部尺度。

> [!IMPORTANT] 定理 19.12（同时 Adèle 比较定理与 Newton 截断高度不等式）
> 固定代数闭包 ${\overline{\mathbb{Q}}}$。对数域 $K \subset {\overline{\mathbb{Q}}}$ 上非零置位张量 $T$，定义其**阿基米德 Frobenius 高度**（archimedean Frobenius height，扩域不变）为
>
> $$
> h_\infty(T) \coloneqq \frac{1}{[K : {\mathbb{Q}}]}\sum_{\sigma\colon K \hookrightarrow {\mathbb{C}}} \ln\|\sigma T\|_F.
> $$
>
>
> 1. **（全尺度同时比较）** 存在 ${\overline{\mathbb{Q}}}$ 上单一几何张量泛函 $H$，且对每个素数 $p$ 存在对偶 $(v, P_1)$（其中 $v \mid p$ 为 ${\overline{\mathbb{Q}}}$ 的位，$P_1$ 为 $v$ 处尺度 $1$ 的局部张量泛函）上的单一 Borel 概率测度，其在任意数域 $K$ 上诱导的位分布恰为 $(n_w)_{w \mid p}$。对测度支集中的每一对 $(v, P_1)$，由位置缩放公式
>
> $$
> P_\lambda(T; x) \coloneqq \lambda\, P_1(T; x/\lambda) \qquad (\lambda > 0) \tag{19.11}
> $$
>
>     一次性定义全部尺度 $\lambda > 0$ 的局部张量泛函族（关于 $\lambda$ 逐点连续），且对任意非零代数整置位张量 $T$ 与任意 $\lambda > 0$ 同时成立
>
> $$
> P_\lambda(T) \le H(T), \qquad
>       \sum_p \mathbb{E}_{\lambda, p}\bigl[H(T) - P_\lambda(T)\bigr] \le \lambda\, h_\infty(T). \tag{19.12}
> $$
> 2. **（多项式 Gauss 扩张与 Newton 截断高度不等式）** 设 $\Pi$ 为 $H$ 或有限位局部张量泛函，$t \in {\mathbb{R}}^d$ 为变量权向量。对 $d$ 元、总次数 $\le D$ 的非零多项式张量 $T(U) \in {\mathcal{O}}_K[U_1, \dots, U_d]$（位于点集 $S$），置 $f_n(\Pi, t; T) \coloneqq \frac{1}{n}\max_e\bigl(\Pi([U^e] T^{\otimes n}) - t\cdot e\bigr)$，则其**Gauss 扩张** $\Pi_t(T) \coloneqq \lim_{n \to \infty} f_n(\Pi, t; T)$ 存在、关于位置与权联合凸，且满足收敛速度 $| \Pi_t(T) - f_n(\Pi, t; T) | \le \frac{W(S)}{n}\ln\binom{nD+d}{d}$。对任意有限位集合 $B \supseteq M_K^\infty$ 上给定的 Newton 截断形变数据（在各位独立剔除低几何值项，以 $G_v$ 界定 $B$ 内局部对数上界），成立
>
> $$
> \sum_{v \notin B} n_v\,\mathbb{E}_v\bigl[H_t(T) - P_t(T)\bigr]
>       \le \sum_{v \in B} n_v G_v. \tag{19.13}
> $$
>
>     特别地，若在每个复嵌入下于单位多圆盘边界上均有 $\|T\|_F \le e^M$，则 $\sum_p \mathbb{E}_{\lambda, p}[H_t(T) - P_t(T)] \le \lambda M$。

**证明要点.** (1) 选取递增全虚数域塔 $K_1 \subset K_2 \subset \cdots \uparrow {\overline{\mathbb{Q}}}$，在每一层固定尺度 $\lambda = 1$ 调用定理 19.8 并在紧逐点收敛空间中取极限分布，得到 ${\overline{\mathbb{Q}}}$ 上与 $K$ 无关的 $H$ 及每素数 $p$ 处 $(v, P_1)$ 的概率测度。验证 (19.11)：因 $W(S/\lambda) = W(S)/\lambda$，位置缩 $\lambda^{-1}$ 倍再乘 $\lambda$ 恰好把赋值尺度由 $1$ 变为 $\lambda$ 并保持直和规则 $\operatorname{soft}_{W(S)}$ 与几何泛函的齐次性 $\lambda H(T; x/\lambda) = H(T; x)$，从而自动把 $\lambda = 1$ 的不等式推至全体 $\lambda > 0$。因 $T$ 代数整，有限位均有 $F_v(T) \le 1$，故局部不等式化为 $P_\lambda(T) \le H(T)$，全局期望和右侧收缩为 $\lambda h_\infty(T)$。

  (2) Gauss 扩张收敛由多项式系数的 $\binom{nD+d}{d}$ 项直和分解与 $\operatorname{soft}_{W(S)}$ 误差界导出。为证明 (19.13)，由于不同有限位允许各自截断不同低次项，利用同时强逼近引理（在避开目标有限位集合的辅助素数上引入受控分母）构造单一数域乘子，将各位被剔除的低几何值项乘以“在自身位接近 $1$、在其余考察位接近 $0$”的全局标量，合成单一整张量后直接套用 (19.12)，避免逐项叠加放大常数。 $\blacksquare$

## 19.3 算术张量不变量、高度比较不等式与下界传递

有了 Adèle 比较与 HN 滤过两件工具，本节将它们收束为可直接调用的算术张量不变量、秩加强斜率不等式、高维张量 Siegel 引理，以及通往第 20 章与卷九·第 20 章的双轨传递定理。

### 19.3.1 算术张量秩、高度定价泛函与张量斜率不等式

> [!NOTE] 定义 19.13（算术张量秩与对数高度定价泛函）
> 设 $\overline{\mathcal{E}}_1, \dots, \overline{\mathcal{E}}_k$ 为数域 $K$ 上 Hermite 向量丛，$T \in \mathcal{E}_1 \otimes_{{\mathcal{O}}_K} \cdots \otimes_{{\mathcal{O}}_K} \mathcal{E}_k$ 为非零整张量。
>
> 1. **高度受限算术张量秩**（height-bounded arithmetic tensor rank）$R_{\le B}(T)$ 定义为将 $T$ 写作纯张量分解 $T = \sum_{i=1}^r v_{i,1}\otimes\cdots\otimes v_{i,k}$（$v_{i,j} \in \mathcal{E}_{j,K}$）且每个纯张量满足对数高度 $\frac{1}{[K:{\mathbb{Q}}]}\sum_{v\in M_K}\sum_{j=1}^k \ln\|v_{i,j}\|_v \le B$ 所需的最小项数 $r$（若不存在则置 $+\infty$）。
> 2. 给定平面置位 $x$ 与尺度 $\lambda > 0$，由定理 19.12 定义**算术对数高度定价泛函**（arithmetic log-height pricing functional）：
>
> $$
> \Phi_\lambda(T;\, x)
>       \coloneqq H(T;\, x) - \frac{1}{\lambda}\sum_p \mathbb{E}_{\lambda, p}\bigl[H(T;\, x) - P_\lambda(T;\, x)\bigr]
>       \;\ge\; H(T;\, x) - h_\infty(T).
> $$
>
>     该量在纯量缩放 $T \mapsto cT$（$c \in {\mathcal{O}}_K\setminus\{0\}$）下满足精确平差 $\Phi_\lambda(cT) = \Phi_\lambda(T) - \frac{1}{[K:{\mathbb{Q}}]}\sum_\sigma \ln|\sigma(c)|$，在无有限位损耗时退化为几何定价 $H(T)$。

在 Arakelov 斜率一侧，当一个非零张量 $T \in \mathcal{E} \otimes \mathcal{F}$ 具有较高矩阵秩 $q$ 时，它的 Frobenius 范数必然携带几何平均–算术平均所产生的额外因子 $\sqrt{q}$，从而给出严格强于朴素斜率和的 Bost–Chen 秩加强斜率不等式。

> [!IMPORTANT] 定理 19.14（张量斜率不等式与 Bost–Chen 秩加强界）
> 设 $\overline{\mathcal{E}}, \overline{\mathcal{F}}$ 为 $\operatorname{Spec}{\mathcal{O}}_K$ 上非零 Hermite 向量丛，张量积 $\overline{\mathcal{E}}\otimes\overline{\mathcal{F}}$ 配备正交张量积度量。
>
> 1. **（Bost 滤波态射斜率不等式）** 若 $\phi\colon \mathcal{E} \to \mathcal{F}$ 为非零 ${\mathcal{O}}_K$-线性映射，记算子范数对数高度 $h_{\mathrm{op}}(\phi) \coloneqq \frac{1}{[K:{\mathbb{Q}}]}\sum_{\sigma\colon K\hookrightarrow{\mathbb{C}}}\ln\|\phi_\sigma\|_{\mathrm{op}}$，则
>
> $$
> \widehat{\mu}_{\min,n}(\overline{\mathcal{E}})
>       \le \widehat{\mu}_{\max,n}(\overline{\mathcal{F}}) + h_{\mathrm{op}}(\phi). \tag{19.14}
> $$
>
>     进一步地，若 $\mathcal{E} = \mathcal{E}_0 \supsetneq \mathcal{E}_1 \supsetneq \cdots \supsetneq \mathcal{E}_m = 0$ 为饱和降滤过，$\overline{\mathcal{G}}_i \coloneqq \overline{\mathcal{E}}_{i-1}/\overline{\mathcal{E}}_i$，且诱导态射 $\phi_i\colon \mathcal{G}_i \hookrightarrow \mathcal{F}_i$ 均为单射，则
>
> $$
> \widehat{\deg}_n(\overline{\mathcal{E}})
>       \le \sum_{i=1}^m \operatorname{rank}(\mathcal{G}_i)\bigl(\widehat{\mu}_{\max,n}(\overline{\mathcal{F}}_i) + h_{\mathrm{op}}(\phi_i)\bigr).
> $$
> 2. **（Bost–Chen 秩加强张量斜率不等式）** 设非零张量 $T \in \mathcal{E}\otimes_{{\mathcal{O}}_K}\mathcal{F}$ 视为线性映射 $\phi_T\colon \mathcal{E}_K^\vee \to \mathcal{F}_K$ 时秩为 $q \ge 1$，记 $\overline{\mathcal{L}}_T \coloneqq (KT \cap (\mathcal{E}\otimes\mathcal{F}))$ 为其生成的饱和秩 $1$ Hermite 子丛。则成立
>
> $$
> \widehat{\deg}_n(\overline{\mathcal{L}}_T)
>       \le \widehat{\mu}_{\max,n}(\overline{\mathcal{E}})
>         + \widehat{\mu}_{\max,n}(\overline{\mathcal{F}})
>         - \frac{1}{2}\ln q. \tag{19.15}
> $$
> 3. **（张量积最大斜率恒等式）** 在正交张量积度量下，两个半稳定 Hermite 向量丛的张量积仍半稳定，一般地成立精确等式
>
> $$
> \widehat{\mu}_{\max,n}(\overline{\mathcal{E}} \otimes \overline{\mathcal{F}})
>       = \widehat{\mu}_{\max,n}(\overline{\mathcal{E}}) + \widehat{\mu}_{\max,n}(\overline{\mathcal{F}}).
> $$

**证明.** (1) 令 $\mathcal{Q} \coloneqq \mathcal{E}/(\ker\phi_K \cap \mathcal{E})$（配商度量）与 $\mathcal{I} \coloneqq \phi(\mathcal{E})^{\mathrm{sat}} \subseteq \mathcal{F}$（配子度量），两者同秩 $r_0 \ge 1$，诱导整单射 $\bar\phi\colon \mathcal{Q} \hookrightarrow \mathcal{I}$ 满足 $\|\bar\phi_\sigma\|_{\mathrm{op}} = \|\phi_\sigma\|_{\mathrm{op}}$。对行列式映射 $\det\bar\phi\colon \det\mathcal{Q} \hookrightarrow \det\mathcal{I}$ 计算算术度数差：有限位整除性给出 $\ln\#(\mathcal{I}/\bar\phi(\mathcal{Q})) \ge 0$，无穷位每个奇异值不超过 $\|\phi_\sigma\|_{\mathrm{op}}$，故 $\|\det\bar\phi_\sigma\| \le \|\phi_\sigma\|_{\mathrm{op}}^{r_0}$，于是

$$
\widehat{\deg}_n(\overline{\mathcal{I}}) - \widehat{\deg}_n(\overline{\mathcal{Q}})
    = \frac{\ln\#(\mathcal{I}/\bar\phi(\mathcal{Q}))}{[K:{\mathbb{Q}}]}
      - \frac{1}{[K:{\mathbb{Q}}]}\sum_\sigma \ln\|\det\bar\phi_\sigma\|
    \ge -r_0\, h_{\mathrm{op}}(\phi).
$$

  同除以 $r_0$ 并由 $\widehat{\mu}_{\min,n}(\overline{\mathcal{E}}) \le \widehat{\mu}_n(\overline{\mathcal{Q}})$ 及 $\widehat{\mu}_n(\overline{\mathcal{I}}) \le \widehat{\mu}_{\max,n}(\overline{\mathcal{F}})$ 即得 (19.14)。滤波情形将上述单射估计逐项用于 $\phi_i\colon \overline{\mathcal{G}}_i \hookrightarrow \overline{\mathcal{F}}_i$ 并借助命题 19.2(2) 求和即证。

  (2) 记 $\mathcal{Q} \coloneqq \mathcal{E}^\vee/(\ker\phi_T \cap \mathcal{E}^\vee)$（配商度量）与 $\mathcal{I} \coloneqq \phi_T(\mathcal{E}_K^\vee)\cap \mathcal{F}$（配子度量），二者秩均为 $q$。由张量与线性映射的典范对应，自然配对 $\mathcal{L}_T \otimes_{{\mathcal{O}}_K} \mathcal{E}^\vee \to \mathcal{F}$ 诱导秩 $q$ 整单射 $\psi\colon \mathcal{L}_T \otimes_{{\mathcal{O}}_K} \mathcal{Q} \hookrightarrow \mathcal{I}$。在每个无穷位 $\sigma$ 上，取单位向量 $u \in \mathcal{L}_{T,\sigma}$（如 $u = T / \|T\|_\sigma$）；因 $\mathcal{Q}_\sigma \cong (\ker\phi_{T,\sigma})^\perp \subset \mathcal{E}_\sigma^\vee$ 且 $\mathcal{I}_\sigma \subset \mathcal{F}_\sigma$ 为等距嵌入，$\psi_\sigma(u \otimes \cdot)\colon \mathcal{Q}_\sigma \to \mathcal{I}_\sigma$ 的 $q$ 个奇异值恰为 $\sigma_1/\|T\|_\sigma, \dots, \sigma_q/\|T\|_\sigma$，其中 $\sigma_1, \dots, \sigma_q$ 为 $\phi_{T,\sigma}$ 的全部非零奇异值，满足 $\sum_{j=1}^q \sigma_j^2 = \|T\|_\sigma^2$。由 AM–GM 不等式，

$$
\|\det\psi_\sigma\|
    = \frac{\prod_{j=1}^q \sigma_j}{\|T\|_\sigma^q}
    \le \left(\frac{\frac{1}{q}\sum_{j=1}^q \sigma_j^2}{\|T\|_\sigma^2}\right)^{q/2}
    = q^{-q/2}.
$$

  故 $\widehat{\deg}_n(\overline{\mathcal{I}}) - \widehat{\deg}_n(\overline{\mathcal{L}}_T \otimes \overline{\mathcal{Q}}) \ge -\frac{1}{[K:{\mathbb{Q}}]}\sum_\sigma \ln(q^{-q/2}) = \frac{q}{2}\ln q$。结合命题 19.2(3) 知 $\widehat{\deg}_n(\overline{\mathcal{L}}_T\otimes\overline{\mathcal{Q}}) = q\widehat{\deg}_n(\overline{\mathcal{L}}_T) + \widehat{\deg}_n(\overline{\mathcal{Q}})$，同除以 $q$ 并由引理 19.4 之对偶等式 $-\widehat{\mu}_n(\overline{\mathcal{Q}}) = \widehat{\mu}_n(\overline{\mathcal{Q}^\vee}) \le \widehat{\mu}_{\max,n}(\overline{\mathcal{E}})$（因 $\mathcal{Q}^\vee \subseteq \mathcal{E}$ 为饱和子丛）与 $\widehat{\mu}_n(\overline{\mathcal{I}}) \le \widehat{\mu}_{\max,n}(\overline{\mathcal{F}})$，立得 (19.15)。

  (3) 下界 $\ge$ 取 $\overline{\mathcal{E}}$ 与 $\overline{\mathcal{F}}$ 的最大去稳定子丛之张量积立得；上界 $\le$ 先将 $\overline{\mathcal{E}}, \overline{\mathcal{F}}$ 沿各自 HN 滤过分解（结合第 18 章 Kempf–Ness 极小范数与多滤过半稳定原理，见习题 19.5），并利用对称幂与高阶外幂上的等距嵌入消去次要常数项即证。 $\blacksquare$

借助第 7 章 Minkowski 第二定理，Arakelov 算术度数可立即转化为小整张量截面的存在性保证，构成高维张量 Siegel 引理。

> [!IMPORTANT] 定理 19.15（张量 Minkowski–Siegel 引理与小截面下界）
> 设 $\overline{\mathcal{E}}$ 为 $\operatorname{Spec}{\mathcal{O}}_K$ 上秩 $r \ge 1$ 的 Hermite 向量丛，记数域判别式绝对值为 $|\Delta_K|$，$d_K \coloneqq [K:{\mathbb{Q}}]$。
>
> 1. **（Arakelov Minkowski 界）** 存在非零整截面 $s \in \mathcal{E}\setminus\{0\}$，使其对数无穷范数满足
>
> $$
> \frac{1}{d_K}\sum_{\sigma\colon K\hookrightarrow{\mathbb{C}}} \ln\|s\|_\sigma
>       \le -\widehat{\mu}_n(\overline{\mathcal{E}}) + \frac{1}{2}\ln\bigl(r\, |\Delta_K|^{1/d_K}\bigr). \tag{19.16}
> $$
> 2. **（高维张量 Siegel 引理）** 设 $\overline{\mathcal{T}} \coloneqq \overline{\mathcal{E}}_1\otimes\cdots\otimes\overline{\mathcal{E}}_k$ 为 $k$ 个 Hermite 向量丛的张量积（总秩 $R = \prod_{j=1}^k r_j$），$\phi\colon \mathcal{T} \to \mathcal{W}$ 为到 Hermite 向量丛 $\overline{\mathcal{W}}$ 的 ${\mathcal{O}}_K$-线性约束映射且像秩 $m \coloneqq \operatorname{rank}\phi(\mathcal{T}) < R$。则存在非零整张量解 $T \in \ker(\phi)\setminus\{0\}$，满足
>
> $$
> \begin{aligned}
> h_\infty(T)
>       &\le \frac{m}{R - m}\Bigl(\widehat{\mu}_{\max,n}(\overline{\mathcal{W}}) + h_{\mathrm{op}}(\phi)\Bigr)
>         - \frac{R}{R - m}\sum_{j=1}^k \widehat{\mu}_n(\overline{\mathcal{E}}_j) \\
>       &\quad + \frac{1}{2}\ln\bigl((R - m)|\Delta_K|^{1/d_K}\bigr).
> \end{aligned}
> $$

**证明.** (1) 将 $\mathcal{E}$ 经 Minkowski 嵌入置入 $N = r d_K$ 维实欧氏空间 $\mathcal{E}_{\mathbb{R}} \coloneqq \mathcal{E}\otimes_{\mathbb{Z}}{\mathbb{R}}$，赋予全体复嵌入求和内积 $\langle s, t\rangle_{\mathrm{Mink}} \coloneqq \sum_{\sigma\colon K\hookrightarrow{\mathbb{C}}}\langle s, t\rangle_\sigma$（复对坐标自动带 $\sqrt{2}$ 缩放因子），则其基本域余体积恰为 $\operatorname{covol}(\mathcal{E}) = |\Delta_K|^{r/2} e^{-\widehat{\deg}(\overline{\mathcal{E}})}$。在 $N$ 维欧氏球 $B_2^N(\rho)$（体积 $\omega_N\rho^N$）上应用第 7 章 Minkowski 凸体定理，结合初等界 $2\omega_N^{-1/N} \le \sqrt{N}$（对 $N=1,2,3$ 直接验证，大 $N$ 由 Stirling 公式 $2\omega_N^{-1/N} \sim \sqrt{2/(\pi e)}\sqrt{N}$ 保证），得非零 $s \in \mathcal{E}$ 使

$$
\sum_{\sigma\colon K\hookrightarrow{\mathbb{C}}} \|s\|_\sigma^2
    = \|s\|_{\mathrm{Mink}}^2
    \le N\,\operatorname{covol}(\mathcal{E})^{2/N}
    = r d_K |\Delta_K|^{1/d_K} e^{-2\widehat{\mu}_n(\overline{\mathcal{E}})}.
$$

  对诸 $\|s\|_\sigma^2$ 用 AM–GM 不等式并取 $\frac{1}{2}\ln$ 即得 (19.16)。

  (2) 令 $\overline{\mathcal{K}} \coloneqq \ker(\phi)$（饱和子丛，秩 $R - m$）与 $\overline{\mathcal{I}} \coloneqq \phi(\mathcal{T})^{\mathrm{sat}} \subseteq \overline{\mathcal{W}}$（秩 $m$）。由命题 19.2(2) 与 (3)，$\widehat{\deg}_n(\overline{\mathcal{K}}) = R\sum_{j=1}^k \widehat{\mu}_n(\overline{\mathcal{E}}_j) - \widehat{\deg}_n(\overline{\mathcal{T}}/\overline{\mathcal{K}})$。对单射 $\bar\phi\colon \overline{\mathcal{T}}/\overline{\mathcal{K}} \hookrightarrow \overline{\mathcal{I}}$ 应用定理 19.14(1) 得 $\widehat{\deg}_n(\overline{\mathcal{T}}/\overline{\mathcal{K}}) \le \widehat{\deg}_n(\overline{\mathcal{I}}) + m\, h_{\mathrm{op}}(\phi) \le m\bigl(\widehat{\mu}_{\max,n}(\overline{\mathcal{W}}) + h_{\mathrm{op}}(\phi)\bigr)$。将所得 $-\widehat{\mu}_n(\overline{\mathcal{K}})$ 代入 (1) 中式 (19.16)，注意 $\frac{1}{d_K}\sum_\sigma \ln\|T\|_\sigma = h_\infty(T)$，即证。 $\blacksquare$

### 19.3.2 向丢番图超越性与算术复杂度的终端传递接口

算术张量几何的最终落脚点在于把上述局部–全局比较与斜率界转化为具体数论与计算复杂度问题的定量障碍。

> [!IMPORTANT] 命题 19.16（算术张量几何的双轨终端传递接口）
> 1. **（丢番图高度与超越性接口 $\to$ 第 20 章）** 设数域 $K$ 上非零代数张量 $T$ 的对数高度（含分母）不超过 $H$，在选定嵌入 $\iota\colon K \hookrightarrow {\mathbb{C}}$ 处高度逼近高成本共享指标张量 $Y$（成本 $w(Y)$），而在局部次数和占比为 $\rho = \sum_{v \in \Sigma} n_v$ 的一组选中位 $\Sigma$ 上，$T$ 均落入误差 $2^{-Q}$ 内且参数化多项式族谱上界一致不超过 $w(Y) - g$（$g > 0$，其余全部共轭容许谱界 $w(Y) + 1$）。选取适当乘子 $\xi \in K$ 对张量幂 $T^{\otimes n}$ 逐项取域迹 $G \coloneqq \operatorname{Tr}_{K/{\mathbb{Q}}}(\xi T^{\otimes n})$，使 $G \in 2^q{\mathbb{Z}}$ 整除、保留 $\iota$ 位贡献并压低非选中位误差；将分解 $Y^{\otimes n} = Z_n + G - R_n$ 代入定理 19.7，在增长与精度条件下排除满足 $\rho Q \ge H / g^4$ 的无限逼近序列。与定理 19.10 及定理 19.12 联立，即为第 20 章复与 $p$-进 Schanuel 猜想、有效截断 Vojta 高度不等式及 $abc$ 路线的核心冲突引擎。
> 2. **（代数电路与算术复杂度下界接口 $\leftrightarrow$ 卷九·第 20 章）** 固定竖直方向 $e$ 与开半圆内闭扇区 $I \subset \{n \in S^1 : n\cdot e > 0\}$，定义角度测度 $\mathrm{d}\omega(n) \coloneqq \frac{1}{2}(n\cdot e)\mathrm{d}\theta$。在有限环序列极限上，对高度窗函数 $F(n, r) \ge 0$ 与多项式 $Q(X) = \sum_\nu c_\nu X^\nu$（记非常数项最小重标定赋值为 $\beta \coloneqq \min_{\nu \ne 0}\lim_b b\operatorname{val}(c_{\nu, b})$），定理 19.12 在扇区细分上的读数容量可加性导出：当独立自由输入仅记录于高度零处时，窗 $F$ 测量 $Q$ 的信息增量精确等于
>
> $$
> \operatorname{Inc}_I(F;\, Q)
>       = \int_I \int_0^\infty \bigl(F(n, r) - \beta / r\bigr)_+\,\frac{\mathrm{d} r}{r}\,\mathrm{d}\omega(n). \tag{19.17}
> $$
>
>     对有限秩自由 ${\mathbb{Z}}$-代数上的整系数代数电路，通过将乘法门沿扇区细分追踪读数增量并用熵界控制残余进位（carry）成本，即可从输出张量的几何容量缺口反推出电路乘法复杂度与矩阵乘法指数 $\omega$ 的算术障碍。

#### 例 19.17（切割秩失灵与素数位局部损耗）

  **(a) 单位等边三角形上的切割秩盲区**：在单位等边三角形顶点 $S = \{x, w, y\}$ 上比较三方共享标签张量 $Y \coloneqq D_S(d) = \sum_{j=1}^d e_j\otimes e_j\otimes e_j$ 与小 Coppersmith–Winograd 张量

$$
U \coloneqq \sum_{j=2}^d \bigl(e_1\otimes e_j\otimes e_j + e_j\otimes e_1\otimes e_j + e_j\otimes e_j\otimes e_1\bigr)
    \qquad (d \ge 2).
$$

  将三顶点按任意二部切割压扁为矩阵，$Y$ 与 $U$ 的矩阵秩均精确等于 $d$，故仅看切割秩完全无法区分二者。然而在平面谱泛函下，$\Delta(S) = 3/2$，故 $w(Y) = \frac{3}{2}\log_2 d$；而 $U$ 是三条单位长连线（各维数 $d-1$、第三点附固定向量 $e_1$）之直和经局部加法限制而成，故 $P(U) \le \log_2(d-1) + \frac{3}{2}\log_2 3$。二者之差随 $d \to \infty$ 以 $\frac{1}{2}\log_2 d$ 速率趋于 $+\infty$。

  **(b) 本原整矩阵的非平凡 $p$-进损耗**：取 $T = \operatorname{diag}(1, p^m)$（$m \ge 1$），虽矩阵元素互素（本原），但在双点单位距下 $H(T) = \ln 2$，而 $p$ 处局部值为 $P_\lambda(T) = \ln(1 + p^{-m\lambda})$，局部损耗为 $\ln\frac{2}{1 + p^{-m\lambda}} > 0$（当 $\lambda \to \infty$ 趋近 $\ln 2$，即模 $p$ 秩从 $2$ 降至 $1$ 的对数损失），严格受右侧阿基米德高度 $\lambda\ln\sqrt{1 + p^{2m}} \approx m\lambda\ln p$ 控制。

#### 例 19.18（Bost–Chen 秩加强斜率不等式的紧性验证）

  在 ${\mathbb{Q}}$ 上取标准半稳定丛 $\overline{\mathcal{E}} = \overline{\mathcal{F}} = ({\mathbb{Z}}^q, \|\cdot\|_2)$，此时 $\widehat{\mu}_{\max}(\overline{\mathcal{E}}) = \widehat{\mu}_{\max}(\overline{\mathcal{F}}) = 0$。考察恒等张量 $T = \sum_{i=1}^q e_i \otimes e_i \in {\mathbb{Z}}^q \otimes {\mathbb{Z}}^q$：其坐标全为 $0, 1$ 故为本原饱和截面，矩阵秩为 $q$，Frobenius 范数 $\|T\|_F = \sqrt{q}$。于是 $\widehat{\deg}(\overline{{\mathbb{Z}} T}) = -\ln\sqrt{q} = -\frac{1}{2}\ln q$，恰在定理 19.14(2) 之 (19.15) 中取得精确等号；对比之下，忽略秩 $q$ 的朴素斜率和上界仅为 $0$，丢失了随秩对数增长的 $-\frac{1}{2}\ln q$ 负余量。

> [!WARNING] 算术张量几何中的三类常见误区
> 1. **误将二部切割秩当作多体张量的完备下界**：如例 19.17(a) 所示，小 Coppersmith–Winograd 张量与三点共享标签在所有二部切割上同秩，必须使用平面凸包半周长 $W(S)$ 驱动的张量泛函才能捕捉真实容量差。
> 2. **误以为本原整张量在有限位无损耗，或遗漏高秩截面的 $-\frac{1}{2}\ln q$ 修正**：整矩阵 $\operatorname{diag}(1, p^m)$ 虽最大公因数为 $1$，但在素数 $p$ 处模约化降秩，贡献正损耗 $\ln\frac{2}{1+p^{-m\lambda}}$；同样地，在 $\overline{\mathcal{E}}\otimes\overline{\mathcal{F}}$ 中高秩本原张量的 Arakelov 度数必然额外下移至少 $\frac{1}{2}\ln q$。
> 3. **混淆单张量比较与同时 Adèle 比较的测度耦合**：若在多步构造或不同尺度 $\lambda$ 上对每个张量独立调用单点上确界再以三角不等式累加，误差常数将随步数指数膨胀；必须依赖定理 19.12 中同一实现 $(v, P_1)$ 经缩放律 (19.11) 的同步求值。

## 19.4 计算镜像、多维视角贯通与本章习题

本节以可运行的精确有理数与数值算法镜像检验 ${\mathbb{Q}}$ 上 Hermite 向量丛的 Arakelov 度数、Harder–Narasimhan 多边形、张量积斜率与多素数 Adèle 损耗平衡，随后收束跨卷架构并给出 6 道分层习题。

### Python (`fractions` / `numpy`)：Hermite 格 HN 多边形、张量积与 Adèle 比较检验

```python
import math
from fractions import Fraction
import numpy as np

# (1) 2D Hermite vector bundle on Q: Arakelov degree, basis invariance and HN polygon
def arakelov_deg_from_gram(G):
    det_val = float(np.linalg.det(G))
    assert det_val > 0
    return -0.5 * math.log(det_val)

def gauss_reduce_2d(G):
    # Exact Gauss reduction on Gram matrix to find shortest nonzero lattice vector
    B = np.eye(2, dtype=int)
    G_cur = G.astype(float).copy()
    while True:
        if G_cur[1, 1] < G_cur[0, 0]:
            B[:, [0, 1]] = B[:, [1, 0]]
            G_cur = B.T @ G @ B
        mu = round(G_cur[0, 1] / G_cur[0, 0])
        if mu == 0:
            break
        B[:, 1] -= mu * B[:, 0]
        G_cur = B.T @ G @ B
    return B, G_cur

# Non-standard Gram matrix G with det(G) = 1 and shortest norm 1/2
G_ex = np.array([[0.25, 0.25], [0.25, 4.25]], dtype=float)
deg_E = arakelov_deg_from_gram(G_ex)
B_red, G_red = gauss_reduce_2d(G_ex)
mu_max_E = -0.5 * math.log(G_red[0, 0])
hn_poly = [(0, 0.0), (1, mu_max_E), (2, deg_E)]
assert abs(deg_E) < 1e-12
assert abs(mu_max_E - math.log(2.0)) < 1e-12
# Verify product-formula invariance under unimodular change U in GL2(Z)
U = np.array([[2, 3], [1, 2]], dtype=float)
assert abs(arakelov_deg_from_gram(U.T @ G_ex @ U) - deg_E) < 1e-12
print(f"2D HN polygon vertices: {[(r, round(d, 5)) for r, d in hn_poly]}")

# (2) Tensor product degree identity and Bost-Chen rank sharpening on rank-q tensor
G_F = np.array([[2.0, 0.5], [0.5, 1.25]], dtype=float)
deg_F = arakelov_deg_from_gram(G_F)
_, G_F_red = gauss_reduce_2d(G_F)
mu_max_F = -0.5 * math.log(G_F_red[0, 0])
G_EF = np.kron(G_ex, G_F)
deg_EF = arakelov_deg_from_gram(G_EF)
assert abs(deg_EF - (2 * deg_E + 2 * deg_F)) < 1e-11
# Check rank-2 identity tensor T = e1 x f1 + e2 x f2 inside E x F
T_mat = np.eye(2)
T_vec = T_mat.reshape(-1)
norm_T = math.sqrt(float(T_vec @ G_EF @ T_vec))
deg_LT = -math.log(norm_T)
rhs_bc = mu_max_E + mu_max_F - 0.5 * math.log(2.0)
assert deg_LT <= rhs_bc + 1e-12
print(f"Tensor deg={deg_EF:.5f} == 2*degE+2*degF; deg(L_T)={deg_LT:.5f} <= BC={rhs_bc:.5f}")

# (3) 3rd-order integer tensor on Z2x2x2: Arakelov degree and per-place Adelic loss
T3 = np.array([[[2, 0], [0, 6]], [[0, 10], [15, 0]]], dtype=int)
frob_T3 = float(np.linalg.norm(T3.astype(float)))
# Standard bundle E1 x E2 x E3 = (Z2, I)x3 has deg = 0 and mu max = 0
deg_LT3 = -math.log(frob_T3)
assert deg_LT3 <= 0.0

def padic_val(n, p):
    v = 0
    n = abs(int(n))
    while n > 0 and n % p == 0:
        n //= p
        v += 1
    return v

def smith_2x4_factors(M):
    # Exact Smith invariant factors of a 2x4 integer matrix via gcd of 1x1 and 2x2 minors
    g1 = 0
    for val in M.reshape(-1):
        g1 = math.gcd(g1, int(val))
    g2 = 0
    for c1 in range(4):
        for c2 in range(c1 + 1, 4):
            det2 = int(M[0, c1]) * int(M[1, c2]) - int(M[0, c2]) * int(M[1, c1])
            g2 = math.gcd(g2, det2)
    assert g1 > 0 and g2 > 0 and g2 % g1 == 0
    return [g1, g2 // g1]

def adelic_loss_check(smith_factors, frob_norm, label, primes=(2, 3, 5)):
    q = len(smith_factors)
    print(f"Adelic check [{label}] Smith={smith_factors}, ||T||F={frob_norm:.4f}:")
    for lam in (0.5, 1.0, 2.0):
        total_loss = 0.0
        for p in primes:
            denom = sum(p ** (-lam * padic_val(d, p)) for d in smith_factors)
            total_loss += math.log(q / denom)
        bound = lam * math.log(frob_norm)
        bc_bound = bound - 0.5 * lam * math.log(q)
        assert total_loss <= bc_bound + 1e-12
        print(f"  lam={lam:.1f}: sum_p loss={total_loss:.5f} <= BC={bc_bound:.5f} <= lam*ln||T||F={bound:.5f}")

# Check all three mode flattenings (2x4) of the 3-tensor T3 at p = 2, 3, 5
for mode in range(3):
    flat = np.moveaxis(T3, mode, 0).reshape(2, 4)
    sf = smith_2x4_factors(flat)
    adelic_loss_check(sf, frob_T3, f"T3-mode{mode}")

# Also check diag(1, 6, 30) (Smith factors 1 | 6 | 30) and product formula for 18/35
A_diag = np.diag([1, 6, 30])
adelic_loss_check([1, 6, 30], float(np.linalg.norm(A_diag, "fro")), "diag(1,6,30)")

q_rat = Fraction(18, 35)
pf_sum = math.log(abs(float(q_rat)))
for p in (2, 3, 5, 7):
    vp = padic_val(q_rat.numerator, p) - padic_val(q_rat.denominator, p)
    pf_sum += -vp * math.log(p)
assert abs(pf_sum) < 1e-12
print(f"Product formula balance for 18/35: {pf_sum:.2e}")
```

> [!NOTE] 多维视角与跨卷贯通：从 Arakelov 斜率到算术张量前沿
> 1. **卷内收束**：本章将第 7 章 Minkowski/Siegel 格几何、第 10 章 Adèle 乘积公式、第 15 章 Arakelov 算术度数、第 16 章 $p$-进 Hodge 滤过与第 17–18 章 Strassen 张量渐近谱和平均宽度定价熔铸为统一的算术张量几何框架，证明了标量乘积公式与高维张量斜率不等式实为同一 Adèle 比较原理在不同阶数下的表现。
> 2. **向下输出**：定理 19.7、定理 19.10 与定理 19.12 直接驱动第 20 章复与 $p$-进 Schanuel 猜想、Vojta 高度不等式及 $abc$ 路线的核心高度冲突构造，并经由命题 19.16(2) 与卷九·第 20 章代数复杂度和矩阵乘法下界无缝对接。

## 本章习题

1. **19.1** **[基础]**  验证 ${\mathbb{Q}}$ 上一维 Hermite 线丛 $\overline{\mathcal{L}} = ({\mathbb{Z}}, \|\cdot\|)$ 的 Arakelov 算术度数 $\widehat{\deg}(\overline{\mathcal{L}}) = -\ln\|1\|$ 在基变换 $1 \mapsto q \in {\mathbb{Q}}^\times$（按分式理想 $q{\mathbb{Z}}$ 逐素数计入全部有限位贡献）下严格不变，说明其与 ${\mathbb{Q}}$ 上乘积公式等价，并推广至任意数域 $K$ 上秩 $1$ Hermite 线丛。
2. **19.2** **[基础]**  考虑 ${\mathbb{Q}}$ 上二维 Hermite 向量丛 $\overline{\mathcal{E}} = ({\mathbb{Z}}^2, G)$，其无穷位内积由非标准正定 Gram 矩阵

$$
G = \begin{pmatrix} 1/4 & 1/4 \\ 1/4 & 17/4 \end{pmatrix}
$$

  给出（$\|x\|^2 = x^\top G x$）。手算 $\widehat{\deg}(\overline{\mathcal{E}})$、最短非零格向量与最大斜率 $\widehat{\mu}_{\max}(\overline{\mathcal{E}})$，判定 $\overline{\mathcal{E}}$ 是否半稳定，并写出其 Harder–Narasimhan 滤过与 HN 多边形的全部顶点坐标。
3. **19.3** **[进阶]**  设 $\overline{\mathcal{E}}, \overline{\mathcal{F}}$ 为数域 $K$ 上秩分别为 $r, s$ 的 Adèle Hermite 向量丛（有限位取 ${\mathcal{O}}_{K_{\mathfrak{p}}}$-格张量积，无穷位取正交张量积范数）。逐位验证行列式映射 $\det(\mathcal{E}\otimes\mathcal{F}) \cong (\det\mathcal{E})^{\otimes s}\otimes(\det\mathcal{F})^{\otimes r}$ 为全位等距同构，由此完整证明张量积算术度数公式 $\widehat{\deg}(\overline{\mathcal{E}}\otimes\overline{\mathcal{F}}) = s\,\widehat{\deg}(\overline{\mathcal{E}}) + r\,\widehat{\deg}(\overline{\mathcal{F}})$。
4. **19.4** **[进阶]**  设 $\overline{\mathcal{E}} = ({\mathbb{Z}}^2, \|\cdot\|)$ 为 ${\mathbb{Q}}$ 上二维 Hermite 向量丛，其关于单位圆盘 $B = \{x \in {\mathbb{R}}^2 : \|x\| \le 1\}$ 的逐次极小为 $0 < \lambda_1 \le \lambda_2$。定义小向量对数计数 $h^0(\overline{\mathcal{E}}) \coloneqq \ln\#\{v \in {\mathbb{Z}}^2 : \|v\| \le 1\}$。利用第 7 章 Minkowski 第二定理证明下界

$$
h^0(\overline{\mathcal{E}}) \ge \max\Bigl(0,\; \widehat{\mu}_{\max}(\overline{\mathcal{E}}),\; \widehat{\deg}(\overline{\mathcal{E}}) + \ln\frac{\pi}{16}\Bigr),
$$

  并借助 Blichfeldt 体积原理将末项常数进一步收紧为 $\widehat{\deg}(\overline{\mathcal{E}}) + \ln\frac{\pi}{4}$。
5. **19.5** **[挑战]**  证明双滤过有限维向量空间张量积的 Harder–Narasimhan 斜率比较引理（Faltings–Bost 经典步）：设域 $k$ 上有限维向量空间 $V, W$ 分别装备一对有限降 ${\mathbb{R}}$-滤过 $(\mathcal{F}_1^\bullet, \mathcal{F}_2^\bullet)$ 与 $(\mathcal{G}_1^\bullet, \mathcal{G}_2^\bullet)$，对任意非零子空间 $U \subseteq V$ 定义度数 $\deg(U) \coloneqq \sum_{\alpha=1}^2 \sum_{t\in{\mathbb{R}}} t\dim\operatorname{gr}^t_{\mathcal{F}_\alpha|_U} U$ 与斜率 $\mu(U) \coloneqq \deg(U)/\dim U$。证明：(1) $V$ 存在同时适配于 $\mathcal{F}_1^\bullet$ 与 $\mathcal{F}_2^\bullet$ 的基；(2) $V \otimes_k W$ 在诱导张量积双滤过下的最大、最小斜率严格满足 $\mu_{\max}(V\otimes_k W) = \mu_{\max}(V) + \mu_{\max}(W)$ 与 $\mu_{\min}(V\otimes_k W) = \mu_{\min}(V) + \mu_{\min}(W)$，从而两个半稳定双滤过空间的张量积仍半稳定。
6. **19.6** **[编程]**  编写自包含 Python（`numpy`/`sympy`）脚本：随机生成若干低秩（$q = 2$）与满秩的 $4\times 4$ 整数矩阵及 $2\times 2\times 2$ 低秩整数张量，在 $p \in \{2, 3, 5, 7\}$ 与无穷位上计算：(1) Smith 不变因子诱导的 Adèle 总局部损耗与阿基米德 Frobenius 高度界 $\lambda\ln\|T\|_F$ 的紧度差；(2) 将矩阵/张量展平视为标准 Hermite 丛 $\overline{\mathcal{E}}\otimes\overline{\mathcal{F}}$ 中秩 $q$ 截面，比较其 Arakelov 度数 $\widehat{\deg}(\overline{{\mathbb{Z}} T})$ 相对于朴素斜率上界与 Bost–Chen 秩加强斜率界 $-\frac{1}{2}\ln q$ 的紧度差，并给出统计输出与断言校验。
