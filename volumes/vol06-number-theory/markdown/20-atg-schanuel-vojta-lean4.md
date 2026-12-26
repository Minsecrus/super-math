# 第 20 章 算术张量几何应用：Schanuel、Vojta、abc/弱 BSD 路线与 Lean 4 核验

> [!TIP] 以算术张量比较组织超越性、丢番图高度与形式化验证链路
> 本章将第 17–19 章建立的张量渐近谱、欧氏平均宽度定价与算术张量几何（ATG）同步 Adèle 比较框架落实到数论最核心的超越性与丢番图高度问题，并以形式化核验收束全卷。下文把复与 $p$-进微分秩等式、有效截断 Vojta 不等式及几何例外集猜想作为假设，分别说明其推论。所述张量几何路线只介绍关键步骤，不构成这些假设的完整证明。
>
> 1. **复与 $p$-进 Schanuel 路线**：把指数关系转化为相对同调路径积分与微分缺损形式，借助 $2$-进 Galois 轨道高度界、喷射阶滤过与同步 Adèle 比较探讨复与 $p$-进 Schanuel 不等式，并推导复 Schanuel 猜想蕴含的四指数猜想等结论；
> 2. **Vojta、强 Bombieri–Lang 与 $abc$ 依赖链**：从含截断计数函数与对数根判别式的有效 Vojta 高度不等式出发，刻画对数一般型簇的几何例外轨迹与强 Bombieri–Lang 有限性，并梳理至 $abc$ 猜想、有效 Mordell、无 Landau–Siegel 零点与 Szpiro/弱 BSD 接口的清晰推导链及常量有效性边界；
> 3. **Lean 4 形式化与依赖审计协议**：对接卷二第 16 章与卷四第 18 章，给出张量预序半环、渐近谱点、Arakelov 过滤模与高度不等式的类型类签名，以及零 `sorryAx`、零 `native_decide` 与防规范漂移的四级审计规程。

## 20.1 复与 $p$-进 Schanuel 猜想的张量几何路线

第 9 章以 Hermite–Lindemann 与 Baker 对数线性型展示了“辅助多项式 + 整数下界 + 解析衰减”这一超越数论范式。然而 Lindemann–Weierstrass 要求所有指数自变量皆为代数数，Baker 定理虽给出有效下界，也仅控制对数的**线性**组合而无法排除一般高次多项式关系。将自变量与指数值一并纳入超越次数计数，即得 **Schanuel 猜想**（Schanuel's conjecture）。

对任意复向量 $z = (z_1, \dots, z_m) \in {\mathbb{C}}^m$，记其有理张成维数（即有理秩）为 $\mathrm{rk}_{\mathbb{Q}}(z) \coloneqq \dim_{\mathbb{Q}}\langle z_1, \dots, z_m\rangle_{\mathbb{Q}}$，并记 $e^z \coloneqq (e^{z_1}, \dots, e^{z_m}) \in ({\mathbb{C}}^\times)^m$。令 $\mathrm{d} \colon {\mathbb{C}} \to \Omega^1_{{\mathbb{C}}/{\mathbb{Q}}}$ 为 ${\mathbb{C}}$ 在 ${\mathbb{Q}}$ 上的泛 Kähler 微分（不要求连续性），对每个 $u \in {\mathbb{C}}$ 定义**指数微分缺损形式**（exponential differential discrepancy）

$$
w(u) \coloneqq \mathrm{d} u - \frac{\mathrm{d}(e^u)}{e^u} \in \Omega^1_{{\mathbb{C}}/{\mathbb{Q}}}. \tag{20.1}
$$

映射 $u \mapsto w(u)$ 是 ${\mathbb{Q}}$-线性的（因 $e^{u+v} = e^u e^v$ 且对任意有理数 $q$ 有 $w(qu) = q w(u)$），它精确度量抽象域导子违背链式法则 $\delta(e^u) = e^u \delta(u)$ 的程度。

> [!IMPORTANT] 定理 20.1（由微分秩假设推出复 Schanuel 猜想）
> 假设对任意 $z = (z_1, \dots, z_m) \in {\mathbb{C}}^m$，指数微分缺损形式张成的复子空间维数满足精确等式
>
> $$
> \dim_{\mathbb{C}} \bigl\langle w(z_1), \dots, w(z_m) \bigr\rangle_{\mathbb{C}} = \mathrm{rk}_{\mathbb{Q}}(z). \tag{20.2}
> $$
>
>   则有 Schanuel 猜想中的超越次数下界
>
> $$
> \mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(z_1, \dots, z_m, e^{z_1}, \dots, e^{z_m}) \ge \mathrm{rk}_{\mathbb{Q}}(z). \tag{20.3}
> $$
>
>   若 $z_1, \dots, z_n \in {\mathbb{C}}$ 在 ${\mathbb{Q}}$ 上线性无关，则 $\mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(z_1, \dots, z_n, e^{z_1}, \dots, e^{z_n}) \ge n$。

**证明要点.** 先确认 (20.2) 蕴含 (20.3)：由定义，$w(z_1), \dots, w(z_m)$ 均落在由 $\mathrm{d} z_1, \dots, \mathrm{d} z_m, \mathrm{d}(e^{z_1}), \dots, \mathrm{d}(e^{z_m})$ 张成的 ${\mathbb{C}}$-子空间内，后者的维数恰等于 $\mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(z, e^z)$。从几何上看，记 $V \subset {\mathbb{G}_a}^m \times {\mathbb{G}_m}^m$ 为 $(z, e^z)$ 在 ${\mathbb{Q}}$ 上的 Zariski 轨迹，则指数图 $\Gamma_m$ 在 $(z, e^z)$ 附近的局部方程为 $Z_j - z_j - \log(Y_j / e^{z_j}) = 0$；(20.2) 断言这些局部方程限制到 $V$ 上的微分恰具满秩 $\mathrm{rk}_{\mathbb{Q}}(z)$。若整数行向量 $u$ 满足 $uz=0$，则在 $V$ 上有 $uZ=0$ 与 $Y^u=1$，因此局部方程相应的线性组合恒为零（所取对数在中心为零）。只需保留对应于一组有理基的方程，故由隐函数定理 $V^{\mathrm{an}} \cap \Gamma_m$ 在 $(z, e^z)$ 处光滑且局部维数为 $\dim V - \mathrm{rk}_{\mathbb{Q}}(z)$（(20.3) 取等当且仅当 $(z, e^z)$ 是该交截的孤立点）。

  至于假设 (20.2) 本身，算术张量几何路线可分为以下四步。

1. **周期积分表述与极小反例约化**：将每个自变量表为沿路径 $u(s) = e^{s z_j}$（$0 \le s \le 1$）的相对同调周期积分 $z_j = \int_1^{e^{z_j}} \frac{\mathrm{d} u}{u}$，并添入回路周期 $\theta \coloneqq 2\pi i$（满足 $w(\theta) = \mathrm{d}\theta$）。若 (20.2) 失败，取最短的 ${\mathbb{Q}}$-线性无关元组 $(\theta, z_1, \dots, z_s)$ 使其微分向量 $(\mathrm{d}\theta, w(z_1), \dots, w(z_s))$ 复线性相关。将这组微分作用在所有 ${\mathbb{Q}}$-导子上，所得像空间不含非零向量 $(0,m)$（$m\in{\mathbb{Z}}^s$）。事实上，投影掉 ${\mathbb{C}}(0,m)$ 相当于将 $z$ 换成 $s-1$ 个独立整线性组合。由极小性，投影后像为 $s$ 维，而原像空间因微分相关至多为 $s$ 维，故投影在其上单射。
2. **全代数端点的 $2$-进 Galois 轨道检验**：若全部端点 $y_j \coloneqq e^{z_j} \in {\overline{\mathbb{Q}}}^\times$ 皆为代数数，取含 $i$ 与各 $y_j$ 的数域 $K$。在 $({\mathbb{G}_m}, \{1, y_j\})$ 的 $2$-进相对同调中，$\operatorname{Gal}({\overline{\mathbb{Q}}}/K)$ 对回路 $\theta$ 作标量伸缩并对每条路径加上 $\theta$ 的 ${\mathbb{Z}}_2$-倍数；由此在有界次数的伸缩–平移坐标多项式空间上诱导出对偶求值平移。其 $2$-进轨道在 ${\mathbb{Q}}_2$ 上张成全对偶空间，经逆周期比较与固定直线检验直接排除 $(\theta, z_1, \dots, z_s)$ 间存在任何非零 ${\mathbb{Q}}$-多项式关系，从而迫使至少存在一个超越端点（不妨设 $y_1 \notin {\overline{\mathbb{Q}}}$）。
3. **仿射群局部映射与留数矛盾归约**：令 $(t, z, y)$ 在原始点 $(\theta, z, e^z)$ 的代数轨迹上变动，定义局部仿射变换坐标

$$
(a, b) \coloneqq \left(\frac{t}{\theta},\; \frac{z - \log y}{\theta}\right),
$$

    选取使 $\log(e^{z_j})=z_j$ 的局部分支，在原始点处该映射的微分恰为 $\theta^{-1}(\mathrm{d}\theta, w(z_1), \dots, w(z_s))$。若能在局部像中嵌入某个移动 $y_1$ 的代数子群芽，则在射影模型上沿 $y_1$ 的零点或极点取留数将产生首坐标为零的非零整向量，与极小性矛盾。
4. **喷射消失阶滤过与同步 Adèle 比较**：为迫使局部像包含该子群芽，在解析分支上取代数近似点及其 Galois 共轭，限制次数 $\le d$ 的群上多项式到“子群芽 $\cap$ 局部像”并按原点消失阶构造横截滤过，在水平 $L d$ 处截断。一方面，若局部像未包含该子群芽，则除 $O_L(1/d)$ 比例基向量外其余截断消失阶皆达 $L d$，故平均截断阶满足下界 $\ge L d - O_L(1)$。另一方面，调用第 19 章同步 Adèle 张量比较：将多项式求值与 $2$-进共轭格上的轨道高度指标组织为带平面位置的整数张量，由有限位期望损耗受阿基米德 Frobenius 高度控制的不等式，导出与截断倍数 $L$ 无关的一致上界 $\le C d$。取 $L > C$ 并令 $d$ 充分大即得矛盾。 $\blacksquare$

> **注 20.2（与第 9 章 Baker 及 Lindemann–Weierstrass 机制的对照）**：
  第 9 章的 Hermite–Lindemann 证明与 Baker 对数线性型定理均依赖**单一固定辅助多项式**在若干整数倍点处的零点重数估计，并用 Liouville 型乘积公式一次完成上下界冲突；但面对自变量与指数同时超越且未知代数次数的情形，单变量零点引理不足以分离多个未知共轭分支的耦合。上述算术张量几何路线则把“周期关系”编码为 $1$-动机相对同调上的 $2$-进与阿基米德双侧度量张量，用同步 Adèle 比较（第 19 章）一次性控制全体共轭处的平均喷射消失阶，从而摆脱对自变量代数性的限制。

> [!IMPORTANT] 推论 20.3（Schanuel 猜想的经典推论与四指数猜想）
> 假设复 Schanuel 不等式 (20.3) 成立，则有以下结论。
>
> 1. **（Lindemann–Weierstrass 回收）** 若代数数 $\alpha_1, \dots, \alpha_n \in {\overline{\mathbb{Q}}}$ 在 ${\mathbb{Q}}$ 上线性无关，则 $e^{\alpha_1}, \dots, e^{\alpha_n}$ 在 ${\mathbb{Q}}$ 上代数无关。
> 2. **（代数数对数的代数无关性）** 设 $\alpha_1, \dots, \alpha_n \in {\overline{\mathbb{Q}}}^\times$ 的对数 $\ln\alpha_1, \dots, \ln\alpha_n$ 在 ${\mathbb{Q}}$ 上线性无关，则 $\ln\alpha_1, \dots, \ln\alpha_n$ 在 ${\mathbb{Q}}$ 上代数无关；特别地，$\ln 2 / \ln 3$ 为超越数，且 $\pi$ 与全体素数的实对数 $\{\ln p : p \text{ 为素数}\}$ 共同在 ${\mathbb{Q}}$ 上代数无关。
> 3. **（四指数猜想）** 设 $x_1, x_2 \in {\mathbb{C}}$ 在 ${\mathbb{Q}}$ 上线性无关，$y_1, y_2 \in {\mathbb{C}}$ 亦在 ${\mathbb{Q}}$ 上线性无关，则四个数 $e^{x_1 y_1}, e^{x_1 y_2}, e^{x_2 y_1}, e^{x_2 y_2}$ 中至少有一个是超越数。
> 4. **（对称多项式与特殊值）** 若已知 $e$ 与 $\pi$ 在 ${\mathbb{Q}}$ 上代数无关（由习题 20.1 给出），则 $e + \pi$ 与 $e\pi$ 同样在 ${\mathbb{Q}}$ 上代数无关，从而二者均为超越数。

**证明.** (1) 因 $\alpha_1, \dots, \alpha_n \in {\overline{\mathbb{Q}}}$ 对域扩张仅贡献代数扩张，有

$$
\mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(e^{\alpha_1}, \dots, e^{\alpha_n})
    = \mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(\alpha_1, \dots, \alpha_n, e^{\alpha_1}, \dots, e^{\alpha_n}) \ge n,
$$

  故 $e^{\alpha_1}, \dots, e^{\alpha_n}$ 代数无关。

  (2) 令 $z_j \coloneqq \ln\alpha_j$，则 $e^{z_j} = \alpha_j \in {\overline{\mathbb{Q}}}$ 均为代数数，故 $\mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(\ln\alpha_1, \dots, \ln\alpha_n) = \mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(z_1, \dots, z_n, \alpha_1, \dots, \alpha_n) \ge n$。对 $\ln 2 / \ln 3$：若 $r_1 \ln 2 + r_2 \ln 3 = 0$（$r_1, r_2 \in {\mathbb{Q}}$），通分后取指数得 $2^{m_1} 3^{m_2} = 1$（$m_i \in {\mathbb{Z}}$），由算术基本定理必有 $m_1 = m_2 = 0$，故 $\ln 2, \ln 3$ 在 ${\mathbb{Q}}$ 上线性无关，从而代数无关，特别地比值 $\ln 2/\ln 3$ 非代数数。类似地，对 $i\pi$ 与任意有限个互异素数的实对数 $\ln p_1, \dots, \ln p_k$：在任意有理线性关系 $c_0(i\pi) + \sum_{j=1}^k c_j \ln p_j = 0$ 中取虚部得 $c_0 = 0$，再取指数得 $\prod p_j^{m_j} = 1$ 故全为零；又 $e^{i\pi} = -1 \in {\overline{\mathbb{Q}}}$、$e^{\ln p_j} = p_j \in {\overline{\mathbb{Q}}}$，故 $i\pi, \ln p_1, \dots, \ln p_k$ 代数无关，除以 $i \in {\overline{\mathbb{Q}}}^\times$ 不改变代数无关性。

  (3) 反设全部四个值 $\alpha_{ij} \coloneqq e^{x_i y_j}$ 均为代数数，则四个乘积 $z_{ij} \coloneqq x_i y_j$ 均为代数数对数。从 $\{z_{11}, z_{12}, z_{21}, z_{22}\}$ 中选取一组 ${\mathbb{Q}}$-线性基 $t_1, \dots, t_r$（$1 \le r \le 4$）。由 (2)，$t_1, \dots, t_r$ 在 ${\mathbb{Q}}$ 上代数无关。将每个 $z_{ij}$ 表为 $t_1, \dots, t_r$ 上的非零有理系数一次齐次多项式 $L_{ij}(t_1, \dots, t_r) \in {\mathbb{Q}}[T_1, \dots, T_r]$。因行列式 $z_{11} z_{22} - z_{12} z_{21} = (x_1 y_1)(x_2 y_2) - (x_1 y_2)(x_2 y_1) = 0$，由 $t_1, \dots, t_r$ 的代数无关性得多项式环 ${\mathbb{Q}}[T_1, \dots, T_r]$ 中的恒等式

$$
L_{11} L_{22} = L_{12} L_{21}.
$$

  非零一次齐次多项式 $L_{11}$ 在唯一分解整环 ${\mathbb{Q}}[T_1, \dots, T_r]$ 中不可约，故 $L_{11} \mid L_{12}$ 或 $L_{11} \mid L_{21}$。若 $L_{12} = q L_{11}$（$q \in {\mathbb{Q}}^\times$），代入 $t$ 得 $x_1 y_2 = q x_1 y_1$，即 $y_2 = q y_1$，与 $y_1, y_2$ 在 ${\mathbb{Q}}$ 上线性无关矛盾；若 $L_{21} = q L_{11}$，同理得 $x_2 = q x_1$，矛盾。

  (4) 设 $s_1 \coloneqq e + \pi,\ s_2 \coloneqq e\pi$。因 $e$ 与 $\pi$ 是首一二次多项式 $T^2 - s_1 T + s_2 = 0$ 的两根，扩张 ${\mathbb{Q}}(e, \pi)/{\mathbb{Q}}(s_1, s_2)$ 次数至多为 $2$，是代数扩张。由此

$$
\mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(e+\pi, e\pi) = \mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(e, \pi) = 2,
$$

  故 $e+\pi$ 与 $e\pi$ 在 ${\mathbb{Q}}$ 上代数无关，特别地二者皆为超越数。 $\blacksquare$

> **注 20.4（与模型论可判定性的跨卷衔接）**：
  在数理逻辑中（衔接卷二模型论框架），实闭域的一阶理论 $\mathrm{Th}({\mathbb{R}}, <, +, \cdot)$ 经量词消去是可判定的；向其添入实指数函数后得到的实指数域 $({\mathbb{R}}, <, +, \cdot, \exp)$ 具有模型完备性。实数情形的 Schanuel 不等式进一步保证：由有序域公理、可定义完备性公理以及微分公理 $\exp' = \exp, \exp(0) = 1$ 组成的递归可枚举公理系统是完备的，从而推出实指数域一阶理论的可判定性。

#### 例 20.5（特殊值塔 $\{e, \pi, e^\pi\}$ 的代数无关验证）

  假设 (20.3) 成立。取 $m = 3$ 与复元组 $(z_1, z_2, z_3) \coloneqq (1, i\pi, \pi)$。对应的指数元组为 $(e^{z_1}, e^{z_2}, e^{z_3}) = (e, -1, e^\pi)$。先验核有理秩：若 $q_1 \cdot 1 + q_2(i\pi) + q_3 \pi = 0$（$q_j \in {\mathbb{Q}}$），取虚部立刻得 $q_2 = 0$；再由第 9 章已知的 $\pi$ 的无理性（实则超越性）得 $q_1 = q_3 = 0$，故 $\mathrm{rk}_{\mathbb{Q}}(1, i\pi, \pi) = 3$。于是

$$
\mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(1, i\pi, \pi, e, -1, e^\pi)
    = \mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(i, \pi, e, e^\pi)
    = \mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(e, \pi, e^\pi) \ge 3.
$$

  因生成元恰有 $3$ 个，故等号成立，即 $e, \pi, e^\pi$ 三者在 ${\mathbb{Q}}$ 上代数无关。还可添入 $\ln\pi$ 与 $\pi^e$。若 $\ln\pi=a/b$（$a,b\in{\mathbb{Z}},\ b>0$），则 $\pi^b=e^a$，矛盾。故 $(1,i\pi,\ln\pi)$ 的有理秩为 $3$，再次应用 (20.3) 得 $e,\pi,\ln\pi$ 代数无关。于是 $1,\pi,\ln\pi,e\ln\pi$ 作为四个不同的单项式有理线性无关，再添入 $i\pi$ 得有理秩 $5$。对这五个自变量应用同一不等式，利用 $\exp(e\ln\pi)=\pi^e$，得 $e,\pi,e^\pi,\ln\pi,\pi^e$ 共同代数无关。

现在转向非阿基米德侧。固定素数 $p$，令 ${\mathbb{C}}_p$ 为 $\overline{{\mathbb{Q}}}_p$ 的完备化（规范化赋值满足 $v_p(p) = 1$，$|x|_p = p^{-v_p(x)}$）。回忆第 1 章与第 16 章，$p$-进指数级数 $\exp_p(z) \coloneqq \sum_{j=0}^\infty z^j/j!$ 的精确开放收敛盘为

$$
D_p \coloneqq \left\{ z \in {\mathbb{C}}_p : v_p(z) > \frac{1}{p - 1} \right\}, \tag{20.4}
$$

且 $\exp_p \colon D_p \xrightarrow{\sim} 1 + D_p$ 为等距群同构，其逆由 $p$-进对数级数 $\log_p(1 + t) = \sum_{j=1}^\infty (-1)^{j-1} t^j / j$ 给出（特别地，对奇素数 $p \ge 3$ 有 $p{\mathbb{Z}}_p \subset D_p$，而对 $p = 2$ 因 $\frac{1}{2-1} = 1$，需取 $4{\mathbb{Z}}_2 \subset D_2$）。

> [!IMPORTANT] 定理 20.6（$p$-进 Schanuel 猜想的条件推论）
> 设 $p$ 为任意素数，$z = (z_1, \dots, z_n) \in D_p^n$，记 $\exp_p(z) \coloneqq (\exp_p(z_1), \dots, \exp_p(z_n))$。令 $\mathrm{d} \colon {\mathbb{C}}_p \to \Omega^1_{{\mathbb{C}}_p/{\mathbb{Q}}}$ 为泛导子，置 $\omega(u) \coloneqq \frac{\mathrm{d}\exp_p(u)}{\exp_p(u)} - \mathrm{d} u$。假设下述微分秩等式成立。
>
> 1. **（微分秩等式与 $p$-进超越次数下界）**
>
> $$
> \dim_{{\mathbb{C}}_p} \bigl\langle \omega(z_1), \dots, \omega(z_n) \bigr\rangle_{{\mathbb{C}}_p} = \mathrm{rk}_{\mathbb{Q}}(z),
> $$
>
>     从而
>
> $$
> \mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}\bigl(z_1, \dots, z_n, \exp_p(z_1), \dots, \exp_p(z_n)\bigr) \ge \mathrm{rk}_{\mathbb{Q}}(z). \tag{20.5}
> $$
>
>     特别地，若 $z_1, \dots, z_n \in p{\mathbb{Z}}_p$（$p \ge 3$）或 $4{\mathbb{Z}}_2$（$p = 2$）在 ${\mathbb{Q}}$ 上线性无关，则 $\mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(z_1,\dots,z_n,\exp_p(z_1),\dots,\exp_p(z_n)) \ge n$。
> 2. **（满秩点有限性）** 对任意定义在 ${\overline{\mathbb{Q}}}$ 上的闭代数簇 $V \subset {\mathbb{G}_a}^n \times {\mathbb{G}_m}^n$（维数 $D$），满足 $\mathrm{rk}_{\mathbb{Q}}(z) = D$ 的 $p$-进指数图点 $(z, \exp_p(z)) \in V \cap (D_p^n \times (1+D_p)^n)$ 仅有有限多个，且它们皆为简单孤立交点并落在一个共同的 ${\mathbb{Q}}_p$ 有限扩张内。

**证明要点.** 由微分秩等式推出超越次数下界与复情形相同。若有理秩为 $D$，则图点在 ${\overline{\mathbb{Q}}}$ 上的代数轨迹维数为 $D$，是 $V$ 的一个分支，图点为其光滑点且不在其他分支上。图方程的微分在此满秩，故交点简单孤立。为证有限性，令 $c=1/(p-1)$，在 $V$ 内取 $v_p(Z_i)\ge c,\ |Y_i|_p\le1,\ Y_i^p=\exp_p(p Z_i)$。右端在该闭盘上收敛，故所得刚性解析空间是 affinoid 空间，仅有有限个不可约分支。再加 $v_p(Z_i)>c,\ v_p(Y_i-1)>c$ 即恢复原指数图，因为在 $1+D_p$ 上取 $p$ 次幂单射。因此每个孤立点都是前述空间的零维分支，只有有限多个。方程定义在 ${\mathbb{Q}}_p$ 的某有限扩张上，零维分支的坐标在该域上代数，取合成域即得结论。

1. **微分秩假设的研究路线**：若要用反证法研究微分秩等式，先考虑最短的有理线性无关反例 $z \in D_p^n$（$y = \exp_p(z)$），则 $(y, z)$ 在 ${\overline{\mathbb{Q}}}$ 上的 Zariski 轨迹 $W$ 维数为 $n - 1$，且映射 $(Y, Z) \mapsto \log_p Y - Z$ 在 $(y, z)$ 处将 $W$ 映为 ${\mathbb{C}}_p^n$ 原点处的光滑超曲面芽（切线接触阶有统一上界）；若所有 $y_i \in {\overline{\mathbb{Q}}}$，则由另一个输入，即弱 $p$-进 Schanuel 假设（有理线性无关的代数数对数在 ${\mathbb{Q}}$ 上代数无关）知 $\dim W \ge n$，矛盾，故必有超越坐标（不妨设 $y_1 \notin {\overline{\mathbb{Q}}}$）。
2. **缩放、$\ell^m$ 标记与跨嵌入喷射长度比较**：将 $(y, z)$ 替换为 $(y^{p^k}, p^k z)$ 使其充分逼近 $(1, 0)$，在轨迹 $W$ 上取高度受控的代数近似点 $b$，并选取异于 $p$ 的辅助素数 $\ell$ 与乘性坐标的 $\ell^m$ 次根标记。选出维数 $h$ 的有理平移子空间 $H$ 及其坐标投影，对次数 $\le d$ 的 $h$ 元多项式 $P$，在 $b$ 的复嵌入处考察 $\textstyle P\bigl(\frac{\log Y_{\mathrm{sel}} - Z_{\mathrm{sel}}}{2\pi i}\bigr)$ 的阶数至 $R$ 的 Taylor 喷射。由于图像落在接触阶有界的超曲面内，要求 $1 \le i \le R$ 各层受限喷射为零至多施加 $O(R^h)$ 个独立条件；而在第二条解析弧（满足 $\log Y = Z$）上，每一层都重复测试同一个常数项 $P(0)$。
3. **同步 Adèle 长度界与 Fontaine 周期对照**：将多项式系数空间在跨嵌入 $p$-进与阿基米德估值下的对数阶数（长度）代入第 19 章同步 Adèle 比较定理，在标度参数 $\lambda$ 变化下取 $q=\binom{d+h}{h}$ 个标记，通过插值从平移后的常数项恢复全部系数。若每个标记带来的长度增益至少为 $wR$（$w>0$ 与 $d,R$ 无关），而总损耗至多为 $O(qd+R^h)$，则 $qwR=O(qd+R^h)$，即 $wR=O(d+R^h/q)$。取 $d=\lfloor R^{n/(n+1)}\rfloor$，由 $1\le h\le n$ 得 $R^h/q=O((R/d)^h)=o(R)$，矛盾。从第 16 章视角看，在 $p$-进 Hodge 理论中 Fontaine 周期环 $\mathbf{B}_{\mathrm{cris}} \subset \mathbf{B}_{\mathrm{dR}}$ 内的分圆周期 $t = \log[\varepsilon]$ 扮演复回路周期 $2\pi i$ 的算术角色，而 $\exp_p$ 仅在 $D_p$ 上收敛。由 (2) 对图点的代数轨迹应用满秩有限性可知，当某个自变量在 ${\mathbb{Q}}_p$ 上超越时，(20.5) 不能取等，故下界提升至 $\mathrm{rk}_{\mathbb{Q}}(z) + 1$。 $\blacksquare$

#### 例 20.7（$p$-进指数图上的等号紧例与收敛盘边界）

  固定素数 $p$ 与整数 $j \ge 2$，置 $\beta \coloneqq p^j \in D_p \setminus \{0\}$。考察映射 $T(u) \coloneqq \beta \exp_p(u)$ 在闭球 $p^j {\mathbb{Z}}_p \subset D_p$ 上的作用：因对一切 $u, v \in p^j {\mathbb{Z}}_p$ 有 $|\exp_p(u) - \exp_p(v)|_p = |u - v|_p$，故 $|T(u) - T(v)|_p = p^{-j} |u - v|_p$，是严格压缩映射。由完备度量空间的 Banach 不动点定理，$T$ 存在唯一不动点 $w_\beta \in p^j {\mathbb{Z}}_p \setminus \{0\}$ 满足 $w_\beta = \beta \exp_p(w_\beta)$。例如当 $p = 5,\ j = 2$（$\beta = 25$）时，逐次迭代在模 $5^8$ 下迅速收敛至

$$
w_{25} \equiv 219\,400 = 5^2 + 5^4 + 4\cdot 5^6 + 2\cdot 5^7 \pmod{5^8}.
$$

  因 $w_\beta \neq 0$ 有 $\mathrm{rk}_{\mathbb{Q}}(w_\beta) = 1$，假设 (20.5) 成立，则 $\mathrm{tr.deg}_{\mathbb{Q}} {\mathbb{Q}}(w_\beta, \exp_p(w_\beta)) \ge 1$；另一方面 $\exp_p(w_\beta) = \beta^{-1} w_\beta$ 使超越次数至多为 $1$。故**等号精确取得**，且 $w_\beta$ 与 $\exp_p(w_\beta)$ 两者皆为超越数（对应方程 $Y = \beta^{-1} Z$ 与 $\Gamma_1$ 的简单孤立交点）。若忽略收敛盘条件 (20.4)，例如在 $p = 2$ 时误取 $z = 2 \in 2{\mathbb{Z}}_2 \setminus D_2$，则由 $v_2(2^j / j!) = j - (j - s_2(j)) = s_2(j) \ge 1$（$s_2(j)$ 为二进制数字和），特别是 $s_2(2^m)=1$，可知通项不趋于零，$\exp_2(2)$ 根本不收敛。

## 20.2 Vojta 猜想、强 Bombieri–Lang 与 abc/ERH/弱 BSD 接口

从超越数论转向射影簇上的代数点高度分布，Nevanlinna 复分析值分布论与丢番图逼近之间的深刻字典（高度 $h_D \leftrightarrow$ 特征函数 $T_D$、邻近函数 $m_S \leftrightarrow$ 逼近函数 $m$、计数函数 $N_S \leftrightarrow$ 零点计数 $N$、对数根判别式 $d(F) \leftrightarrow$ 覆叠分歧项 $N_{\mathrm{ram}}$）统摄在 Vojta 高度不等式之下。

> [!NOTE] 定义 20.8（邻近函数、截断计数函数与对数根判别式）
> 设 $K$ 为数域，$S \subset M_K$ 为包含全部无穷位的有限位集合，$X/K$ 为光滑固有整簇，$D \subset X$ 为约化几何正规交叉除子（允许为空）。固定 $X$ 在 ${\mathcal{O}}_{K, S_0}$（$S_0 \supseteq S$ 为有限位集）上的固有整模型 $\mathcal{X}$ 及具有一般支集 $D$ 的闭子概形 $\mathcal{D} \subset \mathcal{X}$。对任意代数点 $x \in (X \setminus D)({\overline{\mathbb{Q}}})$，记其定义域 $F \coloneqq K(x)$，定义：
>
> 1. **对数根判别式**（logarithmic root discriminant）：
>
> $$
> d(F) \coloneqq \frac{\ln |\operatorname{disc}(F/{\mathbb{Q}})|}{[F : {\mathbb{Q}}]}; \tag{20.6}
> $$
> 2. **截断计数函数**（truncated counting function，每个非排除接触素位仅计重数 $1$）：
>
> $$
> N_S^{(1)}(D, x) \coloneqq \frac{1}{[F : {\mathbb{Q}}]} \sum_{\substack{w \nmid S_0 \\ x \bmod w \in \mathcal{D}}} \ln \#\kappa(w), \tag{20.7}
> $$
>
>     其中 $w$ 遍历 $F$ 上不位于 $S_0$ 之上的有限素位，$\kappa(w)$ 为其剩余域，$x \bmod w \in \mathcal{D}$ 表示 $x$ 经固有性延拓到 ${\mathcal{O}}_{F, w}$ 后的约化落入 $\mathcal{D}$；
> 3. **邻近函数与未截断计数函数**：设 $\{\lambda_{D, w}\}$ 为 $D$ 的一组局部 Weil 函数（沿用第 14 章未除以全局次数的局部次数 $n_w=[F_w:{\mathbb{Q}}_{w|_{\mathbb{Q}}}]$，与第 14 章绝对对数 Weil 高度 $h_D$ 满足第一主定理 $h_D(x) = m_S(D, x) + N_S(D, x) + O(1)$），其中
>
> $$
> m_S(D, x) \coloneqq \frac{1}{[F:{\mathbb{Q}}]} \sum_{w \mid S} n_w \lambda_{D, w}(x),
>       \quad
>       N_S(D, x) \coloneqq \frac{1}{[F:{\mathbb{Q}}]} \sum_{w \nmid S} n_w \lambda_{D, w}(x),
> $$
>
>     且恒满足截断不等式 $N_S^{(1)}(D, x) \le N_S(D, x) + O(1)$。

更换整模型或有限排除集 $S_0$ 仅改变有限个素位的接触判定，由局部次数公式对 $N_S^{(1)}(D, x)$ 的影响至多为 $O(1)$。下面假定有效截断 Vojta 高度不等式，并推导其有理点形式。

> [!IMPORTANT] 定理 20.9（有效截断 Vojta 假设及其有理点推论）
> 设 $X$ 为数域 $K$ 上的光滑固有整簇，$D \subset X$ 为约化几何正规交叉除子（可为空），$A$ 为大（big）线丛，$S \supseteq M_K^\infty$ 为有限位集。给定模型与高度表示数据、整数次数上界 $r \ge 1$ 及有理数 $\varepsilon > 0$，假设可有效计算一个包含 $D$ 的真闭 $K$-子集 $Z \subsetneq X$ 与正整数 $C > 0$，使得对一切满足 $F = K(x)$ 且 $[F : K] \le r$ 的代数点 $x \in (X \setminus Z)({\overline{\mathbb{Q}}})$ 均有
>
> $$
> h_{K_X + D}(x) \;\le\; d(F) + N_S^{(1)}(D, x) + \varepsilon h_A(x) + C. \tag{20.8}
> $$
>
>   特别地，取 $r = 1$（即有理点 $x \in (X \setminus Z)(K)$，此时 $d(F) = d(K) = O(1)$）并代入 $h_D = m_S(D, x) + N_S(D, x) + O(1) \ge m_S(D, x) + N_S^{(1)}(D, x) - O(1)$，立即得到经典 Nevanlinna 形态的 Vojta 不等式：
>
> $$
> m_S(D, x) + h_{K_X}(x) \;\le\; \varepsilon h_A(x) + O(1). \tag{20.9}
> $$

**证明要点.** 有理点推论已由上述代入得到。这里另述研究有效截断不等式本身的四个环节。

1. **证明搜索与非标准单违例点归约**：在固定递归一阶理论中枚举候选对 $(Z, C)$ 及其证明。对任意有限个候选对，因 $X$ 整，其例外集之并仍为真闭子集，可合并为单个候选对。若搜索永不终止，由一阶逻辑完备性与紧性定理（卷二逻辑基础）存在一个模型及其中单个违例点 $x$，它避开一切标准真闭子集且高度 $H \coloneqq h_A(x)$ 超过一切标准整数，其对数典范高度超出 $d(F) + N_S^{(1)}(D, x)$ 至少 $\varepsilon H$。因此只需证明该点处 $h_{K_X + D}(x) \le N_S^{(1)}(D, x) + d(F) + o(H)$。
2. **超额接触整除编码与 Witt 喷射障碍**：以三点标记直线上的互素正整数 $a + b = c$ 为原型，超出首重接触的整除增益为

$$
\sum_{p \mid abc} (\operatorname{ord}_p(abc) - 1)\ln p = \ln(abc) - \ln\operatorname{rad}(abc).
$$

    在直线乘积上用单个截断 Witt 变量扣去公共素因子的首次接触，把目标点 $z^*$ 及其高阶接触编码为行支集不相交的整数矩阵对 $(S_1, S_2)$（$S_2$ 元素最大公因子远超 $S_1$ 绝对值上界）。尽管紧性只给出一个违例点，但可通过同余构造一系列辅助点 $z_i$ 及小矩阵 $D_i$，在大量“模拟素数” $\ell$ 处以高 $\ell$-进精度将 $S_1 - S_2$ 近似为 $D_i$ 之和。对任意充分大素数 $p \equiv 1 \pmod 4$，由格转移（第 7 章）构造有界次数 ${\mathbb{F}}_p$-多项式矩阵 $G$，在截断 Witt 环喷射上同时满足 $G S_1 \equiv I$（于 $z^*$）且 $G D_i \equiv 0$（于全部 $z_i$）。
3. **同步 Adèle 张量比较导出不可能性**：将张量各指标安置于辅助平面上的四个位置点，调用第 19 章同步 Adèle 比较定理——存在统一几何张量泛函 $H_{\mathrm{geo}}$ 与逐素数局部概率律 $(v, P_\lambda)$，对全部非零整系数定位张量 $T$ 与标度 $\lambda > 0$ 同时成立

$$
P_\lambda(T) \le H_{\mathrm{geo}}(T),
      \qquad
      \sum_p \mathbb{E}_{\lambda, p}\bigl[H_{\mathrm{geo}}(T) - P_\lambda(T)\bigr] \le \lambda h_\infty(T), \tag{20.10}
$$

    其中直和规则由平面点集凸包半周长（平均宽度 $W(S)$，第 18 章）给出。把辅助块指标集中于单一点后，在各模拟素数 $\ell$ 处合并块逼近 $S_1 - S_2$，借助 (20.10) 与二元熵估计，把未知位置 $k \in \{1, \dots, m\}$ 处插入 $S_1$ 所引起的泛函增量封顶；然而模 $p$ 后用 $G$ 对猜测位置 $j$ 做测试使仅 $j = k$ 存活并把位置复制到第四点，直和平均宽度下界严格超出实测输出上界，从而对充分大素数 $p$ 彻底排除此类矩阵 $G$ 的存在。
4. **对数 Jacobian、余切斜率与系数 $1$ 控制**：由直线乘积的联合计数过渡到一般簇 $X$ 上的对数 Jacobian，经有限位同余插值匹配局部标架，对非负斜率对数余切子丛运用叶状结构判准与对偶格转移构造短对数切向量基。在良素数 $p$ 处，所有可能的分母修正均平行于单值化元的对数微分方向，故在交错外积（行列式）中至多出现一次；在分歧指数为 $e_w$ 的素位 $w$ 处，总阶损至多为 $e_w$（接触处）或 $e_w - 1$（非接触处），恰好由相对差积（贡献至少 $e_w - 1$ 至 $d(F)$）与截断计数（贡献 $1$ 至 $N_S^{(1)}$）完全吸收，精准确立两项前的系数均为 $1$。 $\blacksquare$

高维情形下，(20.8) 中的例外子集 $Z$ 可能依赖次数上界 $r$ 与容差 $\varepsilon$。若 $(X, D)$ 是对数一般型配对，则进一步的问题是能否将全部异常子簇收束为一个纯几何定义的真闭子集。

> [!IMPORTANT] 定理 20.10（几何例外集假设与强 Bombieri–Lang 的条件推论）
> 设 $K$ 为特征 $0$ 域，$X/K$ 正维、几何整且射影，$D \subsetneq X$ 为真闭子集。对不落入 $D$ 内的每个整闭子簇 $Y \subset X_{\overline{K}}$，取射影解消 $f \colon V \to Y \hookrightarrow X_{\overline{K}}$ 使 $\Delta \coloneqq (f^{-1} D)_{\mathrm{red}}$ 为简单正规交叉除子，若 $K_V + \Delta$ 为大除子，则称 $Y$ 相对于 $D$ 为**对数一般型**（log general type）。记 $E(X, D)$ 为 $D$ 与全体非对数一般型的正维闭整子簇 $Y$ 之并。设 $(X, D)$ 为对数一般型配对，置 $U \coloneqq X \setminus E(X, D)$。假定对所有这类配对均有下述 (1)，并假定数域上的有效截断 Vojta 不等式成立。
>
> 1. **（Lang 几何闭性与一致性假设）** $E(X, D) \subsetneq X$ 是真闭子集，其形成与代数闭域扩张相容，且对任意丰富线丛 $H$，所有与 $U$ 相交的正维子簇 $Y$ 满足一致伪有效下界 $\tau \coloneqq \inf_{Y, f} \sup\{t \ge 0 : K_V + \Delta - t f^* H \text{ 伪有效}\} > 0$。
> 2. **（几何开集上的一致高度界）** 当 $K$ 为数域时，对任意有限位集 $S \supseteq M_K^\infty$、整数 $r \ge 1$ 及 $0 < c < \tau$，存在常数 $O_{r, c}(1)$ 使一切 $x \in U({\overline{\mathbb{Q}}})$（$F = K(x),\ [F:K] \le r$）满足
>
> $$
> c\, h_H(x) \;\le\; d(F) + N_S^{(1)}(D, x) + O_{r, c}(1). \tag{20.11}
> $$
> 3. **（强 Bombieri–Lang 与整点有限性）** 设 $K$ 在 ${\mathbb{Q}}$ 上有限生成。对任意有限生成域扩张 $K'/K$：若 $D = \varnothing$，则有理点集 $U(K')$ 有限；若 $A \subset K'$ 为分式域为 $K'$ 的有限生成 ${\mathbb{Z}}$-代数且 $\mathcal{U}$ 为满足 $\mathcal{U}_{K'} \cong (X \setminus D)_{K'}$ 的有限型分离 $A$-概形，则整点集 $\{x \in \mathcal{U}(A) : x_{K'} \in U(K')\}$ 有限。特别地，固定数域 $K$ 与亏格 $g \ge 2$，光滑射影曲线 $C/K$ 的有理点数 $\#C(K)$ 具有仅依赖 $(K, g)$ 的**一致上界**。

**证明要点.** (1) 是独立输入。研究这一假设的一条途径是在带边界的 Witt 喷射空间上对负扭多项式求导并限制到子簇 $Y$，在特征 $p$ 下获得非零符号并归结为射影丛上固定除子类的交截不等式，在特征 $0$ 中导出一致余切斜率下界 $\tau > 0$ 及 $E(X, D)$ 的 Zariski 闭性。(2) 选取有理数 $a \in (c, \tau)$，则 $K_V + \Delta - a f^* H$ 为大除子，在某个真闭子集外有 $h_{K_V+\Delta} \ge a h_{f^* H} - O(1)$；在双有理映射的同构开集上，约化逆像的截断计数与原计数相差 $O(1)$。对 $(V, \Delta)$ 应用 (20.8)（取大线丛 $f^*H$ 和小于 $a-c$ 的正有理容差），再对被丢弃的严格低维子簇迭代降维，有限步终止即得 (20.11)。(3) 当 $K'$ 为数域时，若 $D=\varnothing$，截断计数为零。整点情形扩大有限集 $S$ 使模型在 $S$ 外一致，计数也为零。由 (20.11) 和第 14 章 Northcott 定理即得有限性。若 $K'$ 在 ${\mathbb{Q}}$ 上超越次数为正，须对超越次数归纳，将 $K'$ 写成一条曲线的函数域，在曲线上取射影模型，在边界中加入适当的有限条纤维使总空间为对数一般型。由 (1) 可控制不包含于总空间例外集的截面曲线的次数，再在次数充分高的闭点特化以保持不同截面的区分。落在总空间例外集内的截面，其泛点落在真闭子集中，再对维数归纳；最后，亏格 $g \ge 2$ 曲线的有理点一致上界由 Caporaso–Harris–Mazur 的一致性定理导出，这里要对覆盖该亏格曲线模空间的曲线族使用纤维幂方法。需注意，定理 20.9 中假设存在可计算对 $(Z, C)$，而本定理的几何闭集 $E(X, D)$ 与 (20.11) 尚未给出计算 $E(X, D)$ 的有效算法。 $\blacksquare$

下面将同步 Adèle 比较与有效截断 Vojta 高度不等式沿四条数论主干逐一展开，明确每一步的前提条件、常数有效性与尚未闭合的公开缺口。

> [!IMPORTANT] 命题 20.11（有效截断 Vojta 的推论与额外假设）
> 假设有效截断 Vojta 不等式 (20.8) 成立。图中实箭头表示蕴含，虚箭头表示需要其他输入或仅有部分联系。
>
> ![矢量示意图](./figures/tikz-b2b03562f2.svg)
>
>   具体各节点结论与假设界定如下：
>
> 1. **（有效 $abc$ 与数域三点界）** 对任意整数 $b \ge 1$ 与有理数 $\eta > 0$，存在可计算常数 $C(b, \eta)$，使一切满足 $[{\mathbb{Q}}(x):{\mathbb{Q}}] \le b$ 的 $x \in {\overline{\mathbb{Q}}} \setminus \{0, 1\}$ 及任意含 $x$ 的数域 $E$ 满足
>
> $$
> h(x) \;\le\; (1 + \eta)\Bigl(N_E^{(1)}([0]+[1]+[\infty], x) + d(E)\Bigr) + C(b, \eta). \tag{20.12}
> $$
>
>     特别地，任意互素正整数 $a + b = c$ 满足 $c \le C'(\eta)\operatorname{rad}(abc)^{1+\eta}$（$C'(\eta)$ 可计算），定义三元组**品质**（quality）$q(a, b, c) \coloneqq \frac{\ln c}{\ln\operatorname{rad}(abc)}$，则 $\limsup_{c\to\infty} q(a, b, c) \le 1$（固定 $\eta$ 时根基随 $c$ 趋于无穷，取对数后除以根基的对数，再令 $\eta\to0$）。
> 2. **（有效 Mordell / Faltings，回调第 14 章）** 设 $C/K$ 为数域上亏格 $g \ge 2$ 的光滑射影曲线。在必要时将 $K$ 作一次固定有限扩张，取 Belyi 态射 $\beta \colon C \to {\mathbb{P}}^1$（仅在 $\{0, 1, \infty\}$ 上方分歧）并将有效数域 $abc$ 沿 $\beta$ 拉回，可把第 14 章非有效的 Faltings 有限性提升为有理点高度的**有效可计算上界** $h(P) \le B_{\mathrm{eff}}(C, K)$（$\forall P \in C(K)$）。
> 3. **（无 Landau–Siegel 零点所需的一致性）** 若再假定 (20.12) 对所有次数成立，且常数只依赖 $\eta$，则可用 Granville–Stark 定理排除虚二次域对应的 Landau–Siegel 零点。第 (1) 项允许常数依赖 $b$，未给出这种一致性。即使排除了此类实零点，复零点的分布问题仍在。
> 4. **（Szpiro 界与弱 BSD）** 对 ${\mathbb{Q}}$ 上半稳定椭圆曲线 $E$，整数 $abc$ 猜想推出 $|\Delta_{\min}(E)|\ll_\varepsilon N_E^{6+\varepsilon}$，其中 $N_E$ 为导子。该界控制坏约化的规模，本身未给出解析秩 $r_{\mathrm{an}}\ge 2$ 时构造足够多独立有理点的方法，因而此处没有得到弱 BSD 等式 $\operatorname{rank} E({\mathbb{Q}})=\operatorname{ord}_{s=1}L(E,s)$。

**证明.** (1) 对 $X = {\mathbb{P}}^1_{\mathbb{Q}}$ 与 $D = [0] + [1] + [\infty]$，有 $K_{{\mathbb{P}}^1} + D \sim {\mathcal{O}}_{{\mathbb{P}}^1}(1)$，选取 $A = {\mathcal{O}}_{{\mathbb{P}}^1}(1)$ 与容差 $\varepsilon = \eta/(1+\eta)$ 调用定理 20.9。有限例外集 $Z \setminus D$ 由可计算的整系数非零多项式零点组成，其高度受 Mahler 测度界（系数绝对值之和的对数）控制，故可吸收进常数 $C(b, \eta)$ 并除以 $1 - \varepsilon = (1+\eta)^{-1}$，先在 $F = {\mathbb{Q}}(x)$ 上得证。再将 $F$ 扩至任意有限扩张 $E/F$：若 $x$ 在 $F$ 的素位 $w$ 处接触 $D$，则在每个 $u \mid w$ 处均接触 $D$；按局部次数公式 $\sum_{u \mid w} e_{u/w} f_{u/w} = [E:F]$，将 $N_F^{(1)}$ 改写为以 $[E:{\mathbb{Q}}]$ 为分母的和时，每个 $u \mid w$ 带权重 $e_{u/w}$，而 $N_E^{(1)}$ 仅带权重 $1$，差额恰为

$$
\frac{1}{[E:{\mathbb{Q}}]} \sum_{u \mid w} (e_{u/w} - 1)\ln \#\kappa(u).
$$

  由判别式传递性与相对差积指数下界 $v_u(\mathfrak{D}_{E/F}) \ge e_{u/w} - 1$，上述差额不超过 $d(E) - d(F)$ 在 $u \mid w$ 处的局部贡献，故 $N_E^{(1)}(D, x) + d(E) \ge N_F^{(1)}(D, x) + d(F)$，(20.12) 对一切 $E \supseteq F$ 成立。正整数情形 $x = a/c$ 的细节作为习题 20.2 完成。

  (2) 设 $\beta$ 定义在固定数域 $L\supseteq K$ 上，令 $D_C=(\beta^{-1}\{0,1,\infty\})_{\mathrm{red}}$，$H=\beta^*{\mathcal{O}}_{{\mathbb{P}}^1}(1)$。由 Riemann–Hurwitz 公式，$H\sim K_C+D_C$。对 $P\in C(K)\setminus D_C$，在 (20.12) 中取 $x=\beta(P)$、$E=L$、$b=[L:{\mathbb{Q}}]$。在有限多个坏位之外，$x$ 接触三点等价于 $P$ 接触 $D_C$。故截断计数至多为 $h_{D_C}(P)+O(1)$，从而

$$
h_H(P)\le (1+\eta)h_{D_C}(P)+O(1).
$$

  取正有理数 $\eta$ 使 $\eta\deg D_C<2g-2$，则 $B=H-(1+\eta)D_C$ 有正次数，而上式给出 $h_B(P)\le O(1)$。取充分大的整倍数 $m$ 使 $mB-H$ 为整除子且次数至少为 $2g$，由 Riemann–Roch 可算出无基点线性系的生成截面，故 $m h_B-h_H$ 有可计算下界。这给出 $h_H$ 的有效上界，有限集 $D_C$ 另行计入即可。

  (3) 正是所引定理的应用，需另行假设次数一致性。

  (4) 设 $c_4,c_6,\Delta$ 为整体极小模型的不变量，$c_4^3-c_6^2=1728\Delta$。半稳定时 $N_E=\operatorname{rad}(|\Delta|)$，在每个坏素数处 $c_4$ 为单位，故 $\gcd(c_4^3,c_6^2)\mid1728$。若 $c_4 c_6=0$，则无坏素数，$|\Delta|=1$。否则令 $M=\max(|c_4|^3,c_6^2,1728|\Delta|)$，约去公因子并移项后应用整数 $abc$，得

$$
M\ll_\delta \bigl(|c_4 c_6|N_E\bigr)^{1+\delta}
     \le (M^{5/6}N_E)^{1+\delta}.
$$

  故对 $0<\delta<1/5$ 有 $M\ll_\delta N_E^{6(1+\delta)/(1-5\delta)}$，取充分小的 $\delta$ 即可。反向若只对 Frey 曲线 $y^2=x(x-a)(x+b)$ 的判别式 $16(abc)^2$ 作估计，控制的是乘积，不能把它当作与 $c^6$ 同阶的量。 $\blacksquare$

下表汇总依赖链中各核心节点的输入假设、常数有效性与独立核验接口：


| 节点 | 关键输入假设 | 常数有效性 | 独立核验要点 |
| --- | --- | --- | --- |
| 同步 Adèle 比较 | 整定位张量、均值宽度 $W(S)$ | 显式标度 $\lambda$ | 局部 $P_\lambda \le H_{\mathrm{geo}}$ 与乘积公式取等检验 |
| 截断 Vojta | 光滑固有整簇、正规交叉 $D$、$[F:K]\le r$ | $(Z, C)$ 可计算 | 模型替换 $O(1)$ 稳定性；$d(F)$ 与 $N_S^{(1)}$ 系数皆为 $1$ |
| 强 Bombieri–Lang | 对数一般型 $(X, D)$、在 ${\mathbb{Q}}$ 上有限生成的域 $K'$ | 非有效（$E(X,D)$） | 检查例外子簇闭性与 $\tau > 0$ 一致下界 |
| 有效 $abc$ / Mordell | 三点标记 ${\mathbb{P}}^1$ / 曲线 Belyi 映射 | 有效可计算 | 核验高 $q$ 样本分布与 Belyi 分歧支集 |
| 无 Siegel 零点 / BSD | 次数一致的 $abc$ / 椭圆曲线高度 | 另需一致性 / 接口 | 严守边界：区别无 Siegel 零点与全 ERH、Szpiro 与高秩 BSD |

#### 例 20.12（高品质互素 $abc$ 三元组与超额接触整除量）

  考察经典互素正整数三元组 $1 + 2\cdot 3^7 = 5^4 \cdot 7$（即 $1 + 4\,374 = 4\,375$）：三个加数两两互素，根基为 $\operatorname{rad}(abc) = 2\cdot 3\cdot 5\cdot 7 = 210$，品质高达

$$
q(1, 4\,374, 4\,375) = \frac{\ln 4\,375}{\ln 210} \approx 1.567887,
$$

  在全部满足 $c \le 10^5$ 的互素三元组中位居第一（第二名为 $7^3 + 3^{10} = 2^{11}\cdot 29$，即 $343 + 59\,049 = 59\,392$，$\operatorname{rad} = 1\,218$，$q \approx 1.547075$）。核验定理 20.9 证明中的超额接触整除量：

$$
\sum_{p \mid abc} (\operatorname{ord}_p(abc) - 1)\ln p
    = 6\ln 3 + 3\ln 5 = \ln(3^6\cdot 5^3) = \ln 91\,125,
$$

  而 $\ln(ab) = \ln 4\,374$，二者之差恰为 $\ln(91\,125 / 4\,374) = \ln(4\,375 / 210) = \ln c - \ln\operatorname{rad}(abc) \approx 3.0366 > 0$。这直观解释了为何“高 $q$ 违例”等价于接触重数超额部分 $\sum (\operatorname{ord}_p - 1)\ln p$ 压倒 $\ln(ab)$。

## 20.3 Lean 4 形式化接口与依赖审计协议

算术张量几何与丢番图高度证明涉及跨越组合优化、局部 $p$-进分析、Arakelov 几何与模型论的长链条。为使每一环节可机械复核、避免隐含假设滑移，必须借助 Lean 4 与 Mathlib 的类型类架构（卷四第 18 章）及可信计算基（TCB）审计规程（卷二第 16 章）将核心接口严格形式化。

> [!NOTE] 定义 20.13（ATG 核心对象的 Lean 4 类型类层级）
> 遵循 Mathlib 的遗忘继承（forgetful inheritance）与命题型混入类（Prop-valued mixin）设计原则，将第 17–20 章核心结构分层编码为四类接口：
>
> 1. **`TensorSemiring S`**：数据字段包含直和 `add`、张量积 `mul`、零元 `zero`、单位张量 `one` 与 Strassen 限制预序 `le : S -> S -> Prop`；命题字段包含预序自反性、传递性、与 `add`/`mul` 的单调相容性，以及控制渐近极限的 Archimedean 幂界公理。将额外性质（如交换律、渐近可比较性）拆为命题型混入类，避免卷四第 18 章所述的菱形继承冲突。
> 2. **`SpectralPoint S R`**（给定有序交换半环 `R`，典型取值为 ${\mathbb{R}}_{\ge 0}$ 或离散化模型 ${\mathbb{N}}$）：依赖记录封装函数 `toFun : S -> R` 及五条命题字段 `map_zero`、`map_one`、`map_add`、`map_mul` 与保序性 `mono`；当 $R={\mathbb{R}}_{\ge0}$ 时，其全体组成 Strassen 渐近谱 $\Delta(\mathcal{S})$。
> 3. **`ArakelovFilteredMod K`**：在数域 `K` 上封装有限维向量空间、有限位 ${\mathcal{O}}_K$-格结构、阿基米德 Hermite 范数族、算术度数 `arakelovDeg` 以及 Harder–Narasimhan（HN）斜率滤过（分次斜率递减），使得第 19 章的张量斜率不等式可作为独立引理复用。
> 4. **`HeightInequalitySpec`**：将定理 20.9 与 $abc$ 的陈述本身与证明分离为纯数据–命题规范记录，显式携带 $(X, D, A, S, r, \varepsilon)$ 及存在/可计算输出 $(Z, C)$，便于外部评审者在不阅读万行策略脚本的情况下直接审定定理陈述。

在接入庞大分析库之前，即使在零外部依赖的 Lean 4 核心语言中，类型检查器即可机械验证渐近谱同态的一组基础结构不变量，并立刻暴露纸面推理中容易混淆的不等式方向。

> [!IMPORTANT] 命题 20.14（渐近谱同态的单位保值、极值乘性对偶与非凸性）
> 设 $\mathcal{S}$ 为张量预序半环，对每个 $n \in {\mathbb{N}}$ 递归定义单位张量 $\langle n \rangle \coloneqq \underbrace{1 \oplus \cdots \oplus 1}_{n}$（约定 $\langle 0 \rangle \coloneqq 0$），并定义张量幂 $x^{\otimes k}$。对任意渐近谱同态 $\phi, \phi_1, \phi_2 \in \Delta(\mathcal{S})$（取值于非负全序交换半环 $R$，如 ${\mathbb{R}}_{\ge 0}$ 或 ${\mathbb{N}}$，第 (3) 项取 $R={\mathbb{R}}_{\ge 0}$）：
>
> 1. **（单位保值与幂单调性）** 对一切 $n, k \in {\mathbb{N}}$ 与 $x, y \in \mathcal{S}$，恒有 $\phi(\langle n \rangle) = n$、$\phi(x^{\otimes k}) = \phi(x)^k$，且 $x \le y \implies \phi(x^{\otimes k}) \le \phi(y^{\otimes k})$。
> 2. **（极值包络的乘性对偶）** 定义逐点最小值 $\psi_{\min}(x) \coloneqq \min(\phi_1(x), \phi_2(x))$ 与逐点最大值 $\psi_{\max}(x) \coloneqq \max(\phi_1(x), \phi_2(x))$。则 $\psi_{\min}$ 满足**超乘性**（supermultiplicativity），而 $\psi_{\max}$ 满足**次乘性**（submultiplicativity）：
>
> $$
> \begin{align*}
> \psi_{\min}(x)\psi_{\min}(y) &\;\le\; \psi_{\min}(x \otimes y), \tag{20.13} \\
>       \psi_{\max}(x \otimes y) &\;\le\; \psi_{\max}(x)\psi_{\max}(y). \tag{20.14}
> \end{align*}
> $$
>
>     二者恰好镜像第 17 章中渐近次秩 $\underset{\sim}{\mathrm{Q}}(T) = \min_{\phi \in \Delta}\phi(T)$ 超乘而渐近秩 $\underset{\sim}{\mathrm{R}}(T) = \max_{\phi \in \Delta}\phi(T)$ 次乘的对偶结构；一般地，$\psi_{\min}$ **不满足**次乘性。
> 3. **（渐近谱的线性非凸性）** 若存在 $x \in \mathcal{S}$ 使 $\phi_1(x) \neq \phi_2(x)$，则对任意 $\lambda \in (0, 1)$，线性凸组合 $\psi_\lambda \coloneqq \lambda\phi_1 + (1 - \lambda)\phi_2$ 不保持乘性，因而必不落在 $\Delta(\mathcal{S})$ 中。

**证明.** (1) 对 $n$ 作数学归纳：$\phi(\langle 0 \rangle) = \phi(0) = 0$，且 $\phi(\langle n+1 \rangle) = \phi(\langle n \rangle \oplus 1) = \phi(\langle n \rangle) + \phi(1) = n + 1$。对 $k$ 同理得 $\phi(x^{\otimes k}) = \phi(x)^k$；若 $x \le y$，则 $\phi(x) \le \phi(y)$，由非负有序半环乘法保序性归纳得 $\phi(x)^k \le \phi(y)^k$。

  (2) 对 $i \in \{1, 2\}$，因 $\psi_{\min}(x) \le \phi_i(x)$ 且 $\psi_{\min}(y) \le \phi_i(y)$（各项非负），相乘得

$$
\psi_{\min}(x)\psi_{\min}(y) \le \phi_i(x)\phi_i(y) = \phi_i(x \otimes y).
$$

  右端对 $i = 1, 2$ 同时成立，故小于等于二者之最小值 $\psi_{\min}(x \otimes y)$，即证 (20.13)。完全对偶地，$\phi_i(x \otimes y) = \phi_i(x)\phi_i(y) \le \psi_{\max}(x)\psi_{\max}(y)$ 对 $i = 1, 2$ 成立，取最大值即得 (20.14)。

  (3) 计算 $\psi_\lambda(x \otimes x) - \psi_\lambda(x)^2$：由 $\phi_i(x \otimes x) = \phi_i(x)^2$，直接展开得

$$
\begin{aligned}
\psi_\lambda(x \otimes x) - \psi_\lambda(x)^2
    &= \lambda \phi_1(x)^2 + (1-\lambda)\phi_2(x)^2
       - \bigl(\lambda\phi_1(x) + (1-\lambda)\phi_2(x)\bigr)^2 \\
    &= \lambda(1-\lambda)\bigl(\phi_1(x) - \phi_2(x)\bigr)^2 > 0.
\end{aligned}
$$

  故 $\psi_\lambda(x \otimes x) > \psi_\lambda(x)^2$，凸组合破坏乘性（因此第 17–18 章必须在对数坐标与欧氏宽度下研究谱连通性，而非直接在线性空间中取凸组合）。 $\blacksquare$

> [!NOTE] 定义 20.15（零公理泄露与规范漂移四级审计协议）
> 承接卷二第 16 章的 TCB 极小化框架，对大型数论与算术张量几何 Lean 4 工程（无论人工编写还是自动搜索生成）确立四级独立审计标准：
>
> 1. **（公理白名单审查）** 对每一目标定理执行 `#print axioms` 与传递闭包扫描，要求依赖公理集合包含于标准三公理 {`propext`, `Quot.sound`, `Classical.choice`}；严禁出现 `sorryAx`、自定义 `axiom`、`native_decide`（会引入 `Lean.ofReduceBool` 或 `_native.native_decide` 并将整套 C/LLVM 编译器拉入 TCB），以及进入证明项的 `partial`/`unsafe`/`implemented_by`。
> 2. **（独立内核重验）** 通过 `lean4export` 导出目标声明的完整底层证明项，交由独立实现的极小内核检查器（如 Rust 编写的 `nanoda`）验证，并辅以 `lean4checker` 排查绕过内核写入环境的异常声明。
> 3. **（规范漂移交叉比对）** 针对 **规范漂移**（Spec Drift）——即证明通过编译但定理陈述本身被弱化或退化——强制执行三项小实例测试：(a) 构造非平凡具体模型（例如例 20.12 与 ${\mathbb{N}} \times {\mathbb{N}}$ 乘积半环）检验定义在有限样本上的精确值；(b) 证明全称量词作用的类型非空且排除退化环（$0 = 1$）；(c) 核查自然数截断减法（如 `2 - 3 = 0`）与除以零约定（`x / 0 = 0`）未静默扭曲高度或判别式不等式。
> 4. **（模块化接口隔离与有效性标注）** 将同步 Adèle 比较、Witt 喷射障碍、Vojta 高度界与 $abc$ 推论拆分为独立模块，明确区分返回显式可计算界（如 `Nat`/`Rat` 数据项）与仅断言存在性（`Exists` 于 `Prop`）两类签名。

> [!WARNING] 超越数论、Vojta 依赖链与 Lean 4 审计中的四类典型误区
> 1. **混淆极值谱包络的乘性方向与误把渐近谱当成线性凸集**：逐点最小值 $\min(\phi_1, \phi_2)$ 满足**超乘性**（对应渐近次秩 $\underset{\sim}{\mathrm{Q}}$），逐点最大值 $\max(\phi_1, \phi_2)$ 才满足**次乘性**（对应渐近秩 $\underset{\sim}{\mathrm{R}}$）；当两点不同时，线性凸组合 $\frac{1}{2}(\phi_1+\phi_2)$ 根本不保持乘性（见命题 20.14 与习题 20.6）。
> 2. **忽略 $p$-进指数函数的收敛盘限制**：在定理 20.6 中，条件 $v_p(z_i) > \frac{1}{p-1}$ 不可或缺；特别当 $p = 2$ 且自变量在 ${\mathbb{Q}}_2$ 中时须要求 $z_i \in 4{\mathbb{Z}}_2$ 而非 $2{\mathbb{Z}}_2$，否则 $\exp_2(z_i)$ 级数发散。
> 3. **过度外推 $abc$ 的结论**：有界次数的数域 $abc$ 不提供 Granville–Stark 所用的次数一致性。Szpiro 判别式界也未给出高秩情形下的弱 BSD 等式或 Tate–Shafarevich 群阶的相应估计。
> 4. **把“Lean 4 返回退出码 $0$”等同于数学陈述已获证**：未做公理闭包与规范漂移审计时，隐藏的 `sorryAx`、`native_decide`、空类型上的全称量化，或在 ${\mathbb{N}}$ 上误用截断减法 $a - b$ 都会让错误或空洞的命题通过编译。

## 20.4 代码与形式化验证实践

本节以双语言代码收束全卷：先在零外部依赖的 Lean 4 核心语言中无 `sorry` 形式化基础结构引理所需的部分公理及取值于 ${\mathbb{N}}$ 的谱点同态（不含完整半环律与 Archimedean 幂界），并附公理审查指令；再以自包含 Python 脚本穷尽扫描 $c \le 10^5$ 的高品质互素 $abc$ 三元组、核验经典高品质样本与 $p$-进不动点，并运行静态公理审计测试。

### Lean 4：张量预序半环、渐近谱点同态与无 `sorry` 引理核验

```lean
-- Self-contained Lean 4 core model (zero sorry, zero axioms)
class TensorSemiring (S : Type) where
  zero : S
  one : S
  add : S -> S -> S
  mul : S -> S -> S
  le : S -> S -> Prop
  le_refl : forall x : S, le x x
  le_trans : forall x y z : S, le x y -> le y z -> le x z
  add_le_add : forall a b c d : S, le a b -> le c d -> le (add a c) (add b d)
  mul_le_mul : forall a b c d : S, le a b -> le c d -> le (mul a c) (mul b d)

def unitTensor {S : Type} [TensorSemiring S] : Nat -> S
  | 0 => TensorSemiring.zero
  | n + 1 => TensorSemiring.add (unitTensor n) TensorSemiring.one

def tpow {S : Type} [TensorSemiring S] (x : S) : Nat -> S
  | 0 => TensorSemiring.one
  | k + 1 => TensorSemiring.mul (tpow x k) x

structure SpectralPoint (S : Type) [TensorSemiring S] where
  toFun : S -> Nat
  map_zero : toFun TensorSemiring.zero = 0
  map_one : toFun TensorSemiring.one = 1
  map_add : forall x y : S, toFun (TensorSemiring.add x y) = toFun x + toFun y
  map_mul : forall x y : S, toFun (TensorSemiring.mul x y) = toFun x * toFun y
  mono : forall x y : S, TensorSemiring.le x y -> toFun x <= toFun y

-- Unit tensor preservation: phi(<n>) = n
theorem SpectralPoint.map_unit {S : Type} [TensorSemiring S]
    (phi : SpectralPoint S) : forall n : Nat, phi.toFun (unitTensor n) = n
  | 0 => phi.map_zero
  | n + 1 => by
      change phi.toFun (TensorSemiring.add (unitTensor n) TensorSemiring.one) = n + 1
      rw [phi.map_add, SpectralPoint.map_unit phi n, phi.map_one]

-- Power preservation and monotonicity on tensor powers
theorem SpectralPoint.map_tpow {S : Type} [TensorSemiring S]
    (phi : SpectralPoint S) (x : S) :
    forall k : Nat, phi.toFun (tpow x k) = (phi.toFun x) ^ k
  | 0 => phi.map_one
  | k + 1 => by
      change phi.toFun (TensorSemiring.mul (tpow x k) x) = (phi.toFun x) ^ (k + 1)
      rw [phi.map_mul, SpectralPoint.map_tpow phi x k]; rfl

theorem SpectralPoint.mono_tpow {S : Type} [TensorSemiring S]
    (phi : SpectralPoint S) {x y : S} (h : TensorSemiring.le x y) :
    forall k : Nat, phi.toFun (tpow x k) <= phi.toFun (tpow y k)
  | 0 => by rw [SpectralPoint.map_tpow, SpectralPoint.map_tpow]; exact Nat.le_refl 1
  | k + 1 => by
      change phi.toFun (TensorSemiring.mul (tpow x k) x) <=
             phi.toFun (TensorSemiring.mul (tpow y k) y)
      rw [phi.map_mul, phi.map_mul]
      exact Nat.mul_le_mul (SpectralPoint.mono_tpow phi h k) (phi.mono x y h)

-- Non-vacuous finite-rank model: product semiring Nat x Nat
instance : TensorSemiring (Prod Nat Nat) where
  zero := (0, 0); one := (1, 1)
  add a b := (a.1 + b.1, a.2 + b.2); mul a b := (a.1 * b.1, a.2 * b.2)
  le a b := And (a.1 <= b.1) (a.2 <= b.2)
  le_refl a := And.intro (Nat.le_refl a.1) (Nat.le_refl a.2)
  le_trans _ _ _ h1 h2 := And.intro (Nat.le_trans h1.1 h2.1) (Nat.le_trans h1.2 h2.2)
  add_le_add _ _ _ _ h1 h2 :=
    And.intro (Nat.add_le_add h1.1 h2.1) (Nat.add_le_add h1.2 h2.2)
  mul_le_mul _ _ _ _ h1 h2 :=
    And.intro (Nat.mul_le_mul h1.1 h2.1) (Nat.mul_le_mul h1.2 h2.2)

def proj1 : SpectralPoint (Prod Nat Nat) where
  toFun p := p.1; map_zero := rfl; map_one := rfl
  map_add _ _ := rfl; map_mul _ _ := rfl; mono _ _ h := h.1

#print axioms SpectralPoint.map_unit
#print axioms SpectralPoint.mono_tpow
```

  **代码说明**：以上声明仅依赖 Lean 4 内置核心，全部证明均为纯构造项，`#print axioms` 输出空公理集（无任何隐藏公理或 `sorryAx`）；具体实例 `Prod Nat Nat` 与投影谱点 `proj1` 则提供反空洞化检验，说明此处精简的接口有具体模型。

### Python：$abc$ 品质分布扫描、有理矩阵秩计算与公理审计

```python
import math, re
from fractions import Fraction

# (1) Exhaustive scan of coprime abc triples (c <= 100000, q > 1.2)
N = 100000
rad = [1] * (N + 1)
for p in range(2, N + 1):
    if rad[p] == 1:
        for m in range(p, N + 1, p):
            rad[m] *= p

q_min = 1.2
r_lim = int(N ** (1.0 / q_min)) + 1
cand = [n for n in range(1, N + 1) if rad[n] <= math.isqrt(r_lim) + 1]
hits = {}
for i, x in enumerate(cand):
    rx = rad[x]
    for j in range(i, len(cand)):
        y = cand[j]
        if math.gcd(x, y) != 1 or rx * rad[y] > r_lim:
            continue
        rxy = rx * rad[y]
        if x + y <= N and rxy * rad[x + y] <= r_lim:
            q = math.log(x + y) / math.log(rxy * rad[x + y])
            if q > q_min:
                hits[(min(x, y), max(x, y), x + y)] = (q, rxy * rad[x + y])
        if y > x and rxy * rad[y - x] <= r_lim:
            q = math.log(y) / math.log(rxy * rad[y - x])
            if q > q_min:
                hits[(min(x, y - x), max(x, y - x), y)] = (q, rxy * rad[y - x])

ranked = sorted(hits.items(), key=lambda kv: -kv[1][0])
print(f"Coprime triples c <= {N} with q > {q_min}: {len(ranked)}")
for (a, b, c), (q, r) in ranked[:5]:
    print(f"  {a} + {b} = {c}, rad={r}, q={q:.6f}")
assert ranked[0][0] == (1, 4374, 4375) and abs(ranked[0][1][0] - 1.567887) < 1e-5

# Classic record triple: 2 + (3 to 10) * 109 = 23 to 5
a0, b0, c0 = 2, (3 ** 10) * 109, 23 ** 5
assert a0 + b0 == c0 and math.gcd(a0, b0) == 1
r0 = 2 * 3 * 109 * 23
q0 = math.log(c0) / math.log(r0)
print(f"Record triple: {a0}+{b0}={c0}, rad={r0}, q={q0:.6f}")
assert abs(q0 - 1.629912) < 1e-5

# (2) Ranks of rational coordinate matrices and a 5-adic fixed point
# Linear independence of the underlying numbers is proved separately.
def q_rank(rows):
    mat = [[Fraction(v) for v in row] for row in rows]
    rk, r = 0, 0
    for c in range(len(mat[0])):
        piv = next((i for i in range(r, len(mat)) if mat[i][c]), None)
        if piv is None:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        inv = Fraction(1, mat[r][c])
        mat[r] = [v * inv for v in mat[r]]
        for i in range(len(mat)):
            if i != r and mat[i][c] != 0:
                f = mat[i][c]
                mat[i] = [mat[i][k] - f * mat[r][k] for k in range(len(mat[0]))]
        rk += 1; r += 1
    return rk

assert q_rank([[1, 0, 0, 0, 0, 0], [0, 0, 1, 0, 0, 0]]) == 2
assert q_rank([[1, 0, 0, 0, 0, 0], [0, 0, 1, 0, 0, 0], [0, 1, 0, 0, 0, 0]]) == 3
assert q_rank([[0, 0, 0, 1, 0, 0], [0, 0, 0, 0, 1, 0], [0, 0, 0, 0, 0, 1]]) == 3

# 5-adic fixed point w = 25 * exp5(w) modulo 390625
mod, w = 5 ** 8, 0
for _ in range(10):
    val, pw, fact = Fraction(0), Fraction(1), 1
    for k in range(7):
        val += pw / fact; pw *= w; fact *= (k + 1)
    val *= 25
    w = (val.numerator * pow(val.denominator, -1, mod)) % mod
print(f"5-adic fixed point w mod 5^8 = {w}")
assert w == 219400

# (3) Mini Lean 4 static axiom audit check
BAD = (r"\bsorry\b", r"\bsorryAx\b", r"\bnative_decide\b", r"^\s*axiom\s+")
audit = lambda s: [p for p in BAD if re.search(p, s, re.M)]
assert audit("theorem ok (n : Nat) : n + 0 = n := Nat.add_zero n") == []
assert len(audit("axiom bad : False\ntheorem t : 1 = 2 := by sorry")) == 2
print("All ATG numerical and Lean audit checks passed.")
```

> [!NOTE] 全卷闭环与跨卷结构贯通
> 1. **卷六内部贯通**：第 1–6 章的数域、乘积公式与 LLL 格约简，经第 7–9 章的 Siegel 引理、Roth 与 Baker 丢番图逼近，以及第 10–16 章的 Adèle 环、Dirichlet $L$-函数、Weil 高度机器、Arakelov 几何与 Fontaine $p$-进周期环，最终在第 17–20 章汇入“Strassen 渐近谱 $\to$ 欧氏平均宽度定价 $\to$ 算术张量几何 $\to$ Schanuel/Vojta/$abc$”的统一体系。
> 2. **十卷横向联动**：本章 Lean 4 类型类接口与公理白名单规程直接承接卷二第 16 章（TCB 与 AI 证明审计）和卷四第 18 章（遗忘继承与命题型混入类）；实指数域的可判定性回连卷二模型论；张量渐近谱与秩的次乘/超乘对偶结构则与卷九第 20 章代数复杂度和矩阵乘法指数 $\omega$ 形成双向接口。

## 本章习题

1. **20.1** **[基础]**  假定复 Schanuel 猜想（(20.3)），选取 $z_1 = 1,\ z_2 = i\pi$，严格证明 $e$ 与 $\pi$ 在 ${\mathbb{Q}}$ 上代数无关，并由此推出 $e + \pi$ 与 $e\pi$ 同样在 ${\mathbb{Q}}$ 上代数无关。
2. **20.2** **[基础]**  假设一维有效截断 Vojta 高度不等式 (20.8) 成立。将它应用于 $X = {\mathbb{P}}^1_{\mathbb{Q}}$、约化除子 $D = [0] + [1] + [\infty]$ 与线丛 $A = {\mathcal{O}}_{{\mathbb{P}}^1}(1)$，完整推导出正整数互素三元组 $a + b = c$ 满足 $abc$ 猜想 $c \le C(\varepsilon)\operatorname{rad}(abc)^{1+\varepsilon}$（明确计算 $h(a/c)$、$N_\varnothing^{(1)}(D, a/c)$ 并说明有限例外集的吸收方式）。
3. **20.3** **[进阶]**  仅假定 $abc$ 猜想中的一个界成立（即对某个 $\varepsilon \in (0, 1)$ 存在常数 $C_\varepsilon > 0$ 使一切互素正整数 $a + b = c$ 满足 $c \le C_\varepsilon \operatorname{rad}(abc)^{1+\varepsilon}$），证明**渐近费马大定理**：存在仅依赖 $(\varepsilon, C_\varepsilon)$ 的正整数 $n_0$，使得对一切 $n \ge n_0$，方程 $x^n + y^n = z^n$ 无两两互素的正整数解；进一步验证若已知显式界 $c < \operatorname{rad}(abc)^2$，即可直接排除一切 $n \ge 6$ 的正整数解。
4. **20.4** **[进阶]**  针对经典高品质 $abc$ 三元组 $a = 2,\ b = 3^{10}\cdot 109,\ c = 23^5$：(1) 逐步验证 $a + b = c$ 与 $\gcd(a, b, c) = 1$；(2) 计算 $\operatorname{rad}(abc)$ 与品质 $q(a, b, c) = \frac{\ln c}{\ln\operatorname{rad}(abc)}$，证实 $q \approx 1.6299$；(3) 核验其超额接触整除量 $\sum_{p \mid abc}(\operatorname{ord}_p(abc)-1)\ln p$ 与 $\ln(ab)$ 之差恰好等于 $(1 - q^{-1})\ln c$。
5. **20.5** **[挑战]**  假定复 Schanuel 猜想，严格证明 $\ln 2, \ln 3, \ln 5$ 在 ${\mathbb{Q}}$ 上代数无关（须先完整证明三者在 ${\mathbb{Q}}$ 上线性无关）；进而对比第 9 章 Baker 对数线性型定理，精确说明 Baker 定理无条件给出的 ${\overline{\mathbb{Q}}}$-线性无关及有效定量下界与 Schanuel 代数无关之间的本质差距（例如为何线性无关本身不能排除一般的不可约二次关系）。
6. **20.6** **[编程]**  在 Lean 4 核心语言中（零 `sorry`、零 `native_decide` 与零自定义 `axiom`）完成两项形式化验证：(1) 证明正文精简模型上任意两个取值于 ${\mathbb{N}}$ 的谱点同态的逐点最小值 $\psi_{\min}$ 满足**超乘性**、逐点最大值 $\psi_{\max}$ 满足**次乘性**，并在具体模型 ${\mathbb{N}} \times {\mathbb{N}}$ 上证伪“$\psi_{\min}$ 满足次乘性”；(2) 构造具体反例证明两个渐近谱同态的线性凸组合 $\frac{1}{2}(\phi_1 + \phi_2)$ 不保持乘性；并附自包含 Python 脚本数值复验全部结论。
