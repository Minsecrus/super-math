# 附录 A 术语速查词典

本附录收录由第十卷《超级计算数学》解耦迁入的高维概率、随机矩阵、现代统计推断、因果推断与极小极大统计学习核心术语（对应本卷第 4–6 章及第 11、15–18 章扩充骨架）。其余各编术语随章节扩写持续补充。

## 高维概率、随机矩阵与现代统计学习（第 4–6 章及扩充骨架）




**表 A.1：核心术语速查表：高维集中、随机矩阵与自由概率（第 4、11 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 误差界与统计极限 | Python 速查与反例 |
| --- | --- | --- | --- |
| 亚高斯集中与矩阵 Bernstein Sub-Gaussian / Matrix Bern. | MGF 控尾界（Hoeffding/Bernstein/McDiarmid）；Lieb 凹性推矩阵 Bernstein；JL 降维 | JL 保持 $N$ 点距离仅需 $k=O(\varepsilon^{-2}\ln N)$；随机阵算子范数非渐近界 | 重尾分布无指数尾；高维单位立方体体积集中于边角与赤道 |
| Wigner 与 Marchenko–Pastur Semicircle / MP Law | 对称随机阵谱收敛至半圆律 $\frac{1}{2\pi}\sqrt{4-x^2}$；样本协方差谱服从 MP 律 | 矩法由 Catalan 非交叉配对导出半圆律；高维 $d/n\to c$ 特征值展宽 | 样本数不足时样本协方差特征值严重偏离总体真谱 |
| Stieltjes、BBP 与 TW 边缘 Stieltjes / BBP / Tracy–Widom | Stieltjes 变换 $m_\mu(z)=\int(x-z)^{-1}\mathrm{d}\mu$ 经反演定谱密；BBP 刻画尖峰协方差离群阈值 $\theta>\sqrt{c}$（总体特征值 $\ell_1>1+\sqrt{c}$）；最大特征值经 $d^{2/3}$ 或 $n^{2/3}$ 缩放收敛至 Tracy–Widom 律 | 低于 BBP 阈值 $\theta\le\sqrt{c}$ 时尖峰完全淹没于 MP 噪声体谱，特征向量与真信号正交 | 高维 PCA 主特征值显著高估真方差；四阶矩下边缘涨落具普适 TW 尺度 $O(n^{-2/3})$ |
| 自由概率与 $R$-变换 Free Probability / $R$-Transform | 非交换概率空间中 Voiculescu 自由独立性刻画渐近独立随机矩阵；Cauchy 逆导出 $R$-变换 $R_{\mu\boxplus\nu}=R_\mu+R_\nu$ | 自由加性卷积线性化随机矩阵和的极限谱，自由累积量对应非交叉划分 | 经典独立对应对数特征函数相加，而大型独立随机阵之和服从自由卷积而非经典卷积 |




**表 A.2：核心术语速查表：现代统计推断、因果与高维极小极大理论（第 5–6、15–18 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 误差界与统计极限 | Python 速查与反例 |
| --- | --- | --- | --- |
| 指数族、信息几何与 Lasso Exponential Family / Info Geom | 对数配分 $A(\theta)$ 凸对偶映射自然与均值参数；Fisher–Rao 度规诱导自然梯度 | Cramér–Rao 界；$d\ge 3$ James–Stein 严格占优 MLE；Lasso RE 界 $O(\sigma\sqrt{\frac{s\log d}{n}})$ | 奇异统计模型 Fisher 阵退化；高维线性回归需限制特征值条件 |
| UMVUE 与 Neyman–Pearson UMVUE / Neyman–Pearson | Rao–Blackwell 条件期望降方差，Lehmann–Scheffé 由完备充分统计量唯一定 UMVUE；NP 引理证似然比检验为简单假设最优势检验 | UMVUE 达到一致最小方差（未必紧贴 Cramér–Rao 下界）；单调似然比族推 UMP 检验 | 非完备充分统计量不能保证唯一 UMVUE；双侧检验一般不存在 UMP 检验 |
| 三大渐近检验、BLUE 与 GLM LRT–Wald–Score / GLM | Wilks 似然比、Wald 与 Rao 得分检验局部渐近等价于 $\chi^2_r$；Gauss–Markov 证 OLS 为 BLUE；GLM 经典范连接与 IRLS 求解 | GLM 典范连接使对数似然全局凹且 IRLS 与 Newton–Raphson 重合 | 非正态重尾噪声下 OLS 虽仍为 BLUE 却远逊于稳健 M-估计；Wald 检验不具重参数化不变性 |
| 自助法、保形预测与 FDR–BH Bootstrap / Conformal / FDR | Bootstrap/Jackknife 非参数估计抽样方差；分裂保形预测借可交换性构造区间；BH 过程排序 $p$-值控制错误发现率 | 分裂保形具精确有限样本无分布覆盖 $\ge 1-\alpha$；独立或 PRDS 下 BH 严格控 $\mathrm{FDR}\le q$ | 极值统计量上朴素 Bootstrap 失效；分布漂移破坏保形预测可交换性前提 |
| 因果推断（SCM、AIPW 与 DML） SCM / $do$-Calculus / AIPW / DML | Pearl SCM 借 $d$-分离与 $do$-演算（后门/前门）判定可识别性；Rubin 潜在结果借倾向得分与双重稳健 AIPW / 正交得分 DML 估计 ATE | AIPW 仅需倾向或结果模型其一正确即一致；DML 交叉拟合使核/树干扰估计达 $\sqrt{n}$-渐近正态 | 对碰撞节点（collider）条件化会引入虚假相关；弱工具变量导致 2SLS 严重偏倚 |
| 时序、生存、BvM 与稳健极值 Time Series / Survival / BvM / EVT | ARMA 谱密度与 Kriging；Kaplan–Meier 与 Cox 部分似然；Bernstein–von Mises 后验渐近正态与 Dirichlet 过程；MoM 与极值 GEV | 均值中位数（MoM）仅需有限方差即达亚高斯尾界；FTG 定理将极大值域归类为三族 | 忽略右删失直接删样本严重低估生存率；高维或非正则模型中 BvM 定理可失效 |
| 极小极大下界与泛化理论 Le Cam / Fano / Rademacher | Le Cam 两点、Fano 多假设与 Assouad 超立方体下界；Rademacher、VC/Sauer–Shelah、PAC–Bayes | 高斯均值估计极小极大下界 $\Omega(\sigma^2 d/n)$；一致泛化界 $O(\mathfrak{R}_n+\sqrt{\frac{\ln(1/\delta)}{n}})$ | 过参数化插值网络满足良性过拟合，经典一致收敛界变得空洞 |
| 非参数极小极大与低次硬度 Nonparam. Minimax / Low-Degree | Hölder/Sobolev 光滑类上核密度与局部多项式权衡偏差–方差；低次多项式似然比投影刻画植入团/稀疏 PCA 计算–统计间隙 | $d$ 维 $\beta$-光滑类极小极大率 $\Theta(n^{-2\beta/(2\beta+d)})$；统计可行与多项式可解间存在相变间隙 | 高维 $d$ 增大使非参数速率指数恶化（维数灾难），需低维流形或稀疏结构假设 |
| Dudley 链化与局部复杂度 Dudley / Donsker / Local Rad. | Dudley 多尺度链化用覆盖数熵积分控经验过程上确界；Donsker 类推弱收敛至高斯过程；局部 Rademacher 聚焦低方差子集 | 熵积分收敛推 Donsker 性；结合 Bernstein 条件，局部复杂度将慢率 $O(n^{-1/2})$ 提升至快率 $O(1/n)$ | 单尺度 $\varepsilon$-网损失对数因子或发散，必须多尺度链化积分控制精细几何 |
| 算法一致稳定性 Algorithmic Stability | 单样本替换致损失变化 $\le\beta_n$（Bousquet–Elisseeff 一致稳定性）直接推出泛化误差界，摆脱假设类一致收敛 | $L$-光滑凸目标上 $T$ 步 SGD 稳定性 $\beta_n=O(T\eta/n)$；岭回归 $\beta_n=O(1/(\lambda n))$ | 即使模型容量极大，正则化或早停赋予的稳定性仍能解释良好泛化 |
