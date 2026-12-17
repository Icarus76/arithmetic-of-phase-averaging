# 《相位平均的算术》修订说明

**ICARUS · R4 预印本 · 2026 年 12 月 17 日**

本次统一总论与四篇专论的记号、比较基准和适用范围。命题位置均指本版单行本。总论给出四类应用之间的关系。各专论保留本篇所需的定义和证明，读者可以从其中任意一篇开始。

## 本版的写作与文献修订

与此前公开的三篇版相比，本版新增临界整系数筛与逐层取整两篇专论。本版在五篇审阅稿的基础上统一叙述。数学结果、数值证书和已编号项目保留。下文按篇回顾的区间收紧、精确容量和取整结果均源于前一轮研究。本次重点是把它们的数学对象、假设和证明关系写清楚。

- [写作原则与记号表](Notation%20and%20Writing%20Conventions.md) 列出七条规范、跨篇对照及临界常数的推荐写法。总论区分两种归一化，专论 I 把端点定律直接写成最小切片数的极限。专论 II 以原始失真和位成本陈述 Milnor 候选对的结论。
- 专论 III 把临界常数的极小式与数值界放入定理 1.1、1.3，直接给出两倍尺度表示、零截断极小值和先后极限。专论 IV 在定理内重申可见信息、输入约束、预算与平局规则。
- 新增 17 条正文引文，重点说明既有理论与本篇实验之间的关系。按各篇独立文末条目相加，从 54 条增至 71 条。两种语言采用同一套引文键。下表各行只列本次新增文献，标题链接至文献记录。

| 篇目 | 新增文献 | 论述位置 |
|---|---|---|
| 0 | [DLM · Spectral geometry with a cut-off: topological and metric aspects](https://arxiv.org/abs/1305.2605) | 谱截断、谱作用量和谱连续性 |
| 0 | [ILV · Global and local aspects of spectral actions](https://arxiv.org/abs/1201.6637) | 谱截断、谱作用量和谱连续性 |
| 0 | [Lat · Continuity of the spectrum of Dirac operators of spectral triples for the spectral propinquity](https://arxiv.org/abs/2112.11000) | 谱截断、谱作用量和谱连续性 |
| I | [IK · Generalized eigenvalue problems for meet and join matrices on semilattices](https://arxiv.org/abs/1705.05169) | 半格矩阵、直和与加权切片秩 |
| I | [Gow · The slice rank of a direct sum](https://arxiv.org/abs/2105.08394) | 半格矩阵、直和与加权切片秩 |
| I | [CLZ · Weighted slice rank and a minimax correspondence to Strassen's spectra](https://arxiv.org/abs/2012.14412) | 半格矩阵、直和与加权切片秩 |
| II | [ABH · Godsil–McKay switching and isomorphism](https://arxiv.org/abs/1406.4170) | 同谱图、表示论与平坦环面 |
| II | [BPB · The isospectral fruits of representation theory: quantum graphs and drums](https://arxiv.org/abs/0812.2282) | 同谱图、表示论与平坦环面 |
| II | [MRR · Three's company in six dimensions: irreducible, isospectral, non-isometric flat tori](https://arxiv.org/abs/2412.16709) | 同谱图、表示论与平坦环面 |
| III | [AKM · Extensions of Billingsley's theorem via multi-intensities](https://arxiv.org/abs/1401.1555) | 素因子分布、尺度不变过程与多重强度 |
| III | [HK · On Arratia's coupling and the Dirichlet law for the factors of a random integer](https://arxiv.org/abs/2406.09360) | 素因子分布、尺度不变过程与多重强度 |
| III | [AK · Poisson–Dirichlet limit theorems in combinatorial applications via multi-intensities](https://arxiv.org/abs/1401.1556) | 素因子分布、尺度不变过程与多重强度 |
| III | [Arr · On the central role of the scale invariant Poisson processes on $(0,\infty)$](https://arxiv.org/abs/1611.05572) | 素因子分布、尺度不变过程与多重强度 |
| IV | [Lev · Nonasymptotic bounds for vector quantization in Hilbert spaces](https://arxiv.org/abs/1405.6672) | 二次量化、递推误差与随机舍入 |
| IV | [PS · Improved error bounds for quantization based numerical schemes for BSDE and nonlinear filtering](https://arxiv.org/abs/1510.01048) | 二次量化、递推误差与随机舍入 |
| IV | [BBP · Optimal quantization for the pricing of swing options](https://arxiv.org/abs/0705.2110) | 二次量化、递推误差与随机舍入 |
| IV | [DI · Stochastic rounding 2.0, with a view towards complexity analysis](https://arxiv.org/abs/2410.10517) | 二次量化、递推误差与随机舍入 |

## 总论 0　从乘法到标签缺失

- §3.4 从正整数乘法和素数赋值推导整除指标。对模 $M$ 的剩余类，截断赋值只做到 $v_p(M)$，包括零剩余类的处理。
- 命题 3.4 给出达到 $\varphi(M)/M$ 的充要条件和唯一的 Möbius 系数。模六例子把系数取整与标签缺失区分开。
- §6.1 明确无噪声时的有限化约。一般距离比较用于化约后立方体上的噪声。全立方体的估计另行计入越过半格的坐标。
- §6.3 以相同周期比较三类极小值，区分 $C_{\mathbb Z}^*$ 和 $e^\gamma C_{\mathbb Z}^*$。§6.4 说明逐层取整的非负输入条件。候选辨识、能量恢复和一般几何重构分别陈述。

## 专论 I　边界增量与素数乘积

命题 6.8 比较相邻边长的最小平方失真。在三阶、固定 $Q,K,r$、$N\ge2Q$ 的条件下，增量乘以 $N^2$ 后，素数情形严格小于 $1+7\pi^2/4<19$，合数情形至少为 $21$，等号仅在 $N=4$。两侧来自边界层的网格误差，切片预算造成的超额抵消。这个结论本身没有给出大整数素性测试的速度优势。

附录 C 命题 C.1 保留准确的小素数乘积，分离两个素因子相乘越界所产生的首项。固定 $d\ge3$ 时，$A_{d,P}/(\mathfrak m(P)A_d)$ 的相对修正为 $(2\pi+o(1))/(\sqrt P\log^2 P)$。这里针对完整周期的平均量，未给出秩阈值的同阶余项。

## 专论 II　等谱候选对的反向成本

定理 6.1 固定同一实验、整数网格和单个网络。在 $Q^2\varepsilon_0^2=118080$ 时，$E$ 型的最小容量乘积为 $57600$。$D$ 型从原区间 $[68864,69936]$ 确定为 $69936$。正向问题固定乘积 $57600$，两型的归一化平方失真相差 $433/8784$。正反问题的预算不能互换。

附录 E 是计算机辅助证明。面积 $248\times282$ 的矩形给出 $57604$ 个正交根对。较小面积经谱界留下 76 对尺寸，再筛至 14 对。13,087 个方向均有严格正的整数余量，例外分支 $(259,270,7)$ 单独排除。定理 4.4 的统一起点取 $n\ge35$，命题 6.2 的扰动充分条件放宽至 $\rho\le13/100$，命题 7.1 补全零容差端点。

## 专论 III　临界整系数筛常数

| 位置 | 修订 | 限定 |
|---|---|---|
| 定理 1.1–1.3 | 极限、有限变分式、显式界分开证明。变号区间由 $(1.45627,3.676565)$ 收紧为 $(1.47037,3.51902)$ | 首项 $c_1=1$。高度可固定为任意正整数或不限 |
| 命题 2.2 | 用单个大素数区间证明 $C_{\mathbb Z}^*\ge1/2+\log2>2e^{-\gamma}$ | 可独立于数值证书阅读 |
| 定理 4.4、附录 F | 二倍 Poisson–Dirichlet 分割的二阶矩表示，补入剩余点集和无界系数的处理 | 矩恒等不推出点过程同分布。高阶偶数矩要相应改变尺度 |
| 定理 4.5、附录 G | 构造达到零截断极小值的联合分布，给出正截断相对误差 | 渐近最优性不要求每个截断都精确最优 |
| 命题 7.2、推论 C.1 | 加入两种素数对筛、定向舍入下界和可复算证书 | 参数、区间数与整数余量随程序提供 |
| 推论 7.3 | 有限高度的变号常数递减至不限高度常数 | 先固定高度取算术极限，随后放宽高度 |

[临界常数导读](Critical%20Integer%20Sieve%20Constant.md) 给出模六算例、两个归一化比值和二倍尺度算例。旧计算作为第一轮证书或比较构造保留，其输出与新界的关系见 [复算索引](Computational%20Checks.md)。

## 专论 IV　逐层取整与非零输出

- 补全条件期望和取整次序，区分原始输入、各层状态和末层直接决策。定理 6.1 的 52 表示此后所有层数的两条曲线在单位预算区间上恒等的最小起点。
- 附录 C 固定末层模数 $L$，使用完整标签、无高度限制且逐步无平局。推论 C.2 证明六层单位直接风险上确界达到 $311/40$ 当且仅当 $10\mid L$。固定 $L$ 的能量曲线与自由末层上界之间至少差 $11/(272L)$。
- 定理 8.1 与推论 8.2 处理自然初段上的非负约数和。各层观察完整最大公因数，末层模数为一，半整数向正无穷取整。输入能量渐近为 $\kappa/\log N$ 时，保留非零输出的最短链长为 $\log_2\log N+O(1)$，相应风险比为 $\Theta(\log N)$。
- 附录 F 的 4096 层结果使用另一套预算。输入能量、直接风险与高度均不限，末层模数可选，逐步无平局。所求为实现损失目标的最小承载模数。不能把这个值代入单位预算模型或当作任意输出函数的基本周期。

## 后续研究的取舍

本版保留连续模型的二阶极限、严格夹界和可验证的有限构造。常数的精确值、两类筛的严格分离、非负模型的高度极限、一般高阶矩的算术极限和变号输入的最短链留作后续问题。判素算法的速度、一般网络的渐近成本和更广的几何重构都需要独立论证。共同出现的 Mertens 因子不足以建立这些常数间的代数关系，也未给出黎曼猜想或欧拉常数无理性的证明。

## Revision summary in English

Paper 0 separates changes of support from changes of coefficient domain. Paper I identifies the prime and composite boundary increments and isolates a two-prime contribution to the periodic mean. Paper II completes the inverse minimum for the specified root experiment by an integer certificate. Paper III introduces the critical constant, proves the doubled Poisson–Dirichlet representation and a common limiting optimizer, and sharpens both signed bounds. Paper IV distinguishes fixed from free terminal moduli and derives a depth law for nonnegative low-energy inputs. All claims remain subject to independent mathematical review.
