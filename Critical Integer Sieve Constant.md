# 临界整系数筛常数

**ICARUS · 《相位平均的算术》总论 §6.3 与专论 III 阅读导引**

[中文论文](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves%20%28Chinese%29.pdf)　·　[English paper](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves.pdf)　·　[英文 LaTeX](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves.tex)　·　[复算索引](Computational%20Checks.md)

## 一个有限例子

在模六的剩余类上，取 $F(n)=1+u\,\mathbf1_{2\mid n}+v\,\mathbf1_{3\mid n}$。允许实系数时，最小平均平方是 $2/5$，在 $(-4/5,-3/5)$ 取得。若要求整数，六个平方的和也必须是整数。它至少为 $3$，而 $(-1,0)$ 已经达到这个下界。再允许标签 $6$，就能取 $1-\mathbf1_{2\mid n}-\mathbf1_{3\mid n}+\mathbf1_{6\mid n}$，平均平方降到 $1/3$。

这个例子把两个问题分开了。把实系数改成整数需要多付多少代价？保留整数、允许补全约数标签又能省多少？答案取决于比较基准。

## 三个极小值与两个比值

令 $M_N=\operatorname{lcm}(1,\ldots,N)$，统一在模 $M_N$ 的剩余类上取平均。首项 $c_1=1$ 固定。初段模型的读数是 $F_c(n)=\sum_{q\mid n,\,q\le N}c_q$，能量为

$$
\mathcal E_N(c)=\mathbb E F_c^2
=\sum_{q,r\le N}\frac{c_qc_r}{\operatorname{lcm}(q,r)}.
$$

| 标签与系数 | 极小能量 | 乘上自然对数 $\log N$ 后的极限 |
|---|---|---|
| 只用 $1,\ldots,N$，允许实系数 | $L_{\mathbb R}(N)$ | $1$ |
| 只用 $1,\ldots,N$，允许任意高度整数，读数可变号 | $L_{\pm,\infty}(N)$ | $C_{\mathbb Z}^*$ |
| 允许 $M_N$ 的全部约数，使用整数 | $P_N=\prod_{p\le N}(1-1/p)$ | $e^{-\gamma}$ |

因此 $C_{\mathbb Z}^*$ 也是前两行中整数代价与实数代价的极限比。第二行与第三行的极限比为 $e^\gamma C_{\mathbb Z}^*>2$。总论命题 3.4 还指出，第三行达到该值的充要条件是全部平方自由约数都可用。比较时要保持同一个周期。

## 两条可以分别检查的证明

**先看不依赖数值证书的下界。** 在 $\sqrt N<p\le N$ 上，一个初段标签至多含有一个这样的素因子。对这些素数的命中指示量作中心化。令 $z=\sum_{\sqrt N<p\le N}c_p/p$。利用 $c_p^2\ge |c_p|$，命题 2.2 得到

$$
(\log N)\mathcal E_N(c)\ \ge\ (1+z)^2/s_N+\beta_N|z|,
\qquad s_N\to 3/2-\log2,\quad \beta_N\to 2 .
$$

先对实数 $z$ 取极小再过极限，得到 $C_{\mathbb Z}^*\ge 1/2+\log2>2e^{-\gamma}$。这个次序避免对最优系数的大小作额外假设。比较值 $2e^{-\gamma}$ 来自排除所有不超过 $\sqrt N$ 的素因子。该事件的完整容斥式可能需要超出 $N$ 的标签。

**再看收紧区间的两端。** 定理 1.3 和推论 C.1 给出

$$
1.47037 < C_{\mathbb Z}^* < 3.51902 .
$$

- 下界从第 5 节的三层传递出发。附录 C 严格取 $p>N^{1/4}$，因此四个大素因子的乘积已超过 $N$。以旧证书为起点，用 400,000 个小区间和向外取整复算三轮，所得下界为 $117629802012108673/80000000000000000$。
- 上界只需构造一个可行筛。命题 7.2 先用 100 个区间展示素数对如何进入平方展开，再用 150 个区间控制共享一个素数的配对数。删去 1,566 个无序区间对后，行和之和为 14,129，行和平方和为 1,383,831。代入有理上界得 $3.519017050126$。这两个构造都只用 $0,\pm1$ 和平方自由标签，系数总和为零。
- 要求每个剩余类都有 $F_c\ge0$ 时，系数仍可以为负。此时首项常数满足 $2.000018<\kappa_{+,H}<3.896206$。这两段区间重叠，无法据此证明两个模型的常数严格分离。

## 为什么用两倍的 Poisson–Dirichlet 分割

把素因子 $p$ 的大小记成 $\log p/\log N$。一个允许的平方自由标签对应一个标记和至多为一的子集。平方展开的每一项只看两个子集的并，其总质量至多为二。令 $(V_i)$ 服从 $\mathrm{PD}(1)$，把 $2V_i$ 中落在 $(a,1]$ 的点留下，记为 $\mathcal V_{2,a}$。在二次计算所涉及的区域，所需的有序阶乘矩密度与强度为 $dx/x$ 的 Poisson 过程相同。

取 $a=1/2$，令所有单点系数为 $-1$，其余非空系数为零。若有 $K$ 个保留点，则 $F=1-K$。令 $b=\log2$。原尺度分割至多留一点，二阶矩为 $1-b$。二倍分割和 Poisson 过程都给出 $1-b+b^2$。二倍分割的点数有上界，Poisson 点数可以任意大。这个例子同时说明了尺度的作用和矩相等的适用范围。

对固定 $0<a<1$，按定理 4.4 在同一相容的可交换系数表分布下抽样。各个子集的系数要能同时存在，不能看到每个点集后各自重新选最优表。变号且不限高度时，

$$
C_{\mathbb Z}^*=e^{-\gamma}\lim_{a\downarrow0}
  a^{-1}\min_{P\in\mathscr P_{\pm,\infty}(a)}
  \mathbb E F_P(\mathcal V_{2,a})^2 .
$$

定理 4.5 把标记改写为独立均匀变量，用非负级数定义零截断费用。存在一个联合分布达到极限极小值。沿同一分布取正截断时，相对误差为 $O(a\log(1/a)/\log\log(1/a))$。这给出了渐近最优性，逐个正截断处是否恰好最优是更强的问题。

## 后续问题

1. 具体求值或继续夹紧 $C_{\mathbb Z}^*$。现有区间只给界，没有给出闭式。
2. 判定变号与非负两个常数是否严格分离，以及有限高度能否达到无限高度的值。推论 7.3 已证明变号情形先取 $N\to\infty$ 再取 $H\to\infty$ 可恢复 $C_{\mathbb Z}^*$。
3. 将固定正截断的偶数矩恒等式推进到相应的算术极限。此处还需要控制小标记和高阶尾项。
4. 专论 IV 的保留非零输出构造使用非负性。任意变号极小筛是否有同量级的最短链，仍需单独证明。

## English reading order

Start with Theorems 1.1–1.3 and Proposition 2.2 for the definition and the elementary gap. Check Section 5 and Appendix C for the lower bound, and Proposition 7.2 with Appendix B for the upper bound. Theorems 4.4–4.5 and Appendices E–G address the probabilistic representation and the common limiting optimizer. The elementary gap and the explicit interval can be read independently of the Poisson–Dirichlet representation. Corollary 7.3 removes the height restriction in the signed problem after the arithmetic limit.
