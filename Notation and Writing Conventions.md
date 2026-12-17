# 《相位平均的算术》数学写作规范与记号表

**ICARUS · R4 · 2026 年 12 月 17 日**　[目录](index.html)　[临界常数导读](Critical%20Integer%20Sieve%20Constant.md)　[修订说明](Revision%20Notes.md)

## 七条写作原则

| 原则 | 写法 | 本版例子 |
|---|---|---|
| 一个对象保留一个主记号 | 首次定义给出研究对象、定义域、可行集和计量单位。旧记号只在对照时出现 | 专论 III 用 $C_{\mathbb Z}^*$ 表示临界整系数筛常数 |
| 主要结论直接写出 | 定理中展示目标函数、极限或数值。读者不必先解出几个辅助变量 | 专论 I 定理 1.1 直接写节省的切片比例，专论 II 定理 6.1 直接给出失真与容量乘积 |
| 辅助记号就近定义 | 只为估计使用的变量放入证明。多处复用的定义放在最先需要它的段落，并写清作用范围 | 专论 I 的 $D_Q$ 和 $\sigma$ 只在证明中缩写。专论 III 的尾乘积不出现在定理 4.5 的误差结论中 |
| 等价关系给出等式 | 写清单位转换、比例因子、取极限的次序及其成立条件 | 总论 §6.3 给出两种归一化。专论 III 的推论 7.3 明写先取 $N$ 再取 $H$ 的极限 |
| 重要定理可局部阅读 | 陈述重申关键的对象、预算、量词和例外条件。细节通过带编号的定义定位 | 专论 IV 定理 8.1 指明输入非负、每层观察的信息和半整数的处理 |
| 跨篇沿用主记号 | 改变模型时保留同一对象的符号。局部指标承担不同任务时，先解释对应关系 | 专论 III 的完整周期 $M_N$ 在专论 IV 的链上成为初始模数 $M_0$ |
| 区分论证层次 | 直接结论列在定理或命题中。重写同一结果时标注等价表述。依赖前项的结论说明推导来源。未决问题单列 | 总论 §6.4 合用专论 III、IV，专论 III §7 区分已经证明的界和仍未知的严格分离 |

## 跨篇记号

| 记号 | 含义与条件 | 位置 |
|---|---|---|
| $[q,r]$ | 最小公倍数。$[k]$ 在有限集合的语境下指 $\{1,\ldots,k\}$ | 0、I、III |
| $v_q(n)=\mathbf1_{q\mid n}$ | 标量整除读数。将标记排成向量时用粗体 $\mathbf v_m(i)=v_i(m)$ | 0、I |
| $M_N=[1,\ldots,N]$ | 初段标签的共同周期。链的下标代表层数，故 IV §8 中 $M_0=\operatorname{lcm}(1,\ldots,N)$ | 0、I、III、IV |
| $P_N=\prod_{p\le N}(1-1/p)$ | 互素剩余类的比例。I 附录 C 把截点作为自变量，同一乘积为 $\mathfrak m(N)=P_N$ | 0、I、IV |
| $T=Z+KA+L$ | 目标、付费输出、整数修正与残差。$QZ,A$ 逐项为整数。总论以 $A_0,L_0$ 避免与输入算子混淆 | 0、I、II |
| $\mathcal D,\mathcal R$ | 给定成本下的最小误差、给定容差下的最低成本。下标记录目标或模型 | 0、I、II |
| $B=abc$ | 单个三角网络的容量乘积。位成本为 $\log_2 B$，有预算的最小乘积为 $2^{\mathcal R_Y(\varepsilon)}$ | 0、II |
| $e_0,R_Q(s)$ | 网格最低误差及平方容差为 $e_0^2+s/Q$ 时的最小切片数 | 0、I |
| $F_c(n),\mathcal E_N(c)$ | 初段整系数约数和与完整周期上的平均平方。IV §8 取输入 $X=F_c(n)$ | 0、III、IV |
| $L_{\sigma,H}(N),\kappa_{\sigma,H}$ | 固定首项、符号和高度时的有限极小值与其对数尺度首项常数。$\sigma=+$ 限制约数和非负，系数仍可为负 | III、IV |
| $C_{\mathbb Z}^*$ | 变号且不限高度的临界常数。与一般族的对应为 $C_{\mathbb Z}^*=\kappa_{\pm,\infty}$ | 0、III |
| $J_{\sigma,H}(a)$ | 正截断 $a$ 下的未归一化极小值。$aJ_{\sigma,H}(a)$ 为对应的最小二阶矩 | III |
| $R_{\rm seq},R_*,\Delta$ | 逐层决策的均方风险、末层一次决策的最小风险及额外风险 $\Delta=R_{\rm seq}-R_*$ | 0、IV |

**同形记号的边界。** 专论 I 的 $J_N$ 是张量边界增量，专论 III 的 $J_{\sigma,H}(a)$ 是截断极小值。专论 I 的上支撑泛函 $\Phi$ 和专论 IV 的标量函数 $\Phi(t)=t^2-\operatorname{dist}(t,\mathbb Z)^2$ 分属不同问题。单独摘用时须连同对象名称一起给出。总论用 $\mu_{\rm ar}$ 表示算术 Möbius 函数，以区别于相位平均中的测度 $\mu$。

## 临界常数的推荐表述

取 $c_1=1$，其余系数为任意整数。对模 $M_N$ 均匀的 $n$，令 $F_c(n)=\sum_{q\le N,\,q\mid n}c_q$。允许读数变号。专论 III 的定理 1.1 和 1.3 给出

$$
 C_{\mathbb Z}^*=\lim_{N\to\infty}(\log N)
 \min_{\substack{c\in\mathbb Z^N\\c_1=1}}\mathbb E F_c(n)^2,
 \qquad 1.47037<C_{\mathbb Z}^*<3.51902.
$$

**等价表示。** 在定理 4.4、4.5 的相容性、交换性与支撑条件下，

$$
 C_{\mathbb Z}^*
 =e^{-\gamma}\lim_{a\downarrow0}J_{\pm,\infty}(a)
 =e^{-\gamma}\min_P\mathcal I_0(P).
$$

**直接推论。** 由命题 2.2，$e^\gamma C_{\mathbb Z}^*>2$。这个量给出初段标签与完整约数标签的极限成本比。

**未决问题。** 现有区间不能判定 $\kappa_{+,\infty}>C_{\mathbb Z}^*$。引用时应保留这个限定。

## Editorial conventions in English

1. Give each central object a primary symbol. Introduce legacy notation only at the point of translation.
2. State the actual extremum, limit or bound in the main theorem.
3. Define an auxiliary variable in the argument that uses it. Retain a shared definition when several statements depend on it.
4. Display the equation linking two normalizations. Specify the order of limits and the hypotheses that permit their interchange.
5. Restate the object, restrictions and units needed to read a principal theorem on its own.
6. Reuse notation across papers. Explain when an index denotes a chain level, a cutoff or a target.
7. Distinguish a theorem from its equivalent forms, derived consequences, conjectures and open questions. State the scope of any finite certificate.

A citation should identify the result or methodological precedent it supports. A comparison with previous work should say how the experiment, admissible set or quantity being measured changes. The number of entries in a bibliography is secondary to their relevance.
