# 有限计算索引 · Computational checks

在解压目录内使用 Python 3.10 或以上版本。程序仅用标准库，核对清单后在本地重算，并把结果逐项与随附 JSON 比较。请保留断言。整包重算包含 24 组计算。

~~~text
python -I -B -S -X utf8 verify.py
python -I -B -S -X utf8 verify.py --paper III
python -I -B -S -X utf8 verify.py --integrity
~~~

第二行只复算专论 III 的七组计算，第三行只核对清单。使用 `--quick` 时仅跳过 `dual_52_independent`。如单独运行某个程序，请使用相同的解释器选项。输出 JSON 中的比例单位见各脚本的说明和对应正文。

**复核顺序**　专论 III 的下界先查 `check_critical_sieve` 再查 `check_signed_refinement`。上界先查 `check_sieve_limits` 再查 `check_pair_sieve`。定理 4.4–4.5 依赖条件分布、阶乘矩、紧性与极限论证，须阅读附录 E–G。专论 II 的附录 E 和专论 IV 的附录 F 使用计算机辅助证明，需结合正文核查枚举为何完备。

The scripts are self-contained standard-library programs. Their JSON records cover the finite cases, inequalities and certificates specified below. Proofs of limits, analytic estimates and reductions to finite cases require mathematical review. The integrity manifest detects accidental changes within a trusted copy.

## Paper 0　相位平均的算术：谱三元组、算术率失真与几何反演

| 程序 | 记录 | 检查范围 |
|---|---|---|
| [check_inverse.py](Arithmetic%20of%20Phase%20Averaging/checks/check_inverse.py) | [JSON](Arithmetic%20of%20Phase%20Averaging/checks/check_inverse.json) | 探针矩阵、谱差可见性与热权常数的有限检查 |
| [check_divisors.py](Arithmetic%20of%20Phase%20Averaging/checks/check_divisors.py) | [JSON](Arithmetic%20of%20Phase%20Averaging/checks/check_divisors.json) | 命题 3.4 与乘法分解。覆盖 33,800 组三元组、3,477 个标签子族和模六算例 |

## Paper I　最小公倍数张量的算术率失真与临界相变

| 程序 | 记录 | 检查范围 |
|---|---|---|
| [check_grid.py](Least%20Common%20Multiple%20Tensors/checks/check_grid.py) | [JSON](Least%20Common%20Multiple%20Tensors/checks/check_grid.json) | Euler 乘积的区间、容量与网格误差 |
| [check_endpoint.py](Least%20Common%20Multiple%20Tensors/checks/check_endpoint.py) | [JSON](Least%20Common%20Multiple%20Tensors/checks/check_endpoint.json) | 分块、平均值、删除费用与端点算例 |
| [check_boundary.py](Least%20Common%20Multiple%20Tensors/checks/check_boundary.py) | [JSON](Least%20Common%20Multiple%20Tensors/checks/check_boundary.json) | 命题 6.8 与附录 C。检查 4 至 256 的边界增量、周期均值、例外项和素数对分解 |

## Paper II　有损谱几何与等谱空间的算术辨识

| 程序 | 记录 | 检查范围 |
|---|---|---|
| [check_graphs.py](Lossy%20Spectral%20Geometry/checks/check_graphs.py) | [JSON](Lossy%20Spectral%20Geometry/checks/check_graphs.json) | 扩张图、联结图与两个根系的有限算例 |
| [check_roots.py](Lossy%20Spectral%20Geometry/checks/check_roots.py) | [JSON](Lossy%20Spectral%20Geometry/checks/check_roots.json) | 定理 6.1 中固定容量乘积 57,600 的正向失真、度数界和矩形见证 |
| [check_capacity.py](Lossy%20Spectral%20Geometry/checks/check_capacity.py) | [JSON](Lossy%20Spectral%20Geometry/checks/check_capacity.json) | 定理 6.1 和附录 E。正交内积直接计数、较小面积排除、13,087 个方向及例外分支 |

## Paper III　临界整系数筛的极限常数与 Poisson–Dirichlet 表示

| 程序 | 记录 | 检查范围 |
|---|---|---|
| [check_sieve_limits.py](Critical%20Integer%20Sieves/checks/check_sieve_limits.py) | [JSON](Critical%20Integer%20Sieves/checks/check_sieve_limits.json) | 附录 B 的原始分块构造与有限转移。其中 3.676565 用作新构造的起点 |
| [check_critical_sieve.py](Critical%20Integer%20Sieves/checks/check_critical_sieve.py) | [JSON](Critical%20Integer%20Sieves/checks/check_critical_sieve.json) | 变号模型的第一份三层证书，提供下界 1.45627 |
| [check_signed_refinement.py](Critical%20Integer%20Sieves/checks/check_signed_refinement.py) | [JSON](Critical%20Integer%20Sieves/checks/check_signed_refinement.json) | 推论 C.1，400,000 个小区间、三轮向外取整。最终下界大于 1.47037 |
| [check_pair_sieve.py](Critical%20Integer%20Sieves/checks/check_pair_sieve.py) | [JSON](Critical%20Integer%20Sieves/checks/check_pair_sieve.json) | 命题 7.2，100 与 150 个区间的配对、删边和预算比。最后给出 3.519017050126 的有理上界 |
| [check_positive_sieve.py](Critical%20Integer%20Sieves/checks/check_positive_sieve.py) | [JSON](Critical%20Integer%20Sieves/checks/check_positive_sieve.json) | 非负约数和模型的三次约束、严格余量与大素数剔除 |
| [check_pd.py](Critical%20Integer%20Sieves/checks/check_pd.py) | [JSON](Critical%20Integer%20Sieves/checks/check_pd.json) | 命题 2.2 的有理不等式、有限分解与定理 4.4 的有限类比 |
| [audit_sieve.py](Critical%20Integer%20Sieves/checks/audit_sieve.py) | [JSON](Critical%20Integer%20Sieves/checks/audit_sieve.json) | 三标签算例、周期枚举、传递式和非负模型缺口的交叉检查 |

## Paper IV　逐层取整的代价

| 程序 | 记录 | 检查范围 |
|---|---|---|
| [check_tower.py](Successive%20Rounding/checks/check_tower.py) | [JSON](Successive%20Rounding/checks/check_tower.json) | 条件均值、严格链、平局与精度预算 |
| [check_finite_frontier.py](Successive%20Rounding/checks/check_finite_frontier.py) | [JSON](Successive%20Rounding/checks/check_finite_frontier.json) | 有限状态递推与布尔值检查 |
| [check_terminal.py](Successive%20Rounding/checks/check_terminal.py) | [JSON](Successive%20Rounding/checks/check_terminal.json) | 末层预算、分段节点和概率检查 |
| [check_budget_windows.py](Successive%20Rounding/checks/check_budget_windows.py) | [JSON](Successive%20Rounding/checks/check_budget_windows.json) | 单位区间与其他预算下的有限比较 |
| [dual_52_independent.py](Successive%20Rounding/checks/dual_52_independent.py) | [JSON](Successive%20Rounding/checks/dual_52_independent.json) | 定理 6.1 的独立支撑直线检查。耗时较长，完整复算包含本项 |
| [check_period.py](Successive%20Rounding/checks/check_period.py) | [JSON](Successive%20Rounding/checks/check_period.json) | 第 7 节及附录 E 的周期例子 |
| [verify_minimum_4096.py](Successive%20Rounding/checks/verify_minimum_4096.py) | [JSON](Successive%20Rounding/checks/verify_minimum_4096.json) | 定理 F.1，无输入预算时的精确最小承载模数和末项分支 |
| [check_sieve_depth.py](Successive%20Rounding/checks/check_sieve_depth.py) | [JSON](Successive%20Rounding/checks/check_sieve_depth.json) | 第 8 节的非负筛、严格链和贪心分组，推论 C.2 的固定末层计算 |
| [audit_rounding.py](Successive%20Rounding/checks/audit_rounding.py) | [JSON](Successive%20Rounding/checks/audit_rounding.json) | 剩余类、位数、换测度、六层与周期的独立复核 |
