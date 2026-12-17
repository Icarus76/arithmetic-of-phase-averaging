# Arithmetic of Phase Averaging · 相位平均的算术

**[ICARUS](https://orcid.org/0009-0005-1631-8843)** · 17 December 2026 · R4 · Five mathematical preprints in English and Chinese

[English collection, 123 pages](Arithmetic%20of%20Phase%20Averaging%20%28English%20Collection%29.pdf) · [中文合订本，139 页](相位平均的算术（中文合订本）.pdf) · [Download all five papers and checks · 完整论文集 ZIP](https://raw.githubusercontent.com/Icarus76/arithmetic-of-phase-averaging/main/%E7%9B%B8%E4%BD%8D%E5%B9%B3%E5%9D%87%E7%9A%84%E7%AE%97%E6%9C%AF%EF%BC%88%E4%B8%AD%E8%8B%B1%E5%8F%8C%E8%AF%AD%E8%AE%BA%E6%96%87%E9%9B%86%EF%BC%89.zip)

A finite phase average keeps a spectral difference precisely when the averaging period divides it. How much of the original geometry can we recover from these divisibility tests? The overview and four companion papers study the cost of representing the measurements, distinguishing isospectral spaces, imposing integer coefficients and rounding successive conditional averages.

有限相位平均把谱差化为整除观测。总论从这些观测出发，讨论可以恢复哪些几何信息。四篇专论依次研究张量表示的代价、等谱空间的辨识、筛系数的整数限制，以及逐层取整造成的额外损失。各篇可独立阅读，中英文版的定理与公式编号一致。

## The five papers · 五篇论文

| Paper | English PDF | 中文 PDF | LaTeX |
|---|---|---|---|
| Overview | [Arithmetic of phase averaging. Spectral triples, arithmetic rate–distortion and inverse geometry](相位平均的算术：谱三元组、算术率失真与几何反演/Arithmetic%20of%20phase%20averaging.%20Spectral%20triples,%20arithmetic%20rate–distortion%20and%20inverse%20geometry.pdf) | [相位平均的算术：谱三元组、算术率失真与几何反演](相位平均的算术：谱三元组、算术率失真与几何反演/相位平均的算术：谱三元组、算术率失真与几何反演.pdf) | [Source](相位平均的算术：谱三元组、算术率失真与几何反演/Arithmetic%20of%20phase%20averaging.%20Spectral%20triples,%20arithmetic%20rate–distortion%20and%20inverse%20geometry.tex) |
| I | [Arithmetic rate–distortion and critical scaling of least common multiple tensors](最小公倍数张量的算术率失真与临界相变/Arithmetic%20rate–distortion%20and%20critical%20scaling%20of%20least%20common%20multiple%20tensors.pdf) | [最小公倍数张量的算术率失真与临界相变](最小公倍数张量的算术率失真与临界相变/最小公倍数张量的算术率失真与临界相变.pdf) | [Source](最小公倍数张量的算术率失真与临界相变/Arithmetic%20rate–distortion%20and%20critical%20scaling%20of%20least%20common%20multiple%20tensors.tex) |
| II | [Lossy spectral geometry and arithmetic distinguishability of isospectral spaces](有损谱几何与等谱空间的算术辨识/Lossy%20spectral%20geometry%20and%20arithmetic%20distinguishability%20of%20isospectral%20spaces.pdf) | [有损谱几何与等谱空间的算术辨识](有损谱几何与等谱空间的算术辨识/有损谱几何与等谱空间的算术辨识.pdf) | [Source](有损谱几何与等谱空间的算术辨识/Lossy%20spectral%20geometry%20and%20arithmetic%20distinguishability%20of%20isospectral%20spaces.tex) |
| III | [Limiting constants and Poisson–Dirichlet representations for critical integer sieves](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/Limiting%20constants%20and%20Poisson–Dirichlet%20representations%20for%20critical%20integer%20sieves.pdf) | [临界整系数筛的极限常数与 Poisson–Dirichlet 表示](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示.pdf) | [Source](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/Limiting%20constants%20and%20Poisson–Dirichlet%20representations%20for%20critical%20integer%20sieves.tex) |
| IV | [The cost of successive rounding: conditional expectations and arithmetic realizations](逐层取整的代价/The%20cost%20of%20successive%20rounding%20-%20conditional%20expectations%20and%20arithmetic%20realizations.pdf) | [逐层取整的代价](逐层取整的代价/逐层取整的代价.pdf) | [Source](逐层取整的代价/The%20cost%20of%20successive%20rounding%20-%20conditional%20expectations%20and%20arithmetic%20realizations.tex) |

## Selected results · 主要结果

**Spectral reconstruction and tensor cost.** The overview compares the stability of inversion with two-point and heat probes. The first companion paper quantifies how the minimum slice count falls as the tolerance rises above the grid error floor.

**Isospectral spaces.** In the specified experiment on Milnor’s isospectral tori, the minimum capacity products at the same squared tolerance $Q^2\varepsilon_0^2=118080$ are $57600$ for type $E$ and $69936$ for type $D$. The certificate in Appendix E of the second companion paper excludes all smaller candidates for type $D$.

**The critical integer sieve constant.** For integer coefficients with $c_1=1$, unrestricted height and divisor sums of either sign, the third companion paper studies the minimum mean square over a full period. With $[q,r]$ denoting the least common multiple, Theorems 1.1 and 1.3 give

$$
C_{\mathbb Z}^{*}
=\lim_{N\to\infty}(\log N)
\min_{\substack{c\in\mathbb Z^N\\ c_1=1}}
\sum_{q,r\le N}\frac{c_qc_r}{[q,r]},
\qquad 1.47037<C_{\mathbb Z}^{*}<3.51902 .
$$

The exact value remains open. The current bounds also leave open whether requiring a nonnegative divisor sum strictly increases the limiting constant. [临界整系数筛常数导读](临界整系数筛常数导读.md) 从模六的例子出发，说明归一化、显式上下界和二倍 Poisson–Dirichlet 分割的作用。

**Successive rounding.** The fourth companion paper compares rounding after each conditional expectation with making a single decision at the last level. It treats both fixed and freely chosen terminal moduli. The 52-level threshold and the 4096-level construction have different budget assumptions.

## Reading and verification · 阅读与复算

Extract the ZIP and open `index.html` for the offline contents. The bibliography links back to the pages where the sources are cited. Each English source is self-contained. Run XeLaTeX three times, quoting filenames that contain spaces.

解压后打开 `index.html`，可直接定位各篇定理、附录与计算证书。打开 `参考文献与正文页码.html` 可按研究主题查看文献及其中英文引文页码。下面列出的页码均为分册页码。

[系列记号与写作原则](数学写作原则与记号表.md) · [论文修订说明](论文修订说明.md) · [有限计算复核索引](有限计算复核索引.md) · [Checksums](SHA256SUMS.txt)

| 位置 | 中文与英文单行本页码 |
|---|---|
| 0　§ 6.3　临界整系数筛常数 | [中 20](相位平均的算术：谱三元组、算术率失真与几何反演/相位平均的算术：谱三元组、算术率失真与几何反演.pdf#page=20) · [EN 18](相位平均的算术：谱三元组、算术率失真与几何反演/Arithmetic%20of%20phase%20averaging.%20Spectral%20triples,%20arithmetic%20rate–distortion%20and%20inverse%20geometry.pdf#page=18) |
| III　定理 1.1　临界整系数筛常数的极限 | [中 2](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示.pdf#page=2) · [EN 2](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/Limiting%20constants%20and%20Poisson–Dirichlet%20representations%20for%20critical%20integer%20sieves.pdf#page=2) |
| III　定理 1.3　首项常数的显式界 | [中 3](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示.pdf#page=3) · [EN 2](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/Limiting%20constants%20and%20Poisson–Dirichlet%20representations%20for%20critical%20integer%20sieves.pdf#page=2) |
| III　命题 2.2　单区间下界 | [中 5](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示.pdf#page=5) · [EN 4](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/Limiting%20constants%20and%20Poisson–Dirichlet%20representations%20for%20critical%20integer%20sieves.pdf#page=4) |
| III　定理 4.4　二倍分割的二阶矩 | [中 10](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示.pdf#page=10) · [EN 9](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/Limiting%20constants%20and%20Poisson–Dirichlet%20representations%20for%20critical%20integer%20sieves.pdf#page=9) |
| III　定理 4.5　全局极小分布 | [中 12](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示.pdf#page=12) · [EN 10](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/Limiting%20constants%20and%20Poisson–Dirichlet%20representations%20for%20critical%20integer%20sieves.pdf#page=10) |
| III　命题 7.2　素数对筛上界 | [中 18](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示.pdf#page=18) · [EN 15](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/Limiting%20constants%20and%20Poisson–Dirichlet%20representations%20for%20critical%20integer%20sieves.pdf#page=15) |
| III　推论 C.1　三层递推下界 | [中 24](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示.pdf#page=24) · [EN 20](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/Limiting%20constants%20and%20Poisson–Dirichlet%20representations%20for%20critical%20integer%20sieves.pdf#page=20) |
| III　推论 7.3　系数高度极限 | [中 20](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示.pdf#page=20) · [EN 17](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/Limiting%20constants%20and%20Poisson–Dirichlet%20representations%20for%20critical%20integer%20sieves.pdf#page=17) |
| III　附录 G　移去正截断 | [中 29](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示.pdf#page=29) · [EN 25](临界整系数筛的极限常数与%20Poisson–Dirichlet%20表示/Limiting%20constants%20and%20Poisson–Dirichlet%20representations%20for%20critical%20integer%20sieves.pdf#page=25) |

Use Python 3.10 or later with assertions enabled. The verification program uses only the standard library. Run these commands from the extracted directory for all 24 checks, the seven sieve checks alone, or file integrity alone.

~~~sh
python -I -B -S -X utf8 verify.py
python -I -B -S -X utf8 verify.py --paper III
python -I -B -S -X utf8 verify.py --integrity
~~~

三条命令依次用于完整复算、仅复算临界整系数筛、仅检查文件完整性。程序将输出与配套 JSON 逐项比较。有限计算的复核范围见索引，极限论证及从数学命题到有限计算的归约请参阅原文。

## Citation and earlier edition · 引用与历史版本

ICARUS (2026). *Arithmetic of Phase Averaging (相位平均的算术)*. Revision R4, 17 December 2026. Five preprints. Please identify the individual paper, theorem or section and the Git commit used. [Citation metadata](CITATION.cff).

The [earlier three-paper edition](https://github.com/Icarus76/arithmetic-of-phase-averaging/releases/tag/r2) of 16 December 2026 cites [Zenodo DOI 10.5281/zenodo.25299242](https://doi.org/10.5281/zenodo.25299242). That link is included here for the earlier edition. 引用本次五篇稿件时，请注明论文全名、版本、定理位置及所用提交。

These preprints have not undergone formal peer review. 本系列为公开预印本，尚未经正式同行评审。

© 2026 ICARUS. All rights reserved. [Copyright and access · 版权与访问](版权与访问.md)
