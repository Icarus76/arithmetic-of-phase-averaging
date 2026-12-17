# Arithmetic of Phase Averaging

**[ICARUS](https://orcid.org/0009-0005-1631-8843)** · 17 December 2026 · R4 · Five mathematical preprints in English and Chinese

[English collection, 123 pages](Arithmetic%20of%20Phase%20Averaging%20%28English%20Collection%29.pdf) · [中文合订本，139 页](Arithmetic%20of%20Phase%20Averaging%20%28Chinese%20Collection%29.pdf) · [Download all five papers and checks · 完整论文集 ZIP](https://github.com/Icarus76/arithmetic-of-phase-averaging/releases/download/r4/Arithmetic-of-Phase-Averaging-Bilingual-Collection.zip)

A finite phase average keeps a spectral difference precisely when the averaging period divides it. How much of the original geometry can we recover from these divisibility tests? The overview and four companion papers study the cost of representing the measurements, distinguishing isospectral spaces, imposing integer coefficients and rounding successive conditional averages.

有限相位平均把谱差化为整除观测。总论从这些观测出发，讨论可以恢复哪些几何信息。四篇专论依次研究张量表示的代价、等谱空间的辨识、筛系数的整数限制，以及逐层取整造成的额外损失。各篇可独立阅读，中英文版的定理与公式编号一致。

[Individual citations](How%20to%20Cite.md) · [BibTeX](Citations.bib) · [GitHub Release](https://github.com/Icarus76/arithmetic-of-phase-averaging/releases/tag/r4)

## The five papers · 五篇论文

| English paper | Translation | Source |
|---|---|---|
| [Arithmetic of Phase Averaging: Spectral Triples, Arithmetic Rate-Distortion and Inverse Geometry](Arithmetic%20of%20Phase%20Averaging/Arithmetic%20of%20Phase%20Averaging%20-%20Spectral%20Triples,%20Arithmetic%20Rate-Distortion%20and%20Inverse%20Geometry.pdf) | [Chinese PDF](Arithmetic%20of%20Phase%20Averaging/Arithmetic%20of%20Phase%20Averaging%20-%20Spectral%20Triples,%20Arithmetic%20Rate-Distortion%20and%20Inverse%20Geometry%20%28Chinese%29.pdf) | [LaTeX](Arithmetic%20of%20Phase%20Averaging/Arithmetic%20of%20Phase%20Averaging%20-%20Spectral%20Triples,%20Arithmetic%20Rate-Distortion%20and%20Inverse%20Geometry.tex) |
| [Arithmetic Rate-Distortion and Critical Scaling of Least Common Multiple Tensors](Least%20Common%20Multiple%20Tensors/Arithmetic%20Rate-Distortion%20and%20Critical%20Scaling%20of%20Least%20Common%20Multiple%20Tensors.pdf) | [Chinese PDF](Least%20Common%20Multiple%20Tensors/Arithmetic%20Rate-Distortion%20and%20Critical%20Scaling%20of%20Least%20Common%20Multiple%20Tensors%20%28Chinese%29.pdf) | [LaTeX](Least%20Common%20Multiple%20Tensors/Arithmetic%20Rate-Distortion%20and%20Critical%20Scaling%20of%20Least%20Common%20Multiple%20Tensors.tex) |
| [Lossy Spectral Geometry and Arithmetic Distinguishability of Isospectral Spaces](Lossy%20Spectral%20Geometry/Lossy%20Spectral%20Geometry%20and%20Arithmetic%20Distinguishability%20of%20Isospectral%20Spaces.pdf) | [Chinese PDF](Lossy%20Spectral%20Geometry/Lossy%20Spectral%20Geometry%20and%20Arithmetic%20Distinguishability%20of%20Isospectral%20Spaces%20%28Chinese%29.pdf) | [LaTeX](Lossy%20Spectral%20Geometry/Lossy%20Spectral%20Geometry%20and%20Arithmetic%20Distinguishability%20of%20Isospectral%20Spaces.tex) |
| [Limiting Constants and Poisson-Dirichlet Representations for Critical Integer Sieves](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves.pdf) | [Chinese PDF](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves%20%28Chinese%29.pdf) | [LaTeX](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves.tex) |
| [The Cost of Successive Rounding: Conditional Expectations and Arithmetic Realizations](Successive%20Rounding/The%20Cost%20of%20Successive%20Rounding%20-%20Conditional%20Expectations%20and%20Arithmetic%20Realizations.pdf) | [Chinese PDF](Successive%20Rounding/The%20Cost%20of%20Successive%20Rounding%20-%20Conditional%20Expectations%20and%20Arithmetic%20Realizations%20%28Chinese%29.pdf) | [LaTeX](Successive%20Rounding/The%20Cost%20of%20Successive%20Rounding%20-%20Conditional%20Expectations%20and%20Arithmetic%20Realizations.tex) |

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

The exact value remains open. The current bounds also leave open whether requiring a nonnegative divisor sum strictly increases the limiting constant. [临界整系数筛常数导读](Critical%20Integer%20Sieve%20Constant.md) 从模六的例子出发，说明归一化、显式上下界和二倍 Poisson–Dirichlet 分割的作用。

**Successive rounding.** The fourth companion paper compares rounding after each conditional expectation with making a single decision at the last level. It treats both fixed and freely chosen terminal moduli. The 52-level threshold and the 4096-level construction have different budget assumptions.

## Reading and verification · 阅读与复算

Extract the ZIP and open `index.html` for the offline contents. The bibliography links back to the pages where the sources are cited. Each English source is self-contained. Run XeLaTeX three times, quoting filenames that contain spaces.

解压后打开 `index.html`，可直接定位各篇定理、附录与计算证书。打开 `Bibliography and Page Index.html` 可按研究主题查看文献及其中英文引文页码。下面列出的页码均为分册页码。

[系列记号与写作原则](Notation%20and%20Writing%20Conventions.md) · [论文修订说明](Revision%20Notes.md) · [有限计算复核索引](Computational%20Checks.md) · [Checksums](SHA256SUMS.txt)

| 位置 | 中文与英文单行本页码 |
|---|---|
| 0　§ 6.3　临界整系数筛常数 | [中 20](Arithmetic%20of%20Phase%20Averaging/Arithmetic%20of%20Phase%20Averaging%20-%20Spectral%20Triples,%20Arithmetic%20Rate-Distortion%20and%20Inverse%20Geometry%20%28Chinese%29.pdf#page=20) · [EN 18](Arithmetic%20of%20Phase%20Averaging/Arithmetic%20of%20Phase%20Averaging%20-%20Spectral%20Triples,%20Arithmetic%20Rate-Distortion%20and%20Inverse%20Geometry.pdf#page=18) |
| III　定理 1.1　临界整系数筛常数的极限 | [中 2](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves%20%28Chinese%29.pdf#page=2) · [EN 2](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves.pdf#page=2) |
| III　定理 1.3　首项常数的显式界 | [中 3](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves%20%28Chinese%29.pdf#page=3) · [EN 2](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves.pdf#page=2) |
| III　命题 2.2　单区间下界 | [中 5](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves%20%28Chinese%29.pdf#page=5) · [EN 4](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves.pdf#page=4) |
| III　定理 4.4　二倍分割的二阶矩 | [中 10](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves%20%28Chinese%29.pdf#page=10) · [EN 9](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves.pdf#page=9) |
| III　定理 4.5　全局极小分布 | [中 12](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves%20%28Chinese%29.pdf#page=12) · [EN 10](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves.pdf#page=10) |
| III　命题 7.2　素数对筛上界 | [中 18](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves%20%28Chinese%29.pdf#page=18) · [EN 15](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves.pdf#page=15) |
| III　推论 C.1　三层递推下界 | [中 24](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves%20%28Chinese%29.pdf#page=24) · [EN 20](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves.pdf#page=20) |
| III　推论 7.3　系数高度极限 | [中 20](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves%20%28Chinese%29.pdf#page=20) · [EN 17](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves.pdf#page=17) |
| III　附录 G　移去正截断 | [中 29](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves%20%28Chinese%29.pdf#page=29) · [EN 25](Critical%20Integer%20Sieves/Limiting%20Constants%20and%20Poisson-Dirichlet%20Representations%20for%20Critical%20Integer%20Sieves.pdf#page=25) |

Use Python 3.10 or later with assertions enabled. The verification program uses only the standard library. Run these commands from the extracted directory for all 24 checks, the seven sieve checks alone, or file integrity alone.

~~~sh
python -I -B -S -X utf8 verify.py
python -I -B -S -X utf8 verify.py --paper III
python -I -B -S -X utf8 verify.py --integrity
~~~

三条命令依次用于完整复算、仅复算临界整系数筛、仅检查文件完整性。程序将输出与配套 JSON 逐项比较。有限计算的复核范围见索引，极限论证及从数学命题到有限计算的归约请参阅原文。

## Citation and versions

ICARUS (2026). *Arithmetic of Phase Averaging*. Version R4. [GitHub release](https://github.com/Icarus76/arithmetic-of-phase-averaging/releases/tag/r4) · [ORCID 0009-0005-1631-8843](https://orcid.org/0009-0005-1631-8843).

[How to cite each paper](How%20to%20Cite.md) · [BibTeX](Citations.bib) · [Citation metadata](CITATION.cff) · [Previous three-paper edition](https://github.com/Icarus76/arithmetic-of-phase-averaging/releases/tag/r2)

For the integer sieve bounds, cite *Limiting Constants and Poisson-Dirichlet Representations for Critical Integer Sieves*, Theorem 1.3. These preprints have not undergone formal peer review.

© 2026 ICARUS. All rights reserved. [Copyright and access](Rights.md)
