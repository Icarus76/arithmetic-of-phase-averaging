# Arithmetic of Phase Averaging · 相位平均的算术

**[ICARUS](https://orcid.org/0009-0005-1631-8843)** · R2 · 16 December 2026 · Mathematical preprints

[English collection, 60 pages](phase-averaging-en.pdf) · [中文合订本，68 页](phase-averaging-zh.pdf) · [Complete release](https://github.com/Icarus76/arithmetic-of-phase-averaging/releases/tag/r2)

How much of a spectral system can be recovered after averaging phases and compressing the resulting measurements? These papers study the role of the arithmetic grid, the cost of a tensor representation, and the information retained when two spaces have the same spectrum.

| Paper | English | 中文 | Source |
| --- | --- | --- | --- |
| 0 | [Spectral triples, arithmetic rate–distortion and inverse geometry](Paper-0/paper-0-en.pdf) | [谱三元组、算术率失真与几何反演](Paper-0/paper-0-zh.pdf) | [LaTeX](Paper-0/paper-0-en.tex) |
| I | [Arithmetic rate–distortion and critical scaling of least common multiple tensors](Paper-I/paper-I-en.pdf) | [最小公倍数张量的算术率失真与临界相变](Paper-I/paper-I-zh.pdf) | [LaTeX](Paper-I/paper-I-en.tex) |
| II | [Lossy spectral geometry and arithmetic distinguishability of isospectral spaces](Paper-II/paper-II-en.pdf) | [有损谱几何与等谱空间的算术辨识](Paper-II/paper-II-zh.pdf) | [LaTeX](Paper-II/paper-II-en.tex) |

**Overview.** Divisibility measurements recover a finite energy table. The choice between two-point and heat probes changes the growth of the worst-case noise amplification.

**Paper I.** Divisibility counts give an entrywise nearest rounding of the least common multiple tensor. The endpoint law quantifies how the minimum number of slices decreases as the error budget grows above the grid floor.

**Paper II.** In the common experiment on Milnor’s isospectral tori, the normalized squared distortions differ by 433/8784 at capacity product 57,600. The inverse minimum for type D is bounded between 68,864 and 69,936. Its exact value remains open.

## 阅读与复算

总论从相位平均的观测量出发，比较不同探针的反演稳定性。专论 I 研究最低网格误差附近能节省多少切片。专论 II 用图和等谱环面说明有损表示保留了哪些几何差别。各篇独立编号，中英文定理号和公式号相同。下载完整压缩包后，在本地打开 `index.html` 即可按章节和修订位置跳转。

The three English sources are self-contained. Compile the chosen file three times with XeLaTeX in its own directory. The verification scripts require Python 3.10 or later and use only the standard library. From the project root run

```sh
python -I -B -S -X utf8 Paper-0/verification/check_inverse.py
python -I -B -S -X utf8 Paper-I/verification/check_endpoint.py
python -I -B -S -X utf8 Paper-I/verification/check_grid.py
python -I -B -S -X utf8 Paper-II/verification/check_graphs.py
python -I -B -S -X utf8 Paper-II/verification/check_roots.py
```

Each script prints JSON. Compare it with the corresponding file in the same directory. The cosine and perturbed-phase tests include floating-point calculations. The scripts check finite cases. The general arguments appear in the papers.

## Citation

ICARUS (2026). *Arithmetic of Phase Averaging (相位平均的算术)*. Revision R2. Three preprints. [https://doi.org/10.5281/zenodo.25299242](https://doi.org/10.5281/zenodo.25299242).

ORCID [0009-0005-1631-8843](https://orcid.org/0009-0005-1631-8843). This collection has not undergone formal peer review.

[修订说明](REVISIONS.md) · [Checksums](SHA256SUMS.txt) · [Copyright and access / 版权声明](RIGHTS.md)

© 2026 ICARUS. All rights reserved. The files are publicly available for reading and download.
