# 一些PDE问题（1）

Chengshuo Qiao · Zhijun Lu · Qirui Ying

| 编号 | 论文 | 页数 | LaTeX |
| :--- | :--- | ---: | :--- |
| 01 | [Unit mass for farthest-point Green measures](01-Green-measures/01-Green-measures.pdf) | 4 | [源码](01-Green-measures/01-Green-measures.tex) |
| 02 | [Recovering a potential from planar Schrödinger growth](02-Growing-domains/02-Growing-domains.pdf) | 5 | [源码](02-Growing-domains/02-Growing-domains.tex) |
| 03 | [Nonuniqueness of planar permeability from two pumping responses](03-Two-pumps/03-Two-pumps.pdf) | 4 | [源码](03-Two-pumps/03-Two-pumps.tex) |
| 04 | [Monotone motion of the maximizing pole of a Dirichlet Green function](04-Green-centres/04-Green-centres.pdf) | 6 | [源码](04-Green-centres/04-Green-centres.tex) |
| 05 | [Single-pole concentration and its scale for a Lane–Emden system](05-Lane-Emden/05-Lane-Emden.pdf) | 6 | [源码](05-Lane-Emden/05-Lane-Emden.tex) |
| 06 | [Nearest and highest Gibbs peaks in Jacobi projections of truncated powers](06-Jacobi-peaks/06-Jacobi-peaks.pdf) | 10 | [源码](06-Jacobi-peaks/06-Jacobi-peaks.tex) |
| 07 | [A necessary condition for positivity of generalized Cesàro means](07-Cesaro-means/07-Cesaro-means.pdf) | 3 | [源码](07-Cesaro-means/07-Cesaro-means.tex) |
| 08 | [Sharp fourth-step subordination for generalized Cesàro means at c = 9/25](08-Fourth-step/08-Fourth-step.pdf) | 7 | [源码](08-Fourth-step/08-Fourth-step.tex) |
| 09 | [Sharp one-mode bounds for univalent weighted harmonic maps](09-Weighted-harmonic/09-Weighted-harmonic.pdf) | 4 | [源码](09-Weighted-harmonic/09-Weighted-harmonic.tex) |

## 编译与复核

每篇论文的参考文献均已写入 TeX 文件。使用带有 newtx 的 TeX 发行版，在论文目录中运行三次 pdfLaTeX 以更新交叉引用。

第 8 篇第 5 节使用[有理数验证脚本](08-Fourth-step/cesaro_fourth.py)。[复核脚本](08-Fourth-step/cesaro_recheck.py)会导入前一个脚本，请将两者保存在同一目录。使用 Python 3.10 或更高版本，在该目录中依次运行以下命令，并保持断言启用。

~~~sh
python -B cesaro_fourth.py
python -B cesaro_recheck.py
~~~
