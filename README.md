# 八格点量子链的显式读出协议

**An explicit 17-time sampling law for uniform average mixing on the eight-vertex path.**

读出时刻固定在半整数网格，最大的时刻为 19.5。按给定权重抽样，同一套协议对八个初始格点都给出恰好均匀的终态位置分布。每个读出概率均严格大于 0.027。

八格点的存在性和至多 17 点上界已有公开证明。本包给出实际读出时刻、精确权重的定义，以及两套原理不同的计算机辅助验证。[在先证明](https://github.com/SCOPE-Science/SCOPE2026/blob/main/2026/10/04/uniform-average-mixing-on-the-eight-vertex-path-p-8--606431707242/RESULT.md)

| 阅读材料 | 文件 |
|---|---|
| 中文研究札记 | [PDF](paper/P8-quantum-walk.pdf) · [可编辑中文源文件](paper/note.zh.html) |
| English proof and independent site-basis derivation | [English manuscript](paper/proof.en.md) |
| 查新范围与更正 | [查新记录](records/prior-art.md) |
| 时刻与权重 | [十二位小数表](records/weights.csv)；精确值见正文线性方程。 |
| 可对照的运行输出 | [能谱法](records/spectral-run.txt) · [格点法](records/site-run.txt) |

## 运行

在仓库根目录使用常规 Python 3，保留断言。第一条命令只用标准库。第二套验证需要 SymPy，已在 1.14.0 下运行。

```sh
python verification/verify_spectrum.py
python -m pip install sympy==1.14.0
python verification/verify_sites.py
```

两条路径分别证明权重正性与均匀混合。第一条使用余弦矩和有理区间消元。第二条从格点上的反对称矩阵出发，使用整系数秩、泰勒余项和逆矩阵扰动界。日志里的小数仅供实验模拟，两个程序的证明判定都不依赖这些小数。此包采用计算机辅助证明，尚无第三方同行评议或 Lean 形式化。研究和程序由对话中的 AI 助手编制。
