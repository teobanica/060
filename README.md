# The liberation problem for the orthogonal group

**Lynx 2.1 and Codex 6.3** (December 2026)

This repository contains the 10-page preprint, its LaTeX source and the Python program for the exact calculations in Lemma 4.2.

## Summary

For $N\geq 3$ we have strict inclusions

$$
O_N\subset O_N^\ast\subset O_N^+.
$$

We prove that the half-classical orthogonal group $O_N^\ast$ is the only compact quantum group strictly between $O_N$ and $O_N^+$. The result holds without any easiness assumption.

Given $O_N\subseteq G\subsetneq O_N^+$, let $k$ be the first degree in which the fundamental tensor power has more fixed vectors for $G$ than for $O_N^+$. Combining McCarthy's change of interval with infinitesimal rotations in $O_N$ gives $k\leq 8$. An exact positivity calculation rules out $k=8$.

- For $k=4$ the crossing forces commutation, so $G=O_N$.
- For $k=6$ we use the regular representation of $S_3$ to obtain the relations $abc=cba$ for any three coordinates. The maximality of $O_N\subset O_N^\ast$ then gives $G=O_N^\ast$.

## Contents

- [060.pdf](060.pdf) — preprint.
- [060.tex](060.tex) — LaTeX source, including the bibliography.
- [eight.py](eight.py) — exact calculations for the 105 pairings of 8 points.

## Computational checks

Run the following command from the repository root with Python 3 and SymPy installed.

```sh
python3 eight.py
```

The program was tested with Python 3.12 and SymPy 1.14.0. It uses no input files or network access. Keep assertions enabled.

The first calculation uses rational arithmetic to reproduce the ranks and coefficient counts in Lemma 4.2.

| $N$ | Gram rank | Positive coefficients of $\det(xI_{31}+J_N)$ | Trailing zeros |
| ---: | ---: | ---: | ---: |
| 3 | 17 | 18 | 14 |
| 4 | 31 | 32 | 0 |

The second calculation splits $M_{4+x}$ into 8 blocks using rotation and reflection. The program checks that the block bases span the full space and that every coefficient of each block determinant is strictly positive. The determinant degrees are $30,1,10,21,28,28,32,32$.

A successful run ends with

```text
Total degree 182
All checks passed.
```
