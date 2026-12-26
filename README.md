# Unitarizability at odd norm and modular data of near-group centers

Zirun Nie · Qiuzhen College, Tsinghua University · Version 2.0, 26 December 2026

[Paper](paper.pdf) · [Standalone source](paper.tex) · [First edition](https://github.com/GhoulRabbit/haagerup-izumi-unitarity/tree/v1.0)

## Odd norm and braid group images

Every pseudo-unitary fusion category of odd Frobenius–Perron dimension norm is unitarizable. We prove Grossman and Izumi’s Conjecture 3.7 for positive near-group categories of odd order. This answers [Question 8.13 of Galindo, Rowell and Ruan](https://arxiv.org/pdf/2611.27972v2#page=40) under the odd norm hypothesis. We sew cyclic covers to compare signed rotation traces and take joint moments by rotating several strings simultaneously. If the Frobenius–Perron dimension is twice an algebraic integer of odd norm, the result also holds for exponent divisible by four.

## Near-group categories and subfactors

We determine the modular factor of the center for positive near-group categories of odd order. For odd cyclic Haagerup–Izumi categories we realize every pointed associator, count the resulting center data and determine which twists in Evans and Gannon’s Question 5 occur as subfactor doubles. The example at t = 39 distinguishes multiplicities of primes from distinct prime factors. We also classify modular categories with two Galois orbits of coprime sizes and the fusion categories with the type D multiplication matrix.

## Relation to version 1

The first version appeared on 25 December 2026 under the title *Unitarizability of pseudo-unitary Haagerup-Izumi categories of odd order*. The Haagerup–Izumi special case can be deduced from prior results. The exclusion of the rank-twelve datum discussed by Liu and Ding already follows from [Grossman and Izumi, Remark 3.10](https://arxiv.org/pdf/1906.07397v2#page=17). Section 1 corrects the attribution and describes the new results. The original tag is preserved.

## Verification

Run XeLaTeX three times on paper.tex with Times New Roman and TeX Gyre Termes Math. Run [verify_examples.py](verify_examples.py) for the finite arithmetic and modular-data checks recorded in [examples.txt](examples.txt). The independent finite verification of the Horn step in [check_horn.py](check_horn.py) with [checks.txt](checks.txt) is retained from version 1. Both scripts use the Python standard library. These checks cover examples. The categorical proofs are given in the paper and have not been formalized.

## Problem and version links

[Galindo, Rowell and Ruan, Question 8.13](https://arxiv.org/pdf/2611.27972v2#page=40) · [Paper page](https://ghoulrabbit.github.io/haagerup-izumi-unitarity/) · [Version 2.0](https://github.com/GhoulRabbit/haagerup-izumi-unitarity/tree/v2.0) · [Citation](CITATION.cff)

Are braid group images relatively compact for every pseudo-unitary braided fusion category? The answer is yes at odd norm. For cyclic Haagerup–Izumi categories of odd order t ≥ 3 every pointed associator occurs. If σ₀ counts divisors, the number of distinct center data is at least σ₀(t²)σ₀(t²+4)/2, with equality when t²+4 is square-free. We also classify the tensor realizations of the type D multiplication matrix.

伪酉融合范畴何时可酉化？全局维数的范数为奇数时可酉化。证明正奇阶近群范畴的 Grossman–Izumi 猜想 3.7，构造全部奇循环结合子，并给出 Evans–Gannon 问题 5 的判据。

Zirun Nie. Unitarizability at odd norm and modular data of near-group centers. Preprint, version 2.0, 26 December 2026. https://github.com/GhoulRabbit/haagerup-izumi-unitarity/tree/v2.0
