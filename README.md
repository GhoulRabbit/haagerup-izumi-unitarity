# Unitarizability of pseudo-unitary Haagerup-Izumi categories of odd order

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0 · 25 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [Exact check](check_horn.py) · [Version 1.0](https://github.com/GhoulRabbit/haagerup-izumi-unitarity/tree/v1.0) · [Paper page](https://ghoulrabbit.github.io/haagerup-izumi-unitarity/)

## Odd-order Haagerup–Izumi categories

Are the positive Galois conjugates of the cyclic Haagerup-Izumi family unitary for every odd order? **Yes, up to tensor equivalence.** Theorem 1.1 applies to every pseudo-unitary realization of the fusion rules over any finite abelian group of odd order. It imposes no extra conditions on the associator. This answers [Gannon, Schopieray and Yadav, Remark 3.8](https://arxiv.org/pdf/2609.25185v1#page=11) and the unitarity question for [Huang’s construction](https://arxiv.org/abs/2609.15986) in [Physics Commons PC-7762](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7762).

## The rank-twelve modular datum

Can the rank-twelve modular datum of Liu and Ding have a nonunitary realization? **No.** [Liu and Ding, Section 6](https://arxiv.org/pdf/2610.15792v1#page=8) left this possibility open after excluding unitary realizations by a multiplicative Horn obstruction. Theorem 1.2 rules out every modular realization of their specified datum. Its fusion ring also occurs with other twists.

## The formal codegree criterion

Theorem 1.3 treats positive spherical modular fusion categories with two exceptional formal codegrees Kb and K/b, where s is a positive odd integer, K = s(s + 4), and b = (s + 2 + √K)/2. All other codegrees must be odd integers at most s + 4. An arithmetic rigidity argument and a coefficientwise congruence extend [Sun’s dyadic rotations](https://hexagonmath.org/2612.01718v1) to these irrational dimensions. A [compactness criterion of Galindo, Rowell and Ruan](https://arxiv.org/pdf/2611.27972v2#page=39) gives unitarizability.

## 奇数阶融合范畴与秩十二模数据

奇数阶循环群上的 Haagerup–Izumi 范畴，正维数的伽罗瓦共轭是否都可酉化？定理 1.1 给出肯定答案，并涵盖任意奇数阶有限阿贝尔群上的伪酉实现。刘九和与丁徐祉晗研究的秩十二模数据是否有非酉实现？定理 1.2 证明这组指定扭转的模数据没有任何模范畴实现。

## Exact finite check

The proof is in the paper. Run `python check_horn.py` with Python 3.10 or later and compare with [the recorded output](checks.txt). The program starts with the spectrum and full twist in Liu and Ding, equation (16). It generates 144 rank-one and 10,296 rank-two inequalities, testing all 1,302 determinant-compatible tuples in six branches with integer arithmetic. Its scope is the cited finite Horn calculation.

## Citation

```bibtex
@misc{Nie2026HaagerupIzumi,
  author = {Zirun Nie},
  title = {Unitarizability of pseudo-unitary {Haagerup--Izumi}
           categories of odd order},
  year = {2026},
  note = {Preprint, version 1.0, 25 December 2026},
  url = {https://github.com/GhoulRabbit/haagerup-izumi-unitarity/tree/v1.0}
}
```
