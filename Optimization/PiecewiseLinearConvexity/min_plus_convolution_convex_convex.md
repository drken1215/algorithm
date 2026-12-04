---
title: Min Plus Convolution (凸と凸)
documentation_of: ./min_plus_convolution_convex_convex.hpp
---

## 概要
数列 $A = (A_{0}, A_{1}, \dots, A_{N})$, $B = (B_{0}, B_{1}, \dots, B_{M})$ に対して

$$C_{k} = \min_{i+j=k} (A_{i} + B_{j})$$

と定義される数列 $C = (C_{0}, C_{1}, \dots, C_{N+M})$ を、$A, B$ の **min-plus convolution** という。$A, B$ のうち少なくとも一方に凸性 or 凹性があるとき、min-plus convolution の計算を高速に実行できることが知られている。


## 解法の概要

- $A, B$ がともに凸のとき：「傾きの等しい線分同士のミンコフスキー和」で求められる
- $A$ が凸のとき：$D_{i,j} = A_{i-j} + B_{j}$ が Monge であることを活かした解法 (SMAWK, CHT など)
- $A$ が凹のとき：$D_{i,j} = A_{i-j} + B_{j}$ が anti-Monge であることを活かした解法 (SMAWK, CHT など)

本ライブラリでは、$A, B$ がともに凸である場合を扱う。


## $A, B$ がともに凸のとき



## 参考文献

- Algorithm Lecture: [凸数列の min-plus 畳み込み](https://info.atcoder.jp/entry/algorithm_lectures/min_plus_convolution)
