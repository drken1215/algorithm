---
title: AtCoder ABC 126 F - XOR Matching (構築) (NoviSteps 1D)
documentation_of: ./ABC_126_F_construction.cpp
---

## 問題概要
$M, K$ を $0$ 以上の整数とする。  
$0$ 以上 $2^{M}$ 以下の整数が 2 個ずつあって、これを並べ替えてできる長さ $2^{M+1}$ の数列 $a$ であって、

+ $a_i = a_j$ となるような任意の $i \lt j$ に対して、$a_{i}$ ${\rm xor}$ $a_{i+1}$  ${\rm xor}$ $\dots$  ${\rm xor}$ $a_{j} = K$ となっている

ようなものを一つ求めよ。存在しない場合は -1 を出力せよ。

## 制約

- $0 \le M \le 17$
- $0 \le K \le 10^{9}$

## 解法メモ

- [解説記事へ](https://drken1215.hatenablog.com/entry/2019/05/19/230600)

