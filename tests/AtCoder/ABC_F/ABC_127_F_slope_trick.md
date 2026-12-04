---
title: AtCoder ABC 127 F - Absolute Minima (slope trick) (NoviSteps 2D)
documentation_of: ./ABC_127_F_slope_trick.cpp
---

# 問題概要
関数 $f(x)$ があります。 はじめ、$f$ は定数関数 $f(x)=0$ である。

$Q$ 個のクエリが与えられるので、順番に処理せよ。

- 更新クエリ `1 a b`:　2整数 $a, b$ が与えられるので、$g(x)=f(x)+ \lvert x − a \rvert +b$ として $f(x)$ を $g(x)$ で置き換える。
- 求値クエリ `2`:　$f(x)$ の最小値を与える $x$、および $f(x)$ の最小値を出力する。ただし、そのような $x$ が複数存在する場合には最小の $x$を答える。


# 制約

- $1 \le Q \le 2 \times 10^{5}$

## 解法メモ

- [解説記事へ](https://drken1215.hatenablog.com/entry/2019/06/15/114700)
