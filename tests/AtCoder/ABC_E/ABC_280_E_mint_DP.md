---
title: AtCoder ABC 280 E - Critical Hit (mint の DP) (NoviSteps 1Q-)
documentation_of: ./ABC_280_E_mint_DP.cpp
---

# 問題概要
体力が $N$ であるモンスターが 1 体います。高橋君はモンスターに対し、モンスターの体力が 1 以上残っている限り繰り返し攻撃を行います。

高橋君は 1 回の攻撃で、$\frac{P}{100}$ の確率でモンスターの体力を 2 減らし、$1 - \frac{P}{100}$ の確率でモンスターの体力を 1 減らします。

モンスターの体力が 0 以下になるまでに行う攻撃回数の期待値を mod 998244353 で出力してください。


# 制約

- $1 \le N \le 2 \times 10^{5}$

## 解法メモ

- [解説記事へ](https://drken1215.hatenablog.com/entry/2022/12/07/113800)
