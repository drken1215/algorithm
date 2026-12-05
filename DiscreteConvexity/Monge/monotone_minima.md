---
title: Monotone 行最小値問題 (Monotone Minima 法, in $O(H + W \log H)$)
documentation_of: ./monotone_minima.hpp
---

## 概要
$H \times W$ 行列 $A$ が Monotone であるとき、計算量 $O(H + W \log H)$ で、$A$ の各行に対する最小値を求める。

本コードでは、$A$ が Monotone であることを次のように定義する。

---
$A$ の $i$ 行目について、最小値を達成する列のうち、最も左の列の番号を $p_{i}$ とする。このとき、

$$p_{0} \le p_{1} \le \dots \le p_{H-1}$$

が成り立つとき、$A$ は Monotone であるという。

---


## 仕様

```cpp
template<class VAL, class FUNC, class COMP = std::less<VAL>> 
vector<pair<VAL, int>> MonotoneMinima(int H, int W, const FUNC &f, const COMP &cmp = COMP())
```

- `VAL`：行列の成分の型
- `H`, `W`：行列の行数と列数
- `f(i, j)`：行列の $(i, j)$ 成分の値を返す関数
- `cmp(a, b)`：$a$ が $b$ より小さいかどうかを判定する関数
  - デフォルトの `cmp = std::less<VAL>` を指定すると、最左の argmin を取得する仕様になる
  - `cmp = greater<VAL>` を指定すると、最左の argmin を取得する仕様になる
- 返り値：受け取る変数を `res` として
  - `res[l].first`: $l$ 行目の最小値
  - `res[l].second`: $l$ 行目の値が最小となる最も左の列の番号


## 問題例

- [COLOCON 2018 Final C - スペースエクスプローラー高橋君](https://atcoder.jp/contests/colopl2018-final-open/tasks/colopl2018_final_c)

## 参考文献

- tatyam: [Monge の手引き書](https://speakerdeck.com/tatyam_prime/monge-noshou-yin-shu)
