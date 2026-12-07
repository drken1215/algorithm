---
title: TM 行最小値問題 (SMAWK 法, in $O(H + W)$)
documentation_of: ./smawk.hpp
---

## 概要
$H \times W$ 行列 $A$ が Monotone であること、Totally Monotone であることを次のように定義する。

---
$A$ の $i$ 行目について、最小値 (最適値) を達成する列のうち、最左の番号 (後述する `PREFER_SMALL_ID` を `false` にする場合は最右の番号) を $p_{i}$ とする。このとき、

$$p_{0} \le p_{1} \le \dots \le p_{H-1}$$

が成り立つとき、$A$ は Monotone であるという。

また、$A$ の任意の部分行列が Monotone であるとき、$A$ は Totally Monotone であるという。

---

Totally Monotone であることは、次の条件と同値である (最小化の場合)。

- `PREFER_SMALL_ID = true` の場合：任意の $i < i'$, $j < j'$ に対して、$A_{i,j} > A_{i,j'} \implies A_{i',j} > A_{i',j'}$
- `PREFER_SMALL_ID = false` の場合：任意の $i < i'$, $j < j'$ に対して、$A_{i,j} \ge A_{i,j'} \implies A_{i',j} \ge A_{i',j'}$

本コードは、Totally Monotone 性を満たす行列 $A$ の各行に対する最小値 (最適値) を、計算量 $O(H + W)$ で求めるものである。


## SMAWK 法と Monotone Minima 法の使い分け
一般に、次の関係が成立する。

---
$A$ は Monge $\implies$ $A$ は Totally Monotone $\implies$ $A$ は Monotone 

---

とくに、$A$ が Monge である場合には、SMAWK 法も Monotone Minima 法も適用できる。実際上は、この手の問題では Monge 性を満たすことが多く、次のように整理できる。

- 高速なランダムアクセスができる場合は、SMAWK 法を使えばよい
- 高速なランダムアクセスができないが、高速なスライドアクセスができる場合には、Monotone Minima 法が使える


||Monotone Minima|SMAWK|
|---|---|---|
| 適用条件 | Monotone | Totally Monotone |
| 時間計算量 (ランダムアクセス) | $O(H + W \log H)$ | $O(H + W)$ |
| 時間計算量 (スライドアクセス) | $O((H + W) \log H)$ | 線形時間の保証なし (基本的には使えない) |
| 空間計算量 | $O(H)$ | $O(H + W)$ |




## 仕様

```cpp
template<
    class VAL,
    bool PREFER_SMALL_ID = true,
    class COMP = less<VAL>,
    class FUNC
> 
vector<pair<VAL, int>> SMAWK(int H, int W, const FUNC &f, const COMP &cmp = COMP())
```

### テンプレート引数

- `VAL`：行列の成分の型
- `PREFER_SMALL_ID`：最小値 (最適値) を達成する列のうち、最左のものを返すかどうか
  - デフォルトでは `true`
  - `false` のときは、最小値 (最適値) を達成する列のうち、最右のものを返す
- `COMP`：大小関係を判定する関数の型
- `FUNC`：行列の成分の値を返す関数の型

### 引数と返り値

- `H`, `W`：行列の行数と列数
- `f(i, j)`：行列の $(i, j)$ 成分の値を返す関数
- `cmp(a, b)`：$a$ が $b$ より優れているかを判定する関数 (狭義弱順序とする)
  - デフォルトでは、$a$ が $b$ より小さいかを判定する
- 返り値：受け取る変数を `res` として
  - `res[l].first`：$l$ 行目の最小値 (最適値)
  - `res[l].second`：$l$ 行目の値が最小値 (最適値) を達成する最左 (`PREFER_SMALL_ID = false` の場合は最右) の列番号

### 応用

| 実現したいこと | `PREFER_SMALL_ID` | `cmp` |
|---|---|---|
| 最小値のうちの左端 (デフォルト) | `true` | `less<VAL>()` |
| 最小値のうちの右端 | `false` | `less<VAL>()` |
| 最大値のうちの左端 | `true` | `greater<VAL>()` |
| 最大値のうちの右端 | `false` | `greater<VAL>()` |

```cpp
// 最小化・左端
auto res = SMAWK<long long>(H, W, f);

// 最小化・右端
auto res = SMAWK<long long, false>(H, W, f);

// 最大化・左端
auto res = SMAWK<long long>(H, W, f, greater<long long>());

// 最大化・右端
auto res = SMAWK<long long, false>(H, W, f, greater<long long>());
```


## 問題例

- [COLOCON 2018 Final C - スペースエクスプローラー高橋君](https://beta.atcoder.jp/contests/colopl2018-final-open/tasks/colopl2018_final_c)

## 参考文献

- tatyam: [Monge の手引き書](https://speakerdeck.com/tatyam_prime/monge-noshou-yin-shu)
- 週刊 spaghetti_source: [Totally Monotone Matrix Searching (SMAWK algorithm)](https://topcoder-g-hatena-ne-jp.jag-icpc.org/spaghetti_source/20120923/1348327542.html)
