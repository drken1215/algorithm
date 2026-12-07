---
title: Monotone 行最小値問題 (Monotone Minima 法, in $O(H + W \log H)$)
documentation_of: ./monotone_minima.hpp
---

## 概要
$H \times W$ 行列 $A$ が Monotone であることを次のように定義する。

---
$A$ の $i$ 行目について、最小値 (最適値) を達成する列のうち、最左の番号 (後述する `PREFER_SMALL_ID` を `false` にする場合は最右の番号) を $p_{i}$ とする。このとき、

$$p_{0} \le p_{1} \le \dots \le p_{H-1}$$

が成り立つとき、$A$ は Monotone であるという。

---

本コードは、Monotone 性を満たす行列 $A$ の各行に対する最小値 (最適値) を、以下に示す計算量で求めるものである。

- 行列 $A$ の各成分に対して $O(1)$ の計算量でランダムアクセスできる場合：$O(H + W \log H)$
- 行列 $A$ の各成分に対して $O(1)$ の計算量でスライドアクセスできる場合：$O((H + W) \log H)$ 


## 仕様

```cpp
template<
    class VAL, 
    bool PREFER_SMALL_ID = true,
    class COMP = less<VAL>,
    class FUNC
> 
vector<pair<VAL, int>> MonotoneMinima(int H, int W, const FUNC &f, const COMP &cmp = COMP())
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
auto res = MonotoneMinima<long long>(H, W, f);

// 最小化・右端
auto res = MonotoneMinima<long long, false>(H, W, f);

// 最大化・左端
auto res = MonotoneMinima<long long>(H, W, f, greater<long long>());

// 最大化・右端
auto res = MonotoneMinima<long long, false>(H, W, f, greater<long long>());
```


## 問題例

- [COLOCON 2018 Final C - スペースエクスプローラー高橋君](https://atcoder.jp/contests/colopl2018-final-open/tasks/colopl2018_final_c)


## 参考文献

- tatyam：[Monge の手引き書](https://speakerdeck.com/tatyam_prime/monge-noshou-yin-shu)
