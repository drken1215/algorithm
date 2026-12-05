---
title: Monotone 単一始点最短路問題 (分割統治 Monotone Minima 法, in $O(N \log^{2} N)$)
documentation_of: ./dd_monotone_minima.hpp
---

## 概要
Monotone Minima 法に対して、オンライン・オフライン変換を施して得られる分割統治 Monotone Minima 法。

DP が

`dp[j] = min_{i < j} (dp[i] + func(i, j))`

の形で表されるときに、`dp[0] = 0` として `dp[N]` の値を求めたいとする。ここで、

`g(j, i) = dp[i] + func(i, j)` 

とする。

分割統治 Monotone Minima 法の各再帰段階で Monotone Minima 法を適用する $g$ の長方形部分行列が Monotone であるならば、$O(N \log^{2} N)$ の計算量で DP テーブルを求めることができる。

なお、上記の DP は、次の DAG 上で頂点 0 を始点とする単一始点最短路問題を解くものともみなせる。

- 頂点：$0, 1, 2, \dots, N$ の $N+1$ 個
- 辺：$0 \le i < j \le N$ となる $i, j$ に対して、重み $f(i, j)$ の有向辺が張られている


## 注意点

- `func(i, j)` が Monotone であっても、`g(j, i) = dp[i] + func(i, j)` が Monotone であるとは限らない
  - その場合には、分割統治 Monotone Minima 法を適用できない
  - さらに、`g(j, i)` 全体が Monotone であっても、各再帰段階で Monotone Minima 法を適用する `g` の長方形部分行列が Monotone であるとは限らない
- `g(j, i)` 全体が Totally Monotone であれば、各再帰段階で Monotone Minima 法を適用する `g` の長方形部分行列が Monotone であることが保証され、分割統治 Monotone Minima 法を適用できる
- `func(i, j)` が Monge であるとき、`g(j, i) = dp[i] + func(i, j)` も Monge である
  - `func` の **Monge 性が「事実上の適用条件」である**といえる
  - 辺のない部分のコストを `INF` とする使い方でも動作するが、Monge 性が壊れないように注意


## 仕様

```cpp
template<class VAL> struct DDMonotoneMinima;
```

構造体 `DDMonotoneMinima<VAL>` を宣言して、関数 `solve(N, f)` を呼び出す。

- 整数 `N`: 頂点番号が $0, 1, 2, \dots, N$ であるとする (頂点数は $N + 1$)
- 関数 `f(l, r)`: 辺 $(l, r)$ のコストを返す関数
- 返り値: 受け取る変数を `res` として
  - `res[v].first`: 頂点 $0$ から頂点 $v$ への最短路の重み
  - `res[v].second`: 頂点 $0$ から頂点 $v$ への最短路において、$v$ に至る直前の頂点の番号 (存在しない場合は -1)
- また、構造体のメンバ変数にも結果が格納される
  - `dp[v]`: 頂点 $0$ から頂点 $v$ への最短路の重み
  - `cnt[v]`: 頂点 $0$ から頂点 $v$ への最短路に含まれる辺の本数
  - `prev[v]`: 頂点 $0$ から頂点 $v$ への最短路において、$v$ に至る直前の頂点の番号 (存在しない場合は -1)
- メンバ関数 `reconstruct(v)` を呼ぶことで、頂点 $0$ から頂点 $v$ への最短路が復元される


### ランダムアクセス版

```cpp
template<class FUNC> vector<pair<VAL, int>> solve(int N, const FUNC &)
```

- 整数 `N`: 頂点番号が $0, 1, 2, \dots, N$ であるとする (頂点数は $N + 1$)
- 関数 `f(l, r)`: 辺 $(l, r)$ のコストを返す関数


### スライドアクセス版

```cpp
template<class ADD, class DEL, class GETCOST> vector<vector<pair<VAL, int>>> solve
(int N, const ADD &add, const DEL &del, const GETCOST &get)
```

- 整数 `N`: 頂点番号が $0, 1, 2, \dots, N$ であるとする (頂点数は $N + 1$)
- 関数 `add(i)`: 辺 $(l, r)$ のコストが、区間 $[l, r)$ についての値に対応するとして、区間に index $i$ の分を追加するときのコストの差分を記述する関数
- 関数 `del(i)`: 辺 $(l, r)$ のコストが、区間 $[l, r)$ についての値に対応するとして、区間から index $i$ の分を削除するときのコストの差分を記述する関数
- 関数 `get()`: 辺 $(l, r)$ のコストを返す関数

呼び出し時には、空区間に対応する状態に初期化しておく。


## 問題例

- [AtCoder EDPC Z - Frog 3](https://atcoder.jp/contests/dp/tasks/dp_z)
- [Codeforces Round 189 (Div. 1) C. Kalila and Dimna in the Logging Industry](https://codeforces.com/contest/319/problem/C)
- [yukicoder No.705 ゴミ拾い Hard](https://yukicoder.me/problems/no/705)

## 参考文献

- tatyam: [Monge の手引き書](https://speakerdeck.com/tatyam_prime/monge-noshou-yin-shu)
