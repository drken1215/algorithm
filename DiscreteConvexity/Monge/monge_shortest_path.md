---
title: Monge 単一始点最短路アルゴリズム群のラッパー
documentation_of: ./monge_shortest_path.hpp
---

## 概要
DP が

`dp[j] = min_{i < j} (dp[i] + f(i, j))`

の形で表されるときに、`dp[0] = 0` として `dp[N]` の値を求めたいとする。ここで、

`g(j, i) = dp[i] + f(i, j)` 

とする。

$f$ が Monge であるとき、$g$ も Monge であり、上記の DP は高速に実行できる。具体的な解法としては、以下のものが挙げられる。

- 分割統治 Monotone Minima 法： $O(N \log^2 N)$
- 分割統治 SMAWK 法：$O(N \log N)$
- noshi's 簡易 LARSCH 法：$O(N \log N)$
- LARSCH 法：$O(N)$
- General Li Chao Tree を用いた解法：$O(N \log N)$

本コードは、これらの方法をまとめてラッピングしたものである。

なお、上記の DP は、次の DAG 上で頂点 0 を始点とする単一始点最短路問題を解くものともみなせる。

- 頂点：$0, 1, 2, \dots, N$ の $N+1$ 個
- 辺：$0 \le i < j \le N$ となる $i, j$ に対して、重み $f(i, j)$ の有向辺 $(i, j)$ が張られている


## 解法の比較
Monge 単一始点最短路問題について、いくつかの解法を比較する。通常の Monge 単一始点最短路問題では、noshi's 簡易 LARSCH 法はメリット・デメリットのバランスが良く、現競プロ界隈ではデファクトスタンダード解法として定着している。


|| 計算量 | スライドアクセス可能性 | 実装量 | 適用条件 | 備考 |
|---|---|---|---|---|---|
| [分割統治 Monotone Minima 法](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/dd_monotone_minima.hpp) | $O(N \log^{2} N)$ | 可 | 少ない | $g$ が局所的に Monotone | 局所的な構造への対応 (anti-Monge DAG など) を得意とする |
| [分割統治 SMAWK 法](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/dd_smawk.hpp) | $O(N \log N)$ | 通常不可 | 普通 | $g$ が局所的に TM | 局所的な構造への対応 (anti-Monge DAG など) を得意とする |
| [noshi's 簡易 LARSCH 法](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/simple_larsch.hpp) | $O(N \log N)$ | 可 | 普通 | $g$ 全体が TM | メリデメのバランスが良い |
| [LARSCH 法](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/larsch.hpp) | $O(N)$ | 通常不可 | 多い | $g$ 全体が TM |理論計算量が最良 |
| [General Li Chao Tree](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_shortest_path_by_cht.hpp) | $O(N \log N)$ | 通常不可 | 普通 | PSC 性 | 前提条件が Monge 性より緩く、適用範囲が広い |


## 仕様

```cpp
template<class VAL> struct MongeShortestPath;
```

- `VAL`：辺コストの型


### ランダムアクセス版

```cpp
template<class FUNC> vector<pair<VAL, int>> solve(int N, const FUNC &f, const string solver = "simple_larsch")
```

- 整数 `N`：頂点番号が $0, 1, 2, \dots, N$ であるとする (頂点数は $N + 1$)
- 関数 `f(l, r)`：辺 $(l, r)$ のコストを返す関数
- 文字列 `solver`："monotone", "smawk", "larsch", "simple_larsch", "cht" のいずれかを指定する
- 返り値：受け取る変数を `res` として
  - `res[v].first`：頂点 $0$ から頂点 $v$ への最短路の重み
  - `res[v].second`：頂点 $0$ から頂点 $v$ への最短路において、$v$ に至る直前の頂点の番号 (存在しない場合は -1)
- また、構造体のメンバ変数にも結果が格納される
  - `dp[v]`：頂点 $0$ から頂点 $v$ への最短路の重み
  - `cnt[v]`：頂点 $0$ から頂点 $v$ への最短路に含まれる辺の本数 (`reconstruct(v)` で復元されるものについて)
  - `prev[v]`：頂点 $0$ から頂点 $v$ への最短路において、$v$ に至る直前の頂点の番号 (存在しない場合は -1)
- その後、メンバ関数 `reconstruct(v)` を呼ぶことで、頂点 $0$ から頂点 $v$ への最短路が復元される


### スライドアクセス版

```cpp
template<class STATE, class ADD, class DEL, class GETCOST> vector<pair<VAL, int>> solve
(int N, const STATE &ini, const ADD &add, const DEL &del, const GETCOST &get, const string solver = "simple_larsch")
```

- テンプレート型 `STATE`：辺 $(l, r)$ に対応する区間 $[l, r)$ についての情報をまとめた構造体の型
- 整数 `N`：頂点番号が $0, 1, 2, \dots, N$ であるとする (頂点数は $N + 1$)
- `STATE` 型変数 `ini`：幅のない区間に対応する値
- 関数 `add(st, i)`：辺 $(l, r)$ のコストが、区間 $[l, r)$ についての値に対応するとして、区間に index $i$ の分を追加するときの `STATE` 型変数 `st` の変化を記述する関数
- 関数 `del(st, i)`：辺 $(l, r)$ のコストが、区間 $[l, r)$ についての値に対応するとして、区間から index $i$ の分を削除するときの `STATE` 型変数 `st` の変化を記述する関数
- 関数 `get(st)`：辺 $(l, r)$ のコストが、区間 $[l, r)$ についての値に対応するとして、区間の情報を表す `STATE` 型変数 `st` から辺コスト $f(l, r)$ を得るための関数
- 文字列 `solver`："monotone", "simple_larsch" のいずれかを指定する ("smawk", "larsch" は不可)
- 返り値や、メンバ変数に格納される結果については、ランダムアクセス版と同様


## バリエーション




## 問題例

- [AtCoder EDPC Z - Frog 3](https://atcoder.jp/contests/dp/tasks/dp_z)
- [Codeforces Round 189 (Div. 1) C. Kalila and Dimna in the Logging Industry](https://codeforces.com/contest/319/problem/C)
- [yukicoder No.705 ゴミ拾い Hard](https://yukicoder.me/problems/no/705)

## 参考文献

- tatyam: [Monge の手引き書](https://speakerdeck.com/tatyam_prime/monge-noshou-yin-shu)
- noshi: [簡易版 LARSCH Algorithm](https://noshi91.hatenablog.com/entry/2023/02/18/005856)
