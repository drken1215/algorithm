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
Monge 単一始点最短路問題について、いくつかの解法を比較する。通常の Monge 単一始点最短路問題では、noshi's 簡易 LARSCH 法はメリット・デメリットのバランスが良く、競技プログラミングにおいて広く用いられている。


|| 計算量 | スライドアクセス可能性 | 実装量 | 適用条件 | 備考 |
|---|---|---|---|---|---|
| [分割統治 Monotone Minima 法](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/dd_monotone_minima.hpp.html) | $O(N \log^{2} N)$ | 可 | 少ない | $g$ が局所的に Monotone | 局所的な構造への対応 (anti-Monge DAG など) を得意とする |
| [分割統治 SMAWK 法](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/dd_smawk.hpp.html) | $O(N \log N)$ | 通常不可 | 普通 | $g$ が局所的に TM | 局所的な構造への対応 (anti-Monge DAG など) を得意とする |
| [noshi's 簡易 LARSCH 法](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/simple_larsch.hpp.html) | $O(N \log N)$ | 可 | 普通 | $g$ 全体が TM | メリデメのバランスが良い |
| [LARSCH 法](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/larsch.hpp.html) | $O(N)$ | 通常不可 | 多い | $g$ 全体が TM |理論計算量が最良 |
| [General Li Chao Tree](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_shortest_path_by_cht.hpp.html) | $O(N \log N)$ | 通常不可 | 普通 | PSC 性 | 前提条件が Monge 性より緩く、適用範囲が広い |

なお、スライドアクセス解法とは、辺 $(l, r)$ のコストが、なんらかの数列や文字列などの区間 $[l, r)$ についての値と対応しており、$l$ や $r$ をインクリメント・デクリメントしたときのコストの差分を高速に計算できることを利用するものを指す。



## 仕様

```cpp
template<
    class VAL,
    template<class, bool> class SOLVER = SimpleLARSCH
> 
struct MongeShortestPath;
```

### テンプレート引数

- `VAL`：辺コストの型
- `SOLVER`：Monge 単一始点最短路問題を解く解法

本コードの選択可能な解法は以下の通りである。

|`SOLVER`|解法|ランダムアクセス版|スライドアクセス版|
|---|---|---|---|
|`DDMonotoneMinima`| 分割統治 Monotone Minima 法 | 可 | 可 |
|`DDSMAWK`| 分割統治 SMAWK 法 | 可 | 不可 |
|`SimpleLARSCH`| noshi's 簡易 LARSCH 法 | 可 | 可 |
|`LARSCH`| LARSCH 法 | 可 | 不可 |
|`MongeShortestPathByCHT`| General Li Chao Tree を用いる方法 | 可 | 不可 |


### ランダムアクセス版の関数 `solve(N, f)`

```cpp
template<class FUNC> vector<pair<VAL, int>> solve(int N, const FUNC &f)
```

- 整数 `N`：頂点番号が $0, 1, 2, \dots, N$ であるとする (頂点数は $N + 1$)
- 関数 `f(l, r)`：辺 $(l, r)$ のコストを返す関数
- 返り値：受け取る変数を `res` として
  - `res[v].first`：頂点 $0$ から頂点 $v$ への最短路の重み
  - `res[v].second`：頂点 $0$ から頂点 $v$ への最短路において、$v$ に至る直前の頂点の番号 (存在しない場合は -1)
- また、構造体のメンバ変数にも結果が格納される
  - `dp[v]`：頂点 $0$ から頂点 $v$ への最短路の重み
  - `cnt[v]`：頂点 $0$ から頂点 $v$ への最短路に含まれる辺の本数 (`reconstruct(v)` で復元されるものについて)
  - `prev[v]`：頂点 $0$ から頂点 $v$ への最短路において、$v$ に至る直前の頂点の番号 (存在しない場合は -1)
- その後、メンバ関数 `reconstruct(v)` を呼ぶことで、頂点 $0$ から頂点 $v$ への最短路が復元される


### スライドアクセス版の関数 `solve(N, ini, add, del, get)`

```cpp
template<class STATE, class ADD, class DEL, class GETCOST> 
vector<pair<VAL, int>> solve(int N, const STATE &ini, const ADD &add, const DEL &del, const GETCOST &get) 
```

- テンプレート型 `STATE`：辺 $(l, r)$ に対応する区間 $[l, r)$ についての情報をまとめた構造体の型
- 整数 `N`：頂点番号が $0, 1, 2, \dots, N$ であるとする (頂点数は $N + 1$)
- `STATE` 型変数 `ini`：幅のない区間に対応する値
- 関数 `add(st, i)`：辺 $(l, r)$ のコストが、区間 $[l, r)$ についての値に対応するとして、区間に index $i$ の分を追加するときの `STATE` 型変数 `st` の変化を記述する関数
- 関数 `del(st, i)`：辺 $(l, r)$ のコストが、区間 $[l, r)$ についての値に対応するとして、区間から index $i$ の分を削除するときの `STATE` 型変数 `st` の変化を記述する関数
- 関数 `get(st)`:辺 $(l, r)$ のコストが、区間 $[l, r)$ についての値に対応するとして、区間の情報を表す `STATE` 型変数 `st` から辺コスト $f(l, r)$ を得るための関数
- 返り値や、メンバ変数に格納される結果については、ランダムアクセス版と同様


### 応用的なメンバ関数
以降、ランダムアクセス版について述べる。スライドアクセス版についても同様である。

```cpp
template<class FUNC>
vector<int> find_lex_opt_path(int N, const FUNC &f, bool lex_min = true) const
```

- `lex_min = true` のとき：頂点 0 を始点とする最短路のうち、訪問する頂点の順序が辞書順最小のものを求める
- `lex_min = false` のとき：頂点 0 を始点とする最短路のうち、訪問する頂点の順序が辞書順最大のものを求める


```cpp
template<class FUNC>
pair<VAL, int> find_opt_num(int N, const FUNC &f, bool cnt_min = true) const 
```

- `cnt_min = true` のとき：頂点 0 から頂点 $N$ へ至る最短路について、そのコストと、路に含まれる辺数の最小値を求める
- `cnt_min = false` のとき：頂点 0 から頂点 $N$ へ至る最短路について、そのコストと、路に含まれる辺数の最大値を求める


## 使用例

### ソルバーの指定

```cpp
// noshi's 簡易 LARSCH（デフォルト）
MongeShortestPath<long long> opt;

// DD Monotone Minima
MongeShortestPath<long long, DDMonotoneMinima> opt;

// DD SMAWK
MongeShortestPath<long long, DDSMAWK> opt;

// noshi's 簡易 LARSCH（明示的に指定）
MongeShortestPath<long long, SimpleLARSCH> opt;

// LARSCH
MongeShortestPath<long long, LARSCH> opt;
```

### ランダムアクセス版

```cpp
// LARSCH 法を指定
MongeShortestPath<long long, LARSCH> opt;

// 通常の単一始点最短路
auto res = opt.solve(N, f);

// 各頂点への最短距離, 各頂点への最短路に含まれる辺の本数, 最短路の遷移元
auto dp = opt.dp;
auto cnt = opt.cnt;
auto prev = opt.prev;

// 頂点 0 から N への最短路
auto path = opt.reconstruct();

// 辞書順最小・最大の最短路
auto path_min = opt.find_lex_opt_path(N, f);
auto path_max = opt.find_lex_opt_path(N, f, false);

// 頂点 N への最短路長と辺数最小値・最大値
auto [mincost, mincnt] = opt.find_opt_num(N, f);
auto [mincost, maxcnt] = opt.find_opt_num(N, f, false);
```

### スライドアクセス版

```cpp
// 簡易 LARSCH 法を指定
MongeShortestPath<long long, SimpleLARSCH> opt;

// 通常の単一始点最短路
opt.solve(N, ini, add, del, get);

// 辞書順最小・最大の最短路
auto path_min = opt.find_lex_opt_path(N, ini, add, del, get);
auto path_max = opt.find_lex_opt_path(N, ini, add, del, get, false);

// 頂点 N への最短路長と辺数最小値・最大値
auto [mincost, mincnt] = opt.find_opt_num(N, ini, add, del, get);
auto [mincost, maxcnt] = opt.find_opt_num(N, ini, add, del, get, false);
```


## 問題例

- [AtCoder EDPC Z - Frog 3](https://atcoder.jp/contests/dp/tasks/dp_z)
- [Codeforces Round 189 (Div. 1) C. Kalila and Dimna in the Logging Industry](https://codeforces.com/contest/319/problem/C)
- [yukicoder No.705 ゴミ拾い Hard](https://yukicoder.me/problems/no/705)


## 参考文献

- tatyam: [Monge の手引き書](https://speakerdeck.com/tatyam_prime/monge-noshou-yin-shu)
- noshi: [簡易版 LARSCH Algorithm](https://noshi91.hatenablog.com/entry/2023/02/18/005856)
