---
title: Monge 単一始点最短路問題 (by noshi's 簡易 LARSCH 法, in $O(N \log N)$)
documentation_of: ./simple_larsch.hpp
---

## 概要
[noshi's 簡易 LARSCH 法](https://noshi91.hatenablog.com/entry/2023/02/18/005856) (計算量 $O(N \log N)$) は、LARSCH 法 (計算量 $O(N)$) から列削減 (Column Reduce) に相当する処理を省略したものである。LARSCH 法と比較すると、計算量がやや悪化する代わりに、実装量を大幅に抑えることができ、辺コストへのスライドアクセスも可能なものとなっている。

DP が

`dp[j] = min_{i < j} (dp[i] + f(i, j))`

の形で表されるときに、`dp[0] = 0` として `dp[N]` の値を求めたいとする。ここで、

`g(j, i) = dp[i] + f(i, j)` 

とする。

$g$ が定義域全体で Totally Monotone であるとき、noshi's 簡易 LARSCH 法を用いて $O(N \log N)$ の計算量で DP テーブルを求めることができる。とくに、$f$ が Monge であるとき、$g$ も Monge であり (したがって Totally Monotone でもあり)、noshi's 簡易 LARSCH 法を適用できる。

なお、上記の DP は、次の DAG 上で頂点 0 を始点とする単一始点最短路問題を解くものともみなせる。

- 頂点：$0, 1, 2, \dots, N$ の $N+1$ 個
- 辺：$0 \le i < j \le N$ となる $i, j$ に対して、重み $f(i, j)$ の有向辺 $(i, j)$ が張られている


### 注意点

- ここで、Totally Monotone 性は、後述する `PREFER_SMALL_ID` で指定された同値処理に関するものとする (具体的には[ここ](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/smawk.hpp.html)を参照)
- `f(i, j)` が Totally Monotone であっても、`g(j, i) = dp[i] + f(i, j)` が Totally Monotone であるとは限らない
- `f(i, j)` が Monge であるとき、`g(j, i) = dp[i] + f(i, j)` も Monge である

上記のことから、`f` の Monge 性は、noshi's 簡易 LARSCH 法を適用できる十分条件だといえる。



## 他の方法との比較
Monge 単一始点最短路問題について、いくつかの解法を比較する。通常の Monge 単一始点最短路問題では、noshi's 簡易 LARSCH 法はメリット・デメリットのバランスが良く、競技プログラミングにおいて広く用いられている。


|| 計算量 | スライドアクセス可能性 | 実装量 | 適用条件 | 備考 |
|---|---|---|---|---|---|
| [分割統治 Monotone Minima 法](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/dd_monotone_minima.hpp.html) | $O(N \log^{2} N)$ | 可 | 少ない | $g$ が局所的に Monotone | 局所的な構造への対応 (anti-Monge DAG など) を得意とする |
| [分割統治 SMAWK 法](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/dd_smawk.hpp.html) | $O(N \log N)$ | 通常不可 | 普通 | $g$ が局所的に TM | 局所的な構造への対応 (anti-Monge DAG など) を得意とする |
| [noshi's 簡易 LARSCH 法](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/simple_larsch.hpp.html) | $O(N \log N)$ | 可 | 普通 | $g$ 全体が TM | メリデメのバランスが良い |
| [LARSCH 法](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/larsch.hpp.html) | $O(N)$ | 通常不可 | 多い | $g$ 全体が TM | 理論計算量が最良 |
| [General Li Chao Tree](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_shortest_path_by_cht.hpp.html) | $O(N \log N)$ | 通常不可 | 普通 | PSC 性 | 前提条件が Monge 性より緩く、適用範囲が広い |

なお、スライドアクセス解法は、辺 $(l, r)$ のコストがなんらかの数列や文字列などの区間 $[l, r)$ についての値と対応しており、愚直に計算すると時間を要するが、$l$ や $r$ をインクリメント・デクリメントしたときのコストの差分を高速に計算できる状況を考えている。スライドアクセス解法が可能であるとは、$l$ や $r$ をインクリメント・デクリメントする回数を小さく抑えられることを意味する。


## 仕様

```cpp
template<class VAL, bool PREFER_SMALL_ID = true> 
struct SimpleLARSCH;
```

### テンプレート引数

- `VAL`：辺コストの型
- `PREFER_SMALL_ID`：最短路の遷移元となり得る頂点が複数存在するとき、頂点番号が最小のものを選択するかどうか
  - デフォルトでは `true`
  - `false` の場合は頂点番号が最大のものを選択する


### ランダムアクセス版の関数 `solve(N, f)`

```cpp
template<class FUNC> vector<pair<VAL, int>> 
solve(int N, const FUNC &f)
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
template<class STATE, class ADD, class DEL, class GETCOST> vector<pair<VAL, int>> 
solve(int N, const STATE &ini, const ADD &add, const DEL &del, const GETCOST &get)
```

- テンプレート型 `STATE`：辺 $(l, r)$ に対応する区間 $[l, r)$ についての情報をまとめた構造体の型
- 整数 `N`：頂点番号が $0, 1, 2, \dots, N$ であるとする (頂点数は $N + 1$)
- `STATE` 型変数 `ini`：幅のない区間に対応する値
- 関数 `add(st, i)`：辺 $(l, r)$ のコストが、区間 $[l, r)$ についての値に対応するとして、区間に index $i$ の分を追加するときの `STATE` 型変数 `st` の変化を記述する関数
- 関数 `del(st, i)`：辺 $(l, r)$ のコストが、区間 $[l, r)$ についての値に対応するとして、区間から index $i$ の分を削除するときの `STATE` 型変数 `st` の変化を記述する関数
- 関数 `get(st)`:辺 $(l, r)$ のコストが、区間 $[l, r)$ についての値に対応するとして、区間の情報を表す `STATE` 型変数 `st` から辺コスト $f(l, r)$ を得るための関数
- 返り値や、メンバ変数に格納される結果については、ランダムアクセス版と同様


なお、区間ウィンドウ $[l, r)$ についての情報をまとめた構造体 `STATE` が必要になるのは、noshi's 簡易 LARSCH 法の内部では、2 つのウィンドウ (中央の頂点への緩和と右端の頂点への緩和) を独立に管理するためである。STATE のコピーによって、互いに干渉せず更新可能な 2 つの状態が生成されることを仮定する。

`add`、`del`、`get` の呼び出し回数の総和は $O(N\log N)$ である。



## 応用
一般に、最短路は複数考えられることがある。頂点 $0$ を始点とする最短路のうち、辺数を最小化・最大化したり、経路内の頂点列の辞書順を最小化・最大化したりする問題を考える。

辺コスト関数 $f$ が Monge である場合 (より一般には $g$ 全体が Monotone である場合) には、`PREFER_SMALL_ID` の値や、DP の向きを適切に設定することによって、下表に示すバリエーションに対応できる。

|DP の方向|`PREFER_SMALL_ID = true`|`PREFER_SMALL_ID = false`|
|---|---|---|
|順方向|辺数最小|辺数最大|
|逆方向|辺数最小・辞書順最大|辺数最大・辞書順最小|

具体的な実現方法については、以下を参照。

- [EDPC Z - Frog 3 において、コスト最小な経路のうち辞書順最小のものを求める](https://drken1215.github.io/algorithm/tests/MyTests/EDPC_Z_lexicographically_smallest.test.cpp)
- [EDPC Z - Frog 3 において、コスト最小な経路についての、辺数の最小値と最大値を求める](https://drken1215.github.io/algorithm/tests/MyTests/EDPC_Z_find_range_edge_num.test.cpp)


## 使用例

```cpp
// AtCoder EDPC Z - Frog 3
/*
    H は単調増加数列
    chmin(dp[j], dp[i] + (H[j] - H[i])^2 + C)
    i -> j のコスト：(H[j] - H[i])^2 ...... 差の凸関数は Monge
    スタート: 0, ゴール: N-1
*/
int main() {
    long long N, C;
    cin >> N >> C;
    vector<long long> H(N);
    for (long long i = 0; i < N; i++) cin >> H[i];
    auto func = [&](int i, int j) -> long long {
        return (H[j] - H[i]) * (H[j] - H[i]) + C;
    };
    SimpleLARSCH<long long> opt;
    auto res = opt.solve(N-1, func);
    cout << res[N-1].first << endl;
}
```


## 問題例

- [AtCoder EDPC Z - Frog 3](https://atcoder.jp/contests/dp/tasks/dp_z)
- [Codeforces Round 189 (Div. 1) C. Kalila and Dimna in the Logging Industry](https://codeforces.com/contest/319/problem/C)
- [yukicoder No.705 ゴミ拾い Hard](https://yukicoder.me/problems/no/705)


## 参考文献

- tatyam：[Monge の手引き書](https://speakerdeck.com/tatyam_prime/monge-noshou-yin-shu)
- noshi：[簡易版 LARSCH Algorithm](https://noshi91.hatenablog.com/entry/2023/02/18/005856)
