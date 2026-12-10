---
title: Monotone 単一始点最短路問題 (分割統治 Monotone Minima 法, in $O(N \log^{2} N)$)
documentation_of: ./dd_monotone_minima.hpp
---

## 概要
Monotone Minima 法に対して、オンライン・オフライン変換を施して得られる分割統治 Monotone Minima 法。

DP が

`dp[j] = min_{i < j} (dp[i] + f(i, j))`

の形で表されるときに、`dp[0] = 0` として `dp[N]` の値を求めたいとする。ここで、

`g(j, i) = dp[i] + f(i, j)` 

とする。

分割統治 Monotone Minima 法の各再帰段階で Monotone Minima 法を適用する $g$ の長方形部分行列が Monotone であるならば、$O(N \log^{2} N)$ の計算量で DP テーブルを求めることができる。

なお、上記の DP は、次の DAG 上で頂点 0 を始点とする単一始点最短路問題を解くものともみなせる。

- 頂点：$0, 1, 2, \dots, N$ の $N+1$ 個
- 辺：$0 \le i < j \le N$ となる $i, j$ に対して、重み $f(i, j)$ の有向辺 $(i, j)$ が張られている


## 注意点

### 適用できない場合

- `f(i, j)` が Monotone であっても、`g(j, i) = dp[i] + f(i, j)` が Monotone であるとは限らない
- さらに、`g(j, i)` 全体が Monotone であっても、各再帰段階で Monotone Minima 法を適用する `g` の長方形部分行列が Monotone であるとは限らない

### 適用できる場合

- `g(j, i)` 全体が Totally Monotone であるとき、`g` の長方形部分行列が Monotone であることが保証される
- `f(i, j)` が Monge であるとき、`g(j, i) = dp[i] + f(i, j)` も Monge であることが保証される
  - **`f` の Monge 性が「事実上の適用条件」**だといえる


## 仕様

```cpp
template<class VAL, bool PREFER_SMALL_ID = true> 
struct DDMonotoneMinima;
```

### テンプレート引数

- `VAL`：辺コストの型
- `PREFER_SMALL_ID`：内部の Monotone Minima 法において、最小値 (最適値) を達成する列のうち、最左のものを返すかどうか
  - デフォルトでは `true`
  - `false` のときは、最小値 (最適値) を達成する列のうち、最右のものを返す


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


### スライドアクセス版の関数 `solve(N, add, del, get)`
スライドアクセス版は、辺 $(l, r)$ のコストが、なんらかの数列や文字列などの区間 $[l, r)$ についての値と対応しており、愚直に計算すると時間を要するが、$l$ や $r$ をインクリメント・デクリメントしたときのコストの差分を高速に計算できる状況を考えている。

```cpp
template<class ADD, class DEL, class GETCOST> 
vector<pair<VAL, int>> solve(int N, const ADD &add, const DEL &del, const GETCOST &get)
```

- 整数 `N`：頂点番号が $0, 1, 2, \dots, N$ であるとする (頂点数は $N + 1$)
- 関数 `add(i)`：辺 $(l, r)$ のコストが、区間 $[l, r)$ についての値に対応するとして、区間に index $i$ の分を追加するときのコストの差分を記述する関数
- 関数 `del(i)`：辺 $(l, r)$ のコストが、区間 $[l, r)$ についての値に対応するとして、区間から index $i$ の分を削除するときのコストの差分を記述する関数
- 関数 `get()`：辺 $(l, r)$ のコストを返す関数
- 返り値や、メンバ変数に格納される結果については、ランダムアクセス版と同様

呼び出し時には、空区間に対応する状態に初期化しておく。また、終了時に管理区間が空区間に戻っていることは保証しない。


## 応用
一般に、最短路は複数考えられることがある。頂点 $0$ を始点とする最短路のうち、辺数を最小化・最大化したり、経路内の頂点列の辞書順を最小化・最大化したりする問題を考える。

辺コスト関数 $f$ が Monge である場合には、`PREFER_SMALL_ID` の値や、DP の向きを適切に設定することによって、下表に示すバリエーションに対応できる。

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
    DDMonotoneMinima<long long> opt;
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
