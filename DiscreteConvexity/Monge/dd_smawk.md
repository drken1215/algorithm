---
title: TM 単一始点最短路問題 (分割統治 SMAWK 法, in $O(N \log N)$)
documentation_of: ./dd_smawk.hpp
---

## 概要
SMAWK 法に対して、オンライン・オフライン変換を施して得られる分割統治 SMAWK 法。

DP が

`dp[j] = min_{i < j} (dp[i] + f(i, j))`

の形で表されるときに、`dp[0] = 0` として `dp[N]` の値を求めたいとする。ここで、

`g(j, i) = dp[i] + f(i, j)` 

とする。

分割統治 SMAWK 法の各再帰段階で SMAWK 法を適用する $g$ の長方形部分行列が Totally Monotone であるならば、$O(N \log N)$ の計算量で DP テーブルを求めることができる。とくに、$g$ 全体が Totally Monotone であるならば、$O(N \log N)$ の計算量で DP テーブルを求めることができる。

なお、上記の DP は、次の DAG 上で頂点 0 を始点とする単一始点最短路問題を解くものともみなせる。

- 頂点：$0, 1, 2, \dots, N$ の $N+1$ 個
- 辺：$0 \le i < j \le N$ となる $i, j$ に対して、重み $f(i, j)$ の有向辺 $(i, j)$ が張られている


### 注意点

- ここで、Totally Monotone 性は、後述する `PREFER_SMALL_ID` で指定された同値処理に関するものとする (具体的には[ここ](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/smawk.hpp.html)を参照)
- `f(i, j)` が Totally Monotone であっても、`g(j, i) = dp[i] + f(i, j)` が Totally Monotone であるとは限らない
- `f(i, j)` が Monge であるとき、`g(j, i) = dp[i] + f(i, j)` も Monge である

上記のことから、`f` の Monge 性は、分割統治 SMAWK 法を適用できる十分条件だといえる。


## 解法比較
分割統治 SMAWK 法と noshi's 簡易 LARSCH 法の比較を示す。辺コスト関数 $f$ が Monge である場合には双方適用できる。

|観点|分割統治 SMAWK 法|noshi's 簡易 LARSCH 法|
|---|---|---|
|適用条件| 各再帰段階の長方形部分行列が Totally Monotone | 遷移行列が定義域内で Totally Monotone |
|計算量 (ランダムアクセス) | $O(N \log N)$ | $O(N \log N)$ |
|計算量 (スライドアクセス) | 同等の計算量の保証なし | $O(N \log N)$ |
|空間計算量| $O(N)$ | $O(N)$ |
|実装量| 多い | 少ない |
|局所的な構造への対応 (anti-Monge DAG など)| 得意 (適宜列を反転するなどにより) | 苦手 |

- 通常の Monge 単一始点最短路問題では、noshi's 簡易 LARSCH 法の利点が上回る場面は多い
  - 同等の計算量でスライドアクセスに対応可能であるなど
- 一方、分割統治 SMAWK 法は、定義域全体では Totally Monotone 性が成立しない場合でも、各長方形部分行列の内部で Totally Monotone 性が成立すれば適用できるという利点をもつ
  - たとえば、辺コスト関数 $f$ が anti-Monge である場合にも、各長方形部分行列を左右反転すると Monge 性を満たすことを利用して対応できる
    - ただし、列順序の反転およびそれに伴う同値処理に対応するよう実装を変更する必要がある


## 仕様

```cpp
template<class VAL, bool PREFER_SMALL_ID = true> 
struct DDSMAWK;
```

### テンプレート引数

- `VAL`：辺コストの型
- `PREFER_SMALL_ID`：内部の SMAWK 法において、最小値 (最適値) を達成する列のうち、最左のものを返すかどうか
  - デフォルトでは `true`
  - `false` のときは、最小値 (最適値) を達成する列のうち、最右のものを返す


### 最短路を求める関数 `solve(N, f)`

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
    DDSMAWK<long long> opt;
    auto res = opt.solve(N-1, func);
    cout << res[N-1].first << endl;
}
```


## 問題例

- [AtCoder EDPC Z - Frog 3](https://atcoder.jp/contests/dp/tasks/dp_z)
- [Codeforces Round 189 (Div. 1) C. Kalila and Dimna in the Logging Industry](https://codeforces.com/contest/319/problem/C)
- [yukicoder No.705 ゴミ拾い Hard](https://yukicoder.me/problems/no/705)


## 参考文献

- tatyam: [Monge の手引き書](https://speakerdeck.com/tatyam_prime/monge-noshou-yin-shu)
- 週刊 spaghetti_source: [Totally Monotone Matrix Searching (SMAWK algorithm)](https://topcoder-g-hatena-ne-jp.jag-icpc.org/spaghetti_source/20120923/1348327542.html)
- tmaehara: [動的計画法高速化テクニック（オフライン・オンライン変換）](https://qiita.com/tmaehara/items/0687af2cfb807cde7860)
- noshi：[簡易版 LARSCH Algorithm](https://noshi91.hatenablog.com/entry/2023/02/18/005856)
