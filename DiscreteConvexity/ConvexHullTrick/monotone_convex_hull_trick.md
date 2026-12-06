---
title: Convex Hull Trick (直線, 傾き単調, by Deque, in O(log N), クエリも単調ならならし O(1))
documentation_of: ./monotone_convex_hull_trick.hpp
---

## 概要
挿入する直線の傾きが**単調減少 (単調非増加)**であることを前提とした、最も基本的な Convex Hull Trick の実装である。次のクエリに答えることができる (以降、関数の挿入回数を $N$ とする)。

----

- 【挿入】：直線を表す関数 $f_{i}(x) = a_{i} x + b_{i}$ を、$i = 0, 1, \dots, N-1$ に対して順に挿入する (計算量はならし $O(1)$)
- 【取得】：$x$ 座標が与えられて、$\min_{i}f_{i}(x)$ の値を出力する (計算量は後述)

----

ここで、

- $a_{0} \ge a_{1} \ge a_{2} \ge \dots$

であることを制約として課す。取得クエリの $x$ 座標については単調性を課さないが、課すと計算量が改善する。

- 取得クエリの $x$ 座標に単調性を課さない場合：$O(\log N)$
- 取得クエリの $x$ 座標が単調増加 (単調非減少) である場合：ならし $O(1)$


## 仕様

```cpp
template<
    class VAL, 
    class X = long long, 
    bool PREFER_SMALL_ID = true,
    class LARGE = conditional_t<is_floating_point_v<VAL> || is_floating_point_v<X>, long double, __int128_t>
>
struct MonotoneConvexHullTrick;
```

### テンプレート引数

- `VAL`：直線の係数 $a, b$ および取得クエリの返り値の型
  - $ax + b$ の値が `VAL` 型の範囲に収まるように設定する
- `X`：$x$ 座標の型
  - デフォルトでは `long long` 型
- `PREFER_SMALL_ID`：最小値を達成する関数のうち、ID が最小のものを返すかどうか 
  - デフォルトでは `true`
  - `false` のときは、最小値を達成する関数のうち ID 最大のものを返す
    - 使用例は「[EDPC Z - Frog 3 において、コスト最小な経路のうち辞書順最小のものを求める](https://drken1215.github.io/algorithm/tests/MyTests/EDPC_Z_lexicographically_smallest.test.cpp)」を参照
- `LARGE`：直線評価・外積判定に使用する中間計算型
  - デフォルトでは `__int128_t` 型
  - `VAL` や `X` に対して浮動小数点型を使用する場合は、中間計算型 `LARGE` も適切な浮動小数点型に設定する必要がある

`VAL` 以外は、一部の特殊な問題を除き、デフォルト値を変更する必要性が生じる機会は少ないと考えられる。

### メンバ

- コンストラクタ：`MonotoneConvexHullTrick(VAL inf = numeric_limits<VAL>::max() / 2)`
  - `inf`：無限大を表す値
- 関数の挿入
  - `insert(a, b)`：関数 $f(x) = ax + b$ を挿入する。計算量はならし $O(1)$ 
    - $a$ は挿入順について単調減少 (単調非増加) であることを課す
    - 挿入した関数には、`insert()` の呼び出し順に $0, 1, 2, \dots$ と ID が割り当てられる
- 1 点取得
  - `query(x)`：{$\min_{i} f_{i}(x)$, 最小を達成する $i$} を返す。計算量は $O(\log N)$
    - 直線が存在しない場合は {$\infty$, $-1$} を返す
  - `query_monotone(x)`：{$\min_{i} f_{i}(x)$, 最小を達成する $i$} を返す。計算量はならし $O(1)$
    - 直線が存在しない場合は {$\infty$, $-1$} を返す
    - $x$ がクエリ呼び出し順について単調増加 (単調非減少) であることを課す

### 注意事項

- `query_monotone(x)` は、関数内部で**破壊的な変更を行なっている**。一度この操作を行った後は、**その座標より小さい座標に対する取得クエリを行ってはならない**
- 空間計算量は $O(N)$ である


## 使用例

```cpp
int main() {
    int N;
    cin >> N;
    vector<long long> a(N);
    for (int i = 0; i < N; ++i) cin >> a[i];

    // Convex Hull Trick (y 座標が long long 型) を定義する
    MonotoneConvexHullTrick<long long> cht;

    // 直線 f_i(x) = -2i x + a[i] + i² を i = 0, 1, ..., N-1 について N 本挿入する
    // 傾き: -2i, 切片: a[i] + i²
    for (long long i = 0; i < N; ++i) cht.insert(-2LL * i, a[i] + i * i);

    // x = 0, 1, ..., N-1 について、[min_{i} f_i(x), そのときの i] を求める
    for (long long x = 0; x < N; ++x) {
        auto [min_f, id] = cht.query_monotone(x);
    }
}
```


## 問題例

- [AtCoder EDPC Z - Frog 3](https://atcoder.jp/contests/dp/tasks/dp_z)
- [COLOCON 2018 Final C - スペースエクスプローラー高橋君](https://beta.atcoder.jp/contests/colopl2018-final-open/tasks/colopl2018_final_c)
- [yukicoder No.952 危険な火薬庫](https://yukicoder.me/problems/no/952)
- [yukicoder No.2546 Many Arithmetic Sequences](https://yukicoder.me/problems/no/2546)


## アルゴリズム
下側包絡線を構成する直線を Deque で管理する。

直線 $l$ の挿入時には、Deque の末尾に保持されている 2 直線 $p, q$ との位置関係を以下のように考慮する。

---

- $l$ の傾きが $q$ と等しいとき
  - $l, q$ のうち下側にある方のみを残す
- $l$ の傾きが $q$ より小さいとき、以下を繰り返す：
  - $l$ が $p, q$ の交点を通るか、その下側を通るとき：直線 $q$ は不要であると判断し、$q$ を捨てる
  - $l$ が $p, q$ の交点よりも上側を通るとき：反復を停止して $p, q, l$ をすべて残す

---

取得クエリ `query(x)` については、Deque 内の直線の評価値 $f_{i}(x)$ が $i$ について単峰であることを利用して、二分探索によって $\min_{i} f_{i}(x)$ を求めることができる。

取得クエリ `query_monotone(x)` については、$x$ が単調非減少であることを利用して、不要になった Deque の先頭の直線を順次削除することにより、ならし計算量 $O(1)$ で $\min_{i} f_{i}(x)$ を求めることができる。


## 参考文献

- えび: [Convex Hull Trick](https://hcpc-hokudai.github.io/archive/algorithm_convex_hull_trick_001.pdf)
