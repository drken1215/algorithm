---
title: Convex Hull Trick (直線：傾き単調, by Deque, in $O(\log N)$) (クエリも単調なら $O(1)$)
documentation_of: ./monotone_convex_hull_trick.hpp
---

## 概要
挿入する直線の傾きが**単調減少 (単調非増加)**であることを前提とした Convex Hull Trick。次のクエリに答えるデータ構造である。

----

- 【挿入】：直線 $f_{i}(x) = a_{i} x + b_{i}$ を順に挿入する (計算量はならし $O(1)$)
- 【取得】：$x$ 座標が与えられて、$\min_{i}f_{i}(x)$ の値を出力する (計算量は後述)

----

ここで、

- $a_{0} \ge a_{1} \ge a_{2} \ge \dots$

であることを制約として課す。取得クエリの $x$ 座標については単調性を課さないが、課すと計算量が改善する。

- 取得クエリの $x$ 座標が単調増加 (単調非減少) である場合：ならし $O(1)$
- 取得クエリの $x$ 座標に単調性を課さない場合：$O(\log N)$


## 仕様

```cpp
template<class VAL> struct MonotoneConvexHullTrick;
```

- テンプレート引数:
  - `VAL`: 関数の $f(x)$ の値の型
  - `X`: $x$ 座標の型
- コンストラクタ: `MonotoneConvexHullTrick(VAL inf = numeric_limits<VAL>::max() / 2)`
  - `inf`: 無限大を表す値
- 関数の挿入
  - `insert(a, b)`: 関数 $f(x) = ax + b$ を挿入する。計算量はならし $O(1)$ 
    - $a$ は挿入順について単調減少 (単調非増加) であることを課す
- 1 点取得
  - `query(x)`: {$\min_{i} f_{i}(x)$, 最小を達成する $i$} を返す ($x$ に対して定義された関数が存在しない場合は {$\infty$, $-1$})。計算量は $O(\log X)$
  - `query_monotone(x)`: {$\min_{i} f_{i}(x)$, 最小を達成する $i$} を返す。計算量はならし $O(1)$
    - $x$ がクエリ呼び出し順について単調増加 (単調非減少) であることを課す
    - 破壊的な操作であることに注意。一度この操作を行った後は、**その座標より小さい座標に対する取得クエリを行ってはならない**

## 問題例

- [AtCoder EDPC Z - Frog 3](https://atcoder.jp/contests/dp/tasks/dp_z) (Monge 単一始点最短路) (NoviSteps 3D+)

## 参考文献

- えび: [Convex Hull Trick](https://hcpc-hokudai.github.io/archive/algorithm_convex_hull_trick_001.pdf)
