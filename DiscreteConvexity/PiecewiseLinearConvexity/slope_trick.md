---
title: slope trick (傾きの変化点を管理 by priority queue)
documentation_of: ./slope_trick.hpp
---

## 概要
傾きが $l, l+1, \dots, r$ の線分を順に繋いでできる**区分線形凸関数** $f(x)$ を扱うデータ構造である。次のデータを管理する。

---

- `min_f`: $f$ の最小値
- `L`: $f$ のグラフの傾きが $0$ 以下の部分（左側曲線と呼ぶこととする）についての、傾きの変化点の多重集合
- `R`: $f$ のグラフの傾きが $0$ 以下の部分（右側曲線と呼ぶこととする）についての、傾きの変化点の多重集合

---

また、左側曲線・右側曲線が一律に左右へ動くことを表現するために、以下のデータを追加でもたせている。

- `offsetL`: $f$ の左側曲線がどの程度左右にずれているか
- `offsetR`: $f$ の右側曲線がどの程度左右にずれているか


## dual slope trick との比較
区分線形凸関数のデータの持ち方として、区間 $[l, l+1), [l+1, l+2), \dots, [r-1, r)$ の傾きをそれぞれもつ方法も考えられる (dual slope trick)。両者を比較すると、次のようになる。

| 方式 | slope trick (本方式) | dual slope trick |
|---|---|---|
| 最小値の取得 | 容易 | 困難 |
| 点取得 | 困難 | 容易 |
| 移動距離の大きいスライド操作 | 容易 | 困難 |
| $c \max(0, x-a)$ の加算・min plus convolution ($\lvert a \rvert$ 大, $\lvert c \rvert$ 小) | 容易 | 困難 |
| $c \max(0, x-a)$ の加算・min plus convolution ($\lvert a \rvert$ 小, $\lvert c \rvert$ 大) | 困難 | 容易 |

なお、`slide(a, b)` は、$(a, 0)$ と $(b, 0)$ とを結ぶ線分との min plus convolution と等価である。


## 仕様

### コンストラクタ

```cpp
SlopeTrick(COORD inf = numeric_limits<COORD>::max() / 2) : min_f(0), offsetL(0), offsetR(0), INF(inf) {
    assert(inf > 0);
}
```

- 初期状態では、関数 $f(x) = 0$ を表す

### 取得
このデータの持ち方では、最小値取得は容易だが、点取得は計算時間がかかる。これが逆になるデータの持ち方 (dual slope trick) もある。

- `get_min()`: $f$ の最小値を返す。計算量は $O(1)$
- `get_lines()`: $f$ を構成する線分の列を返す。計算量は $O(N \log N)$
- `eval(x)`: $x$ 座標が $x$ の点における $f$ の値 $f(x)$ を返す。計算量は $O(N \log N)$

### 加算操作
このデータの持ち方では、傾きの絶対値が大きい線分の加算は困難である。基本的に傾きの絶対値が $1$ であるような線分の加算を想定している。

- `add_const(b)`: $f(x)$ += $b$。計算量は $O(1)$
- `add_relu(a)`: $f(x)$ += $\max(0, x - a)$。計算量は $O(\log N)$
- `add_irelu(a)`: $f(x)$ += $\max(0, a - x)$。計算量は $O(\log N)$
- `add_abs(a)`: $f(x)$ += $\lvert x - a \rvert$。計算量は $O(\log N)$
- `add(g)`: $f(x)$ += $g(x)$, ならし計算量 $O(\log^{2} N)$

### min plus convolution

- `min_plus_convolution_abs(a)`: $f(x)$ <- $h(x) = \min_{y + z = x, z \ge 0} (f(y) + \lvert z - a \rvert)$。計算量は $O(\log N)$

### スライド操作
このデータの持ち方は、移動距離の大きいスライド操作に強い。

- `clear_left()`: $f(x)$ ← $\min_{y \ge x} f(y)$。計算量は $O(1)$
- `clear_right()`: $f(x)$ ← $\min_{y \le x} f(y)$。計算量は $O(1)$
- `slide(a)`: $f(x)$ ← $f(x - a)$。計算量は $O(1)$
- `slice(a, b)`: $f(x)$ ← $\min_{a \le y \le b} f(x - y)$ = $\min_{x-b \le y \le x-a} f(y)$。計算量は $O(1)$
  - $a \le b$ であることが必要


## 参考文献

- maspy: [slope trick (1) 解説編](https://maspypy.com/slope-trick-1-%E8%A7%A3%E8%AA%AC%E7%B7%A8)
- maspy: [slope trick (2) 問題編](https://maspypy.com/slope-trick-2-%e5%95%8f%e9%a1%8c%e7%b7%a8)
- maspy: [slope trick (3) slope trick の凸共役](https://maspypy.com/slope-trick-3-slope-trick-%E3%81%AE%E5%87%B8%E5%85%B1%E5%BD%B9)
