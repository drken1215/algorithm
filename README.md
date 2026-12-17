→ [本アルゴリズム集をデプロイしたページ](https://drken1215.github.io/algorithm/)

# 概要

|分類|内容|具体例|
|---|---|---|
|→ **[DATA STRUCTURE](#ds)**|データ構造|Union-Find など|
|→ **[DATA STRUCTURE (ALG)](#dsalg)**|代数的データ構造|モノイドなど|
|→ **[DATA STRUCTURE (SEG)](#dsseg)**|区間についてのデータ構造|セグメント木など|
|→ **[DISCRETE CONVEXITY](#convex)**|離散凸性に関するアルゴリズム|slope trick など|
|→ **[ENUMERATIVE COMBINATORICS](#comb)**|数え上げ組合せ論|modint、二項係数など|
|→ **[FLOW](#flow)**|フローに関するアルゴリズム|Dinic 法など|
|→ **[GEOMETRY](#geo)**|計算幾何アルゴリズム|円の交点など|
|→ **[GRAPH](#graph)**|グラフに関するアルゴリズム|強連結成分分解など|
|→ **[LINEAR ALGEBRA](#linear)**|線形代数のアルゴリズム|行列計算など|
|→ **[NUMBER THEORY](#number)**|整数論的アルゴリズム|素因数分解など|
|→ **[OPTIMIZATION](#search)**|探索ベースの最適化アルゴリズム|二分探索など|
|→ **[POLYNOMIAL](#fps)**|FPS や多項式のアルゴリズム|多項式補間、FPS 合成など|
|→ **[STRING](#string)**|文字列に関するアルゴリズム|Suffix Array など|
|→ **[TREE](#tree)**|木上のデータ構造とアルゴリズム|Euler ツアーなど|
|→ **[OTHERS](#ot)**|その他|サイコロなど|

下のアルゴリズム集のリンクが付いていないものは、実装予定であることを意味します。  

## 難易度表記の目安

- (★☆☆☆)：一般教養、NoviSteps グレード基準で 2Q 以下相当
- (★★☆☆)：初等典型、NoviSteps グレード基準で 1Q, 1D 相当
- (★★★☆)：中堅典型、NoviSteps グレード基準で 2D, 3D 相当
- (★★★★)：高度典型、NoviSteps グレード基準で 4D 以上相当

→ [NoviSteps グレード基準表](https://docs.google.com/spreadsheets/d/1s16tFRvwbzUkp0EccO3f0R69ABQbMi4Hh1T_dr3ndjg)

## 使用方法

→ [本アルゴリズム集を動かすための環境構築方法 (mac OS)](#setup)




　
<a name="ds"></a>
# データ構造 (DATA STRUCTURE)
Union-Find やセグメント木など、データ構造の実装です。

## Union-Find

- (★☆☆☆) [Union-Find (union by size, 列挙可能)](https://drken1215.github.io/algorithm/DataStructure/union_find.hpp.html)
- (★☆☆☆) [Union-Find (union by rank)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/union_find_rank.cpp)
- (★★☆☆) [ポテンシャル付き Union-Find](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/weighted_union_find.cpp)
- (★★☆☆) [列挙可能 Union-Find](https://drken1215.github.io/algorithm/tests/AtCoder/ABC_F/ABC_328_F_enumerable_union_find.cpp)
- (★★★☆) [undo 付き Union-Find](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/union_find_can_undo.cpp)
- (★★★☆) [部分永続 Union-Find](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/partially_persistent_union_find.cpp)
- (★★★★) 動的 Union-Find
- (★★★★) 並列 Union-Find
- (★★★★) 領域 Union-Find
- (★★★★) 完全永続 Union-Find

## ヒープ・キュー

- (★☆☆☆) [二分ヒープ](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/heap.cpp)
- (★★☆☆) [削除可能 priority queue](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/removable_queue.cpp)
- (★★★☆) [両端 priority queue (削除も可能)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/double_ended_priority_queue.cpp)
- (★★★★) Skew Heap (マージ可能ヒープ)
- (★★★★) Paring Heap (マージ可能ヒープ)
- (★★★★) Radix Heap
- (★★★★) Fibonacci Heap
- (★★★★) 永続 queue

## ハッシュ・ハッシュテーブル

- (★★☆☆) [ハッシュ](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/hash.cpp)
- (★★☆☆) [Zobrist ハッシュ](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/zobrist_hash.cpp)
- (★★★☆) [ハッシュテーブル (64 bit 整数用)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/fast_hash_table.cpp)

## 順序付き集合

- (★★☆☆) [順序付き集合 (by std::set)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/predecessor_set.cpp)
- (★★☆☆) [N 以下の非負整数の順序付き集合 (by BIT)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/predecessor_bit.cpp)
- (★★★☆) [N 以下の非負整数の順序付き集合 (by 64 分木)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/predecessor_64_tree.cpp)
- (★★★☆) [Binary Trie](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/binary_trie.cpp)
- (★★★☆) [区間の集合を set で管理するテク (del と add が互いに逆操作である必要がある場合)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/intervals_set.cpp)
- (★★★☆) [区間の集合を set で管理するテク (del と add が互いに逆操作でなくてもよい場合)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/intervals_set_with_noninvertible_del.cpp)

## Sparse Table

- (★★★☆) [Sparse Table](https://drken1215.github.io/algorithm/DataStructure/sparse_table.hpp.html)
- (★★★★) [Disjoint Sparse Table](https://drken1215.github.io/algorithm/DataStructure/disjoint_sparse_table.hpp.html)

## ウェーブレット行列

- (★★★☆) [ウェーブレット行列](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/wavelet_matrix.cpp)
- (★★★★) [BIT on ウェーブレット行列 (一点加算対応)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/BIT_on_wavelet_matrix.cpp)
- (★★★★) [セグメント木 on ウェーブレット行列](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/segment_tree_on_wavelet_matrix.cpp)

## 動的データ構造

- (★★★★) 動的セグメント木
- (★★★★) 動的 BIT
- (★★★★) 動的ウェーブレット行列
- (★★★★) 動的二次元セグメント木
- (★★★★) 動的二次元 BIT

## 永続データ構造

- (★★★★) 永続配列
- (★★★★) 永続赤黒木

## その他

- (★☆☆☆) [累積和](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/cumulative_sum.cpp)
- (★★★☆) [スライド最小値](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/sliding_minimum.cpp)
- (★★★☆) [SWAG](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/swag.cpp)
- (★★★☆) [Mo 法](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/mo.cpp)
- (★★★☆) [並列二分探索](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/parallel_binary_search.cpp)
- (★★★☆) 根付き木のハッシュ
- (★★★★) [動的 bitset](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/dynamic_bitset.cpp)
- (★★★★) Dynamic Connectivity



　
<a name="dsalg"></a>
# 代数的データ構造 (DATA STRUCTURE (ALG))
モノイドなど、代数的データ構造の実装です。

## モノイド


## 作用付きモノイド





ㅤ
<a name="dsseg"></a>
# 区間操作系のデータ構造 (DATA STRUCTURE (SEG))
セグメント木など、区間操作系のデータ構造の実装です。

## 抽象的なセグメント木

- (★★☆☆) [セグメント木](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/segment_tree.cpp)
- (★★★☆) 双対セグメント木
- (★★★☆) [遅延評価セグメント木](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/segment_tree_lazy.cpp)
- (★★★★) Segment Tree Beats (俗称)

## さまざまなセグメント木

- (★★☆☆) [RMQ (by セグメント木)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/range_minimum_query.cpp)
- (★★★☆) [Starry Sky 木 (俗称)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/starry_sky_tree.cpp)
- (★★★☆) [マージソート過程木 (領域木)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/merge_sort_tree.cpp)
- (★★★★) 永続セグメント木

## BIT (Binary Indexed Tree)

- (★★☆☆) [BIT](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/binary_indexed_tree.cpp)
- (★★★☆) [BIT (区間加算, 区間和取得に両対応)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/binary_indexed_tree_RAQ.cpp)

## セグメント木・BIT の応用

- (★★☆☆) [転倒数](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/inversion_number.cpp)
- (★★★☆) [転倒距離 (多重集合として一致する 2 系列)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/inversion_number_general.cpp)
- (★★★☆) [長方形の和集合](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/union_of_rectangles.cpp)

## 二次元データ構造

- (★☆☆☆) [二次元累積和](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/cumulative_sum_2D.cpp)
- (★★★☆) [二次元セグメント木](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/segment_tree_2d.cpp)
- (★★★☆) [二次元 BIT](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/binary_indexed_tree_2D.cpp)
- (★★★★) [二次元 BIT (領域加算, 領域和取得に両対応)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/binary_indexed_tree_2D_RAQ.cpp)
- (★★★★) 二次元 Sparse Table

## Splay 木

- (★★★★) Splay 木
- (★★★★) 遅延伝播反転可能 Splay 木

## 赤黒木

- (★★★★) 赤黒木

## その他平衡二分探索木

- (★★★★) [RBST](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DataStructure/randomized_binary_search_tree.cpp)
- (★★★★) Treap
- (★★★★) AVL 木
- (★★★★) 遅延伝播反転可能 RBST
- (★★★★) 遅延伝播反転可能 Treap



ㅤ
<a name="convex"></a>
# 離散凸性 (DISCRETE CONVEXITY)
離散凸性に関するアルゴリズムです。

## 全部乗せシリーズ

- (★★★★) [Convex Hull Trick 全部乗せ](https://drken1215.github.io/algorithm/DiscreteConvexity/ConvexHullTrick/convex_hull_trick_all.hpp.html)
- (★★★★) Min Plus Convolution 全部乗せ
- (★★★★) [Monge 単一始点最短路解法 全部乗せ](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_shortest_path.hpp.html)
- (★★★★) [Monge 全部乗せ](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_all.hpp.html)
- (★★★★) マトロイド 全部乗せ

## 凸性を活かした最適化技法

- (★★★★) [Alien Trick --- min: f(x) s.t. g(x) = K (by ラグランジュ緩和)](https://drken1215.github.io/algorithm/Optimization/Programming/alien_trick.hpp.html)

## 区分線形凸関数の活用 1： Slope Trick

- (★★★☆) [Slope Trick (傾きの変化点を管理 by priority queue)](https://drken1215.github.io/algorithm/DiscreteConvexity/PiecewiseLinearConvexity/slope_trick.hpp.html)
- (★★★★) [Dual Slope Trick (各区間の傾きを管理 by priority queue)](https://drken1215.github.io/algorithm/DiscreteConvexity/PiecewiseLinearConvexity/dual_slope_trick.hpp.html)
- (★★★★) [Super Slope Trick (by Splay 木)](https://drken1215.github.io/algorithm/DiscreteConvexity/PiecewiseLinearConvexity/super_slope_trick.hpp.html)

## 区分線形凸関数の活用 2： Min Plus Convolution

- (★★★☆) [Min Plus Convolution (凸と凸)](https://drken1215.github.io/algorithm/DiscreteConvexity/PiecewiseLinearConvexity/min_plus_convolution_convex_convex.hpp.html)
- (★★★★) Min Plus Convolution (凸と任意)
- (★★★★) Min Plus Convolution (凹と任意)
- (★★★★) Axiotis-Tzamos Knapsack

## 区分線形凸関数の活用 3： Convex Hull Trick

- (★★★☆) [Convex Hull Trick (直線, 傾き単調, by Deque, in O(log N)) (クエリも単調ならならし O(1))](https://drken1215.github.io/algorithm/DiscreteConvexity/ConvexHullTrick/monotone_convex_hull_trick.hpp.html)
- (★★★★) [Convex Hull Trick (直線, 傾き単調でなくてよい, by Li Chao Tree, in O(log X))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/DiscreteConvexity/convex_hull_trick_by_li_chao_tree.cpp)
- (★★★★) Convex Hull Trick (直線, 傾き単調でなくてよい, by Line Container, in O(log N))
- (★★★★) General Convex Hull Trick (一般関数, 交差方向の単調性を仮定, by Deque, in O(log N))
- (★★★★) 2D Line container (max(ax + by) クエリ)

## Li Chao Tree (一般関数は Pairwise Single Crossing 性を仮定)

- (★★★★) Affine Add Li Chao Tree (直線の区間挿入対応, 区間一次式加算対応, in O(log^2 X))
- (★★★★) [General Li Chao Tree (一般関数の区間挿入対応, in O(log^2 X))](https://drken1215.github.io/algorithm/DiscreteConvexity/ConvexHullTrick/general_li_chao_tree.hpp.html)
- (★★★★) Range Min General Li Chao Tree (一般関数の区間挿入対応, 区間最小値取得対応, in O(log^2 X))
- (★★★★) Offline Segment General Li Chao Tree (オフラインな一般関数の区間挿入・クエリ対応, in O(log X))

## 行最小値問題・単一始点最短路問題

- (★★★☆) [Monotone 行最小値問題 (Monotone Minima 法, in O(H + W log H))](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monotone_minima.hpp.html)
- (★★★☆) [Monotone 単一始点最短路問題 (分割統治 Monotone Minima 法, in O(N (log N)^2))](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/dd_monotone_minima.hpp.html)
- (★★★☆) [TM 行最小値問題 (SMAWK 法, in O(H + W))](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/smawk.hpp.html)
- (★★★☆) [TM 単一始点最短路問題 (分割統治 SMAWK 法, in O(N log N))](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/dd_smawk.hpp.html)
- (★★★★) [辺コストのスライドアクセスへの対応 (Monotone Minima OK, SMAWK NG)](https://drken1215.github.io/algorithm/tests/Codeforces/Codeforces_Round_438_Div12_F_d_enum_sliding_monotone_minima.cpp)

## Monge 単一始点最短路問題

- (★★★★) [Monge 単一始点最短路問題 (by Convex Hull Trick, in O(N log N))](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_shortest_path_by_cht.hpp.html)
- (★★★★) [Monge 単一始点最短路問題 (by noshi's 簡易 LARSCH 法, in O(N log N))](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/simple_larsch.hpp.html)
- (★★★★) [Monge 単一始点最短路問題 (by LARSCH 法, in O(N))](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/larsch.hpp.html)
- (★★★★) [anti-Monge 単一始点最短路問題 (by Convex Hull Trick, in O(N log N))](https://drken1215.github.io/algorithm/tests/AtCoder/ABC_480_G_li_chao_tree_by_anti_monge_extension.cpp)
- (★★★★) [anti-Monge 単一始点最短路問題 (by D&D SMAWK 法, in O(N log N))](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/anti_monge_dd_smawk.hpp.html)

## その他 Monge 性, L 凸性

- (★☆☆☆) [Monge 性の判定 (in O(HW))](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_checker.hpp.html)
- (★★★☆) [Monge 行列の min-plus 合成 (in O(N^2))](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_min_plus_composition.hpp.html)
- (★★★☆) [Monge 性 & 単調性を満たす区間 DP の Knuth-Yao Speedup (in O(N^2))](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/knuth_yao.hpp.html)
- (★★★☆) [Monge 単一始点 d-辺最短路の d = 1, 2, ..., D における列挙 (by Monotone Minima, SMAWK 法)](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_enum_d_shortest_paths.hpp.html)
- (★★★★) [Monge 単一始点 d-辺最短路問題 (by Alien DP)](https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/alien_dp.hpp.html)

## さまざまなマトロイド

- (★★★☆) 二値マトロイド
- (★★★☆) グラフマトロイド
- (★★★☆) 分割マトロイド
- (★★★☆) 横断マトロイド
- (★★★☆) マトロイド上の Greedy 法

## その他マトロイド, M 凸性

- (★★★★) マトロイド交差
- (★★★★) 重み付きマトロイド交差
- (★★★★) マトロイド Union
- (★★★★) 線形マトロイドパリティ
- (★★★★) 最大辺数最小重みの辺素な二つの全域森
- (★★★★) 基多面体





　
<a name="comb"></a>
# 数え上げ組合せ論 (ENUMERATIVE COMBINATORICS)
Modint や二項係数など、数え上げ組合せ論に関するアルゴリズムです。組合せゲーム理論などの話題も含めています。

## Modint

- (★☆☆☆) [Modint](https://drken1215.github.io/algorithm/EnumerativeCombinatorics/Modint/modint.hpp.html)
- (★★☆☆) [実行時に法が決まる Modint](https://drken1215.github.io/algorithm/EnumerativeCombinatorics/Modint/dynamic_modint.hpp.html)
- (★★★☆) [モンゴメリ乗算を用いた Modint (mod は 2^62 未満の奇数)](https://drken1215.github.io/algorithm/EnumerativeCombinatorics/Modint/mongomery_modint.hpp.html)

## 二項係数

- (★☆☆☆) [二項係数 (オーソドックス, n<=10^7, r<=10^7, p<=10^9)](https://drken1215.github.io/algorithm/EnumerativeCombinatorics/CombinatorialNumbers/bicoef.hpp.html)
- (★☆☆☆) [二項係数 (愚直計算, n<=10^9, r<=10^7, p<=10^9)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/EnumerativeCombinatorics/mod_binomial_coefficient_naive.cpp)
- (★☆☆☆) [二項係数 (漸化式計算, n<=5000, r<=5000, p<=10^9)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/EnumerativeCombinatorics/mod_binomial_coefficient_dp.cpp)
- (★★★☆) [二項係数 (任意 mod, n<=10^7, r<=10^7, m<=10^9)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/EnumerativeCombinatorics/mod_binomial_coefficient_any_mod.cpp)

## 写像12相

- (★★☆☆) [重複組合せ](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/EnumerativeCombinatorics/combination_with_repetition.cpp)
- (★★★☆) [カタラン数](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/EnumerativeCombinatorics/catalan_number.cpp)
- (★★★☆) [分割数 P(N, K) (in O(NK))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/EnumerativeCombinatorics/partition_number_pnk.cpp)
- (★★★★) [分割数 P(N) (in O(N√N))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/EnumerativeCombinatorics/partition_number_pn.cpp)
- (★★★☆) 第一種スターリング数
- (★★★☆) 第二種スターリング数
- (★★★☆) ベル数

## その他の数

- (★★★☆) ベルヌーイ数
- (★★★☆) モンモール数

## ゲーム

- (★★☆☆) [Nim](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/EnumerativeCombinatorics/nim.cpp)
- (★★☆☆) Grundy 数
- (★★★★) Nim Product
- (★★★★) Grundy 数と多項式環の変換
- (★★★★) 超現実数

## その他

- (★★☆☆) [LIS and LDS](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/EnumerativeCombinatorics/LIS_and_LDS.cpp)
- (★★★★) プリューファーコード
- (★★★★) 半環



ㅤ
<a name="flow"></a>
# フロー (FLOW)
フロー関連のアルゴリズムです。

- (★★★★) [フロー 全部乗せ](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/flow_all.cpp)

## 最大流

- (★★★☆) [最大流 (Ford-Fulkerson 法)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/max_flow_ford_fulkerson.cpp)
- (★★★☆) [最大流 (Dinic 法, in O(V^2E))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/max_flow_dinic.cpp)
- (★★★☆) [最大流 (Push-Relabel 法, in O(V^2√E))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/max_flow_push_relabel.cpp)
- (★★★☆) [フローの s-t パス・サイクルへの分解](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/max_flow_decomposition.cpp)
- (★★★★) [最小流量制約付き最大流](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/max_b_flow.cpp)

## 最小カット

- (★★★☆) [最小カットの復元 (残余グラフから)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/min_cut.cpp)
- (★★★☆) 最小カットの構造の解明 (by 残余グラフの SCC)
- (★★★★) [全域最小カット (Stoer-Wanger 法, in O(V^3))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/stoer_wagner.cpp)
- (★★★★) [Gomory-Hu 木](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/gomory_hu_tree.cpp)

## 最小費用流

- (★★★☆) [最小費用流 (Primal-Dual 法, 正辺のみ)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/min_cost_flow_primal_dual.cpp)
- (★★★☆) [最小費用流 (Primal-Dual 法, 負辺対応 by ポテンシャル, 負閉路 NG)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/min_cost_flow_primal_dual_negative.cpp)
- (★★★★) [最小費用循環流 (Goldberg-Tarjan 法, by cost-scaling, 負閉路 OK)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/min_cost_circulating_flow.cpp)
- (★★★★) [費用流の s-t パス・サイクルへの分解](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/min_cost_flow_decomposition.cpp)

## 最小費用 b-flow

- (★★★★) [最小費用 b-flow 全部乗せ](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/min_cost_b_flow_all.cpp)
- (★★★★) [最小流量制約付き最小費用 b-flow (by primal-dual, 負閉路 NG)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/min_cost_b_flow_by_primal_dual.cpp)
- (★★★★) [最小流量制約付き最小費用 b-flow (by cost-scaling)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/min_cost_b_flow_by_cost_scaling.cpp)
- (★★★★) [最小流量制約付き最小費用 b-flow (by ネットワーク単体法)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/min_cost_b_flow_by_network_simplex_method.cpp)

## 二部マッチング

- (★★★☆) [二部マッチング (Hopcroft-Karp 法, in O(E√V))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/hopcroft_karp.cpp)
- (★★★★) 密グラフの二部マッチングの高速化 (by bitset 高速化)

## 重み付き二部マッチング

- (★★★☆) [重み付き二部マッチング (Hungarian 法, in O(N^3))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/hungarian.cpp)
- (★★★★) 重み付き二部マッチング (LAPJV 法, in O(N^3) faster)
- (★★★★) アンバランス重み付き二部マッチング (in O((K^2 log N + K^3)N))

## 二部マッチングの応用

- (★★★☆) [二部グラフの最大独立集合](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/max_independent_set_of_bipartite_graph.cpp)
- (★★★☆) [二部グラフの最小点被覆](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/min_vertex_cover_of_bipartite_graph.cpp)
- (★★★☆) [二部グラフの最小辺被覆](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/min_edge_cover_of_bipartite_graph.cpp)
- (★★★☆) [DAG の最小パス被覆](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/dag_path_cover.cpp)

## 劣モジュラ関数のグラフ表現

- (★★★☆) [Project Selection Problem (俗称：燃やす埋める)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/project_selection_problem.cpp)
- (★★★★) [3 変数以下 2 値の劣モジュラ関数の和の最小化](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/three_variable_submodular_optimization.cpp)
- (★★★★) [2 変数以下 K 値の Monge 関数の和の最小化](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/two_variable_monge_optimization.cpp)

## 特殊なグラフ上の最小費用流の slope trick 帰着

- (★★★★) 1 端子 + パスグラフ上の最小費用流 (by slope trick)
- (★★★★) K 端子 + パスグラフ上の最小費用流 (by maroon 典型)
- (★★★★) 2 x N グリッドグラフ上の最小費用流 (by series-parallel -> slope trick)

## 最小費用流の応用

- (★★★★) [最小凸費用 b-flow (by primal-dual)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/min_cost_convex_flow.cpp)
- (★★★★) [最小費用テンション (最小費用流問題の双対問題)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Flow/min_cost_tension.cpp)




　
<a name="geo"></a>
# 幾何 (GEOMETRY)
幾何アルゴリズムです。

- (★★★☆) [幾何 全部乗せ](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/All.cpp)

## 基本要素

- (★☆☆☆) [基本要素 (点, 線分, 円)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/basic_elements.cpp)
- (★☆☆☆) [偏角ソート](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/arg_sort.cpp)

## 点, 線分, 三角形などの位置関係

- (★☆☆☆) [点と線分の位置関係 (ccw)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/ccw.cpp)
- (★☆☆☆) [点と三角形の包含関係](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/is_contain_in_the_triangle.cpp)

## 射影, 交差判定, 距離

- (★☆☆☆) [射影](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/projection.cpp)
- (★☆☆☆) [線分と線分の交差判定](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/is_intersect_two_segments.cpp)
- (★☆☆☆) [線分と線分との距離](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/distance_two_segments.cpp)

## 直線や円の交点

- (★☆☆☆) [直線と直線の交点](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/crosspoint_two_lines.cpp)
- (★★☆☆) [円と直線の交点](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/crosspoint_line_circle.cpp)
- (★★☆☆) [円と円の交点](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/crosspoint_two_circles.cpp)
- (★★☆☆) [円と線分の交点](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/crosspoint_segment_circle.cpp)

## 多角形

- (★☆☆☆) [多角形の面積](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/area_polygon.cpp)
- (★★☆☆) [点と多角形の包含判定](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/is_contain_in_the_polygon.cpp)
- (★★☆☆) [凸性判定](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/is_convex.cpp)
- (★★☆☆) [凸包](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/convex_hull.cpp)
- (★★★☆) [凸多角形の直径](https://github.com/drken1215/algorithm/blob/master/Geometry/diameter.cpp)
- (★★★☆) [凸多角形の切断](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/convex_cut.cpp)
- (★★★☆) 凸多角形と直線の交点 O(log N)

## 円

- (★★☆☆) [接線](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/tanline.cpp)
- (★★★☆) [共通接線 (2 円)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/common_tanline.cpp)
- (★★★☆) [3 点を通る円](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/circumscribed_circle.cpp)
- (★★★☆) [アポロニウスの円](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/apollonius.cpp)
- (★★★☆) [円と円の共通部分の面積](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/area_common_two_circles.cpp)
- (★★★☆) [円と多角形の共通部分の面積](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/area_common_circle_polygon.cpp)
- (★★★★) 最小包含円

## ボロノイ図

- (★★★☆) [ボロノイ図 (単純ver, in O(N^3))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/voronoi.cpp)
- (★★★★) ボロノイ図 (O(N log N))
- (★★★★) ドロネーの三角形分割 (期待値 O(N^2))

## 三次元幾何

- (★★★☆) [三次元幾何一式](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/basic_elements_3D.cpp)
- (★★★☆) 四面体 (AOJ 2060)

## その他

- (★★☆☆) [垂直二等分線](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/perpendicular_bisector.cpp)
- (★★★☆) [最近点対](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Geometry/closest_two_points.cpp)
- (★★★☆) 線分併合
- (★★★☆) 線分アレンジメント
- (★★★☆) 双対変換
- (★★★★) kd 木




　
<a name="graph"></a>
# グラフ (GRAPH)
グラフアルゴリズムです

## グラフ

- (★☆☆☆) [グラフテンプレート](https://drken1215.github.io/algorithm/Graph/graph.hpp.html)
- (★★★☆) ランダムツリー生成
- (★★★☆) ランダムグラフ生成

## グラフ探索

- (★☆☆☆) [連結成分の個数 (by DFS)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/dfs.cpp)
- (★☆☆☆) [連結成分の個数 (by BFS)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/bfs.cpp)
- (★☆☆☆) [二部グラフ判定 (by DFS)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/is_bipartite_dfs.cpp)
- (★☆☆☆) [二部グラフ判定 (by BFS)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/is_bipartite_bfs.cpp)
- (★★☆☆) [トポロジカルソート (by DFS)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/topological_sort_dfs.cpp)
- (★★☆☆) [トポロジカルソート (by BFS)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/topological_sort_bfs.cpp)
- (★★☆☆) [閉路検出 (サイクル検出, by DFS)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/cycle_detection.cpp)

## 連結成分分解

- (★★☆☆) [強連結成分分解](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/strongly_connected_components.cpp)
- (★★★☆) [橋, 関節点列挙 (Low-Link)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/low_link.cpp)
- (★★★☆) [二重辺連結成分分解 (Bridge-Block 木)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/two_edge_connected_components.cpp)
- (★★★☆) [二重頂点連結成分分解 (Block-Cut 木)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/biconnected_components.cpp)
- (★★★★) 三重辺連結成分分解 (SPQR 木)

## 最短路問題

- (★☆☆☆) [重みなしグラフの最短路 (by BFS, in O(E))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/shortest_path_bfs.cpp)
- (★☆☆☆) [重みが 0, 1 のみのグラフの最短路 (by 0-1 BFS, in O(E))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/shortest_path_01bfs.cpp)
- (★☆☆☆) [単一始点最短路 (Dijkstra 法, 正辺のみ, in O(V + E log V))](https://drken1215.github.io/algorithm/Graph/dijkstra.hpp.html)
- (★☆☆☆) [単一始点最短路 (Bellman-Ford 法, 負辺対応, in O(VE))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/shortest_path_bellman_ford.cpp)
- (★☆☆☆) [全頂点対間最短路 (Floyd-Warshall 法, in O(V^3))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/floyd_warshall.cpp)
- (★★★☆) [全頂点対間最短路 (Johnson 法, in O(EV log V))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/johnson.cpp)
- (★★★☆) [SPFA (Shortest Path Faster Algorithm)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/spfa.cpp)
- (★★★☆) 最短路問題の双対問題 (俗称：牛ゲー)

## 全域木, 路

- (★★☆☆) 最小全域木 (Kruskal 法)
- (★★★☆) 有向 Euler 路
- (★★★☆) [無向 Euler 路](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/euler_tour_undirected.cpp)
- (★★★★) 最小有向全域木 (Chu-Liu/Edmonds 法)
- (★★★★) [無向グラフの全域木の個数 (行列木定理)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/matrix_tree_theorem.cpp)

## グラフ上の指数時間アルゴリズム

- (★★★☆) [最大安定集合問題 (in O(1.381^V))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/maximum_stable_set.cpp)
- (★★★☆) 最大クリーク列挙（in O(1.443^V)）
- (★★★☆) [頂点彩色 (in O(2^V V))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/vertex_coloring.cpp)
- (★★★★) 辺彩色
- (★★★★) 最小シュタイナー木 (in O(V 3^t + V^2 2^t + V^3))

## 一般グラフのマッチング

- (★★★★) [重みなし一般グラフの最大マッチング (by 行列補間, in O(V^3))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/max_general_matching_by_matrix_completion.cpp)
- (★★★★) 重みなし一般グラフの最大マッチング (Edmonds 法, in O(V^3))
- (★★★★) 重み付き一般グラフの最大マッチング (Edmonds 法, in O(V^3))

## その他

- (★★☆☆) [オンライン二部グラフ判定 (by Union-Find)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/online_bipartite_judging.cpp)
- (★★★☆) [サイクル基底 (XOR 和をとるもの)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Graph/cycle_basis.cpp)
- (★★★★) 補グラフの最短路
- (★★★★) 二部グラフの辺彩色 (Alon 法, in O(E log E))




　
<a name="linear"></a>
# 線形代数 (LINEAR ALGEBRA)
行列計算など、線形代数に関するアルゴリズムです

## 体上の行列

- (★★★☆) [実数体上の行列 (加法・減法・乗法, 行列累乗, 行列式 (in O(N^3)), 逆行列 (in O(N^3)))](https://drken1215.github.io/algorithm/LinearAlgebra/Matrix/double_matrix.hpp.html)
- (★★★☆) [Fp 体上の行列 (加法・減法・乗法, 行列累乗, 行列式 (in O(N^3)), 逆行列 (in O(N^3)))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/LinearAlgebra/matrix_modp.cpp)
- (★★★☆) [一般の可換体上の行列 (加法・減法・乗法, 行列累乗, 行列式 (in O(N^3)), 逆行列 (in O(N^3)))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/LinearAlgebra/matrix_field.cpp)

## 環上の行列

- (★★★☆) [半環上の行列 (加法・乗法, 行列累乗)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/LinearAlgebra/matrix_semiring.cpp)
- (★★★★) [Euclid 環上の行列 (加法・減法・乗法, 行列累乗, 行列式 (in O(N^3 log M)))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/LinearAlgebra/matrix_euclid_ring.cpp)
- (★★★★) [Fp 係数の多項式行列 (加法・減法・乗法, 行列累乗, 行列式 (in O(N^3 D)))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/LinearAlgebra/matrix_polynomial.cpp)
- (★★★★) [一般の可換環上の行列 (加法・減法・乗法, 行列累乗, 行列式 (in O(N^4)))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/LinearAlgebra/matrix_ring.cpp)

## 行列式

- (★★★★) [任意 mod 行列式 (by Euclid 環上の行列式計算 in O(N^3 log M)))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/LinearAlgebra/matrix_determinant_in_general_mod.cpp)
- (★★★★) [Fp 体上の行列の特性多項式 (in O(N^3))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/LinearAlgebra/characteristic_polynomial.cpp)
- (★★★★) [Fp 体上の行列の行列式 det(M0 + M1x) (in O(N^3))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/LinearAlgebra/determinant_matrix_linear_expression.cpp)

## F2 体上の線形代数

- (★★★☆) [F2 体上の行列 (with bitset 高速化)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/LinearAlgebra/matrix_binary.cpp)
- (★★★☆) [XOR 基底 (俗称：noshi 基底)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/LinearAlgebra/xor_basis.cpp)
- (★★★☆) F2 ベクトル空間の交差

## その他の行列アルゴリズム

- (★★★★) Strassen 法
- (★★★★) 余因子行列
- (★★★★) 多項式行列の prefix product M(0)M(1)...M(K-1)
- (★★★★) ハフニアン (完全マッチングの個数に帰着)
- (★★★★) パフィアン

## さまざまな行列

- (★★★★) Black Box Linear Algebra (行列式計算 in O(N^2 + N T(N)))
- (★★★★) 巡回行列 (行列式計算 in O(N^2))
- (★★★★) 上三角 Toeplitz 行列 (行列式計算 in O(N^2))
- (★★★★) K 重対角行列 (行列式計算 in O(NK^2))
- (★★★★) 二項係数行列の作用
- (★★★★) スターリング数行列の作用




　
<a name="number"></a>
# 整数論 (NUMBER THEORY)
整数論的アルゴリズムです。

## 整数論的アルゴリズムの基礎

- (★☆☆☆) [約数列挙](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/divisor_naive.cpp)
- (★☆☆☆) [素数判定](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/is_prime_naive.cpp)
- (★☆☆☆) [素因数分解](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/prime_factorization_naive.cpp)
- (★☆☆☆) [最大公約数 (Euclid の互除法)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/gcd_naive.cpp)
- (★☆☆☆) [最小公倍数 (Euclid の互除法)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/lcm_naive.cpp)

## modpow, modinv, 離散対数

- (★☆☆☆) [拡張 Euclid の互除法](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/extended_GCD.cpp)
- (★☆☆☆) [a^n, a^{-1} (mod m)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/mod_pow_inv.cpp)
- (★★★☆) [離散対数](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/mod_log.cpp)

## 素数

- (★★★☆) [確率的な高速素数判定 (Miller-Rabin 法)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/is_prime_Miller_Rabin.cpp)
- (★★★☆) [確率的な高速素因数分解 (Pollard のロー法)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/pollard_rho.cpp)
- (★★★☆) [原始根](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/primitive_root.cpp)
- (★★★☆) [位数 (a^x ≡ 1 (mod p) となる最小の x)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/order.cpp)

## エラトステネスの篩

- (★☆☆☆) [エラトステネスの篩](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/Eratosthenes.cpp)
- (★★☆☆) [エラトステネスの区間篩](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/Eratosthenes_segment.cpp)
- (★★☆☆) [高速素因数分解, 約数列挙, メビウス関数 (エラトステネスの篩風)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/fast_prime_factorization_eratosthenes.cpp)
- (★★★★) 線形篩
- (★★★★) アトキンの篩

## 乗法的関数

- (★★☆☆) [Euler のトーティエント関数](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/euler_function.cpp)
- (★★★★) Euler のトーティエント関数の和
- (★★★★) 高速ゼータ変換：約数倍数関係
- (★★★★) [添字 GCD Convolution](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/fast_gcd_convolution.cpp)
- (★★★★) 添字 LCM Convolution
- (★★★★) Multivariate Multiplication
- (★★★★) 乗法的関数の列挙
- (★★★★) 乗法的関数の prefix sum の列挙
- (★★★★) 無平方数の個数
- (★★★★) N 以下の素数の個数 (O(N^{2/3}))

## 方程式

- (★★★☆) [中国剰余定理](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/chinese_reminder_theorem.cpp)
- (★★★☆) [中国剰余定理 (Garner 法)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/garner.cpp)
- (★★★★) [ペル方程式](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/Pell_equation.cpp)
- (★★★★) [平方剰余 (Tonelli–Shanks 法)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/mod_sqrt.cpp)
- (★★★★) Kth Root (MOD) (Tonelli–Shanks 法)

## 多倍長整数

- (★★★☆) [多倍長整数 (ナイーブ)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/big_integer.cpp)
- (★★★★) 多倍長整数 (高速)
- (★★★★) 多倍長整数の分数
- (★★★★) 多倍長整数の最大公約数

## 有理数

- (★★★☆) [有理数](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/rational_number.cpp)
- (★★★☆) [Stern-Brocot 木](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/stern_brocot_tree.cpp)
- (★★★★) Enumerate Convex
- (★★★★) Enumerate Quotients

## その他

- (★☆☆☆) [平衡三進法展開](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/power_of_three.cpp)
- (★★★☆) [floor sum](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/floor_sum.cpp)
- (★★★★) [ガウス整数](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/NumberTheory/gauss_integer.cpp)




　
<a name="search"></a>
# 探索・最適化 (OPTIMIZATION)
探索や最適化に関するアルゴリズムです。

## さまざまな全探索法

- (★★☆☆) [next_combination (nCk 通りの全探索)](https://drken1215.github.io/algorithm/Optimization/Search/next_combination.hpp.html)
- (★★☆☆) [下位集合の列挙 (3^N 通りの全探索)](https://drken1215.github.io/algorithm/Optimization/Search/prev_subset.hpp.html)
- (★★☆☆) 上位集合の列挙

## さまざまな動的計画法

- (★☆☆☆) [ナップサック問題](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Optimization/knapsack_dp_example.cpp)
- (★☆☆☆) [LIS](https://drken1215.github.io/algorithm/Optimization/DP/lis.hpp.html)
- (★☆☆☆) [LCS](https://drken1215.github.io/algorithm/Optimization/DP/lcs.hpp.html)
- (★☆☆☆) [編集距離](https://drken1215.github.io/algorithm/Optimization/DP/edit_distance.hpp.html)
- (★★☆☆) [グリッドに含まれる最大正方形](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Optimization/largest_square_in_grid.cpp)
- (★★★☆) [ヒストグラム長方形面積最大化](https://drken1215.github.io/algorithm/Optimization/DP/histogram.hpp.html)
- (★★★★) 最適二分探索木 (Hu-Tucker 法, in O(N log N))

## さまざまな最適化技法

- (★☆☆☆) [二分探索](https://drken1215.github.io/algorithm/Optimization/Search/binary_search.hpp.html)
- (★★★★) [単体法 (二段階単体法)](https://drken1215.github.io/algorithm/Optimization/Programming/simplex_method.hpp.html)
- (★★★★) min: Σ_{i}Σ_{j} f[i](x[i][j]) s.t. Σ_{i}Σ_{j} x[i][j] = C
- (★★★★) 分枝限定法

## SAT

- (★★★☆) [2-SAT](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Optimization/two_sat.cpp)
- (★★★★) SAT Solver

## ヒューリスティック探索

- (★★★☆) α-β 探索
- (★★★☆) 焼き鈍し法
- (★★★☆) A*
- (★★★☆) IDA*

## 指数時間アルゴリズム

- (★★★★) Set Cover
- (★★★★) k-Cover (O(2^N N))
- (★★★★) k-partition (O(2^N N^3))



ㅤ
<a name="fps"></a>
# 形式的冪級数・多項式 (POLYNOMIAL)
形式的冪級数や多項式に関するアルゴリズムです

- (★★★★) [形式的冪級数・多項式　全部乗せ](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/formal_power_series.cpp)

## FFT, NTT, Convolution

- (★★★☆) [FFT (高速フーリエ変換)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/fft.cpp)
- (★★★☆) [NTT (高速剰余変換)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/NTT.cpp)
- (★★★☆) [任意 mod Convolution (mod < 10^9)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/NTT_any_mod.cpp)
- (★★★★) [mod 2^64 Convolution](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/NTT_mod_2_64.cpp)
- (★★★★) Relaxed Convolution
- (★★★★) 二次元 FFT
- (★★★★) 多変数巡回 FFT

## 形式的冪級数 (FPS)

- (★★★★) [Inv of FPS](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/inv_formal_power_series.cpp)
- (★★★★) [Exp of FPS](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/exp_formal_power_series.cpp)
- (★★★★) [Log of FPS](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/log_formal_power_series.cpp)
- (★★★★) [Pow of FPS](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/pow_formal_power_series.cpp)
- (★★★★) [Sqrt of FPS](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/sqrt_formal_power_series.cpp)

## FPS のアルゴリズム

- (★★★★) [Bostan-Mori 法](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/bostan_mori.cpp)
- (★★★★) [Berlekamp-Massey 法](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/berlekamp_massey.cpp)
- (★★★★) [Power Projection](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/power_projection.cpp)
- (★★★★) [FPS の合成 (Kinoshita-Li 法, in O(N (log N)^2))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/composition_formal_power_series.cpp)
- (★★★★) [FPS の逆関数 (Kinoshita-Li 法, in O(N (log N)^2))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/compositional_inverse_formal_power_series.cpp)
- (★★★★) pow 列挙
- (★★★★) 部分分数分解
- (★★★★) 常微分方程式
- (★★★★) 三角関数

## さまざまな FPS

- (★★★★) オンライン FPS
- (★★★★) 多変数 FPS

## 多項式の基底変換

- (★★★☆) [Polynomial Taylor Shift (in O(N log N))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/polynomial_taylor_shift.cpp)
- (★★★☆) Lagrange 補間 (f(0), f(1), ..., f(D) -> f(x))
- (★★★★) [多項式補間 (in O(N(log N)^2))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/polynomial_interpolation.cpp)
- (★★★★) [多項式補間 (等比数列のとき) (in O(N log N))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/polynomial_interpolation_in_geometric_sequence.cpp)
- (★★★★) [Multipoint Evaluation (in O(M(log M)^2 + N log N))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/multipoint_evaluation.cpp)
- (★★★★) [Multipoint Evaluation (等比数列のとき) (by chirp z-transform, in O(N log N))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/multipoint_evaluation_in_geometric_sequence.cpp)
- (★★★★) [多項式の基底変換：Monomial 基底 → Newton 基底 (in O(N(log N)^2))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/polynomial_monomial_to_newton.cpp)

## 多項式のアルゴリズム

- (★★★☆) [多項式マージテク (次数の総和が D の多項式の総積 in O(D (log D)^2))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/polynomial_merge_technique.cpp)
- (★★★☆) [多項式の累乗 f(x)^e mod g(x)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/polynomial_mod_pow.cpp)
- (★★★☆) [多項式の middle product (c[i] = sum_j a[i+j]b[j])](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/polynomial_middle_product.cpp)
- (★★★★) [多項式の評価点シフト (in O((N + M)log(N + M))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/polynomial_shift_sampling.cpp)
- (★★★★) [多項式の除算 (by NTT, inv of FPS, in O(N log N))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/polynomial_div.cpp)
- (★★★★) [多項式 GCD (by half-gcd, in O(N(log N)^2))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/polynomial_gcd.cpp)
- (★★★★) [多項式の零点を求める (mod 998244353)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Polynomial/polynomial_root_finding.cpp)

## 集合冪級数 (SPS)

- (★★★☆) [高速ゼータ変換・高速メビウス変換](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/EnumerativeCombinatorics/fast_zeta_transform.cpp)
- (★★★★) [高速アダマール変換](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/EnumerativeCombinatorics/fast_hadmard_transform.cpp)
- (★★★★) AND Convolution
- (★★★★) OR Convolution
- (★★★★) XOR Convolution
- (★★★★) Subset Convolution
- (★★★★) 集合冪級数の exp
- (★★★★) 集合冪級数の合成

## さまざまな値の高速計算

- (★★★★) 自然数の k 乗和 (Faulhaber の公式)
- (★★★★) Σ{i=0}^{n-1} r^i i^d
- (★★★★) Σ{i=0}^{∞} r^i i^d
- (★★★★) Σ{i=0}^{n-1} a^i f(i)
- (★★★★) N! mod P (by FPS, O(√P log P))
- (★★★★) Tetration
- (★★★★) 二項係数の prefix sum の多点評価
- (★★★★) Karatsuba 法




　
<a name="string"></a>
# 文字列 (String)
文字列アルゴリズムです。

## 構文解析

- (★★☆☆) [LL(1) 再帰下降パーサ](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/String/parser.cpp)

## 文字列検索

- (★★☆☆) [ローリングハッシュ](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/String/rolling_hash.cpp)
- (★★★☆) [単一パターン検索 (KMP 法)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/String/knuth_morris_pratt.cpp)
- (★★★★) 複数パターン検索 (Aho-Corasick 法)
- (★★★★) 二次元ローリングハッシュ
- (★★★★) セグメント木上のローリングハッシュ

## Suffix Array

- (★★★☆) [Suffix Array](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/String/suffix_array.cpp)
- (★★★☆) Suffix Tree
- (★★★☆) Suffix Automation

## さまざまな文字列アルゴリズム

- (★★☆☆) [Z 法](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/String/z_algorithm.cpp)
- (★★★☆) [Manacher 法](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/String/manacher.cpp)
- (★★★☆) Run Enumerate

## さまざまな文字列データ構造

- (★★★☆) Trie 木
- (★★★★) Palindromic 木 (AOJ 2292)

## 有名問題

- (★★★☆) [文字列の相異なる subsequence の個数 (by 集める DP, in O(N))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/String/num_of_subsequences_faster.cpp)
- (★★★☆) [文字列の相異なる substring の個数 (by Suffix Array, in O(N))](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/String/num_of_substrings.cpp)
- (★★★☆) [N 個の文字列の concat のうち、辞書順最小のもの](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/String/smallest_concat.cpp)

## その他

- (★☆☆☆) [ランレングス圧縮](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/String/run_length_compression.cpp)
- (★★★★) ワイルドカードパターンマッチング




　
<a name="tree"></a>
# 木 (Tree)
木上のクエリに答えるデータ構造や、木に関する問題を解くアルゴリズムの実装です

## 木

- (★★★☆) [木の走査 (部分木サイズ, LCA, Euler tour など)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Tree/run_tree.cpp)
- (★★★☆) [LCA (by ダブリング)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Tree/lca_by_doubling.cpp)
- (★★★☆) [木の直径](https://github.com/drken1215/algorithm/blob/master/Tree/diameter.cpp)
- (★★★☆) 木の中心
- (★★★☆) 木の重心
- (★★★★) 木の Distance Frequency Table

## 木の亜種 (Functional Graph など)

- (★★★☆) [Functional グラフの分解 (連結)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Tree/functional_graph_connected.cpp)
- (★★★☆) [Functional グラフの分解 (非連結)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Tree/functional_graph.cpp)
- (★★★☆) [Namori グラフの分解 (連結)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Tree/namori_graph_connected.cpp)
- (★★★☆) [Namori グラフの分解 (非連結)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Tree/namori_graph.cpp)

## 木 DP

- (★★☆☆) 木 DP
- (★★★☆) 二乗の木 DP (俗称)
- (★★★☆) [全方位木 DP](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Tree/rerooting.cpp)
- (★★★☆) [全方位木 DP (辺に重みがある場合)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Tree/rerooting_with_edge.cpp)

## Euler Tour

- (★★★☆) [Euler Tour](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Tree/euler_tour.cpp)
- (★★★☆) [LCA (by Euler Tour)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Tree/lca_euler_tour.cpp)
- (★★★☆) 部分木加算 (by Euler Tour)

## HL 分解

- (★★★☆) [HL 分解](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Tree/heavy_light_decomposition.cpp)
- (★★★☆) [LCA (by HL 分解)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Tree/lca_heavy_light_decomposition.cpp)

## 重心分解

- (★★★☆) [重心分解](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Tree/tree_centroid_decomposition.cpp)

## Link-Cut 木

- (★★★★) Link-Cut 木
- (★★★★) 部分木加算 (by Link-Cut 木)
- (★★★★) 遅延伝播 Link-Cut 木

## toptree

- (★★★★) toptree

## さまざまな木

- (★★★☆) Union-Find のマージ過程を表す木
- (★★★☆) [Cartesian Tree](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Tree/cartesian_tree.cpp)
- (★★★☆) Auxiliary Tree
- (★★★☆) Inclusion Tree

## その他の問題

- (★★★☆) [強平衡二分木の Distance Frequency Table](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Tree/find_various_values_of_binary_tree.cpp)
- (★★★☆) DSU on Tree
- (★★★☆) 動的直径
- (★★★☆) 動的 rerooting
- (★★★★) Level Ancester




　
<a name="ot"></a>
# その他 (OTHERS)
その他のアルゴリズムです

## コードテンプレート

- (★★☆☆) [けんちょんの競プロ用コードテンプレート](https://drken1215.github.io/algorithm/Others/template.hpp.html)
- (★★★☆) [AtCoder Library 全展開コード (ペースト用)](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Others/acl.cpp)

## マクロ・定数

- (★☆☆☆) [競プロ用 便利マクロ](https://drken1215.github.io/algorithm/Others/macro.hpp.html)
- (★☆☆☆) [正方グリッドの 4 近傍, 8 近傍, ハニカムグリッドの 6 近傍](https://drken1215.github.io/algorithm/Others/grid.hpp.html)
- (★★☆☆) [10^n](https://drken1215.github.io/algorithm/Others/power_of_ten.hpp.html)
- (★★☆☆) [無限大を表す定数](https://drken1215.github.io/algorithm/Others/infty.hpp.html)

## 入出力

- (★☆☆☆) [STL コンテナの IO ストリーム (vector, set など)](https://drken1215.github.io/algorithm/Others/stl_container_stream.hpp.html)
- (★★☆☆) [128 ビット整数の IO ストリーム](https://drken1215.github.io/algorithm/Others/int128.hpp.html)
- (★★★★) [Fast IO](https://drken1215.github.io/algorithm/Others/fast_io.hpp.html)

## よく使う処理

- (★☆☆☆) [負数にも対応した floor, ceil](https://drken1215.github.io/algorithm/Others/floor_ceil.hpp.html)
- (★☆☆☆) [座標圧縮](https://drken1215.github.io/algorithm/Others/coordinate_compression.hpp.html)
- (★★☆☆) [ビット演算を用いたさまざまな処理群](https://drken1215.github.io/algorithm/Others/bit_utility.hpp.html)
- (★★☆☆) [x^K <= N となる最大の整数 x](https://drken1215.github.io/algorithm/Others/kth_root.hpp.html)
- (★★☆☆) [タイマー](https://drken1215.github.io/algorithm/Others/timer.hpp.html)
- (★★☆☆) [XorShift, ランダムシャッフル](https://drken1215.github.io/algorithm/Others/xorshift.hpp.html)

## ソート

- (★☆☆☆) [クイックソート](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Others/quick_sort.cpp)
- (★☆☆☆) [マージソート](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Others/merge_sort.cpp)
- (★☆☆☆) [ヒープソート](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Others/heap_sort.cpp)
- (★☆☆☆) [計数ソート](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Others/counting_sort.cpp)
- (★☆☆☆) [挿入ソート](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Others/insertion_sort.cpp)
- (★☆☆☆) [選択ソート](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Others/selection_sort.cpp)
- (★☆☆☆) [バブルソート](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Others/bubble_sort.cpp)
- (★☆☆☆) [シェルソート](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Others/shell_sort.cpp)
- (★☆☆☆) [コムソート](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Others/comb_sort.cpp)
- (★☆☆☆) [ボゴソート](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Others/bogo_sort.cpp)

## その他

- (★★☆☆) [サイコロ](https://drken1215.github.io/algorithm/Others/dice.hpp.html)
- (★★☆☆) [曜日](https://drken1215.github.io/algorithm/Others/day_of_the_week.hpp.html)
- (★★☆☆) [数独ソルバー](https://drken1215.github.io/algorithm/tests/OtherAlgorithmExamples/Others/sudoku/sudoku.cpp)



ㅤ
<a name="setup"></a>
# 本アルゴリズム集の環境構築方法 (macOS)

## 必要なもの

- Xcode Command Line Tools
- Homebrew
- Git / GitHub SSH authentication

## セットアップ手順

```
git clone git@github.com:drken1215/algorithm.git
cd algorithm
make setup
```

## Shell の設定 (~/.zshrc)

```
typeset -U path PATH
export PATH="$HOME/.venvs/oj-helper-py312/bin:$PATH"
ulimit -Ss "$(ulimit -Hs)"
```

YUKICODER_TOKEN もこれとは別に設定します

## 使い方

- `make`: sample.cpp ファイルに書かれたコードを実行します
  - このとき生成される sample_bundled.cpp ファイルを各種オンラインジャッジに提出します
- `make verify`: 本レポジトリの tests/ 以下に書かれたすべての .test.cpp ファイルのテストを実行します
  - 未変更の検証済みファイルはスキップします
- `make docs`: oj-verify によるライブラリのドキュメントを生成します



　
# License
These codes are licensed under CC0.
[![CC0](http://i.creativecommons.org/p/zero/1.0/88x31.png "CC0")](http://creativecommons.org/publicdomain/zero/1.0/deed.ja)
