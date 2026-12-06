#define PROBLEM "https://atcoder.jp/contests/colopl2018-final-open/tasks/colopl2018_final_c"

#include <bits/stdc++.h>
using namespace std;

#include "monotone_convex_hull_trick.hpp"

int main() {
    long long N;
    cin >> N;
    vector<long long> a(N), res(N, 1LL<<60);
    for (int i = 0; i < N; ++i) cin >> a[i];

    // Convex Hull Trick (y 座標が long long 型) を定義する
    MonotoneConvexHullTrick<long long> cht;

    // 直線 f_i(x) = -2i x + a[i] + i^2 を i = 0, 1, ..., N-1 について挿入する
    for (long long i = 0; i < N; ++i) cht.insert(-2LL * i, a[i] + i*i);

    // x = 0, 1, ..., N-1 について、[min_{i} f_i(x), そのときの i] を求める
    for (long long x = 0; x < N; ++x) {
        auto [min_f, id] = cht.query_monotone(x);
        cout << min_f + x * x << endl;
    }
}
