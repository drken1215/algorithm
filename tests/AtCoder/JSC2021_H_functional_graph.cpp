#define PROBLEM "https://atcoder.jp/contests/jsc2021/tasks/jsc2021_h"

#include <bits/stdc++.h>
using namespace std;

#include "functional_graph.hpp"
#include "lazy_segment_tree.hpp"

int main() {
    // step 1: 入力と、Functional Graph グラフの分解（無向グラフだが、Functional Graph として見た方がやりやすい）
    long long N, M; 
    cin >> N >> M;
    Graph<long long> G(N);
    for (int i = 0; i < N; i++) {
        long long A, C; 
        cin >> A >> C, A--;
        G.add_edge(i, A, C);
    }
    ConnectedFunctionalGraph fg(G);
    int C = fg.cycle.size();

    // step 2: ひげ部分の imos 法処理と、サイクル上のパスの取得
    vector<long long> imos(N, 0), X(M), Y(M);
    vector<pair<long long, long long>> paths;
    for (int i = 0; i < M; i++) {
        cin >> X[i] >> Y[i], X[i]--, Y[i]--;
        int rx = fg.root[X[i]], ry = fg.root[Y[i]];
        if (rx == ry) {
            auto lca = fg.get_lca(X[i], Y[i]);
            imos[X[i]]++, imos[lca]--, imos[Y[i]]++, imos[lca]--;
        } else {
            imos[X[i]]++, imos[rx]--, imos[Y[i]]++, imos[ry]--;
            int idx = fg.cmp[rx], idy = fg.cmp[ry];
            if (idx > idy) swap(idx, idy);
            paths.emplace_back(idx, idy);
        }
    }
    auto rec = [&](auto &&rec, int v) -> long long {
        long long res = 0;
        for (auto e : fg.childs[v]) {
            res += rec(rec, e.to);
            imos[v] += imos[e.to];
            if (imos[e.to]) res += e.val;
        }
        return res;
    };
    long long mori = 0;
    for (auto r : fg.roots) mori += rec(rec, r);

    // step 3: サイクル部分の初期コストの計算
    using pll = pair<long long, long long>;
    vector<pair<long long, long long>> ini(C);
    long long all_sum = 0;
    for (int i = 0; i < C; i++) {
        ini[i] = make_pair(0, fg.cycle[i].val); 
        all_sum += fg.cycle[i].val;
    }
    const long long INF = 1LL << 60;
    auto op = [&](pll a, pll b) -> pll {
        if (a.first == b.first) return pll(a.first, a.second + b.second);
        else return min(a, b);
    };
    auto mapping = [&](long long f, pll a) -> pll { return pll(a.first + f, a.second); };
    auto composition = [&](long long g, long long f) -> long long { return g + f; };
    LazySegmentTree<pll, long long> seg(ini, op, mapping, composition, pll(INF, 0), 0);
    auto calc_score = [&]() -> long long {
        auto [mi, sum] = seg.all_prod();
        return (mi == 0 ? all_sum - sum : all_sum);
    };
    vector<vector<long long>> left(N), right(N);
    for (int i = 0; i < paths.size(); i++) {
        auto [x, y] = paths[i];
        left[x].emplace_back(i), right[y].emplace_back(i), seg.apply(x, y, 1);
    }
    long long cur = mori + calc_score();

    // step 4: サイクル部分の差分更新の計算
    long long res = cur;
    for (int i = 0; i < N - 1; i++) {
        // erase を ((i-1+N)%N, i) から (i, i+1) に移す
        // 始点が i になっているやつは、反転する
        for (auto id : left[i]) {
            auto [x, y] = paths[id];  // (x < y)
            seg.apply(x, y, -1);
            seg.apply(y, C, 1), seg.apply(0, x, 1);
        }
        // 終点が i になっているやつは、反転する
        for (auto id : right[i]) {
            auto [x, y] = paths[id];  // (x < y)
            seg.apply(x, y, 1);
            seg.apply(y, C, -1), seg.apply(0, x, -1);
        }
        cur = mori + calc_score();
        res = min(res, cur);
    }
    cout << res << endl;
}
