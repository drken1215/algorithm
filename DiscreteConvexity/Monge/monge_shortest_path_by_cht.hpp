#pragma once
#include <cassert>
#include <limits>
#include <optional>
#include <type_traits>
#include <utility>
using namespace std;

#include "general_li_chao_tree.hpp"

// find shortest path on DAG with Pairwise Single Crossing cost, by Li Chao Tree, O(N log N)
// vertex: 0, 1, 2, ..., N
// A(j, i) = dp[i] + f(i, j) must be Pairwise Single Crossing (must be in all 0 <= i, j <= N, including i >= j)
// Attention: Even if f is Pairwise Single Crossing, A is not necessarily Pairwise Single Crossing
// edges: (i, j), j >= start[i] (i + 1 <= start[i] <= N + 1), start is non-decreasing
template<class VAL, bool PREFER_SMALL_ID = true> 
struct MongeShortestPathByCHT {
    // results
    vector<VAL> dp;
    vector<int> cnt, prev;

    // solver
    template<class FUNC> vector<pair<VAL, int>> 
    solve(int N, const FUNC &f, const vector<int> &start, bool use_segment_insertion = true) {
        assert(N >= 0);
        assert((int)start.size() == N);
        for (int i = 0; i < N; i++) {
            assert(i + 1 <= start[i] && start[i] <= N + 1);
            if (i > 0) assert(start[i - 1] <= start[i]);
        }
        vector<pair<VAL, int>> res(N + 1, {VAL(0), -1});
        auto make_func = [&](int i) {
            return [&, i](long long j) -> VAL { return res[i].first + f(i, j); };
        };
        GeneralLiChaoTree<VAL, decltype(make_func(0))> cht(1, N + 1, numeric_limits<VAL>::max() / 2);
        int i = 0;
        for (int j = 1; j <= N; j++) {
            while (i < N && j >= start[i]) {
                if (use_segment_insertion) {
                    // 挿入する関数群が j >= start[i] の領域でのみ PSC であるとき、use_segment_insertion = true にする
                    cht.insert_segment(make_func(i), start[i], N + 1);
                } else {
                    // 挿入する関数群が全ての i, j に対して PSC であるとき、use_segment_insertion = false にする
                    cht.insert(make_func(i));
                }
                i++;
            }
            res[j] = cht.query(j);
        };

        dp.assign(N + 1, VAL(0));
        cnt.assign(N + 1, 0);
        prev.assign(N + 1, -1);
        for (int r = 1; r <= N; r++) {
            dp[r] = res[r].first;
            prev[r] = res[r].second;
            if (prev[r] != -1) cnt[r] = cnt[prev[r]] + 1;
        }
        return res;
    }
    template<class FUNC> vector<pair<VAL, int>>
    solve(int N, const FUNC &f, bool use_segment_insertion = true) {
        vector<int> start(N);
        iota(start.begin(), start.end(), 1);
        return solve(N, f, start, use_segment_insertion);
    }

    // reconstruct the shortest path
    vector<int> reconstruct(int v = -1) const {
        if (dp.empty()) return {};
        if (v == -1) v = (int)dp.size() - 1;
        assert(0 <= v && v < (int)dp.size());
        vector<int> path;
        while (v != -1) {
            assert(v == 0 ? prev[v] == -1 : 0 <= prev[v] && prev[v] < v);
            path.emplace_back(v);
            v = prev[v];
        }
        reverse(path.begin(), path.end());
        return path;
    }
};
