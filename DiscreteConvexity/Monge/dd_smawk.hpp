#pragma once
#include <cassert>
#include <functional>
#include <numeric>
#include <utility>
#include <vector>
#include <algorithm>
using namespace std;

#include "smawk.hpp"

// find shortest path on DAG by D&D SMAWK, in O(N log N)
// vertex: 0, 1, 2, ..., N
// A(j, i) = dp[i] + f(i, j) must be totally monotone
// Attention: Even if f is totally monotone, A is not necessarily totally monotone
// slide access NG
template<class VAL, bool PREFER_SMALL_ID = true> 
struct DDSMAWK {
    static constexpr VAL INF = numeric_limits<VAL>::max() / 2;
    static constexpr int CNT_INF = numeric_limits<int>::max() / 2;

    // results
    vector<VAL> dp;
    vector<int> cnt, prev;

    // solver
    template<class FUNC> vector<pair<VAL, int>> solve(int N, const FUNC &f) {
        assert(N >= 0);
        dp.assign(N + 1, INF);
        cnt.assign(N + 1, 0);
        prev.assign(N + 1, -1);
        vector<pair<VAL, int>> res(N + 1, make_pair(INF, -1));
        vector<pair<VAL, int>> tmp(N + 1);
        dp[0] = VAL(0), res[0].first = VAL(0);
        auto f2 = [&](int i, int j) -> VAL { return res[j].first + f(j, i); };
        auto rec = [&](auto &&rec, int left, int right) -> void {
            if (right - left <= 1) return;
            int mid = left + (right - left) / 2;
            rec(rec, left, mid);
            vector<int> X(right - mid), Y(mid - left);
            iota(X.begin(), X.end(), mid);
            iota(Y.begin(), Y.end(), left);
            SMAWKRec<VAL, PREFER_SMALL_ID>(X, Y, f2, tmp);
            for (auto x : X) {
                bool update = true;
                if constexpr (PREFER_SMALL_ID) update = (tmp[x].first < res[x].first);
                else update = (tmp[x].first <= res[x].first);
                if (res[x].second == -1 || update) res[x] = tmp[x];
            }
            rec(rec, mid, right);
        };
        rec(rec, 0, N + 1);
        for (int r = 1; r <= N; r++) {
            dp[r] = res[r].first;
            prev[r] = res[r].second;
            if (prev[r] != -1) cnt[r] = cnt[prev[r]] + 1;
        }
        return res;
    }

    // reconstruct the shortest path
    vector<int> reconstruct(int v = -1) const {
        if (dp.empty()) return {};
        if (v == -1) v = (int)dp.size() - 1;
        assert(0 <= v && v < (int)dp.size());
        if (dp[v] == INF) return {};
        vector<int> path;
        while (v != -1) {
            assert(-1 <= prev[v] && prev[v] < v);
            path.emplace_back(v);
            v = prev[v];
        }
        reverse(path.begin(), path.end());
        return path;
    }
};
