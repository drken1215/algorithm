#pragma once
#include <cassert>
#include <functional>
#include <numeric>
#include <utility>
#include <vector>
#include <algorithm>
using namespace std;

// noshi's simplified LARSCH
// find shortest path from vertex 0 on DAG in O(N log N)
// vertex: 0, 1, 2, ..., N
// f(i, j) must be Monge (Then, A(j, i) = dp[i] + f(i, j) is also Monge)
// slide access OK
template<class VAL, bool PREFER_SMALL_ID = true> 
struct SimpleLARSCH {
    // results
    vector<VAL> dp;
    vector<int> cnt, prev;

    // solver (random access ver)
    template<class FUNC> vector<pair<VAL, int>> solve(int N, const FUNC &f) {
        auto eval_cursor = [&](int c, int l, int r) -> VAL { return f(l, r); };
        return inner_solve(N, eval_cursor);
    }

    // solver (slide access ver)
    template<class STATE, class ADD, class DEL, class GETCOST> vector<pair<VAL, int>> 
    solve(int N, const STATE &ini, const ADD &add, const DEL &del, const GETCOST &get) {
        STATE window[2] = {ini, ini};
        int cl[2] = {0, 0}, cr[2] = {0, 0};
        auto eval_cursor = [&](int c, int l, int r) -> VAL {
            while (cr[c] < r) add(window[c], cr[c]++);
            while (cl[c] > l) add(window[c], --cl[c]);
            while (cr[c] > r) del(window[c], --cr[c]);
            while (cl[c] < l) del(window[c], cl[c]++);
            return get(window[c]);
        };
        return inner_solve(N, eval_cursor);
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

private:
    // common solver (both random access and slide access)
    template<class EVAL> vector<pair<VAL, int>> inner_solve(int N, const EVAL &eval_cursor) {
        assert(N >= 0);
        dp.assign(N + 1, VAL(0));
        cnt.assign(N + 1, 0);
        prev.assign(N + 1, -1);
        auto relax = [&](int c, int l, int r) -> void {
            assert(0 <= l && l < r && r <= N);
            assert(l == 0 || prev[l] != -1);
            bool update = true;
            VAL val = dp[l] + eval_cursor(c, l, r);
            if constexpr (PREFER_SMALL_ID) update = (prev[r] == -1 || val < dp[r] || (val == dp[r] && l < prev[r]));
            else update = (prev[r] == -1 || val < dp[r] || (val == dp[r] && l > prev[r]));
            if (update) dp[r] = val, prev[r] = l;
        };
        auto rec = [&](auto &&rec, int l, int r) -> void {
            if (r - l <= 1) return;
            int m = l + (r - l) / 2;
            int low = max(0, prev[l]), high = prev[r];
            assert(0 <= low && low <= high && high <= l);
            for (int k = low; k <= high; k++) relax(0, k, m);
            rec(rec, l, m);
            for (int k = l + 1; k <= m; k++) relax(1, k, r);
            rec(rec, m, r);
        };
        if (N > 0) relax(0, 0, N), rec(rec, 0, N);
        
        // find cnt and ress
        vector<pair<VAL, int>> res(N + 1, {VAL(0), -1});
        for (int r = 1; r <= N; r++) {
            assert(0 <= prev[r] && prev[r] < r);
            cnt[r] = cnt[prev[r]] + 1;
            res[r] = {dp[r], prev[r]};
        }
        return res;
    }
};
