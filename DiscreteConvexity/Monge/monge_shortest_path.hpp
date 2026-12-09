#pragma once
#include <cassert>
#include <vector>
#include <utility>
#include <algorithm>
using namespace std;

#include "simple_larsch.hpp"
#include "larsch.hpp"
#include "dd_monotone_minima.hpp"
#include "dd_smawk.hpp"
#include "monge_shortest_path_by_cht.hpp"

// Monge DAG Shortest Path Wrapper
// vertex: 0, 1, 2, ..., N
template<
    class VAL,
    template<class, bool> class SOLVER = SimpleLARSCH
> 
struct MongeShortestPath {
    // results
    vector<VAL> dp;
    vector<int> cnt, prev;

    // solver (random access ver.), Monge なら辺数最小の最短路が求まる
    template<class FUNC> vector<pair<VAL, int>> solve(int N, const FUNC &f) {
        SOLVER<VAL, true> opt;
        auto res = opt.solve(N, f);
        store_results(opt);
        return res;
    }

    // solver (slide access ver.), Monge なら辺数最小の最短路が求まる
    template<class STATE, class ADD, class DEL, class GETCOST> 
    vector<pair<VAL, int>> solve(int N, const STATE &ini, const ADD &add, const DEL &del, const GETCOST &get) {
        SOLVER<VAL, true> opt;
        auto res = inner_slide_solve(opt, N, ini, add, del, get);
        store_results(opt);
        return res;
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

    // find the lexicographically smallest / largest shortest path
    template<class FUNC>
    vector<int> find_lex_opt_path(int N, const FUNC &f, bool lex_min = true) const {
        auto rev_f = [&](int i, int j) -> VAL { return f(N - j, N - i); };
        if (lex_min) {
            SOLVER<VAL, false> opt;
            opt.solve(N, rev_f);
            return inner_reverse(N, opt.reconstruct());
        } else {
            SOLVER<VAL, true> opt;
            opt.solve(N, rev_f);
            return inner_reverse(N, opt.reconstruct());
        }
    }
    template<class STATE, class ADD, class DEL, class GETCOST>
    vector<int> find_lex_opt_path(int N, const STATE &ini, const ADD &add, const DEL &del, const GETCOST &get,
    bool lex_min = true) {
        auto rev_add = [&](STATE &st, int i) { add(st, N - 1 - i); };
        auto rev_del = [&](STATE &st, int i) { del(st, N - 1 - i); };
        if (lex_min) {
            SOLVER<VAL, false> opt;
            inner_slide_solve(opt, N, ini, rev_add, rev_del, get);
            return inner_reverse(N, opt.reconstruct());
        } else {
            SOLVER<VAL, true> opt;
            inner_slide_solve(opt, N, ini, rev_add, rev_del, get);
            return inner_reverse(N, opt.reconstruct());
        }
    }

    // find the min-cnt and max-cnt
    template<class FUNC>
    pair<VAL, int> find_opt_num(int N, const FUNC &f, bool cnt_min = true) const {
        if (cnt_min) {
            SOLVER<VAL, true> opt;
            opt.solve(N, f);
            return {opt.dp[N], opt.cnt[N]};
        } else {
            SOLVER<VAL, false> opt;
            opt.solve(N, f);
            return {opt.dp[N], opt.cnt[N]};
        }
    }
    template<class STATE, class ADD, class DEL, class GETCOST>
    pair<VAL, int> find_opt_num(int N, const STATE &ini, const ADD &add, const DEL &del, const GETCOST &get,
    bool cnt_min = true) {
        if (cnt_min) {
            SOLVER<VAL, true> opt;
            inner_slide_solve(opt, N, ini, add, del, get);
            return {opt.dp[N], opt.cnt[N]};
        } else {
            SOLVER<VAL, false> opt;
            inner_slide_solve(opt, N, ini, add, del, get);
            return {opt.dp[N], opt.cnt[N]};
        }
    }

private:
    // store the results from the solver
    template<class OPT> void store_results(OPT &opt) {
        dp = std::move(opt.dp);
        cnt = std::move(opt.cnt);
        prev = std::move(opt.prev);
    }

    // reverse the path
    static vector<int> inner_reverse(int N, vector<int> path) {
        for (auto &v : path) v = N - v;
        reverse(path.begin(), path.end());
        return path;
    }

    // absorb the differences in slide-access interfaces
    template<class OPT, class STATE, class ADD, class DEL, class GETCOST>
    vector<pair<VAL, int>> inner_slide_solve(
        OPT &opt, int N, const STATE &ini, const ADD &add, const DEL &del, const GETCOST &get
    ) {
        if constexpr (requires {opt.solve(N, ini, add, del, get);}) {
            return opt.solve(N, ini, add, del, get);  // simple LARSCH
        } else {
            STATE st = ini;
            auto add2 = [&](int i) { add(st, i); };
            auto del2 = [&](int i) { del(st, i); };
            auto get2 = [&]() -> VAL { return get(st); };
            if constexpr (requires {opt.solve(N, add2, del2, get2);}) {
                return opt.solve(N, add2, del2, get2);
            } else {
                static_assert(sizeof(OPT) == 0, "The solver does not support slide access.");
            }
        }
    }
};
