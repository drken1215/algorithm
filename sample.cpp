#define PROBLEM "https://judge.yosupo.jp/problem/aplusb"

/*
    EDPC Z - Frog 3 について、コストを最小化する経路のうち、辺数が最小値と最大値を求める
*/
#include <bits/stdc++.h>
using namespace std;

#include "stl_container_stream.hpp"
#include "xorshift.hpp"
#include "convex_hull_trick_all.hpp"
#include "monge_all.hpp"


// Monotone Convex Hull Trick による解法 (ここでは、後ろから解いてみる)
pair<int,int> solve_by_monotone_cht(int N, long long C, const vector<long long> &H) {
    // dp[i]: 頂点 i から終点までの最短距離
    vector<long long> dp1(N), dp2(N);
    vector<int> cmp1(N, 0), cmp2(N, 0);

    // それぞれ最小 ID (辺数最小になる)・最大 ID (辺数最大になる) を優先する CHT
    MonotoneConvexHullTrick<long long, long long, true> cht1;  // 最小 ID
    MonotoneConvexHullTrick<long long, long long, false> cht2;  // 最大 ID
    for (int i = N - 1; i >= 0; --i) {
        if (i == N - 1) {
            dp1[i] = dp2[i] = 0;
        } else {
            auto [val1, id1] = cht1.query_monotone(-H[i]);
            auto [val2, id2] = cht2.query_monotone(-H[i]);
            dp1[i] = val1 + H[i] * H[i] + C, dp2[i] = val2 + H[i] * H[i] + C;
            cmp1[i] = cmp1[N-1-id1] + 1, cmp2[i] = cmp2[N-1-id2] + 1;
        }
        cht1.insert(H[i] * 2, dp1[i] + H[i] * H[i]);
        cht2.insert(H[i] * 2, dp2[i] + H[i] * H[i]);
    }
    return {cmp1[0], cmp2[0]};  // {辺数最小値, 辺数最大値}
}

// Monotone Minima による解法 (前から解く)
pair<int,int> solve_by_monotone_minima(int N, long long C, const vector<long long> &H) {
    auto func = [&](int i, int j) -> long long {
        return (H[j] - H[i]) * (H[j] - H[i]) + C;
    };

    // それぞれ最小 ID (辺数最小になる)・最大 ID (辺数最大になる) を優先するソルバー
    DDMonotoneMinima<long long, true> opt1;
    DDMonotoneMinima<long long, false> opt2;
    opt1.solve(N - 1, func);
    opt2.solve(N - 1, func);
    return {opt1.cnt[N-1], opt2.cnt[N-1]};  // {辺数最小値, 辺数最大値}
}

// SMAWK による解法 (前から解く)
pair<int,int> solve_by_smawk(int N, long long C, const vector<long long> &H) {
    auto func = [&](int i, int j) -> long long {
        return (H[j] - H[i]) * (H[j] - H[i]) + C;
    };

    // それぞれ最小 ID (辺数最小になる)・最大 ID (辺数最大になる) を優先するソルバー
    DDSMAWK<long long, true> opt1;
    DDSMAWK<long long, false> opt2;
    opt1.solve(N - 1, func);
    opt2.solve(N - 1, func);
    return {opt1.cnt[N-1], opt2.cnt[N-1]};  // {辺数最小値, 辺数最大値}
}

// noshi's simple LARSCH 法による解法 (前から解く)
pair<int,int> solve_by_simple_larsch(int N, long long C, const vector<long long> &H) {
    auto func = [&](int i, int j) -> long long {
        return (H[j] - H[i]) * (H[j] - H[i]) + C;
    };

    // それぞれ最小 ID (辺数最小になる)・最大 ID (辺数最大になる) を優先するソルバー
    SimpleLARSCH<long long, true> opt1;
    SimpleLARSCH<long long, false> opt2;
    opt1.solve(N - 1, func);
    opt2.solve(N - 1, func);
    return {opt1.cnt[N-1], opt2.cnt[N-1]};  // {辺数最小値, 辺数最大値}
}

// LARSCH 法による解法 (前から解く)
pair<int,int> solve_by_larsch(int N, long long C, const vector<long long> &H) {
    auto func = [&](int i, int j) -> long long {
        return (H[j] - H[i]) * (H[j] - H[i]) + C;
    };

    // それぞれ最小 ID (辺数最小になる)・最大 ID (辺数最大になる) を優先するソルバー
    SimpleLARSCH<long long, true> opt1;
    SimpleLARSCH<long long, false> opt2;
    opt1.solve(N - 1, func);
    opt2.solve(N - 1, func);
    return {opt1.cnt[N-1], opt2.cnt[N-1]};  // {辺数最小値, 辺数最大値}
}

// ラッパーのテスト
pair<int,int> solve_by_wrapper(int N, long long C, const vector<long long> &H) {
    auto func = [&](int i, int j) -> long long {
        return (H[j] - H[i]) * (H[j] - H[i]) + C;
    };
    MongeShortestPath<long long, SimpleLARSCH> opt;
    auto [mincost1, mincnt] = opt.find_opt_num(N - 1, func);
    auto [mincost2, maxcnt] = opt.find_opt_num(N - 1, func, false);
    return {mincnt, maxcnt};
}

// 単体テスト
void my_test() {
    vector<long long> input({1, 3, 4, 5, 10, 11, 12, 13});
    pair<int, int> correct{4, 4};
    assert(solve_by_monotone_cht(8, 5, input) == correct);
    assert(solve_by_monotone_minima(8, 5, input) == correct);
    assert(solve_by_smawk(8, 5, input) == correct);
    assert(solve_by_simple_larsch(8, 5, input) == correct);
    assert(solve_by_larsch(8, 5, input) == correct);
    assert(solve_by_wrapper(8, 5, input) == correct);

    xorshift rng;
    for (int iter = 0; iter < 50; iter++) {
        int N = rng.rand_int(5, 20001);
        long long C = rng.rand_ll(1, 101);
        vector<long long> H(N);
        set<long long> already;
        for (int i = 0; i < N; i++) {
            do {
                H[i] = rng.rand_int(1, 1000001);
            } while (already.count(H[i]));
            already.insert(H[i]);
        }
        sort(H.begin(), H.end());

        auto res_monotone_cht = solve_by_monotone_cht(N, C, H);
        auto res_monotone_minima = solve_by_monotone_minima(N, C, H);
        auto res_smawk = solve_by_smawk(N, C, H);
        auto res_simple_larsch = solve_by_simple_larsch(N, C, H);
        auto res_larsch = solve_by_larsch(N, C, H);
        auto res_wrapper = solve_by_wrapper(N, C, H);
        cerr << iter << ": " << res_monotone_cht << endl;
        assert(res_monotone_minima == res_monotone_cht);
        assert(res_smawk == res_monotone_cht);
        assert(res_simple_larsch == res_monotone_cht);
        assert(res_larsch == res_monotone_cht);
        assert(res_wrapper == res_monotone_cht);
    }
}

void librarychecker() {
    int A, B;
    cin >> A >> B;
    cout << A + B << endl;
}

int main() {
    my_test();
    librarychecker();
}
