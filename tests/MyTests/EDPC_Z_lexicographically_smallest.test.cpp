#define PROBLEM "https://judge.yosupo.jp/problem/aplusb"

/*
    EDPC Z - Frog 3 について、コストを最小化する経路のうち、辞書順最小のものを求める
*/
#include <bits/stdc++.h>
#include <cassert>
using namespace std;

#include "stl_container_stream.hpp"
#include "xorshift.hpp"
#include "convex_hull_trick_all.hpp"
#include "monge_all.hpp"


// Monotone Convex Hull Trick による解法
vector<int> solve_by_monotone_cht(int N, long long C, const vector<long long> &H) {
    // dp[i]: 頂点 i から終点までの最短距離
    vector<long long> dp(N);

    // nxt[i]: 辞書順最小の最短路における次頂点
    vector<int> nxt(N, -1);

    // 最大 ID を優先
    MonotoneConvexHullTrick<long long, long long, false> cht;
    for (int i = N - 1; i >= 0; --i) {
        if (i == N - 1) {
            dp[i] = 0;
        } else {
            auto [val, id] = cht.query_monotone(-H[i]);
            dp[i] = val + H[i] * H[i] + C;
            nxt[i] = N - 1 - id;  // 挿入時の ID を元の頂点番号に変換
        }
        cht.insert(H[i] * 2, dp[i] + H[i] * H[i]);
    }
    vector<int> path;
    for (int v = 0; v != -1; v = nxt[v]) path.push_back(v);
    return path;
}

// Monotone Minima による解法
vector<int> solve_by_monotone_minima(int N, long long C, const vector<long long> &H) {
    // 辺の向きと頂点番号を反転
    auto func = [&](int i, int j) -> long long {
        return (H[j] - H[i]) * (H[j] - H[i]) + C;
    };
    auto g = [&](int i, int j) -> long long {
        return func(N - 1 - j, N - 1 - i);
    };

    // 反転後の頂点番号について最大 ID を優先
    DDMonotoneMinima<long long, false> solver;
    solver.solve(N - 1, g);

    // 反転後の DAG における最短路を復元
    auto path = solver.reconstruct();

    // 元の頂点番号・経路順序に戻す
    for (auto &v : path) v = N - 1 - v;
    reverse(path.begin(), path.end());
    return path;
}

// SMAWK による解法
vector<int> solve_by_smawk(int N, long long C, const vector<long long> &H) {
    // 辺の向きと頂点番号を反転
    auto func = [&](int i, int j) -> long long {
        return (H[j] - H[i]) * (H[j] - H[i]) + C;
    };
    auto g = [&](int i, int j) -> long long {
        return func(N - 1 - j, N - 1 - i);
    };

    // 反転後の頂点番号について最大 ID を優先
    DDSMAWK<long long, false> solver;
    solver.solve(N - 1, g);

    // 反転後の DAG における最短路を復元
    auto path = solver.reconstruct();

    // 元の頂点番号・経路順序に戻す
    for (auto &v : path) v = N - 1 - v;
    reverse(path.begin(), path.end());
    return path;
}

// noshi's simple LARSCH 法による解法
vector<int> solve_by_simple_larsch(int N, long long C, const vector<long long> &H) {
    // 辺の向きと頂点番号を反転
    auto func = [&](int i, int j) -> long long {
        return (H[j] - H[i]) * (H[j] - H[i]) + C;
    };
    auto g = [&](int i, int j) -> long long {
        return func(N - 1 - j, N - 1 - i);
    };

    // 反転後の頂点番号について最大 ID を優先
    SimpleLARSCH<long long, false> solver;
    solver.solve(N - 1, g);

    // 反転後の DAG における最短路を復元
    auto path = solver.reconstruct();

    // 元の頂点番号・経路順序に戻す
    for (auto &v : path) v = N - 1 - v;
    reverse(path.begin(), path.end());
    return path;
}

// LARSCH 法による解法
vector<int> solve_by_larsch(int N, long long C, const vector<long long> &H) {
    // 辺の向きと頂点番号を反転
    auto func = [&](int i, int j) -> long long {
        return (H[j] - H[i]) * (H[j] - H[i]) + C;
    };
    auto g = [&](int i, int j) -> long long {
        return func(N - 1 - j, N - 1 - i);
    };

    // 反転後の頂点番号について最大 ID を優先
    LARSCH<long long, false> solver;
    solver.solve(N - 1, g);

    // 反転後の DAG における最短路を復元
    auto path = solver.reconstruct();

    // 元の頂点番号・経路順序に戻す
    for (auto &v : path) v = N - 1 - v;
    reverse(path.begin(), path.end());
    return path;
}

// ラッパーのテスト
vector<int> solve_by_wrapper(int N, long long C, const vector<long long> &H) {
    auto func = [&](int i, int j) -> long long {
        return (H[j] - H[i]) * (H[j] - H[i]) + C;
    };
    MongeShortestPath<long long, SimpleLARSCH> opt;
    auto path = opt.find_lex_opt_path(N - 1, func);
    return path;
}

// 単体テスト
void my_test() {
    vector<long long> input({1, 3, 4, 5, 10, 11, 12, 13});
    vector<int> correct({0, 1, 3, 4, 7});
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
        cerr << iter << ": " << res_monotone_cht.size() << endl;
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
