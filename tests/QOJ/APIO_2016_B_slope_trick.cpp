#define PROBLEM "https://qoj.ac/contest/259/problem/3"

#include <bits/stdc++.h>
using namespace std;

#include "slope_trick.hpp"

// APIO 2016 Republic of Korea B - Fireworks
/*
    dp[v][x] := 頂点 v を根とする根付き木について、そこから上に飛び出ている分も含めて長さを x にする最小コスト

    dp[p][x+y] = min_{x, y>=0}(sum_{c}(dp[c][x])) + |y-L|) <- min-plus convolution
*/
int main() {
    int N, M;
    cin >> N >> M;
    vector<pair<int, long long>> P(N + M, {-1, 0});
    vector<vector<int>> tree(N + M);
    for (int i = 1; i < N + M; i++) {
        cin >> P[i].first >> P[i].second, P[i].first--;
        tree[P[i].first].emplace_back(i);
    }
    vector<SlopeTrick<long long>> dp(N + M);
    auto rec = [&](auto &&rec, int v) -> void {
        for (auto c : tree[v]) rec(rec, c), dp[v].add(dp[c]);
        if (tree[v].empty()) dp[v].add_abs(P[v].second);
        else if (v > 0) dp[v].min_plus_convolution_abs(P[v].second);
    };
    rec(rec, 0);
    cout << dp[0].get_min() << endl;
}
