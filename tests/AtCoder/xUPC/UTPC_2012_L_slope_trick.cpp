#define PROBLEM "https://atcoder.jp/contests/utpc2012/tasks/utpc2012_12"

#include <bits/stdc++.h>
using namespace std;

#include "slope_trick.hpp"

// UTPC 2012 L - じょうしょうツリー
/*
    深さを足しておくことで、条件を x[p] >= x[c] と表せる状態にしておく

    dp_v[x] = Σ_{c}(min_{y <= x}(dp_c[y])) + |x - A[v]|
*/
int main() {
    int N;
    cin >> N;
    vector<vector<int>> tree(N);
    vector<long long> P(N, -1), A(N);
    cin >> A[0];
    for (int i = 1; i < N; i++) {
        cin >> P[i] >> A[i], P[i]--;
        tree[P[i]].emplace_back(i);
    }
    vector<SlopeTrick<long long>> dp(N);
    auto rec = [&](auto &&rec, int v, int depth = 0) -> void {
        A[v] += depth;
        for (auto c : tree[v]) {
            rec(rec, c, depth + 1);
            dp[c].clear_right();
            dp[v].add(dp[c]);
        }
        dp[v].add_abs(A[v]);
    };
    rec(rec, 0);
    cout << dp[0].get_min() << endl;
}
