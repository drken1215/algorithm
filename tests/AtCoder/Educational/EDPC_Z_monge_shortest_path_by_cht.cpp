#define PROBLEM "https://atcoder.jp/contests/dp/tasks/dp_z"

#include <bits/stdc++.h>
using namespace std;

#include "monge_shortest_path_by_cht.hpp"

// AtCoder EDPC Z - Frog 3
/*
    H は単調増加数列
    chmin(dp[j], dp[i] + (H[j] - H[i])^2 + C)
    i -> j のコスト：(H[j] - H[i])^2 ...... 差の凸関数は Monge
    スタート: 0, ゴール: N-1
*/
int main() {
    long long N, C;
    cin >> N >> C;
    vector<long long> H(N);
    for (long long i = 0; i < N; i++) cin >> H[i];
    auto func = [&](int i, int j) -> long long {
        return (H[j] - H[i]) * (H[j] - H[i]) + C;
    };
    MongeShortestPathByCHT<long long> opt;
    auto res = opt.solve(N-1, func);
    cout << res[N-1].first << endl;
}
