#define PROBLEM "https://yukicoder.me/problems/no/2078"

#include <bits/stdc++.h>
using namespace std;

#include "monge_shortest_path_by_cht.hpp"

/*
    dp[j] = min_{j < i} (dp[i] + func(i, j))
    func(i, j) = (j - i)^2 + X
*/
void solve() {
    long long X, A;
    cin >> X >> A;
    auto func = [&](long long i, long long j) -> long long { return (j - i) * (j - i) + X; };
    MongeShortestPathByCHT<long long> opt;
    auto res = opt.solve(A, func);
    cout << res.back().first << endl;
}

int main() {
    int T;
    cin >> T;
    while (T--) solve();
}
