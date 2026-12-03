#define PROBLEM "https://atcoder.jp/contests/abc280/tasks/abc280_e"

#include <bits/stdc++.h>
using namespace std;

#include "modint.hpp"

int main() {
    using mint = Fp<>;
    int N, P;
    cin >> N >> P;
    vector<mint> dp(N + 1, 0);
    for (int i = 1; i <= N; i++) {
        mint p = mint(P) / 100, q = mint(1) - p;
        dp[i] += (dp[i-1] + 1) * q;
        dp[i] += (dp[max(i-2, 0)] + 1) * p;
    }
    cout << dp[N] << endl;
}