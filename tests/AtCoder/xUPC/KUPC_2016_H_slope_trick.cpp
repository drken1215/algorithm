#define PROBLEM "https://atcoder.jp/contests/kupc2016/tasks/kupc2016_h"

#include <bits/stdc++.h>
using namespace std;

#include "slope_trick.hpp"

// KUPC 2016 H - 壁壁壁壁壁壁壁
/*
    dp[x] := その時点で、はみ出し枚数が x のときのコストの最小値 (最後のはみ出しを含む)
    nex[x] = min_{x - (A[i] - B[i]) <= y} (dp[y]) + |x|
*/
int main() {
    long long N;
    cin >> N;
    vector<long long> A(N), B(N);
    for (int i = 0; i < N; i++) cin >> A[i];
    for (int i = 0; i < N; i++) cin >> B[i];
    SlopeTrick<long long> dp;
    for (int i = 0; i < N * 2; i++) dp.add_abs(0);
    for (int i = 0; i < N; i++) {
        dp.slide(-dp.INF, A[i]-B[i]);
        dp.add_abs(0);
    }
    long long res = dp.eval(0);
    cout << res << endl;
}
