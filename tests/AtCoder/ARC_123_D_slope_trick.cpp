#define PROBLEM "https://atcoder.jp/contests/arc123/tasks/arc123_d"

#include <bits/stdc++.h>
using namespace std;

#include "slope_trick.hpp"

// AtCoder ARC 123 D - Inc, Dec - Decomposition
/*
    dp[x] := 最初の i 項目までについて、正数列 B の末項が x である場合の操作回数の最小値
        y = B[i-1], x = B[i] を満たす条件は
        ・y <= x
        ・A[i-1] - y >= A[i] - x 　⇔  y <= x - (A[i] - A[i-1])
    nex[x] = min_{y <= x - max(0, A[i]-A[i-1])} dp[y] + |x| + |x - A[i]|
*/
int main() {
    long long N;
    cin >> N;
    vector<long long> A(N);
    for (int i = 0; i < N; i++) cin >> A[i];
    SlopeTrick<long long> dp;
    dp.add_abs(0), dp.add_abs(A[0]);
    for (int i = 1; i < N; i++) {
        dp.slide(max(0LL, A[i]-A[i-1]), dp.INF);
        dp.add_abs(0), dp.add_abs(A[i]);
    }
    auto res = dp.get_min();
    cout << res << endl;
}
