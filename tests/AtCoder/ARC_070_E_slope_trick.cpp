#define PROBLEM "https://atcoder.jp/contests/arc070/tasks/arc070_c"

#include <bits/stdc++.h>
using namespace std;

#include "slope_trick.hpp"

// AtCoder ARC 070 E - NarrowRectangle
/*
    nex[x] = min_{x-(R[i-1]-L[i-1]) <= y <= x+(R[i]-L[i])} (dp[y]) + |x - L[i]|
*/
int main() {
    long long N;
    cin >> N;
    vector<long long> L(N), R(N);
    for (int i = 0; i < N; i++) cin >> L[i] >> R[i];
    SlopeTrick<long long> dp;
    dp.add_abs(L[0]);
    for (int i = 1; i < N; i++) {
        dp.slide(-(R[i]-L[i]), R[i-1]-L[i-1]);
        dp.add_abs(L[i]);
    }
    cout << dp.get_min() << endl;
}
