#define PROBLEM "https://atcoder.jp/contests/awc0100/tasks/awc0100_n"

#include <bits/stdc++.h>
using namespace std;

#include "slope_trick.hpp"

// AtCoder AWC 0100 N - 株価の補正
/*
    nex[x] = min_{y <= x-1} dp[y] + |x - H[i]|
*/
int main() {
    long long N;
    cin >> N;
    vector<long long> H(N);
    for (int i = 0; i < N; i++) cin >> H[i];

    SlopeTrick<long long> st;
    for (int i = 0; i < N; i++) {
        st.slide(1, st.INF);
        st.add_abs(H[i]);
    }
    cout << st.get_min() << endl;
}
