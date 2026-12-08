#define PROBLEM "https://codeforces.com/contest/319/problem/C"

#include <bits/stdc++.h>
using namespace std;

#include "monge_shortest_path_by_cht.hpp"

// Codeforces Round 189 (Div. 1) C. Kalila and Dimna in the Logging Industry
/*
    A: 単調増加, B: 単調減少, ともに長さ N
    i -> j のコストが、B[i] × A[j] で与えられる ..... 単調増加 × 単調減少は Monge
    スタート: 0, ゴール: N-1
*/
int main() {
    long long N;
    cin >> N;
    vector<long long> A(N), B(N);
    for (int i = 0; i < N; i++) cin >> A[i];
    for (int i = 0; i < N; i++) cin >> B[i];
    auto func = [&](int i, int j) -> long long {
        return B[i] * A[j];
    };
    MongeShortestPathByCHT<long long> opt;
    auto res = opt.solve(N-1, func);
    cout << res[N-1].first << endl;
}
