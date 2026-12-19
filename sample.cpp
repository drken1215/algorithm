#define PROBLEM "https://judge.yosupo.jp/problem/aplusb"

#include <bits/stdc++.h>
using namespace std;

#include "template.hpp"

void solve() {
    ll N, H;
    cin >> N >> H;
    vll W(N); cin >> W;
    H -= N + 1;

    if (H < 0) { cout << -1 << endl; return; }
    priority_queue<pll> que;
    REP(i, N) que.push(pll(W[i]/2, 1));
    ll res = accum(W);
    REP(iter, min(H, N * 2)) {
        auto [val, num] = que.top(); que.pop();
        res -= val;
        if (num == 1) que.push(pll(val/2, 2));
    }
    cout << res << endl;
}

int main() {
    int T;
    cin >> T;
    while (T--) solve();
}