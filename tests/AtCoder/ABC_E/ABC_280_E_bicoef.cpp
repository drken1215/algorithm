#define PROBLEM "https://atcoder.jp/contests/abc280/tasks/abc280_e"

#include <bits/stdc++.h>
using namespace std;

#include "bicoef.hpp"

int main() {
    using mint = Fp<>;
    int N, P;
    cin >> N >> P;
    BiCoef<mint> bc(N + 1);
    mint res = 0, p = mint(P) / 100, q = mint(1) - p;
    for (int k = 0; k <= N; ++k) {
        // CASE 1
        if (N-k*2 >= 0) {
            mint prob = bc.com(N-k, k) * p.pow(k) * q.pow(N-k*2);
            res += prob * (N-k);
        }

        // CAE 2
        if (N-k*2-1 >= 0) {
            mint prob = bc.com(N-k-1, k) * p.pow(k+1) * q.pow(N-k*2-1);
            res += prob * (N-k);
        }
    }
    cout << res << endl;
}