#define PROBLEM "https://atcoder.jp/contests/abc489/tasks/abc489_e"

#include <bits/stdc++.h>
using namespace std;

#include "bit_on_wavelet_matrix.hpp"

int main() {
    // Wavelet Matrix に 2 次平面上の各点を登録
    long long N, M, res = 0;
    cin >> N >> M;
    vector<int> S(N), T(N);
    BITonWaveletMatrix<int, long long> wm;
    for (int i = 0; i < N; i++) {
        cin >> S[i] >> T[i], T[i] += S[i];
        wm.add_point(S[i], T[i]);
    }
    wm.build();

    // 各点の重みを 1 としておく
    for (int i = 0; i < N; i++) wm.add(S[i], T[i], 1);

    // 集計
    for (int i = 0; i < N; i++) {
        // S[i] <= S[j] <= T[i] かつ S[i]+M <= T[j] を満たす j の個数を加算
        res += wm.sum(S[i], T[i]+1, S[i]+M, M*2);
    }
    cout << res << endl;
}
