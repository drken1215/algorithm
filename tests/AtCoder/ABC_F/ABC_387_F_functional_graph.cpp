#define PROBLEM "https://atcoder.jp/contests/abc387/tasks/abc387_f"

#include <bits/stdc++.h>
using namespace std;

#include "functional_graph.hpp"
#include "modint.hpp"

int main() {
    using mint = Fp<>;
    int N, M;
    cin >> N >> M;
    vector<long long> A(N);
    Graph<long long> G(N);
    for (int i = 0; i < N; i++) {
        cin >> A[i], A[i]--;
        G.add_edge(i, A[i]);
    }
    FunctionalGraph fg(G);

    vector dp(N, vector(M, mint(0))), sdp(N, vector(M+1, mint(0)));
    auto rec = [&](auto &&rec, int v) -> void {    
        for (auto e : fg.childs[v]) rec(rec, e.to);
        for (long long val = 0; val < M; val++) {
            dp[v][val] = 1;
            for (auto e : fg.childs[v]) dp[v][val] *= sdp[e.to][val+1];
            sdp[v][val+1] = sdp[v][val] + dp[v][val];
        }
    };
    mint res = 1;
    for (auto rts : fg.roots) {
        mint sub = 0;
        for (auto r : rts) rec(rec, r);
        for (long long val = 0; val < M; val++) {
            mint tmp = 1;
            for (auto r : rts) tmp *= dp[r][val];
            sub += tmp;
        }
        res *= sub;
    }
    cout << res << endl;
}
