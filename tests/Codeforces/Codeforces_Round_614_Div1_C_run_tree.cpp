#define PROBLEM "https://codeforces.com/contest/1292/problem/C"

#include <bits/stdc++.h>
using namespace std;

#include "tree.hpp"

// Codeforces Round #614 (Div. 1) C. Xenon's Attack on the Gangs
int main() {
    int N;
    scanf("%d", &N);
    Graph G(N);
    for (int i = 0; i < N-1; ++i) {
        int u, v;
        scanf("%d %d", &u, &v);
        --u, --v;
        G.add_bidirected_edge(u, v);
    }
    
    // Run Tree
    Tree tr(G);
    vector<vector<long long>> dp(N, vector<long long>(N, -1));
    
    // メモ化再帰
    auto rec = [&](auto self, int u, int v) -> long long {
        if (dp[u][v] != -1) return dp[u][v];
        if (dp[v][u] != -1) return dp[v][u];
        if (u == v) return 0;

        long long res = 0;
        int up = tr.get_parent(u, v), vp = tr.get_parent(v, u);
        res = max(res, self(self, up, v));
        res = max(res, self(self, vp, u));
        res += tr.get_size(up, u) * tr.get_size(vp, v);
        return dp[u][v] = dp[v][u] = res;
    };
    
    // 集計
    long long res = 0;
    for (int i = 0; i < N; ++i) for (int j = i+1; j < N; ++j) {
        res = max(res, rec(rec, i, j));
    }
    cout << res << endl;
}
