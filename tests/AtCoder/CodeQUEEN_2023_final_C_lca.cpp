#define PROBLEM "https://atcoder.jp/contests/codequeen2023-final-open/tasks/codequeen2023_final_c"

#include <bits/stdc++.h>
using namespace std;

#include "tree.hpp"

// CodeQUEEN 決勝 C - Path Intersection
int main() {
    int N, S, T;
    cin >> N >> S >> T;
    --S, --T;
    Graph G(N);
    for (int i = 0; i < N-1; ++i) {
        int u, v;
        cin >> u >> v;
        --u, --v;
        G.add_bidirected_edge(u, v);
    }
    
    Tree rt(G, S);
    for (int v = 0; v < N; ++v) {
        int lca = rt.get_lca(v, T);
        cout << rt.get_dist(lca, v) + 1 << endl;
    }
}
