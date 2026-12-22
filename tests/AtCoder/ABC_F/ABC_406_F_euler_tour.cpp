#define PROBLEM "https://atcoder.jp/contests/abc406/tasks/abc406_f"

#include <bits/stdc++.h>
using namespace std;

#include "tree.hpp"
#include "bit.hpp"

int main() {
    int N, Q, u, v;
    cin >> N;
    Graph G(N);
    vector<pair<int,int>> edges(N-1);
    for (int i = 0; i < N-1; i++) {
        cin >> u >> v, u--, v--;
        edges[i] = {u, v};
        G.add_bidirected_edge(u, v);
    }
    Tree tr(G);
    cin >> Q;
    long long all = 0;
    BIT<long long> bit(tr.tour.size() + 1);
    for (int qid = 0; qid < Q; qid++) {
        long long type, v, x, y;
        cin >> type;
        if (type == 1) {
            cin >> v >> x, v--;
            bit.add(tr.vs(v), x);
            all += x;
        } else if (type == 2) {
            cin >> y, y--;
            int u = edges[y].first, v = edges[y].second;
            if (tr.depth[u] > tr.depth[v]) swap(u, v);

            long long uv_size = tr.get_size(u, v), vu_size = tr.get_size(v, u);
            long long uv_sum = bit.sum(tr.vs(v), tr.vt(v)+1);  // +1 is necessary!
            long long vu_sum = all - uv_sum;
            long long uv = uv_size + uv_sum, vu = vu_size + vu_sum;
            long long res = abs(uv - vu);
            cout << res << '\n';
        } 
    }
}
