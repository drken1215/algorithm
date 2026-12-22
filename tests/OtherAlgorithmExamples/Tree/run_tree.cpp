//
// 木を走査して、さまざまな情報を求める
//
// verified:
//   CodeQUEEN 決勝 C - Path Intersection
//     https://atcoder.jp/contests/codequeen2023-final-open/tasks/codequeen2023_final_c
//
//   ABC 406 F - Compare Tree Weights (for Euler Tour)
//     https://atcoder.jp/contests/abc406/tasks/abc406_f
//


#include <bits/stdc++.h>
using namespace std;



//------------------------------//
// Examples
//------------------------------//




// CodeQUEEN 決勝 C - Path Intersection
void CodeQUEEN_D() {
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
    
    RunTree rt(G, S);
    for (int v = 0; v < N; ++v) {
        int lca = rt.get_lca(v, T);
        cout << rt.get_dist(lca, v) + 1 << endl;
    }
}


// ABC 406 F - Compare Tree Weights
template <class Abel> struct BIT {
    Abel UNITY_SUM = 0;
    vector<Abel> dat;
    
    // [0, n)
    BIT(int n, Abel unity = 0) : UNITY_SUM(unity), dat(n, unity) { }
    void init(int n) {
        dat.assign(n, UNITY_SUM);
    }
    
    // a is 0-indexed
    inline void add(int a, Abel x) {
        for (int i = a; i < (int)dat.size(); i |= i + 1)
            dat[i] = dat[i] + x;
    }
    
    // [0, a), a is 0-indexed
    inline Abel sum(int a) {
        Abel res = UNITY_SUM;
        for (int i = a - 1; i >= 0; i = (i & (i + 1)) - 1)
            res = res + dat[i];
        return res;
    }
    
    // [a, b), a and b are 0-indexed
    inline Abel sum(int a, int b) {
        return sum(b) - sum(a);
    }
    
    // debug
    void print() {
        for (int i = 0; i < (int)dat.size(); ++i)
            cout << sum(i, i + 1) << ",";
        cout << endl;
    }
};
void ABC_406_F() {
    int N, Q, u, v;
    cin >> N;
    Graph G(N);
    vector<pair<int,int>> edges(N-1);
    for (int i = 0; i < N-1; i++) {
        cin >> u >> v, u--, v--;
        edges[i] = {u, v};
        G.add_bidirected_edge(u, v);
    }
    RunTree rt(G);
    cin >> Q;
    long long all = 0;
    BIT<long long> bit(rt.tour.size() + 1);
    for (int qid = 0; qid < Q; qid++) {
        long long type, v, x, y;
        cin >> type;
        if (type == 1) {
            cin >> v >> x, v--;
            bit.add(rt.vs(v), x);
            all += x;
        } else if (type == 2) {
            cin >> y, y--;
            int u = edges[y].first, v = edges[y].second;
            if (rt.depth[u] > rt.depth[v]) swap(u, v);

            long long uv_size = rt.get_size(u, v), vu_size = rt.get_size(v, u);
            long long uv_sum = bit.sum(rt.vs(v), rt.vt(v)+1);  // +1 is necessary!
            long long vu_sum = all - uv_sum;
            long long uv = uv_size + uv_sum, vu = vu_size + vu_sum;
            long long res = abs(uv - vu);
            cout << res << '\n';
        } 
    }
}


int main() {
    Codeforces_614_C();
    //CodeQUEEN_D();
    //ABC_406_F();
}