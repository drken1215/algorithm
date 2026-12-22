#line 1 "sample.cpp"
#include <bits/stdc++.h>
using namespace std;

#line 3 "https://drken1215.github.io/algorithm/Tree/tree.hpp.html"
#include <cassert>
using namespace std;

#line 3 "https://drken1215.github.io/algorithm/Graph/graph.hpp.html"
#include <cassert>
using namespace std;

// Edge Class
template<class VAL = long long> struct Edge {
    using value_type = VAL;

    // inner values
    int from, to;
    VAL val;

    // constructors
    Edge() : from(-1), to(-1) { }
    Edge(int f, int t, VAL v = 1) : from(f), to(t), val(v) {}
    Edge(const Edge&) = default;
    Edge& operator = (const Edge&) = default;

    // getters
    VAL get_val() const { return val; }
    VAL get_cost() const { return val; }
    VAL get_weight() const { return val; }

    // output
    friend ostream& operator << (ostream& s, const Edge& e) {
        return s << e.from << "->" << e.to << "(" << e.val << ")";
    }
};

// graph class
template<class VAL = long long> struct Graph {
    using value_type = VAL;
    using edge_type = Edge<VAL>;

    // inner values
    int V;
    bool record_edge_index = false;
    vector<vector<Edge<VAL>>> list;
    vector<unordered_map<int, int>> id;  // id[v][w] := the index of node w in G[v]

    // constructors
    Graph(int n = 0, bool rei = false) {
        init(n, rei);
    }
    void init(int n = 0, bool rei = false) {
        V = n;
        record_edge_index = rei;
        list.assign(n, vector<Edge<VAL>>());
        if (record_edge_index) id.assign(n, unordered_map<int, int>());
    }
    Graph(const Graph&) = default;
    Graph& operator = (const Graph&) = default;
    void resize(int n) { 
        V = n;
        list.resize(n);
    }
    void assign(int n) {
        V = n;
        list.assign(n, vector<Edge<VAL>>());
    }
    void clear() {
        V = 0;
        list.clear();
    }
    void clear(int v) {
        assert(v >= 0 && v < (int)list.size());
        list[v].clear();
    }

    // getters
    vector<Edge<VAL>> &operator [] (int i) { return list[i]; }
    const vector<Edge<VAL>> &operator [] (int i) const { return list[i]; }
    size_t size() const { return list.size(); }
    Edge<VAL> &get_edge(int u, int v) {
        assert(record_edge_index);
        assert(u >= 0 && u < (int)list.size() && v >= 0 && v < (int)list.size());
        assert(id[u].count(v) && id[u][v] >= 0 && id[u][v] < (int)list[u].size());
        return list[u][id[u][v]];
    }
    const Edge<VAL> &get_edge(int u, int v) const {
        assert(record_edge_index);
        assert(u >= 0 && u < (int)list.size() && v >= 0 && v < (int)list.size());
        assert(id[u].count(v) && id[u].at(v) >= 0 && id[u].at(v) < (int)list[u].size());
        return list[u][id[u].at(v)];
    }

    // add edge
    void add_edge(int from, int to, VAL val = 1) {
        assert(0 <= from && from < (int)list.size() && 0 <= to && to < (int)list.size());
        if (record_edge_index) id[from][to] = (int)list[from].size(); 
        list[from].push_back(Edge(from, to, val));
    }
    void add_bidirected_edge(int from, int to, VAL val = 1) {
        assert(0 <= from && from < (int)list.size() && 0 <= to && to < (int)list.size());
        if (record_edge_index) id[from][to] = (int)list[from].size();
        list[from].push_back(Edge(from, to, val));
        if (from != to) {
            if (record_edge_index) id[to][from] = (int)list[to].size(); 
            list[to].push_back(Edge(to, from, val));
        }
    }

    // input (only tree-case)
    friend istream& operator >> (istream &is, Graph &G) {
        for (int i = 0; i < G.V - 1; i++) {
            int u, v;
            is >> u >> v, u--, v--;
            G.add_bidirected_edge(u, v);
        }
        return is;
    }

    // output
    friend ostream &operator << (ostream &os, const Graph &G) {
        os << endl;
        for (int i = 0; i < (int)G.size(); ++i) {
            os << i << " -> ";
            for (int j = 0; j < (int)G[i].size(); j++) {
                if (j) os << ", ";
                os << G[i][j].to << "(" << G[i][j].val << ")";
            }
            os << endl;
        }
        return os;
    }
};
#line 7 "https://drken1215.github.io/algorithm/Tree/tree.hpp.html"

// Run Tree (including Euler Tour)
template<class GRAPH> struct Tree {
    using VAL = typename GRAPH::value_type;
    using EDGE = typename GRAPH::edge_type;

    // id[v][w] := the index of node w in G[v]
    vector<unordered_map<int, int>> id;

    // siz[v][i] := the size of subtree of G[v][i] with parent v
    vector<vector<long long>> siz;
    
    // for finding lca
    int root;
    vector<vector<int>> parent;
    vector<int> depth;

    // Euler tour
    vector<int> tour; // the node-number of i-th element of Euler-tour
    vector<int> v_s_id, v_t_id; // the index of Euler-tour of node v
    vector<int> e_id; // the index of edge e (v*2 + (0: root to leaf, 1: leaf to root))

    // constructor
    Tree() {}
    Tree(const GRAPH &G, int root = 0) : root(root) {
        init(G, root);
    }
    
    // init
    void init(const GRAPH &G, int root = 0) {
        int N = (int)G.size();
        id.assign(N, unordered_map<int,int>()), siz.assign(N, vector<long long>());
        for (int v = 0; v < N; v++) siz[v].assign((int)G[v].size(), 0);
        int h = 1, ord = 0;
        while ((1<<h) < N) h++;
        parent.assign(h, vector<int>(N, -1)), depth.resize(N);
        tour.resize(N*2-1), v_s_id.resize(N), v_t_id.resize(N), e_id.resize(N*2);
        rec(G, root, -1, 0, ord);
        for (int i = 0; i+1 < (int)parent.size(); ++i) {
            for (int v = 0; v < N; v++)
                if (parent[i][v] != -1)
                    parent[i+1][v] = parent[i][parent[i][v]];
        }
    }

    // get_size(u, v) := the size of subtree v with parent u
    long long get_size(int u, int v) {
        return siz[u][id[u][v]];
    }

    // get first / last id of node v in Euler tour
    int vs(int v) { return v_s_id[v]; }
    int vt(int v) { return v_t_id[v]; }
    int get_v(int id) { return tour[id]; }

    // get edge-id of (pv, v) in Euler tour
    int e(int v, bool leaf_to_root = false) {
        assert(v != root);
        if (!leaf_to_root) return e_id[v * 2];
        else return e_id[v * 2 + 1];
    }
    int e(int u, int v) {
        if (depth[u] < depth[v]) return e(v);
        else return e(u, false);
    }
    pair<int, int> get_e(int id) { 
        return make_pair(tour[id], tour[id + 1]);
    }

    // get_parent(v, p) := the parent of v directed for p
    int get_parent(int v) { return parent[0][v]; }
    int kth_ancestor(int v, int k) {
        if (k > depth[v]) return root;
        int goal_depth = depth[v] - k;
        for (int i = (int)parent.size()-1; i >= 0; i--)
            if (parent[i][v] != -1 && depth[parent[i][v]] >= goal_depth) 
                v = parent[i][v];
        return v;
    }
    int get_parent(int v, int p) {
        if (v == p) return -1;
        int lca = get_lca(v, p);
        if (lca != v) return parent[0][v];
        else return kth_ancestor(p, depth[p] - depth[v] - 1);
    }

    // lca(u, v)
    int get_lca(int u, int v) {
        if (depth[u] > depth[v]) swap(u, v);
        for (int i = 0; i < (int)parent.size(); i++) {
            if ((depth[v] - depth[u]) & (1<<i))
                v = parent[i][v];
        }
        if (u == v) return u;
        for (int i = (int)parent.size()-1; i >= 0; i--) {
            if (parent[i][u] != parent[i][v]) {
                u = parent[i][u];
                v = parent[i][v];
            }
        }
        return parent[0][u];
    }

    // dist(u, v)
    long long get_dist(int u, int v) {
        int lca = get_lca(u, v);
        return depth[u] + depth[v] - depth[lca]*2;
    }

    // is node v in s-t path?
    bool is_on_path(int s, int t, int v) {
        return get_dist(s, v) + get_dist(v, t) == get_dist(s, t);
    };
    
    // rec
    int rec(const GRAPH &G, int v, int p, int d, int &ord) {
        int p_index = -1;
        int sum = 1;
        parent[0][v] = p, depth[v] = d;
        tour[ord] = v, v_s_id[v] = v_t_id[v] = ord;
        ord++;
        for (int i = 0; i < (int)G[v].size(); i++) {
            int ch = G[v][i].to;
            id[v][ch] = i;
            if (ch == p) {
                p_index = i;
                continue;
            }
            e_id[ch * 2] = ord - 1;
            int s = rec(G, ch, v, d+1, ord);
            siz[v][i] = s;
            sum += s;
            tour[ord] = v;
            v_t_id[v] = ord;
            e_id[ch * 2 + 1] = ord - 1;
            ord++;
        }
        if (p_index != -1) siz[v][p_index] = (int)G.size() - sum;
        return sum;
    }
};
#line 3 "https://drken1215.github.io/algorithm/DataStructure/bit.hpp.html"
#include <cassert>
using namespace std;

// BIT
template <class Abel> struct BIT {
    Abel UNITY_SUM = 0;
    vector<Abel> dat;
    
    // [0, n)
    BIT(int n, Abel unity = 0) : UNITY_SUM(unity), dat(n, unity) { }
    void init(int n) {
        dat.assign(n, UNITY_SUM);
    }
    int size() const {
        return (int)dat.size();
    }
    
    // a is 0-indexed
    inline void add(int a, Abel x) {
        for (int i = a; i < (int)dat.size(); i |= i + 1)
            dat[i] = dat[i] + x;
    }
    
    // [0, a), a is 0-indexed, [a, b), a and b are 0-indexed
    inline Abel sum(int a) const {
        Abel res = UNITY_SUM;
        for (int i = a - 1; i >= 0; i = (i & (i + 1)) - 1)
            res = res + dat[i];
        return res;
    }
    inline Abel sum(int a, int b) const {
        return sum(b) - sum(a);
    }
    inline Abel operator [] (int i) const {
        return sum(i, i + 1);
    }
    
    // debug
    friend ostream& operator << (ostream &s, const BIT &bit) {
        for (int i = 0; i < (int)bit.size(); ++i) s << bit[i] << " ";
        return s;
    }
};
#line 6 "sample.cpp"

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
