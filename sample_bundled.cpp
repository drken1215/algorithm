#line 1 "sample.cpp"
#include <bits/stdc++.h>
using namespace std;

#line 3 "https://drken1215.github.io/algorithm/Tree/functional_graph.hpp.html"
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
#line 7 "https://drken1215.github.io/algorithm/Tree/functional_graph.hpp.html"

// 連結バージョン
// 連結な Functional Graph を、サイクルと森に分解する
// G[v] の出次数が 1 でなければならない
template<class GRAPH> struct ConnectedFunctionalGraph {
    using VAL = typename GRAPH::value_type;
    using EDGE = typename GRAPH::edge_type;

    // cycle
    const int NOT_IN_CYCLE = -1;
    vector<int> roots;  // nodes in the cycle
    vector<Edge<VAL>> cycle;  // the cycle
    vector<int> cmp;  // order in tye cycle

    // trees
    vector<vector<Edge<VAL>>> childs;
    vector<unordered_map<int,int>> id;  // id[v][w] := the index of node w in G[v]
    vector<long long> siz;  // the size of v-subtree
    
    // for finding lca
    vector<vector<int>> parent;
    vector<int> root, depth;

    // Euler tour
    vector<int> tour; // the node-number of i-th element of Euler-tour
    vector<int> v_s_id, v_t_id; // the index of Euler-tour of node v
    vector<int> e_id; // the index of edge e (v*2 + (0: root to leaf, 1: leaf to root)

    // constructor
    ConnectedFunctionalGraph() {}
    ConnectedFunctionalGraph(const GRAPH &G, int s = 0) {
        init(G, s);
    }

    // get first / last id of node v in Euler tour
    int vs(int v) { return v_s_id[v]; }
    int vt(int v) { return v_t_id[v]; }
    int get_v(int id) { return tour[id]; }

    // get edge-id of (pv, v) in Euler tour
    int e(int v, bool leaf_to_root = false) {
        assert(cmp[v] == NOT_IN_CYCLE);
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
    int get_parent(int v) { return parent[0][v];  }
    int get_root(int v) { return root[v]; }
    int kth_ancestor(int v, int k) {
        if (k > depth[v]) return root[v];
        int goal_depth = depth[v] - k;
        for (int i = (int)parent.size()-1; i >= 0; i--)
            if (parent[i][v] != -1 && depth[parent[i][v]] >= goal_depth) 
                v = parent[i][v];
        return v;
    }
    int get_parent(int v, int p) {
        assert(v != p && root[v] == root[p]);
        int lca = get_lca(v, p);
        if (lca != v) return parent[0][v];
        else return kth_ancestor(p, depth[p] - depth[v] - 1);
    }

    // lca(u, v)
    int get_lca(int u, int v) {
        assert(root[u] == root[v]);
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
        if (root[u] == root[v]) {
            int lca = get_lca(u, v);
            return depth[u] + depth[v] - depth[lca] * 2;
        } else {
            int res = depth[u] + depth[v];
            u = root[u], v = root[v];
            int cycledis = max(cmp[u], cmp[v]) - min(cmp[u], cmp[v]);
            cycledis = min(cycledis, (int)cycle.size() - cycledis);
            res += cycledis;
            return res;
        }
    }

    // is node v in s-t path?
    bool is_on_path(int s, int t, int v) {
        return get_dist(s, v) + get_dist(v, t) == get_dist(s, t);
    };
    
    // init
    void init(const GRAPH &G, int s = 0) {
        int N = (int)G.size();

        // step 0: assertion
        for (int v = 0; v < N; v++) assert(G[v].size() == 1);
        
        // step 1: detect a node in the cycle
        roots.clear(), cycle.clear();
        vector<bool> seen(N, false), finished(N, false);
        int r = s;
        do {
            assert(r != -1);
            seen[r] = true;
            r = G[r][0].to; 
        } while (!seen[r]);

        // step 2: construct cycle
        int v = r, iter = 0;
        cmp.assign(N, NOT_IN_CYCLE);
        do {
            roots.emplace_back(v);
            cycle.emplace_back(G[v][0]);
            cmp[v] = iter++;
            v = G[v][0].to;
        } while (v != r);

        // step 3: construct trees
        int D = 0;
        while ((1LL << D) < N) D++;
        parent.assign(D + 1, vector<int>(N, -1)), childs.resize(N);
        for (int v = 0; v < N; v++) {
            if (cmp[v] != NOT_IN_CYCLE) {
                parent[0][v] = v;
            } else {
                childs[G[v][0].to].emplace_back(EDGE(G[v][0].to, v, G[v][0].val));
                parent[0][v] = G[v][0].to;
            }
        }
        for (int i = 0; i < D; i++) for (int v = 0; v < N; v++) {
            parent[i + 1][v] = parent[i][parent[i][v]];
        }

        // step 4: run trees
        depth.resize(N), root.resize(N), siz.resize(N), id.resize(N);
        tour.resize(N * 2 - 1), v_s_id.resize(N), v_t_id.resize(N), e_id.resize(N * 2);
        int ord = 0;
        auto rec = [&](auto &&rec, int v, int d, int r) -> int {
            int sum = 1;
            depth[v] = d, root[v] = r, tour[ord] = v, v_s_id[v] = v_t_id[v] = ord;
            ord++;
            for (int i = 0; i < (int)childs[v].size(); i++) {
                int ch = childs[v][i].to;
                id[v][ch] = i;
                e_id[ch * 2] = ord - 1;
                sum += rec(rec, ch, d + 1, r);
                tour[ord] = v, v_t_id[v] = ord, e_id[ch * 2 + 1] = ord - 1;
                ord++;
            }
            siz[v] = sum;
            return sum;
        };
        for (auto r : roots) rec(rec, r, 0, r);
    }
};

// 非連結バージョン
// 連結とは限らない Functional Graph を、サイクルと森に分解していく
// G[v] := 頂点 v から出ている辺
template<class GRAPH> struct FunctionalGraph {
    using VAL = typename GRAPH::value_type;
    using EDGE = typename GRAPH::edge_type;

    // cycles
    const int NOT_IN_CYCLE = -1;
    vector<vector<int>> roots;  // nodes in each cycle
    vector<vector<EDGE>> cycles;  // the cycles
    vector<int> cmp;  // order in tye cycle
    
    // trees
    vector<vector<EDGE>> childs;
    vector<unordered_map<int,int>> id;  // id[v][w] := the index of node w in G[v]
    vector<long long> siz;  // the size of v-subtree
    
    // for finding lca
    vector<vector<int>> parent;
    vector<int> root, depth, which_cycle;

    // Euler tour
    vector<int> tour; // the node-number of i-th element of Euler-tour
    vector<int> v_s_id, v_t_id; // the index of Euler-tour of node v
    vector<int> e_id; // the index of edge e (v*2 + (0: root to leaf, 1: leaf to root)

    // constructor
    FunctionalGraph() { }
    FunctionalGraph(const GRAPH &G) {
        init(G);
    }

    // get first / last id of node v in Euler tour
    int vs(int v) { return v_s_id[v]; }
    int vt(int v) { return v_t_id[v]; }
    int get_v(int id) { return tour[id]; }

    // get edge-id of (pv, v) in Euler tour
    int e(int v, bool leaf_to_root = false) {
        assert(cmp[v] == NOT_IN_CYCLE);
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
    int get_parent(int v) { return parent[0][v];  }
    int get_root(int v) { return root[v]; }
    int kth_ancestor(int v, int k) {
        if (k > depth[v]) return root[v];
        int goal_depth = depth[v] - k;
        for (int i = (int)parent.size()-1; i >= 0; i--)
            if (parent[i][v] != -1 && depth[parent[i][v]] >= goal_depth) 
                v = parent[i][v];
        return v;
    }
    int get_parent(int v, int p) {
        assert(v != p && root[v] == root[p]);
        int lca = get_lca(v, p);
        if (lca != v) return parent[0][v];
        else return kth_ancestor(p, depth[p] - depth[v] - 1);
    }

    // lca(u, v)
    int get_lca(int u, int v) {
        assert(root[u] == root[v]);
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
        assert(which_cycle[u] == which_cycle[v]);
        if (root[u] == root[v]) {
            int lca = get_lca(u, v);
            return depth[u] + depth[v] - depth[lca] * 2;
        } else {
            int res = depth[u] + depth[v];
            u = root[u], v = root[v];
            int cycledis = max(cmp[u], cmp[v]) - min(cmp[u], cmp[v]);
            cycledis = min(cycledis, (int)cycles[which_cycle[v]].size() - cycledis);
            res += cycledis;
            return res;
        }
    }

    // is node v in s-t path?
    bool is_on_path(int s, int t, int v) {
        return get_dist(s, v) + get_dist(v, t) == get_dist(s, t);
    };
    
    // init
    void detect_all_cycles(const GRAPH &G) {
        int N = (int)G.size();
        roots.clear(), cycles.clear();
        cmp.assign(N, NOT_IN_CYCLE);
        vector<bool> seen(N, false), finished(N, false);
        vector<int> history;
        auto pop_history = [&]() -> void {
            while (!history.empty()) {
                int v = history.back();
                finished[v] = true;
                history.pop_back();
            }
        };
        auto detect_a_node_in_the_cycle = [&](int v) {
            do {
                seen[v] = true;
                history.push_back(v);
                v = G[v][0].to;
                if (finished[v]) {
                    v = -1;
                    break;
                }
            } while (!seen[v]);
            pop_history();
            return v;
        };
        auto reconstruct = [&](int r) -> pair<vector<int>, vector<EDGE>> {
            vector<int> sub_roots;
            vector<EDGE> cycle;
            int v = r, iter = 0;
            do {
                sub_roots.emplace_back(v);
                cycle.emplace_back(G[v][0]);
                cmp[v] = iter++;
                v = G[v][0].to;
            } while (v != r);
            return {sub_roots, cycle};
        };
        for (int v = 0; v < (int)G.size(); ++v) {
            if (finished[v]) continue;
            int r = detect_a_node_in_the_cycle(v);
            if (r == -1) continue;
            auto [sub_roots, cycle] = reconstruct(r);
            if (!cycle.empty()) {
                roots.emplace_back(sub_roots);
                cycles.emplace_back(cycle);
            }
        }
    }
    void init(const GRAPH &G, int s = 0) {
        int N = (int)G.size();

        // step 0: assertion
        for (int v = 0; v < N; v++) assert(G[v].size() == 1);
        
        // step 1: detect all cycles
        detect_all_cycles(G);

        // step 2: construct trees
        // min non-negative i such that n <= 2^i
        int D = 0;
        while ((1LL << D) < N) D++;
        parent.assign(D + 1, vector<int>(N, -1)), childs.resize(N);
        for (int v = 0; v < N; v++) {
            if (cmp[v] != NOT_IN_CYCLE) {
                parent[0][v] = v;
            } else {
                childs[G[v][0].to].emplace_back(EDGE(G[v][0].to, v, G[v][0].val));
                parent[0][v] = G[v][0].to;
            }
        }
        for (int i = 0; i < D; i++) for (int v = 0; v < N; v++) {
            parent[i + 1][v] = parent[i][parent[i][v]];
        }

        // step 3: run trees
        depth.resize(N), root.resize(N), which_cycle.resize(N);
        siz.resize(N), id.resize(N);
        tour.resize(N * 2 - 1), v_s_id.resize(N), v_t_id.resize(N), e_id.resize(N * 2);
        int ord = 0;
        auto rec = [&](auto &&rec, int v, int d, int cid, int r) -> int {
            int sum = 1;
            depth[v] = d, root[v] = r, which_cycle[v] = cid;
            ord++;
            for (int i = 0; i < (int)childs[v].size(); i++) {
                int ch = childs[v][i].to;
                id[v][ch] = i;
                e_id[ch * 2] = ord - 1;
                sum += rec(rec, ch, d + 1, cid, r);
                tour[ord] = v, v_t_id[v] = ord, e_id[ch * 2 + 1] = ord - 1;
                ord++;
            }
            siz[v] = sum;
            return sum;
        };
        for (int cid = 0; cid < (int)roots.size(); cid++) {
            for (auto r : roots[cid]) {
                ord = 0;
                rec(rec, r, 0, cid, r);
            }
        }
    }
};
#line 3 "https://drken1215.github.io/algorithm/DataStructure/lazy_segment_tree.hpp.html"
#include <cassert>
using namespace std;

/*
    Lazy Segment Tree は「作用つきモノイド」上で定義される
        OP(x, y): 2 つのモノイド間に定義される演算
        MAPPING(f, x): f(x), モノイド元 x への作用素 f による作用
        COMPOSITION(g, f): g o f, 作用素 f への作用素 g の合成
        IDENTITY_MONOID: モノイドの単位元
        IDENTITY_ACTION: 作用素の単位元

    // Construction
    LazySegmentTree(N, op, mapping, composition, identity_monoid, identity_lazy)
    LazySegmentTree(v, op, mapping, composition, identity_monoid, identity_lazy)
      ex: starry sky tree (区間加算、区間min取得)
        auto op = [](long long x, long long y) { return min(x, y); };
        auto mapping = [](int f, long long x) { f + x; };  // replace x with f + x
        auto composition = [](int g, int f) { g + f; };  // replace f with g + f
        LazySegmentTree<long long, long long> seg(N, op, mapping, composition, (1LL<<60), 0);

    // Queries
    set(i, v): 添字 i の箇所を値 v にする, O(log N)
    apply(l, r, a): 区間 [l, r) を作用素 a を用いて更新する, O(log N)
    prod(l, r): 区間 [l, r) についての演算結果を返す, O(log N)
*/
template<class Monoid, class Action> struct LazySegmentTree {
    // various function types
    using FuncMonoid = function<Monoid(Monoid, Monoid)>;
    using FuncAction = function<Monoid(Action, Monoid)>;
    using FuncComposition = function<Action(Action, Action)>;

    // core member
    int N;
    FuncMonoid OP;
    FuncAction ACT;
    FuncComposition COMP;
    Monoid IDENTITY_MONOID;
    Action IDENTITY_ACTION;
    
    // inner data
    int log, offset;
    vector<Monoid> dat;
    vector<Action> lazy;
    
    // constructor
    LazySegmentTree() {}
    LazySegmentTree(const FuncMonoid op, const FuncAction act, const FuncComposition comp,
                    const Monoid &identity_monoid, const Action &identity_action) 
                    : OP(op), ACT(act), COMP(comp), 
                    IDENTITY_MONOID(identity_monoid), IDENTITY_ACTION(identity_action) {}
    LazySegmentTree(int n, const FuncMonoid op, const FuncAction act, const FuncComposition comp,
                    const Monoid &identity_monoid, const Action &identity_action) {
        init(n, op, act, comp, identity_monoid, identity_action);
    }
    LazySegmentTree(const vector<Monoid> &v,
                    const FuncMonoid op, const FuncAction act, const FuncComposition comp,
                    const Monoid &identity_monoid, const Action &identity_action) {
        init(v, op, act, comp, identity_monoid, identity_action);
    }
    void init(const FuncMonoid op, const FuncAction act, const FuncComposition comp,
              const Monoid &identity_monoid, const Action &identity_action) {
        OP = op, ACT = act, COMP = comp;
        IDENTITY_MONOID = identity_monoid, IDENTITY_ACTION = identity_action;      
    }
    void init(int n) {
        N = n, 
        log = 0, offset = 1;
        while (offset < N) ++log, offset <<= 1;
        dat.assign(offset * 2, IDENTITY_MONOID);
        lazy.assign(offset * 2, IDENTITY_ACTION);
    }
    void init(const vector<Monoid> &v) {
        init((int)v.size());
        build(v);
    }
    void init(int n, const FuncMonoid op, const FuncAction act, const FuncComposition comp,
              const Monoid &identity_monoid, const Action &identity_action) {
        init(op, act, comp, identity_monoid, identity_action);
        init(n);
    }
    void init(const vector<Monoid> &v,
              const FuncMonoid op, const FuncAction act, const FuncComposition comp,
              const Monoid &identity_monoid, const Action &identity_action) {
        init((int)v.size(), op, act, comp, identity_monoid, identity_action);
        build(v);
    }
    void build(const vector<Monoid> &v) {
        assert(N == (int)v.size());
        for (int i = 0; i < N; ++i) dat[i + offset] = v[i];
        for (int k = offset - 1; k > 0; --k) pull_dat(k);
    }
    int size() const {
        return N;
    }
    
    // basic functions for lazy segment tree
    void pull_dat(int k) {
        dat[k] = OP(dat[k * 2], dat[k * 2 + 1]);
    }
    void apply_lazy(int k, const Action &f) {
        dat[k] = ACT(f, dat[k]);
        if (k < offset) lazy[k] = COMP(f, lazy[k]);
    }
    void push_lazy(int k) {
        apply_lazy(k * 2, lazy[k]);
        apply_lazy(k * 2 + 1, lazy[k]);
        lazy[k] = IDENTITY_ACTION;
    }
    void pull_dat_deep(int k) {
        for (int h = 1; h <= log; ++h) pull_dat(k >> h);
    }
    void push_lazy_deep(int k) {
        for (int h = log; h >= 1; --h) push_lazy(k >> h);
    }
    
    // setter and getter, update A[i], i is 0-indexed, O(log N)
    void set(int i, const Monoid &v) {
        assert(0 <= i && i < N);
        int k = i + offset;
        push_lazy_deep(k);
        dat[k] = v;
        pull_dat_deep(k);
    }
    Monoid get(int i) {
        assert(0 <= i && i < N);
        int k = i + offset;
        push_lazy_deep(k);
        return dat[k];
    }
    Monoid operator [] (int i) {
        return get(i);
    }
    
    // apply f for index i
    void apply(int i, const Action &f) {
        assert(0 <= i && i < N);
        int k = i + offset;
        push_lazy_deep(k);
        dat[k] = ACT(f, dat[k]);
        pull_dat_deep(k);
    }
    // apply f for interval [l, r)
    void apply(int l, int r, const Action &f) {
        assert(0 <= l && l <= r && r <= N);
        if (l == r) return;
        l += offset, r += offset;
        for (int h = log; h >= 1; --h) {
            if (((l >> h) << h) != l) push_lazy(l >> h);
            if (((r >> h) << h) != r) push_lazy((r - 1) >> h);
        }
        int original_l = l, original_r = r;
        for (; l < r; l >>= 1, r >>= 1) {
            if (l & 1) apply_lazy(l++, f);
            if (r & 1) apply_lazy(--r, f);
        }
        l = original_l, r = original_r;
        for (int h = 1; h <= log; ++h) {
            if (((l >> h) << h) != l) pull_dat(l >> h);
            if (((r >> h) << h) != r) pull_dat((r - 1) >> h);
        }
    }
    
    // get prod of interval [l, r)
    Monoid prod(int l, int r) {
        assert(0 <= l && l <= r && r <= N);
        if (l == r) return IDENTITY_MONOID;
        l += offset, r += offset;
        for (int h = log; h >= 1; --h) {
            if (((l >> h) << h) != l) push_lazy(l >> h);
            if (((r >> h) << h) != r) push_lazy(r >> h);
        }
        Monoid val_left = IDENTITY_MONOID, val_right = IDENTITY_MONOID;
        for (; l < r; l >>= 1, r >>= 1) {
            if (l & 1) val_left = OP(val_left, dat[l++]);
            if (r & 1) val_right = OP(dat[--r], val_right);
        }
        return OP(val_left, val_right);
    }
    Monoid all_prod() {
        return dat[1];
    }
    
    // get max r that f(get(l, r)) = True (0-indexed), O(log N)
    // f(IDENTITY) need to be True
    int max_right(const function<bool(Monoid)> f, int l = 0) {
        if (l == N) return N;
        l += offset;
        push_lazy_deep(l);
        Monoid sum = IDENTITY_MONOID;
        do {
            while (l % 2 == 0) l >>= 1;
            if (!f(OP(sum, dat[l]))) {
                while (l < offset) {
                    push_lazy(l);
                    l = l * 2;
                    if (f(OP(sum, dat[l]))) {
                        sum = OP(sum, dat[l]);
                        ++l;
                    }
                }
                return l - offset;
            }
            sum = OP(sum, dat[l]);
            ++l;
        } while ((l & -l) != l);  // stop if l = 2^e
        return N;
    }

    // get min l that f(get(l, r)) = True (0-indexed), O(log N)
    // f(IDENTITY) need to be True
    int min_left(const function<bool(Monoid)> f, int r = -1) {
        if (r == 0) return 0;
        if (r == -1) r = N;
        r += offset;
        push_lazy_deep(r - 1);
        Monoid sum = IDENTITY_MONOID;
        do {
            --r;
            while (r > 1 && (r % 2)) r >>= 1;
            if (!f(OP(dat[r], sum))) {
                while (r < offset) {
                    push_lazy(r);
                    r = r * 2 + 1;
                    if (f(OP(dat[r], sum))) {
                        sum = OP(dat[r], sum);
                        --r;
                    }
                }
                return r + 1 - offset;
            }
            sum = OP(dat[r], sum);
        } while ((r & -r) != r);
        return 0;
    }
    
    // debug stream
    friend ostream& operator << (ostream &s, LazySegmentTree seg) {
        for (int i = 0; i < (int)seg.size(); ++i) {
            s << seg[i];
            if (i != (int)seg.size() - 1) s << " ";
        }
        return s;
    }
    
    // dump
    void dump() {
        for (int i = 0; i <= log; ++i) {
            for (int j = (1 << i); j < (1 << (i + 1)); ++j) {
                cout << "{" << dat[j] << "," << lazy[j] << "} ";
            }
            cout << endl;
        }
    }
};
#line 6 "sample.cpp"

int main() {
    // step 1: 入力と、Functional Graph グラフの分解（無向グラフだが、Functional Graph として見た方がやりやすい）
    long long N, M; 
    cin >> N >> M;
    Graph<long long> G(N);
    for (int i = 0; i < N; i++) {
        long long A, C; 
        cin >> A >> C, A--;
        G.add_edge(i, A, C);
    }
    ConnectedFunctionalGraph fg(G);
    int C = fg.cycle.size();

    // step 2: ひげ部分の imos 法処理と、サイクル上のパスの取得
    vector<long long> imos(N, 0), X(M), Y(M);
    vector<pair<long long, long long>> paths;
    for (int i = 0; i < M; i++) {
        cin >> X[i] >> Y[i], X[i]--, Y[i]--;
        int rx = fg.root[X[i]], ry = fg.root[Y[i]];
        if (rx == ry) {
            auto lca = fg.get_lca(X[i], Y[i]);
            imos[X[i]]++, imos[lca]--, imos[Y[i]]++, imos[lca]--;
        } else {
            imos[X[i]]++, imos[rx]--, imos[Y[i]]++, imos[ry]--;
            int idx = fg.cmp[rx], idy = fg.cmp[ry];
            if (idx > idy) swap(idx, idy);
            paths.emplace_back(idx, idy);
        }
    }
    auto rec = [&](auto &&rec, int v) -> long long {
        long long res = 0;
        for (auto e : fg.childs[v]) {
            res += rec(rec, e.to);
            imos[v] += imos[e.to];
            if (imos[e.to]) res += e.val;
        }
        return res;
    };
    long long mori = 0;
    for (auto r : fg.roots) mori += rec(rec, r);

    // step 3: サイクル部分の初期コストの計算
    using pll = pair<long long, long long>;
    vector<pair<long long, long long>> ini(C);
    long long all_sum = 0;
    for (int i = 0; i < C; i++) {
        ini[i] = make_pair(0, fg.cycle[i].val); 
        all_sum += fg.cycle[i].val;
    }
    const long long INF = 1LL << 60;
    auto op = [&](pll a, pll b) -> pll {
        if (a.first == b.first) return pll(a.first, a.second + b.second);
        else return min(a, b);
    };
    auto mapping = [&](long long f, pll a) -> pll { return pll(a.first + f, a.second); };
    auto composition = [&](long long g, long long f) -> long long { return g + f; };
    LazySegmentTree<pll, long long> seg(ini, op, mapping, composition, pll(INF, 0), 0);
    auto calc_score = [&]() -> long long {
        auto [mi, sum] = seg.all_prod();
        return (mi == 0 ? all_sum - sum : all_sum);
    };
    vector<vector<long long>> left(N), right(N);
    for (int i = 0; i < paths.size(); i++) {
        auto [x, y] = paths[i];
        left[x].emplace_back(i), right[y].emplace_back(i), seg.apply(x, y, 1);
    }
    long long cur = mori + calc_score();

    // step 4: サイクル部分の差分更新の計算
    long long res = cur;
    for (int i = 0; i < N - 1; i++) {
        // erase を ((i-1+N)%N, i) から (i, i+1) に移す
        // 始点が i になっているやつは、反転する
        for (auto id : left[i]) {
            auto [x, y] = paths[id];  // (x < y)
            seg.apply(x, y, -1);
            seg.apply(y, C, 1), seg.apply(0, x, 1);
        }
        // 終点が i になっているやつは、反転する
        for (auto id : right[i]) {
            auto [x, y] = paths[id];  // (x < y)
            seg.apply(x, y, 1);
            seg.apply(y, C, -1), seg.apply(0, x, -1);
        }
        cur = mori + calc_score();
        res = min(res, cur);
    }
    cout << res << endl;
}
