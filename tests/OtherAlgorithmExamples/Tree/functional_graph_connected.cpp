//
// Functional Graph をサイクルと森に分解する
//
// verified:
//   第二回日本最強プログラマー学生選手権 H - Shipping
//     https://atcoder.jp/contests/jsc2021/tasks/jsc2021_h
//




//------------------------------//
// Solver
//------------------------------//


// 第二回日本最強プログラマー学生選手権 H - Shipping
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

void The2ndSaikyoKonH() {
    // step 1: 入力と、Functional Graph グラフの分解（無向グラフだが、Functional Graph として見た方がやりやすい）
    long long N, M; 
    cin >> N >> M;
    Graph<long long> G(N);
    for (int i = 0; i < N; i++) {
        long long A, C; 
        cin >> A >> C, A--;
        G.add_edge(i, A, C);
    }
    RunConnectedFunctionalGraph<long long> fg(G);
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


int main() {
    The2ndSaikyoKonH();
}