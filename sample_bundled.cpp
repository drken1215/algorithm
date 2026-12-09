#line 1 "sample.cpp"
#define PROBLEM "https://atcoder.jp/contests/abc218/tasks/abc218_h"

#include <bits/stdc++.h>
using namespace std;

#line 3 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/alien_dp.hpp.html"
#include <cassert>
using namespace std;

#line 2 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_shortest_path.hpp.html"
#include <cassert>
#line 6 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_shortest_path.hpp.html"
using namespace std;

#line 2 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/simple_larsch.hpp.html"
#include <cassert>
#line 6 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/simple_larsch.hpp.html"
using namespace std;

// noshi's simplified LARSCH
// find shortest path from vertex 0 on DAG in O(N log N)
// vertex: 0, 1, 2, ..., N
// f(i, j) must be Monge (Then, A(j, i) = dp[i] + f(i, j) is also Monge)
// slide access OK
template<class VAL, bool PREFER_SMALL_ID = true> 
struct SimpleLARSCH {
    // results
    vector<VAL> dp;
    vector<int> cnt, prev;

    // solver (random access ver)
    template<class FUNC> vector<pair<VAL, int>> solve(int N, const FUNC &f) {
        auto eval_cursor = [&](int c, int l, int r) -> VAL { return f(l, r); };
        return inner_solve(N, eval_cursor);
    }

    // solver (slide access ver)
    template<class STATE, class ADD, class DEL, class GETCOST> vector<pair<VAL, int>> 
    solve(int N, const STATE &ini, const ADD &add, const DEL &del, const GETCOST &get) {
        STATE window[2] = {ini, ini};
        int cl[2] = {0, 0}, cr[2] = {0, 0};
        auto eval_cursor = [&](int c, int l, int r) -> VAL {
            while (cr[c] < r) add(window[c], cr[c]++);
            while (cl[c] > l) add(window[c], --cl[c]);
            while (cr[c] > r) del(window[c], --cr[c]);
            while (cl[c] < l) del(window[c], cl[c]++);
            return get(window[c]);
        };
        return inner_solve(N, eval_cursor);
    }

    // reconstruct the shortest path
    vector<int> reconstruct(int v = -1) const {
        if (dp.empty()) return {};
        if (v == -1) v = (int)dp.size() - 1;
        assert(0 <= v && v < (int)dp.size());
        vector<int> path;
        while (v != -1) {
            assert(v == 0 ? prev[v] == -1 : 0 <= prev[v] && prev[v] < v);
            path.emplace_back(v);
            v = prev[v];
        }
        reverse(path.begin(), path.end());
        return path;
    }

private:
    // common solver (both random access and slide access)
    template<class EVAL> vector<pair<VAL, int>> inner_solve(int N, const EVAL &eval_cursor) {
        assert(N >= 0);
        dp.assign(N + 1, VAL(0));
        cnt.assign(N + 1, 0);
        prev.assign(N + 1, -1);
        auto relax = [&](int c, int l, int r) -> void {
            assert(0 <= l && l < r && r <= N);
            assert(l == 0 || prev[l] != -1);
            bool update = true;
            VAL val = dp[l] + eval_cursor(c, l, r);
            if constexpr (PREFER_SMALL_ID) update = (prev[r] == -1 || val < dp[r] || (val == dp[r] && l < prev[r]));
            else update = (prev[r] == -1 || val < dp[r] || (val == dp[r] && l > prev[r]));
            if (update) dp[r] = val, prev[r] = l;
        };
        auto rec = [&](auto &&rec, int l, int r) -> void {
            if (r - l <= 1) return;
            int m = l + (r - l) / 2;
            int low = max(0, prev[l]), high = prev[r];
            assert(0 <= low && low <= high && high <= l);
            for (int k = low; k <= high; k++) relax(0, k, m);
            rec(rec, l, m);
            for (int k = l + 1; k <= m; k++) relax(1, k, r);
            rec(rec, m, r);
        };
        if (N > 0) relax(0, 0, N), rec(rec, 0, N);
        
        // find cnt and res
        vector<pair<VAL, int>> res(N + 1, {VAL(0), -1});
        for (int r = 1; r <= N; r++) {
            assert(0 <= prev[r] && prev[r] < r);
            cnt[r] = cnt[prev[r]] + 1;
            res[r] = {dp[r], prev[r]};
        }
        return res;
    }
};
#line 2 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/larsch.hpp.html"
#include <cassert>
#line 7 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/larsch.hpp.html"
using namespace std;

// subroutine of LARSCH
// online triangular totally monotone matrix search, in O(N)
// A(i, j) is defined for 0 <= j <= i < N
template<class VAL, class FUNC, bool PREFER_SMALL_ID = true> 
struct SubLARSCH {
private:
    struct RowReduce;
    struct ColReduce;
    struct ColMap {
        const ColMap* parent = nullptr;
        const vector<int> *v = nullptr;
        int mapping(int i) const {
            int x = (v ? (*v)[i] : i);
            return (parent ? parent->mapping(x) : x);
        }
    };
    struct Eval {
        const FUNC *f = nullptr;
        long long a = 1, b = 0;  // row = a * i + b
        const ColMap *cm = nullptr;

        // judge whether the right col is preferred
        bool better(int i, int l, int r) const {
            int row = int(a * i + b);
            int x = (cm ? cm->mapping(l) : l);
            int y = (cm ? cm->mapping(r) : r);
            assert(x < y);
            if (y > row) return false;
            VAL lval = (*f)(row, x), rval = (*f)(row, y);
            if constexpr (PREFER_SMALL_ID) return (rval < lval);
            else return rval <= lval;
        }
    };
    struct RowReduce {
        int N;
        Eval e;
        int cur_row = 0, state = 0;
        unique_ptr<ColReduce> rec;
        RowReduce(int N_, const Eval &e_) : N(N_), e(e_) {
            int M = N / 2;
            if (M > 0) {
                Eval e2 = e;
                e2.a = e.a * 2, e2.b = e.a + e.b;
                rec = make_unique<ColReduce>(M, e2);
            }
        }
        void reset() {
            cur_row = 0, state = 0;
            if (rec) rec->reset();
        }
        int get_argmin() {
            assert(cur_row < N);
            int i = cur_row++;
            if (!(i & 1)) {
                int prev = state, next = (i + 1 == N ? N - 1 : rec->get_argmin());
                state = next;
                assert(prev <= next);
                int res = prev;
                for (int j = prev + 1; j <= next; j++) if (e.better(i, res, j)) res = j;
                return res;
            } else {
                assert(state <= i);
                if (state == i) return i;
                return (e.better(i, state, i) ? i : state);
            }
        }
    };
    struct ColReduce {
        int N;
        Eval e;
        int cur_row = 0;
        vector<int> cols;
        ColMap cm;
        RowReduce rec;
        ColReduce(int N_, const Eval &e_) 
        : N(N_), e(e_), cols(), cm{e.cm, &cols}, rec(N_, Eval{e.f, e.a, e.b, &cm}) {
            cols.reserve(N);
        } 
        void reset() {
            cur_row = 0;
            cols.clear();
            rec.reset();
        }
        void push_col(int i, int j) {
            while (!cols.empty()) {
                int siz = (int)cols.size();
                if (siz == i) break;
                int last = cols.back();
                if (e.better(siz - 1, last, j)) cols.pop_back();
                else break;
            }
            if ((int)cols.size() < N) cols.emplace_back(j);
        }
        int get_argmin() {
            assert(cur_row < N);
            int i = cur_row++;
            if (i == 0) {
                cols.clear();
                cols.emplace_back(0);
            } else {
                push_col(i, i * 2 - 1);
                push_col(i, i * 2);
            }
            int p = rec.get_argmin();
            assert(0 <= p && p < (int)cols.size());
            return cols[p];
        }
    };

    FUNC f;
    ColMap root_cm;
    Eval root_eval;
    unique_ptr<RowReduce> base;

public:
    explicit SubLARSCH(int N_, const FUNC &f_) : f(f_), root_cm{nullptr, nullptr}, root_eval{&f, 1, 0, &root_cm} {
        assert(N_ >= 0);
        base = make_unique<RowReduce>(N_, root_eval);
    }
    SubLARSCH(const SubLARSCH &) = delete;
    SubLARSCH &operator=(const SubLARSCH &) = delete;
    SubLARSCH(SubLARSCH &&) = delete;
    SubLARSCH &operator=(SubLARSCH &&) = delete;

    void reset() {
        base->reset();
    }
    int get_argmin() {
        return base->get_argmin();
    }
};

// LARSCH
// find shortest path from vertex 0 on DAG in O(N)
// vertex: 0, 1, 2, ..., N
// f(i, j) should be Monge (Then, A(j, i) = dp[i] + f(i, j) is also Monge)
// slide access NG
template<class VAL, bool PREFER_SMALL_ID = true> struct LARSCH {
    // results
    vector<VAL> dp;
    vector<int> cnt, prev;

    // solver
    template<class FUNC> vector<pair<VAL, int>> solve(int N, const FUNC &f) {
        assert(N >= 0);
        dp.assign(N + 1, VAL(0));
        cnt.assign(N + 1, 0);
        prev.assign(N + 1, -1);
        vector<pair<VAL, int>> res(N + 1, {VAL(0), -1});
        auto f2 = [&](int i, int j) -> VAL {
            assert(0 <= j && j <= i && i < N);
            assert(j == 0 || prev[j] != -1);
            return dp[j] + f(j, i + 1);
        };
        SubLARSCH<VAL, decltype(f2), PREFER_SMALL_ID> lar(N, f2);
        for (int r = 1; r <= N; r++) {
            int l = lar.get_argmin();
            assert(0 <= l && l < r);
            dp[r] = dp[l] + f(l, r);
            prev[r] = l;
            cnt[r] = cnt[l] + 1;
            res[r] = {dp[r], prev[r]};
        }
        return res;
    }

    // reconstruct the shortest path
    vector<int> reconstruct(int v = -1) const {
        if (dp.empty()) return {};
        if (v == -1) v = (int)dp.size() - 1;
        assert(0 <= v && v < (int)dp.size());
        vector<int> path;
        while (v != -1) {
            assert(v == 0 ? prev[v] == -1 : 0 <= prev[v] && prev[v] < v);
            path.emplace_back(v);
            v = prev[v];
        }
        reverse(path.begin(), path.end());
        return path;
    }
};
#line 2 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/dd_monotone_minima.hpp.html"
#include <cassert>
#line 6 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/dd_monotone_minima.hpp.html"
using namespace std;

#line 2 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monotone_minima.hpp.html"
#include <cassert>
#line 6 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monotone_minima.hpp.html"
using namespace std;

// find min_j f(i, j) for all i, by Monotone Minima, in O(H + W log H)
// f(i, j) must be monotone with respect to COMP and PREFER_SMALL_ID
// slide access OK
template<
    class VAL, 
    bool PREFER_SMALL_ID = true,
    class COMP = less<VAL>,
    class FUNC
> 
void MonotoneMinimaRec(int hl, int hr, int wl, int wr, 
const FUNC &f, vector<pair<VAL, int>> &res, const COMP &cmp = COMP()) {
    if (hr - hl <= 0) return;
    assert(wl < wr);
    int hm = hl + (hr - hl) / 2, pos = wl;
    VAL best = f(hm, wl);
    for (int j = wl + 1; j < wr; j++) {
        VAL val = f(hm, j);
        bool update = true;
        if constexpr (PREFER_SMALL_ID) update = cmp(val, best);
        else update = !cmp(best, val);
        if (update) best = val, pos = j;
    }
    res[hm] = {best, pos};
    MonotoneMinimaRec<VAL, PREFER_SMALL_ID>(hl, hm, wl, pos + 1, f, res, cmp);
    MonotoneMinimaRec<VAL, PREFER_SMALL_ID>(hm + 1, hr, pos, wr, f, res, cmp);
}

template<
    class VAL, 
    bool PREFER_SMALL_ID = true,
    class COMP = less<VAL>,
    class FUNC
> 
vector<pair<VAL, int>> MonotoneMinima(int H, int W, const FUNC &f, const COMP &cmp = COMP()) {
    assert(H >= 0 && W >= 0);
    assert(H == 0 || W > 0);    
    vector<pair<VAL, int>> res(H);
    MonotoneMinimaRec<VAL, PREFER_SMALL_ID>(0, H, 0, W, f, res, cmp);
    return res;
}
#line 9 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/dd_monotone_minima.hpp.html"

// find shortest path on DAG by D&D Monotone Minima, in O(N (log N)^2)
// vertex: 0, 1, 2, ..., N
// every rectangular transition matrix searched by Monotone Minima must be monotone
// in particular, this condition holds if f is Monge
// slide access OK
template<class VAL, bool PREFER_SMALL_ID = true> 
struct DDMonotoneMinima {
    // results
    vector<VAL> dp;
    vector<int> cnt, prev;

    // solver (random access ver)
    template<class FUNC> vector<pair<VAL, int>> solve(int N, const FUNC &f) {
        assert(N >= 0);
        vector<pair<VAL, int>> res(N + 1, {VAL(0), -1});
        vector<pair<VAL, int>> tmp(N + 1);
        auto f2 = [&](int i, int j) -> VAL {
            assert(j == 0 || res[j].second != -1);
            return res[j].first + f(j, i);
        };
        auto rec = [&](auto &&rec, int left, int right) -> void {
            if (right - left <= 1) return;
            int mid = left + (right - left) / 2;
            rec(rec, left, mid);
            MonotoneMinimaRec<VAL, PREFER_SMALL_ID>(mid, right, left, mid, f2, tmp);
            for (int x = mid; x < right; x++) {
                bool update = true;
                if constexpr (PREFER_SMALL_ID) update = (tmp[x].first < res[x].first);
                else update = (tmp[x].first <= res[x].first);
                if (res[x].second == -1 || update) res[x] = tmp[x];
            }
            rec(rec, mid, right);
        };
        rec(rec, 0, N + 1);

        // find dp, cnt, prev
        dp.assign(N + 1, VAL(0));
        cnt.assign(N + 1, 0);
        prev.assign(N + 1, -1);
        for (int r = 1; r <= N; r++) {
            dp[r] = res[r].first;
            prev[r] = res[r].second;
            assert(0 <= prev[r] && prev[r] < r);
            cnt[r] = cnt[prev[r]] + 1;
        }
        return res;
    }

    // solver (slide access ver)
    template<class ADD, class DEL, class GETCOST> 
    vector<pair<VAL, int>> solve(int N, const ADD &add, const DEL &del, const GETCOST &get) {
        int left = 0, right = 0;
        auto f = [&](int i, int j) -> VAL {
            assert(i <= j);
            while (i < left) add(--left);
            while (right < j) add(right++);
            while (left < i) del(left++);
            while (j < right) del(--right);
            return get();
        };
        return solve(N, f);
    }

    // reconstruct the shortest path
    vector<int> reconstruct(int v = -1) const {
        if (dp.empty()) return {};
        if (v == -1) v = (int)dp.size() - 1;
        assert(0 <= v && v < (int)dp.size());
        vector<int> path;
        while (v != -1) {
            assert(v == 0 ? prev[v] == -1 : 0 <= prev[v] && prev[v] < v);
            path.emplace_back(v);
            v = prev[v];
        }
        reverse(path.begin(), path.end());
        return path;
    }
};
#line 2 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/dd_smawk.hpp.html"
#include <cassert>
#line 8 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/dd_smawk.hpp.html"
using namespace std;

#line 2 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/smawk.hpp.html"
#include <cassert>
#line 8 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/smawk.hpp.html"
using namespace std;

// find min_j f(i, j) for all i, by SMAWK, in O(H + W)
// f(i, j) must be totally monotone with respect to COMP and PREFER_SMALL_ID
// X: row indices (increasing), Y: col indices (increasing)
// slide access NG
template<
    class VAL,
    bool PREFER_SMALL_ID = true,
    class COMP = less<VAL>,
    class FUNC
> 
void SMAWKRec(const vector<int> &X, const vector<int> &Y, 
const FUNC &f, vector<pair<VAL, int>> &res, const COMP &cmp = COMP()) {
    if (X.empty()) return;
    assert(!Y.empty());

    // 右側がより優れているかを判定する関数
    auto better = [&](const VAL &rval, const VAL &lval) {
        if constexpr (PREFER_SMALL_ID) return cmp(rval, lval);
        else return !cmp(lval, rval);
    };

    // Reduce Step
    vector<int> X2, Y2;
    X2.reserve(X.size() / 2);
    Y2.reserve(min(X.size(), Y.size()));
    for (auto y : Y) {
        while (!Y2.empty()) {
            int py = Y2.back(), x = X[(int)Y2.size() - 1];
            if (!better(f(x, y), f(x, py))) break;
            Y2.pop_back();
        }
        if (Y2.size() < X.size()) Y2.emplace_back(y);
    }

    // Recurse Step
    for (int i = 1; i < (int)X.size(); i += 2) X2.emplace_back(X[i]);
    SMAWKRec<VAL, PREFER_SMALL_ID>(X2, Y2, f, res, cmp);

    // Interpolate Step
    int p = 0;
    for (int i = 0; i < (int)X.size(); i += 2) {
        int x = X[i];
        int lim = (i + 1 < (int)X.size() ? res[X[i + 1]].second : Y2.back());
        int best = Y2[p];
        VAL val = f(x, best);
        while (Y2[p] < lim) {
            p++;
            VAL nval = f(x, Y2[p]);
            if (better(nval, val)) best = Y2[p], val = nval;
        }
        res[x] = {val, best};
    }
}

template<
    class VAL,
    bool PREFER_SMALL_ID = true,
    class COMP = less<VAL>,
    class FUNC
> 
vector<pair<VAL, int>> SMAWK(int H, int W, const FUNC &f, const COMP &cmp = COMP()) {
    assert(H >= 0 && W >= 0);
    assert(H == 0 || W > 0);    
    if (H == 0) return {};
    vector<pair<VAL, int>> res(H);
    vector<int> X(H), Y(W);
    iota(X.begin(), X.end(), 0);
    iota(Y.begin(), Y.end(), 0);
    SMAWKRec<VAL, PREFER_SMALL_ID>(X, Y, f, res, cmp);
    return res;
}
#line 11 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/dd_smawk.hpp.html"

// find shortest path on DAG by D&D SMAWK, in O(N log N)
// vertex: 0, 1, 2, ..., N
// every rectangular transition matrix searched by SMAWK must be totally monotone
// in particular, this condition holds if f is Monge
// slide access NG
template<class VAL, bool PREFER_SMALL_ID = true> 
struct DDSMAWK {
    // results
    vector<VAL> dp;
    vector<int> cnt, prev;

    // solver
    template<class FUNC> vector<pair<VAL, int>> solve(int N, const FUNC &f) {
        assert(N >= 0);
        vector<pair<VAL, int>> res(N + 1, {VAL(0), -1});
        vector<pair<VAL, int>> tmp(N + 1);
        auto f2 = [&](int i, int j) -> VAL {
            assert(j == 0 || res[j].second != -1);
            return res[j].first + f(j, i);
        };
        auto rec = [&](auto &&rec, int left, int right) -> void {
            if (right - left <= 1) return;
            int mid = left + (right - left) / 2;
            rec(rec, left, mid);
            {
                vector<int> X(right - mid), Y(mid - left);
                iota(X.begin(), X.end(), mid);
                iota(Y.begin(), Y.end(), left);
                SMAWKRec<VAL, PREFER_SMALL_ID>(X, Y, f2, tmp);
                for (auto x : X) {
                    bool update = true;
                    if constexpr (PREFER_SMALL_ID) update = (tmp[x].first < res[x].first);
                    else update = (tmp[x].first <= res[x].first);
                    if (res[x].second == -1 || update) res[x] = tmp[x];
                }
            }
            rec(rec, mid, right);
        };
        rec(rec, 0, N + 1);

        // find dp, cnt, prev
        dp.assign(N + 1, VAL(0));
        cnt.assign(N + 1, 0);
        prev.assign(N + 1, -1);
        for (int r = 1; r <= N; r++) {
            dp[r] = res[r].first;
            prev[r] = res[r].second;
            assert(0 <= prev[r] && prev[r] < r);
            cnt[r] = cnt[prev[r]] + 1;
        }
        return res;
    }

    // reconstruct the shortest path
    vector<int> reconstruct(int v = -1) const {
        if (dp.empty()) return {};
        if (v == -1) v = (int)dp.size() - 1;
        assert(0 <= v && v < (int)dp.size());
        vector<int> path;
        while (v != -1) {
            assert(v == 0 ? prev[v] == -1 : 0 <= prev[v] && prev[v] < v);
            path.emplace_back(v);
            v = prev[v];
        }
        reverse(path.begin(), path.end());
        return path;
    }
};
#line 2 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_shortest_path_by_cht.hpp.html"
#include <cassert>
#line 4 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_shortest_path_by_cht.hpp.html"
#include <optional>
#include <type_traits>
#line 7 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_shortest_path_by_cht.hpp.html"
using namespace std;

#line 3 "https://drken1215.github.io/algorithm/DiscreteConvexity/ConvexHullTrick/general_li_chao_tree.hpp.html"
#include <cassert>
using namespace std;

// General Li-Chao Tree (Dynamic ver.) for Pairwise Single Crossing Functions
template<class VAL, class FUNC, class X = long long> struct DynamicGeneralLiChaoTree {
    struct Node {
        int id = -1;  // function id
        Node *left = nullptr, *right = nullptr;
    };
    
    // inner values using chunk-based memory pool
    vector<unique_ptr<Node[]>> blocks;
    vector<FUNC> funcs;
    Node *root = nullptr;
    X XL, XR;
    VAL INF = numeric_limits<VAL>::max() / 2;
    
    // constructors
    explicit DynamicGeneralLiChaoTree(X xl, X xr, VAL inf = numeric_limits<VAL>::max() / 2)
    : XL(xl), XR(xr), INF(inf) {
        assert(xl < xr);
    }

    // basic functions
    void reserve_functions(size_t n) {
        funcs.reserve(n);
    }
    VAL eval(int id, X x) const {
        return funcs[id](x);
    }
    bool better(int fid, int gid, X x) const {
        VAL a = eval(fid, x), b = eval(gid, x);
        return (a < b) || (a == b && fid < gid);
    }
    void clear() {
        funcs.clear();
        blocks.clear();
        used = BLOCK;
        root = nullptr;
    }

    // insert(f), in O(log X)
    int insert(FUNC f) {
        int id = (int)funcs.size();
        funcs.push_back(std::move(f));
        insert_at(root, XL, XR, id);
        return id;
    }

    // insert_segment(l, r, f), in O(log^2 X)
    int insert_segment(FUNC f, X l, X r) {
        assert(XL <= l && l <= r && r <= XR);
        int id = (int)funcs.size();
        funcs.push_back(std::move(f));
        if (l != r) insert_segment_at(root, XL, XR, l, r, id);
        return id;
    }

    // query(x), in O(log X)
    pair<VAL, int> query(X x) const {
        assert(XL <= x && x < XR);
        VAL best = INF;
        int best_id = -1;
        Node *p = root;
        X left = XL, right = XR;
        while (p) {
            if (p->id != -1) {
                int fid = p->id;
                VAL y = eval(fid, x);
                if (best_id == -1 || y < best || (y == best && fid < best_id)) {
                    best = y, best_id = fid;
                }
            }
            if (right - left == 1) break;
            X mid = (left + right) / 2;
            if (x < mid) p = p->left, right = mid;
            else p = p->right, left = mid;
        }
        return {best, best_id};
    }

private:
    // chunk-based node allocation
    static constexpr int BLOCK = 4096;
    int used = BLOCK;
    Node *new_node() {
        if (used == BLOCK) {
            blocks.emplace_back(make_unique<Node[]>(BLOCK));
            used = 0;
        }
        return &blocks.back()[used++];
    }

    // inner insert
    void insert_at(Node *&p, X left, X right, int fid) {
        Node **cur = &p;
        while (true) {
            if (!*cur) *cur = new_node();
            Node *v = *cur;
            int gid = v->id;
            if (gid == -1) {
                v->id = fid;
                return;
            }
            bool left_better = better(fid, gid, left), right_better = better(fid, gid, right - 1);
            if (!left_better && !right_better) return;
            if (left_better && right_better) {
                v->id = fid;
                return;
            }
            X mid = (left + right) / 2;
            bool mid_better = better(fid, gid, mid);
            if (mid_better) v->id = fid, fid = gid;
            if (left_better != mid_better) cur = &v->left, right = mid;
            else cur = &v->right, left = mid;
        }
    }

    // inner insert_segment
    void insert_segment_at(Node *&p, X left, X right, X l, X r, int fid) {
        if (r <= left || right <= l) return;
        if (l <= left && right <= r) {
            insert_at(p, left, right, fid);
            return;
        }
        if (!p) p = new_node();
        X mid = (left + right) / 2;
        if (l < mid) insert_segment_at(p->left, left, mid, l, r, fid);
        if (mid < r) insert_segment_at(p->right, mid, right, l, r, fid);
    }
};

// General Li-Chao Tree (Coordinate Compression ver.) for Pairwise Single Crossing Functions
template<class VAL, class FUNC, class X = long long> struct GeneralLiChaoTree {
    // inner values
    int N, XL, SIZ;
    bool compressed = true;
    VAL INF = numeric_limits<VAL>::max() / 2;
    vector<X> xs;
    vector<int> ids;
    vector<FUNC> funcs;

    // constructors
    explicit GeneralLiChaoTree(vector<X> xs_, VAL inf = numeric_limits<VAL>::max() / 2, bool sorted = true) 
    : N((int)xs_.size()), XL(0), SIZ(1), compressed(true), INF(inf), xs(std::move(xs_)) {
        if (!sorted) {
            sort(xs.begin(), xs.end());
            xs.erase(unique(xs.begin(), xs.end()), xs.end());
        }
        while (SIZ < N) SIZ <<= 1;
        ids.assign(SIZ << 1, -1);
    }
    explicit GeneralLiChaoTree(int xl, int xr, VAL inf = numeric_limits<VAL>::max() / 2) 
    : N(xr - xl), XL(xl), SIZ(1), compressed(false), INF(inf) {
        assert(N >= 0);
        while (SIZ < N) SIZ <<= 1;
        ids.assign(SIZ << 1, -1);
    }

    // basic functions
    void reserve_functions(size_t n) {
        funcs.reserve(n);
    }
    VAL eval(int id, X x) const {
        return funcs[id](x);
    }
    bool better(int fid, int gid, X x) const {
        VAL a = eval(fid, x), b = eval(gid, x);
        return (a < b) || (a == b && fid < gid);
    }
    void clear() {
        funcs.clear();
        fill(ids.begin(), ids.end(), -1);
    }

    // insert(f), in O(log N)
    int insert(FUNC f) {
        int id = (int)funcs.size();
        funcs.push_back(std::move(f));
        if (N) insert_at(1, 0, SIZ, id);
        return id;
    }

    // insert_segment(f, l, r), in O(log^2 N)
    int insert_segment(FUNC f, X l, X r) {
        assert(l <= r);
        int id = (int)funcs.size();
        funcs.push_back(std::move(f));
        if (N == 0 || l == r) return id;
        int L = lower_bound_index(l);
        int R = lower_bound_index(r);
        if (L == R) return id;
        int a = L + SIZ, b = R + SIZ;
        while (a < b) {
            if (a & 1) {
                int v = a++;
                int depth = 31 - __builtin_clz((unsigned)v);
                int length = SIZ >> depth;
                int left = (v - (1 << depth)) * length;
                insert_at(v, left, left + length, id);
            }
            if (b & 1) {
                int v = --b;
                int depth = 31 - __builtin_clz((unsigned)v);
                int length = SIZ >> depth;
                int left = (v - (1 << depth)) * length;
                insert_at(v, left, left + length, id);
            }
            a >>= 1, b >>= 1;
        }
        return id;
    }

    // query(x), x must be in xs, in O(log N)
    pair<VAL, int> query(X x) const {
        int pos = 0;
        if (compressed) {
            auto it = lower_bound(xs.begin(), xs.end(), x);
            assert(it != xs.end() && *it == x);
            pos = int(it - xs.begin());
        } else {
            assert(X(XL) <= x && x < X(XL + N));
            pos = int(x - XL);
        }
        VAL best = INF;
        int best_id = -1;
        int v = pos + SIZ;
        while (v) {
            int fid = ids[v];
            if (fid != -1) {
                VAL y = eval(fid, x);
                if (best_id == -1 || y < best || (y == best && fid < best_id)) {
                    best = y, best_id = fid;
                }
            }
            v >>= 1;
        }
        return {best, best_id};
    }

private:
    // coordinate compression
    int lower_bound_index(X x) const {
        if (compressed) {
            return int(std::lower_bound(xs.begin(), xs.end(), x) - xs.begin());
        } else {
            if (x <= X(XL)) return 0;
            else if (x >= X(XL) + X(N)) return N;
            else return int(x - X(XL));
        }
    }

    // inner insert
    void insert_at(int v, int left, int right, int fid) {
        auto coord = [&](int i) -> X { 
            i = min(i, N - 1);
            return (compressed ? xs[i] : X(i) + X(XL));
        };
        while (true) {
            int gid = ids[v];
            if (gid == -1) {
                ids[v] = fid;
                return;
            }
            bool left_better = better(fid, gid, coord(left));
            bool right_better = better(fid, gid, coord(right - 1));
            if (!left_better && !right_better) return;
            if (left_better && right_better) {
                ids[v] = fid;
                return;
            }
            X mid = (left + right) / 2;
            bool mid_better = better(fid, gid, coord(mid));
            if (mid_better) ids[v] = fid, fid = gid;
            if (left_better != mid_better) {
                v <<= 1;
                right = mid;
            } else {
                v = v << 1 | 1;
                left = mid;
            }
        }
    }
};
#line 10 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_shortest_path_by_cht.hpp.html"

// find shortest path on DAG with Pairwise Single Crossing cost, by Li Chao Tree, O(N log N)
// vertex: 0, 1, 2, ..., N
// A(j, i) = dp[i] + f(i, j) must be Pairwise Single Crossing (must be in all 0 <= i, j <= N, including i >= j)
// Attention: Even if f is Pairwise Single Crossing, A is not necessarily Pairwise Single Crossing
// edges: (i, j), j >= start[i] (i + 1 <= start[i] <= N + 1), start is non-decreasing
template<class VAL, bool PREFER_SMALL_ID = true> 
struct MongeShortestPathByCHT {
    // results
    vector<VAL> dp;
    vector<int> cnt, prev;

    // solver
    template<class FUNC> vector<pair<VAL, int>> 
    solve(int N, const FUNC &f, const vector<int> &start, bool use_segment_insertion = true) {
        assert(N >= 0);
        assert((int)start.size() == N);
        for (int i = 0; i < N; i++) {
            assert(i + 1 <= start[i] && start[i] <= N + 1);
            if (i > 0) assert(start[i - 1] <= start[i]);
        }
        vector<pair<VAL, int>> res(N + 1, {VAL(0), -1});
        auto make_func = [&](int i) {
            return [&, i](long long j) -> VAL { return res[i].first + f(i, j); };
        };
        GeneralLiChaoTree<VAL, decltype(make_func(0))> cht(1, N + 1, numeric_limits<VAL>::max() / 2);
        int i = 0;
        for (int j = 1; j <= N; j++) {
            while (i < N && j >= start[i]) {
                if (use_segment_insertion) {
                    // 挿入する関数群が j >= start[i] の領域でのみ PSC であるとき、use_segment_insertion = true にする
                    cht.insert_segment(make_func(i), start[i], N + 1);
                } else {
                    // 挿入する関数群が全ての i, j に対して PSC であるとき、use_segment_insertion = false にする
                    cht.insert(make_func(i));
                }
                i++;
            }
            res[j] = cht.query(j);
        };

        dp.assign(N + 1, VAL(0));
        cnt.assign(N + 1, 0);
        prev.assign(N + 1, -1);
        for (int r = 1; r <= N; r++) {
            dp[r] = res[r].first;
            prev[r] = res[r].second;
            if (prev[r] != -1) cnt[r] = cnt[prev[r]] + 1;
        }
        return res;
    }
    template<class FUNC> vector<pair<VAL, int>>
    solve(int N, const FUNC &f, bool use_segment_insertion = true) {
        vector<int> start(N);
        iota(start.begin(), start.end(), 1);
        return solve(N, f, start, use_segment_insertion);
    }

    // reconstruct the shortest path
    vector<int> reconstruct(int v = -1) const {
        if (dp.empty()) return {};
        if (v == -1) v = (int)dp.size() - 1;
        assert(0 <= v && v < (int)dp.size());
        vector<int> path;
        while (v != -1) {
            assert(v == 0 ? prev[v] == -1 : 0 <= prev[v] && prev[v] < v);
            path.emplace_back(v);
            v = prev[v];
        }
        reverse(path.begin(), path.end());
        return path;
    }
};
#line 13 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_shortest_path.hpp.html"

// Monge DAG Shortest Path Wrapper
// vertex: 0, 1, 2, ..., N
template<
    class VAL,
    template<class, bool> class SOLVER = SimpleLARSCH
> 
struct MongeShortestPath {
    // results
    vector<VAL> dp;
    vector<int> cnt, prev;

    // solver (random access ver.), Monge なら辺数最小の最短路が求まる
    template<class FUNC> vector<pair<VAL, int>> solve(int N, const FUNC &f) {
        SOLVER<VAL, true> opt;
        auto res = opt.solve(N, f);
        store_results(opt);
        return res;
    }

    // solver (slide access ver.), Monge なら辺数最小の最短路が求まる
    template<class STATE, class ADD, class DEL, class GETCOST> 
    vector<pair<VAL, int>> solve(int N, const STATE &ini, const ADD &add, const DEL &del, const GETCOST &get) {
        SOLVER<VAL, true> opt;
        auto res = inner_slide_solve(opt, N, ini, add, del, get);
        store_results(opt);
        return res;
    }

    // reconstruct the shortest path
    vector<int> reconstruct(int v = -1) const {
        if (dp.empty()) return {};
        if (v == -1) v = (int)dp.size() - 1;
        assert(0 <= v && v < (int)dp.size());
        vector<int> path;
        while (v != -1) {
            assert(v == 0 ? prev[v] == -1 : 0 <= prev[v] && prev[v] < v);
            path.emplace_back(v);
            v = prev[v];
        }
        reverse(path.begin(), path.end());
        return path;
    }

    // find the lexicographically smallest / largest shortest path
    template<class FUNC>
    vector<int> find_lex_opt_path(int N, const FUNC &f, bool lex_min = true) const {
        auto rev_f = [&](int i, int j) -> VAL { return f(N - j, N - i); };
        if (lex_min) {
            SOLVER<VAL, false> opt;
            opt.solve(N, rev_f);
            return inner_reverse(N, opt.reconstruct());
        } else {
            SOLVER<VAL, true> opt;
            opt.solve(N, rev_f);
            return inner_reverse(N, opt.reconstruct());
        }
    }
    template<class STATE, class ADD, class DEL, class GETCOST>
    vector<int> find_lex_opt_path(int N, const STATE &ini, const ADD &add, const DEL &del, const GETCOST &get,
    bool lex_min = true) {
        auto rev_add = [&](STATE &st, int i) { add(st, N - 1 - i); };
        auto rev_del = [&](STATE &st, int i) { del(st, N - 1 - i); };
        if (lex_min) {
            SOLVER<VAL, false> opt;
            inner_slide_solve(opt, N, ini, rev_add, rev_del, get);
            return reverse_path(N, opt.reconstruct());
        } else {
            SOLVER<VAL, true> opt;
            inner_slide_solve(opt, N, ini, rev_add, rev_del, get);
            return reverse_path(N, opt.reconstruct());
        }
    }

    // find the min-cnt and max-cnt
    template<class FUNC>
    pair<VAL, int> find_opt_num(int N, const FUNC &f, bool cnt_min = true) const {
        if (cnt_min) {
            SOLVER<VAL, true> opt;
            opt.solve(N, f);
            return {opt.dp[N], opt.cnt[N]};
        } else {
            SOLVER<VAL, false> opt;
            opt.solve(N, f);
            return {opt.dp[N], opt.cnt[N]};
        }
    }
    template<class STATE, class ADD, class DEL, class GETCOST>
    pair<VAL, int> find_opt_num(int N, const STATE &ini, const ADD &add, const DEL &del, const GETCOST &get,
    bool cnt_min = true) {
        if (cnt_min) {
            SOLVER<VAL, true> opt;
            inner_slide_solve(opt, N, ini, add, del, get);
            return {opt.dp[N], opt.cnt[N]};
        } else {
            SOLVER<VAL, false> opt;
            inner_slide_solve(opt, N, ini, add, del, get);
            return {opt.dp[N], opt.cnt[N]};
        }
    }

private:
    // store the results from the solver
    template<class OPT> void store_results(OPT &opt) {
        dp = std::move(opt.dp);
        cnt = std::move(opt.cnt);
        prev = std::move(opt.prev);
    }

    // reverse the path
    static vector<int> inner_reverse(int N, vector<int> path) {
        for (auto &v : path) v = N - v;
        reverse(path.begin(), path.end());
        return path;
    }

    // absorb the differences in slide-access interfaces
    template<class OPT, class STATE, class ADD, class DEL, class GETCOST>
    vector<pair<VAL, int>> inner_slide_solve(
        OPT &opt, int N, const STATE &ini, const ADD &add, const DEL &del, const GETCOST &get
    ) {
        if constexpr (requires {opt.solve(N, ini, add, del, get);}) {
            return opt.solve(N, ini, add, del, get);  // simple LARSCH
        } else {
            STATE st = ini;
            auto add2 = [&](int i) { add(st, i); };
            auto del2 = [&](int i) { del(st, i); };
            auto get2 = [&]() -> VAL { return get(st); };
            if constexpr (requires {opt.solve(N, add2, del2, get2);}) {
                return opt.solve(N, add2, del2, get2);
            } else {
                static_assert(sizeof(OPT) == 0, "The solver does not support slide access.");
            }
        }
    }
};
#line 3 "https://drken1215.github.io/algorithm/Optimization/Programming/alien_trick.hpp.html"
#include <cassert>
using namespace std;

// Alien Trick (by ラグランジュ緩和)
// lag(λ): x✳︎ = argmin_{x} {f(x) + λ g(x)} としたときのペア値 {f(x✳︎), g(x✳︎)} を返す関数 (最大化の方では argmax)
// 返り値: {最適値, そのときの λ}
template<class VAL> struct AlienTrick {
    // solver
    template<class FUNC> pair<VAL, VAL> solve(const FUNC &lag, VAL K) {
        // zero check
        auto [f0, g0] = lag(VAL(0));
        if (g0 == K) return {f0, VAL(0)};

        // find an initial value of binary search (by doubling)
        VAL lo, hi, flo, fhi, glo, ghi;
        if (g0 > K) {
            lo = 0, flo = f0, glo = g0;
            tie(hi, fhi, ghi) = find_upper_lambda(lag, K);
        } else {
            hi = 0, fhi = f0, ghi = g0;
            tie(lo, flo, glo) = find_lower_lambda(lag, K);
        }
        if (glo == K) return {flo, lo};
        if (ghi == K) return {fhi, hi};
        assert(glo > K && ghi < K);

        // binary search
        // invariant: lo < hi, g(lo) > K, g(hi) < K
        while (hi - lo > VAL(1)) {
            VAL mid = (lo + hi) / 2;
            auto [fmid, gmid] = lag(mid);
            if (gmid == K) return {fmid, mid};
            if (gmid > K) lo = mid, flo = fmid, glo = gmid;
            else hi = mid, fhi = fmid, ghi = gmid;
        }

        // When the minimizer skips g(x) = K due to ties, recover the optimum from the Lagrangian dual value
        VAL reslo = flo + lo * (glo - K), reshi = fhi + hi * (ghi - K);
        if (reslo >= reshi) return {reslo, lo};
        else return {reshi, hi};
    }
    template<class FUNC> pair<VAL, VAL> minimize(const FUNC &lag, VAL K) {
        return solve(lag, K);
    }
    template<class FUNC> pair<VAL, VAL> maximize(const FUNC &lag, VAL K) {
        auto reverse_lag = [&](VAL lambda) -> pair<VAL, VAL> {
            auto [f, g] = lag(-lambda);
            return {-f, g};
        };
        auto [f, g] = solve(reverse_lag, K);
        return {-f, -g};
    }

    // in case: L <= g(x) <= R
    template<class FUNC> pair<VAL, VAL> solve(const FUNC &lag, VAL L, VAL R) {
        assert(L <= R);
        auto [f0, g0] = lag(VAL(0));
        if (L <= g0 && g0 <= R) return {f0, VAL(0)};
        if (g0 > R) return solve(lag, R);
        else return solve(lag, L);
    }
    template<class FUNC> pair<VAL, VAL> minimize(const FUNC &lag, VAL L, VAL R) {
        return solve(lag, L, R);
    }
    template<class FUNC> pair<VAL, VAL> maximize(const FUNC &lag, VAL L, VAL R) {
        auto reverse_lag = [&](VAL lambda) -> pair<VAL, VAL> {
            auto [f, g] = lag(-lambda);
            return {-f, g};
        };
        auto [f, g] = solve(reverse_lag, L, R);
        return {-f, -g};
    }

    // find lo such that g(lo) >= R
    template<class FUNC> tuple<VAL, VAL, VAL> find_lower_lambda(const FUNC &lag, VAL K) {
        auto [f0, g0] = lag(VAL(0));
        VAL lo = 0, hi = 0, flo = f0, glo = g0;
        if (glo >= K) return tie(lo, flo, glo);
        lo = VAL(-1);
        tie(flo, glo) = lag(lo);
        while (glo < K) {
            assert(lo < hi);
            VAL dif = hi - lo;
            hi = lo, lo -= VAL(2) * dif;
            tie(flo, glo) = lag(lo);
        }
        return tie(lo, flo, glo);
    }

    // find hi such that g(hi) <= L
    template<class FUNC> tuple<VAL, VAL, VAL> find_upper_lambda(const FUNC &lag, VAL K) {
        auto [f0, g0] = lag(VAL(0));
        VAL lo = 0, hi = 0, fhi = f0, ghi = g0;
        if (ghi <= K) return tie(hi, fhi, ghi);
        hi = VAL(1);
        tie(fhi, ghi) = lag(hi);
        while (ghi > K) {
            assert(lo < hi);
            VAL dif = hi - lo;
            lo = hi, hi += VAL(2) * dif;
            tie(fhi, ghi) = lag(hi);
        }
        return tie(hi, fhi, ghi);
    }
};
#line 8 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/alien_dp.hpp.html"

// Alien DP
// find the d-edges shortest path from vertex 0 on DAG by Lagrange relaxation
// vertex: 0, 1, 2, ..., N, f(i, j) must be Monge
template<
    class VAL,
    template<class, bool> class SOLVER = SimpleLARSCH
> 
struct AlienDP {
    // inner values
    MongeShortestPath<VAL, SOLVER> msp;
    AlienTrick<VAL> at;

    // solver (random access ver.)
    template<class FUNC> pair<VAL, VAL> solve(int N, const FUNC &f, int D) {
        auto lag = [&](VAL lambda) -> pair<VAL, VAL> {
            auto fg = [&](int i, int j) -> VAL { return f(i, j) + lambda; };
            vector<pair<VAL, int>> obj = msp.solve(N, fg);
            auto cnt = msp.cnt[N];
            auto res = obj.back().first - lambda * cnt;
            return {res, cnt};
        };
        return at.solve(lag, D);
    }

    // solver (slide access ver.)
    template<class STATE, class ADD, class DEL, class GETCOST> 
    pair<VAL, int> solve(int N, const STATE &ini, const ADD &add, const DEL &del, const GETCOST &get, int D) {
        auto lag = [&](VAL lambda) -> pair<VAL, VAL> {
            auto get_lag = [&](STATE &st) -> VAL { return get(st) + lambda; };
            vector<pair<VAL, int>> obj = msp.solve(N, ini, add, del, get_lag);
            auto cnt = msp.cnt[N];
            auto res = obj.back().first - lambda * cnt;
            return {res, cnt};
        };
        return at.solve(lag, D);
    }

    // debugger
    template<class FUNC> void debug(int N, const FUNC &f, VAL start = 0, VAL goal = 10) {
        auto lag = [&](VAL lambda) -> void {
            auto fg = [&](int i, int j) -> VAL { return f(i, j) + lambda; };
            const auto &dp = msp.solve(N, fg);
            auto cnt = msp.cnt[N];
            auto res = dp.back().first - lambda * cnt;
            cout << lambda << ": " << res << "(" << cnt << "); (";
            for (int i = 0; i < (int)dp.size(); i++) {
                if (i) cout << " ";
                cout << "<" << dp[i].first << ", " << dp[i].second << ">";
            }
            cout << ")" << endl;
        };
        for (VAL lambda = start; lambda <= goal; lambda++) lag(lambda);
    }
};
#line 7 "sample.cpp"

int main() {
    long long N, R;
    cin >> N >> R;
    vector<long long> A(N - 1);
    for (int i = 0; i < N - 1; i++) cin >> A[i];
    auto cost = [&](int i, int j) -> long long {
        if (j - i <= 1) return 0;
        if (i == 0) return -A[j - 2];
        else return -A[i - 1] - A[j - 2];
    };
    AlienDP<long long> ad;
    //ad.debug(N, cost);
    auto [resR, cntR] = ad.solve(N, cost, R);
    auto [resB, cntB] = ad.solve(N, cost, N - R);
    auto res = max(-resR, -resB);
    cout << res << endl;
}
