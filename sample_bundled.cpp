#line 1 "sample.cpp"
#define PROBLEM "https://judge.yosupo.jp/problem/aplusb"

#include <bits/stdc++.h>
#include <cassert>
using namespace std;

#line 3 "https://drken1215.github.io/algorithm/Others/stl_container_stream.hpp.html"
using namespace std;

// input stream
template<class T> istream& operator >> (istream &is, vector<T> &P)
{ for (int i = 0; i < (int)P.size(); ++i) cin >> P[i]; return is; }
template<class T> istream& operator >> (istream &is, deque<T> &P)
{ for (int i = 0; i < (int)P.size(); ++i) cin >> P[i]; return is; }
template<class T> istream& operator >> (istream &is, vector<vector<T>> &P)
{ for (int i = 0; i < (int)P.size(); ++i) cin >> P[i]; return is; }

// output stream
#define COUT(x) cout << #x << " = " << (x) << " (L" << __LINE__ << ")" << endl
template<class S, class T> ostream& operator << (ostream &s, const pair<S, T> &P)
{ return s << '<' << P.first << ", " << P.second << '>'; }
template<class T> ostream& operator << (ostream &s, const array<T, 2> &P)
{ return s << '<' << P[0] << "," << P[1] << '>'; }
template<class T> ostream& operator << (ostream &s, const array<T, 3> &P)
{ return s << '<' << P[0] << "," << P[1] << "," << P[2] << '>'; }
template<class T> ostream& operator << (ostream &s, const array<T, 4> &P)
{ return s << '<' << P[0] << "," << P[1] << "," << P[2] << "," << P[3] << '>'; }
template<class T> ostream& operator << (ostream &s, const vector<string> &P)
{ for (int i = 0; i < P.size(); ++i) { s << P[i] << endl; } return s; }
template<class T> ostream& operator << (ostream &s, const vector<T> &P)
{ for (int i = 0; i < P.size(); ++i) { if (i > 0) { s << " "; } s << P[i]; } return s; }
template<class T> ostream& operator << (ostream &s, const deque<T> &P)
{ for (int i = 0; i < P.size(); ++i) { if (i > 0) { s << " "; } s << P[i]; } return s; }
template<class T> ostream& operator << (ostream &s, const vector<vector<T>> &P)
{ for (int i = 0; i < P.size(); ++i) { s << endl << P[i]; } return s << endl; }
template<class T> ostream& operator << (ostream &s, const set<T> &P)
{ for (auto it : P) { s << "<" << it << "> "; } return s; }
template<class T> ostream& operator << (ostream &s, const multiset<T> &P)
{ for (auto it : P) { s << "<" << it << "> "; } return s; }
template<class T> ostream& operator << (ostream &s, const unordered_set<T> &P)
{ for (auto it : P) { s << "<" << it << "> "; } return s; }
template<class S, class T> ostream& operator << (ostream &s, const map<S, T> &P)
{ for (auto it : P) { s << "<" << it.first << "->" << it.second << "> "; } return s; }
template<class S, class T> ostream& operator << (ostream &s, const unordered_map<S, T> &P)
{ for (auto it : P) { s << "<" << it.first << "->" << it.second << "> "; } return s; }

// Yes/No
void yes(bool a) { cout << (a ? "yes" : "no") << endl; }
void YES(bool a) { cout << (a ? "YES" : "NO") << endl; }
void Yes(bool a) { cout << (a ? "Yes" : "No") << endl; }
#line 3 "https://drken1215.github.io/algorithm/Others/xorshift.hpp.html"
#include <cassert>
using namespace std;

// xorshift による乱数生成、周期は2^128-1
struct xorshift {
    unsigned int tx, ty, tz, tw;
    xorshift() : tx(123456789), ty(362436069), tz(521288629), tw(88675123) {}

    // integer
    unsigned int rand_int() {
        unsigned int tt = tx ^ (tx << 11);
        tx = ty, ty = tz, tz = tw;
        return tw = (tw ^ (tw >> 19)) ^ (tt ^ (tt >> 8));
    }
    int rand_int(int left, int right) {
        assert(left < right);
        return rand_int() % (right - left) + left;
    }
    long long rand_ll(long long left, long long right) {
        assert(left < right);
        long long a = rand_int(), b = rand_int();
        return (a * (numeric_limits<int>::max() / 2) + b) % (right - left) + left;
    }

    // double
    double rand_double() {
        return (double)rand_int() / numeric_limits<unsigned int>::max();
    }

    // random shffle
    template<class T> void shuffle(vector<T> &vec) {
        int n = (int)vec.size();
        for (int i = n - 1; i > 0; i--) {
            int k = rand_int() % (i + 1);
            swap(vec[i], vec[k]);
        }
    }
};
#line 2 "https://drken1215.github.io/algorithm/DiscreteConvexity/ConvexHullTrick/monotone_convex_hull_trick.hpp.html"
#include <cassert>
#line 5 "https://drken1215.github.io/algorithm/DiscreteConvexity/ConvexHullTrick/monotone_convex_hull_trick.hpp.html"
#include <optional>
#include <type_traits>
#line 8 "https://drken1215.github.io/algorithm/DiscreteConvexity/ConvexHullTrick/monotone_convex_hull_trick.hpp.html"
using namespace std;

// Convex Hull Trick
/*
    追加クエリの直線の傾きが単調減少 (単調非増加) の場合
 
    - insert(a, b): add y = ax + b, ならし O(1)
    - query(x): min_i{a[i]*x + b[i]}, O(log N)
    - query_monotone(x): min_i{a[i]*x + b[i]}, ならし O(1), x も単調増加 (単調非減少) であることを仮定
*/
template<
    class VAL, 
    class X = long long, 
    bool PREFER_SMALL_ID = true,
    class LARGE = conditional_t<is_floating_point_v<VAL> || is_floating_point_v<X>, long double, __int128_t>
>
struct MonotoneConvexHullTrick {
    struct Line {
        VAL a, b;
        int id;  // function id
        Line(VAL a, VAL b, int id = -1) : a(a), b(b), id(id) {}
        LARGE eval(X x) const { return LARGE(a) * LARGE(x) + LARGE(b); }
    };
    
    // constructors
    explicit MonotoneConvexHullTrick(VAL inf = numeric_limits<VAL>::max() / 2) : INF(inf) {}

    // basic functions
    bool empty() const { return lines.empty(); }
    int size() const { return (int)lines.size(); }  // 現在保持している候補直線数を返す
    void clear() { 
        iter = 0;
        lines.clear();
        last_x.reset();
    }
    
    // insert(ax + b), in amortized O(1)
    void insert(VAL a, VAL b) {
        Line l(a, b, iter++);
        assert(lines.empty() || lines.back().a >= a);
        if (!lines.empty() && lines.back().a == a) {
            if (prefer_left(LARGE(lines.back().b), LARGE(b))) return;
            lines.pop_back();
        }
        while ((int)lines.size() >= 2 && is_redundant(lines[(int)lines.size()-2], lines.back(), l)) {
            lines.pop_back();  // 不要な直線を捨てる
        }
        lines.push_back(l);
    }
    
    // query(x), in O(log N)
    pair<VAL, int> query(X x) const {
        assert(!last_x || *last_x <= x);
        if (lines.empty()) return {INF, -1};
        int low = 0, high = size() - 1;
        while (low < high) {
            int mid = low + (high - low) / 2;
            if (prefer_left(lines[mid].eval(x), lines[mid + 1].eval(x))) high = mid;
            else low = mid + 1;
        }
        return {VAL(lines[low].eval(x)), lines[low].id};
    }
    
    // クエリの単調性も成り立つ場合, in amortized O(1)
    pair<VAL, int> query_monotone(X x) {
        assert(!last_x || *last_x <= x);
        last_x = x;
        if (lines.empty()) return {INF, -1};
        auto val = lines[0].eval(x);
        while ((int)lines.size() >= 2) {
            auto nval = lines[1].eval(x);
            if (prefer_left(val, nval)) break;
            lines.pop_front();
            val = nval;
        }
        return {VAL(val), lines[0].id};
    }

private:
    // inner values
    VAL INF;
    int iter = 0;
    deque<Line> lines;
    optional<X> last_x;

    // 左側の直線と右側の直線の評価値を比較し、左側の直線を優先すべきかを判定する
    static bool prefer_left(LARGE lval, LARGE rval) {
        if constexpr (PREFER_SMALL_ID) return lval <= rval;
        else return lval < rval;
    }

    // 直線 l の挿入時に、Deque の末尾の 2 直線 p, q との位置関係を比較して、q が不要であるかを判定する
    static bool is_redundant(const Line &p, const Line &q, const Line &l) {
        return (LARGE(p.a) - LARGE(q.a)) * (LARGE(l.b) - LARGE(q.b)) 
            <= (LARGE(q.a) - LARGE(l.a)) * (LARGE(q.b) - LARGE(p.b));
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
// f(i, j) must be monotone (the leftmost argmin is not decreasing)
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
// every rectangular transition matrix searched by Monotone Minima must be monotone.
// in particular, this condition holds if f is Monge.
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
// f(i, j) must be totally monotone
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
// A(j, i) = dp[i] + f(i, j) must be totally monotone
// Attention: Even if f is totally monotone, A is not necessarily totally monotone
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
#line 12 "sample.cpp"


// Monotone Convex Hull Trick による解法
vector<int> solve_by_monotone_cht(int N, long long C, const vector<long long> &H) {
    // dp[i]: 頂点 i から終点までの最短距離
    vector<long long> dp(N);

    // nxt[i]: 辞書順最小の最短路における次頂点
    vector<int> nxt(N, -1);

    // 最大 ID を優先
    MonotoneConvexHullTrick<long long, long long, false> cht;
    for (int i = N - 1; i >= 0; --i) {
        if (i == N - 1) {
            dp[i] = 0;
        } else {
            auto [val, id] = cht.query_monotone(-H[i]);
            dp[i] = val + H[i] * H[i] + C;
            nxt[i] = N - 1 - id;  // 挿入時の ID を元の頂点番号に変換
        }
        cht.insert(H[i] * 2, dp[i] + H[i] * H[i]);
    }
    vector<int> path;
    for (int v = 0; v != -1; v = nxt[v]) path.push_back(v);
    return path;
}

// Monotone Minima による解法
vector<int> solve_by_monotone_minima(int N, long long C, const vector<long long> &H) {
    // 辺の向きと頂点番号を反転
    auto func = [&](int i, int j) -> long long {
        return (H[j] - H[i]) * (H[j] - H[i]) + C;
    };
    auto g = [&](int i, int j) -> long long {
        return func(N - 1 - j, N - 1 - i);
    };

    // 反転後の頂点番号について最大 ID を優先
    DDMonotoneMinima<long long, false> solver;
    solver.solve(N - 1, g);

    // 反転後の DAG における最短路を復元
    auto path = solver.reconstruct();

    // 元の頂点番号・経路順序に戻す
    for (auto &v : path) v = N - 1 - v;
    reverse(path.begin(), path.end());
    return path;
}

// SMAWK による解法
vector<int> solve_by_smawk(int N, long long C, const vector<long long> &H) {
    // 辺の向きと頂点番号を反転
    auto func = [&](int i, int j) -> long long {
        return (H[j] - H[i]) * (H[j] - H[i]) + C;
    };
    auto g = [&](int i, int j) -> long long {
        return func(N - 1 - j, N - 1 - i);
    };

    // 反転後の頂点番号について最大 ID を優先
    DDSMAWK<long long, false> solver;
    solver.solve(N - 1, g);

    // 反転後の DAG における最短路を復元
    auto path = solver.reconstruct();

    // 元の頂点番号・経路順序に戻す
    for (auto &v : path) v = N - 1 - v;
    reverse(path.begin(), path.end());
    return path;
}

// 単体テスト
void my_test() {
    vector<long long> input({1, 3, 4, 5, 10, 11, 12, 13});
    vector<int> correct({0, 1, 3, 4, 7});
    assert(solve_by_monotone_cht(8, 5, input) == correct);
    assert(solve_by_monotone_minima(8, 5, input) == correct);
    assert(solve_by_smawk(8, 5, input) == correct);

    xorshift rng;
    for (int iter = 0; iter < 50; iter++) {
        int N = rng.rand_int(5, 20001);
        long long C = rng.rand_ll(1, 101);
        vector<long long> H(N);
        set<long long> already;
        for (int i = 0; i < N; i++) {
            do {
                H[i] = rng.rand_int(1, 1000001);
            } while (already.count(H[i]));
            already.insert(H[i]);
        }
        sort(H.begin(), H.end());

        auto res_monotone_cht = solve_by_monotone_cht(N, C, H);
        auto res_monotone_minima = solve_by_monotone_minima(N, C, H);
        auto res_smawk = solve_by_smawk(N, C, H);
        cerr << iter << ": " << res_monotone_cht << ", " << res_monotone_minima << endl;
        assert(res_monotone_minima == res_monotone_cht);
        assert(res_smawk == res_monotone_cht);
    }
}

void librarychecker() {
    int A, B;
    cin >> A >> B;
    cout << A + B << endl;
}

int main() {
    my_test();
    librarychecker();
}
