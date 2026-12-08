#line 1 "sample.cpp"
#define PROBLEM "https://judge.yosupo.jp/problem/aplusb"

/*
    EDPC Z - Frog 3 について、コストを最小化する経路のうち、辞書順最小のものを求める
*/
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
#line 3 "https://drken1215.github.io/algorithm/DiscreteConvexity/ConvexHullTrick/convex_hull_trick_all.hpp.html"
#include <cassert>
using namespace std;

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
#line 3 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_all.hpp.html"
#include <cassert>
using namespace std;

#line 3 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_checker.hpp.html"
#include <cassert>
using namespace std;

// check whether N x M matrix f is Monge or not, in O(NM)
template<class FUNC> bool is_monge
(int N, int M, const FUNC &f, bool upper_triangular = false, bool output_detail = true) {
    assert(N > 0 && M > 0);
    for (int i = 0; i + 1 < N; i++) {
        for (int j = (upper_triangular ? i+2 : 0); j + 1 < M; j++) {
            auto f00 = f(i, j), f01 = f(i, j + 1), f10 = f(i + 1, j), f11 = f(i + 1, j + 1);
            if (f00 + f11 > f10 + f01) {
                if (output_detail) {
                    cout << "Not Monge! " << endl;
                    cout << "f(" << i << ", " << j << ") = " << f(i, j) << ", ";
                    cout << "f(" << i << ", " << j + 1 << ") = " << f(i, j + 1) << endl;
                    cout << "f(" << i + 1 << ", " << j << ") = " << f(i + 1, j) << ", ";
                    cout << "f(" << i + 1 << ", " << j + 1 << ") = " << f(i + 1, j + 1) << endl;
                }
                return false;
            }
        }
    }
    return true;
}

// check whether N x M matrix f is anti-Monge or not, in O(NM)
template<class FUNC> bool is_anti_monge
(int N, int M, const FUNC &f, bool upper_triangular = false, bool output_detail = true) {
    assert(N > 0 && M > 0);
    for (int i = 0; i + 1 < N; i++) {
        for (int j = (upper_triangular ? i+2 : 0); j + 1 < M; j++) {
            auto f00 = f(i, j), f01 = f(i, j + 1), f10 = f(i + 1, j), f11 = f(i + 1, j + 1);
            if (f00 + f11 < f10 + f01) {
                if (output_detail) {
                    cout << "Not anti-Monge! " << endl;
                    cout << "f(" << i << ", " << j << ") = " << f(i, j) << ", ";
                    cout << "f(" << i << ", " << j + 1 << ") = " << f(i, j + 1) << endl;
                    cout << "f(" << i + 1 << ", " << j << ") = " << f(i + 1, j) << ", ";
                    cout << "f(" << i + 1 << ", " << j + 1 << ") = " << f(i + 1, j + 1) << endl;
                }
                return false;
            }
        }
    }
    return true;
}
#line 3 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_shortest_path.hpp.html"
#include <cassert>
using namespace std;

#line 2 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/simple_larsch.hpp.html"
#include <cassert>
#line 8 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/simple_larsch.hpp.html"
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
        
        // find cnt and ress
        vector<pair<VAL, int>> res(N + 1, {VAL(0), -1});
        for (int r = 1; r <= N; r++) {
            assert(0 <= prev[r] && prev[r] < r);
            cnt[r] = cnt[prev[r]] + 1;
            res[r] = {dp[r], prev[r]};
        }
        return res;
    }
};
#line 3 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/larsch.hpp.html"
#include <cassert>
using namespace std;

// LARSCH, in O(N)
// vertex: 0, 1, 2, ..., N
// f(i, j) must be Monge (Then, A(j, i) = dp[i] + f(i, j) is also Monge)
template<class VAL, class FUNC, bool PREFER_SMALL_ID = true> 
struct SubLARSCH {
    struct RowReduce;
    struct ColReduce;
    struct ColMap {
        const ColMap* parent = nullptr;
        const vector<int> *v = nullptr;
        constexpr int mapping(int i) const {
            int x = (v ? (*v)[i] : i);
            return (parent ? parent->mapping(x) : x);
        }
    };
    struct Eval {
        const FUNC *f = nullptr;
        long long a = 1, b = 0;  // row = a * i + b
        const ColMap *cm = nullptr;
        constexpr VAL operator () (int i, int j) const {
            int i2 = int(a * i + b), j2 = (cm ? cm -> mapping(j) : j);
            return (*f)(i2, j2);
        }
    };
    struct RowReduce {
        int N;
        Eval e;
        int cur_row = 0, state = 0;
        unique_ptr<ColReduce> rec;
        constexpr RowReduce(int N_, const Eval &e_) : N(N_), e(e_) {
            int M = N / 2;
            if (M > 0) {
                Eval e2 = e;
                e2.a = e.a * 2, e2.b = e.a + e.b;
                rec = make_unique<ColReduce>(M, e2);
            }
        }
        constexpr void reset() {
            cur_row = 0, state = 0;
            if (rec) rec->reset();
        }
        int get_argmin() {
            int i = cur_row++;
            if (!(i & 1)) {
                int prev = state, next = (i + 1 == N ? N - 1 : rec->get_argmin());
                state = next;
                int res = prev;
                for (int j = prev + 1; j <= next; j++) {
                    if (e(i, res) > e(i, j)) res = j;
                }
                return res;
            } else {
                return (e(i, state) <= e(i, i) ? state : i);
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
        constexpr ColReduce(int N_, const Eval &e_) 
        : N(N_), e(e_), cols(), cm{e.cm, &cols}, rec(N_, Eval{e.f, e.a, e.b, &cm}) {
            cols.reserve(N);
        } 
        constexpr void reset() {
            cur_row = 0;
            cols.clear();
            rec.reset();
        }
        constexpr void push_col(int i, int j) {
            while (!cols.empty()) {
                int siz = (int)cols.size();
                if (siz == i) break;
                int last = cols.back();
                if (e(siz - 1, last) > e(siz - 1, j)) cols.pop_back();
                else break;
            }
            if ((int)cols.size() != N) cols.emplace_back(j);
        }
        constexpr int get_argmin() {
            int i = cur_row++;
            if (i == 0) {
                cols.clear();
                cols.emplace_back(0);
            } else {
                push_col(i, i * 2 - 1);
                push_col(i, i * 2);
            }
            return cols[rec.get_argmin()];
        }
    };

    FUNC f;
    ColMap root_cm;
    Eval root_eval;
    unique_ptr<RowReduce> base;
    explicit SubLARSCH(int N_, const FUNC &f_) 
    : f(std::move(f_)), root_cm{nullptr, nullptr}, root_eval{&f, 1, 0, &root_cm} {
        base = make_unique<RowReduce>(N_, root_eval);
    }
    constexpr void reset() {
        base->reset();
    }
    constexpr int get_argmin() {
        return base->get_argmin();
    }
};

template<class VAL, bool PREFER_SMALL_ID = true> struct LARSCH {
    VAL INF = numeric_limits<VAL>::max() / 2;
    int CNT_INF = numeric_limits<int>::max() / 2;

    // results
    vector<VAL> dp;
    vector<int> cnt, prev;

    // solver
    template<class FUNC> vector<pair<VAL, int>> solve(int N, const FUNC &f) {
        dp.assign(N + 1, INF);
        cnt.assign(N + 1, CNT_INF);
        prev.assign(N + 1, 0);
        vector<pair<VAL, int>> res(N + 1, make_pair(numeric_limits<VAL>::max() / 2, -1));
        dp[0] = 0, cnt[0] = 0, res[0].first = 0;
        auto f2 = [&](int i, int j) -> VAL {
            i++;
            if (i <= j) return INF;
            else return dp[j] + f(j, i);
        };
        SubLARSCH<VAL, decltype(f2), PREFER_SMALL_ID> lar(N, f2);
        for (int r = 1; r <= N; r++) {
            int l = lar.get_argmin();
            dp[r] = dp[l] + f(l, r);
            prev[r] = l;
            cnt[r] = cnt[l] + 1;
        }
        for (int r = 1; r <= N; r++) res[r] = {dp[r], prev[r]};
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
#line 10 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_shortest_path.hpp.html"

// Monge Shortest Path Wrapper
// vertex: 0, 1, 2, ..., N
// f(i, j) must be Monge (Then, A(j, i) = dp[i] + f(i, j) is also Monge)
template<class VAL, bool PREFER_SMALL_ID = true>
struct MongeShortestPath {
    // results
    vector<VAL> dp;
    vector<int> cnt, prev;

    // solver (random access ver)
    template<class FUNC> vector<pair<VAL, int>> solve(int N, const FUNC &f, const string solver = "simple_larsch") {
        vector<pair<VAL, int>> res(N + 1);
        if (solver == "simple_larsch") {
            SimpleLARSCH<VAL, PREFER_SMALL_ID> opt;
            res = opt.solve(N, f);
            dp = opt.dp, cnt = opt.cnt, prev = opt.prev;
        } else if (solver == "larsch") {
            LARSCH<VAL, PREFER_SMALL_ID> opt;
            res = opt.solve(N, f);
            dp = opt.dp, cnt = opt.cnt, prev = opt.prev;
        } else if (solver == "monotone") {
            DDMonotoneMinima<VAL, PREFER_SMALL_ID> opt;
            res = opt.solve(N, f);
            dp = opt.dp, cnt = opt.cnt, prev = opt.prev;
        } else if (solver == "smawk") {
            DDSMAWK<VAL, PREFER_SMALL_ID> opt;
            res = opt.solve(N, f);
            dp = opt.dp, cnt = opt.cnt, prev = opt.prev;
        } else {
            cout << "no solver" << endl;
            assert(true);
        }
        return res;
    }

    // solver (slide access ver)
    template<class STATE, class ADD, class DEL, class GETCOST> vector<pair<VAL, int>> solve
    (int N, const STATE &ini, const ADD &add, const DEL &del, const GETCOST &get, const string solver = "simple_larsch") {
        vector<pair<VAL, int>> res;
        if (solver == "simple_larsch") {
            SimpleLARSCH<VAL, PREFER_SMALL_ID> opt;
            res = opt.solve(N, ini, add, del, get);
            dp = opt.dp, cnt = opt.cnt, prev = opt.prev;
        } else if (solver == "monotone") {
            DDMonotoneMinima<VAL, PREFER_SMALL_ID> opt;
            STATE st = ini;
            int left = 0, right = 0;
            auto f = [&](int i, int j) -> long long {
                while (left < i) del(st, left++);
                while (i < left) add(st, --left);
                while (right < j) add(st, right++);
                while (j < right) del(st, --right);
                return get(st);
            };
            res = opt.solve(N, f);
            dp = opt.dp, cnt = opt.cnt, prev = opt.prev;
        } else {
            cout << "no solver" << endl;
            assert(true);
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
#line 3 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_shortest_path_by_cht.hpp.html"
#include <cassert>
using namespace std;

#line 7 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_shortest_path_by_cht.hpp.html"

// find shortest path on DAG with Pairwise Single Crossing cost, by Li Chao Tree, O(N log N)
// vertex: 0, 1, 2, ..., N
// A(j, i) = dp[i] + f(i, j) must be Pairwise Single Crossing (must be in all 0 <= i, j <= N, including i >= j)
// Attention: Even if f is Pairwise Single Crossing, A is not necessarily Pairwise Single Crossing
// edges: (i, j), j >= start[i] (i + 1 <= start[i] <= N + 1), start is non-decreasing
template<class VAL, class FUNC> vector<pair<VAL, int>> MongeShortestPathByCHT
(int N, const FUNC &f, const vector<int> &start, bool use_segment_insertion = true) {
    assert((int)start.size() == N);
    for (int i = 0; i < N; i++) {
        assert(i + 1 <= start[i] && start[i] <= N + 1);
        if (i > 0) assert(start[i - 1] <= start[i]);
    }
    VAL INF = numeric_limits<VAL>::max() / 2;
    vector<pair<VAL, int>> dp(N + 1, make_pair(numeric_limits<VAL>::max() / 2, -1));
    auto make_func = [&](int i) {
        return [&, i](long long j) -> VAL { return dp[i].first + f(i, j); };
    };
    GeneralLiChaoTree<VAL, decltype(make_func(0))> cht(1, N + 1, INF);
    dp[0].first = 0;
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
        dp[j] = cht.query(j);
    };
    return dp;
}
template<class VAL, class FUNC> vector<pair<VAL, int>> MongeShortestPathByCHT
(int N, const FUNC &f, bool use_segment_insertion = true) {
    vector<int> start(N);
    for (int i = 0; i < N; i++) start[i] = i + 1;
    return MongeShortestPathByCHT<VAL>(N, f, start, use_segment_insertion);
}
#line 3 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_enum_d_shortest_paths.hpp.html"
#include <cassert>
using namespace std;

#line 8 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_enum_d_shortest_paths.hpp.html"

// find the d-edges shortest path for d = 1, 2, ..., D, in O(ND)
// vertex: 0, 1, 2, ..., N
// f(i, j) must be Monge (Then, A(j, i) = dp[i] + f(i, j) is also Monge)
// you can choose SMAWK (random access) or Monotone Minima (slide access)
template<class VAL> struct MongeShortestPathWithDEdges {
    VAL INF = numeric_limits<VAL>::max() / 2;

    // solver (random access ver)
    template<class FUNC> vector<vector<pair<VAL, int>>> solve(int N, const FUNC &f, int D, const string &solver = "smawk") {
        assert(D <= N);
        vector<vector<pair<VAL, int>>> res(N + 1, vector<pair<VAL, int>>(D + 1, make_pair(INF, -1)));
        vector<VAL> dp(N + 1, INF);
        res[0][0].first = 0, dp[0] = 0;
        auto f2 = [&](int i, int j) -> VAL { return (j < i ? dp[j] + f(j, i) : INF); };
        for (int d = 1; d <= D; d++) {
            vector<pair<VAL, int>> tmp;
            if (solver == "smawk") tmp = SMAWK<VAL>(N + 1, N + 1, f2);
            else if (solver == "monotone") tmp = MonotoneMinima<VAL>(N + 1, N + 1, f2);
            else {
                cout << "no solver" << endl;
                assert(true);
            } 
            for (int i = d; i <= N; i++) {
                dp[i] = tmp[i].first;
                res[i][d] = tmp[i];
            }
        }
        return res;
    }

    // solver (slide access ver)
    template<class ADD, class DEL, class GETCOST> vector<vector<pair<VAL, int>>> solve
    (int N, const ADD &add, const DEL &del, const GETCOST &get, int D, const string &solver = "monotone") {
        assert(D <= N);
        vector<vector<pair<VAL, int>>> res(N + 1, vector<pair<VAL, int>>(D + 1, make_pair(INF, -1)));
        vector<VAL> dp(N + 1, INF);
        res[0][0].first = 0, dp[0] = 0;
        int left = 0, right = 0;
        auto f = [&](int i, int j) -> long long {
            while (left < i) del(left++);
            while (i < left) add(--left);
            while (right < j) add(right++);
            while (j < right) del(--right);
            return get();
        };
        auto f2 = [&](int i, int j) -> VAL { return (j < i ? dp[j] + f(j, i) : INF); };
        for (int d = 1; d <= D; d++) {
            vector<pair<VAL, int>> tmp;
            if (solver == "monotone") tmp = MonotoneMinima<VAL>(N + 1, N + 1, f2);
            else {
                cout << "no solver" << endl;
                assert(true);
            } 
            for (int i = d; i <= N; i++) {
                dp[i] = tmp[i].first;
                res[i][d] = tmp[i];
            }
        }
        return res;
    }
};
#line 3 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/alien_dp.hpp.html"
#include <cassert>
using namespace std;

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
template<class VAL> struct AlienDP {
    // inner values
    MongeShortestPath<VAL> msp;
    AlienTrick<VAL> at;

    // solver (random access ver.)
    template<class FUNC> pair<VAL, VAL> solve(int N, const FUNC &f, int D, const string &solver = "simple_larsch") {
        auto lag = [&](VAL lambda) -> pair<VAL, VAL> {
            auto fg = [&](int i, int j) -> VAL { return f(i, j) + lambda; };
            vector<pair<VAL, int>> obj = msp.solve(N, fg, solver);
            auto cnt = msp.cnt[N];
            auto res = obj.back().first - lambda * cnt;
            return {res, cnt};
        };
        return at.solve(lag, D);
    }

    // solver (slide access ver.)
    template<class STATE, class ADD, class DEL, class GETCOST> pair<VAL, int> solve
    (int N, const STATE &ini, const ADD &add, const DEL &del, const GETCOST &get, int D, const string &solver = "simple_larsch") {
        auto lag = [&](VAL lambda) -> pair<VAL, VAL> {
            auto get_lag = [&](STATE &st) -> VAL { return get(st) + lambda; };
            vector<pair<VAL, int>> obj = msp.solve(N, ini, add, del, get_lag, solver);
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
#line 3 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/anti_monge_dd_smawk.hpp.html"
#include <cassert>
using namespace std;

#line 7 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/anti_monge_dd_smawk.hpp.html"

// find shortest path on DAG with anti-Monge cost, by D&D SMAWK, O(NK log N)
// vertex: 0, 1, 2, ..., N
// f(i, j) must be anti-Monge in j >= i + K
// Then, A(j, i) = dp[i] + f(i, j) is also anti-Monge
// slide access NG
template<class VAL, class FUNC> vector<pair<VAL, int>> antiMongeDDSMAWK(int N, const FUNC &f, int K = 1) {
    assert(K >= 1);
    const VAL INF = numeric_limits<VAL>::max() / 4;
    vector<pair<VAL, int>> res(N + 1, make_pair(INF, -1));
    vector<pair<VAL, int>> tmp(N + 1, {INF, -1});
    res[0].first = VAL(0);
    auto relax = [&](int i, int j) -> void {
        if (i != 0 && res[i].second == -1) return;
        VAL val = res[i].first + f(i, j);
        if (val < res[j].first) res[j] = {val, i};
    };
    auto rec = [&](auto &&rec, int left, int right) -> void {
        if (right - left <= 1) return;
        int mid = (left + right) / 2, border = min(right, mid + K - 1);
        rec(rec, left, mid);
        for (int j = mid; j < border; j++) {
            for (int i = left; i < mid && i <= j - K; i++) relax(i, j);
        }
        if (border < right) {
            vector<int> X, Y;
            for (int j = border; j < right; j++) X.push_back(j);
            for (int i = mid - 1; i >= left; i--) {
                if (i == 0 || res[i].second != -1) Y.push_back(i);
            }
            if (!Y.empty()) {
                vector<int> cols(Y.size());
                iota(cols.begin(), cols.end(), 0);
                auto f2 = [&](int j, int k) -> VAL { return res[Y[k]].first + f(Y[k], j); };
                SMAWKRec(X, cols, f2, tmp);
                for (auto x : X) {
                    if (tmp[x].first < res[x].first) res[x] = {tmp[x].first, Y[tmp[x].second]};
                }
            }
        }
        rec(rec, mid, right);
    };
    rec(rec, 0, N + 1);
    return res;
}
#line 3 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/knuth_yao.hpp.html"
#include <cassert>
using namespace std;

// f: Monge, interval monotone ((N+1) x (N+1))
// dp[i][j] = min_{i <= k < j} (dp[i][k] + dp[k][j]) + f(i, j), in O(N^2)
template<class VAL, class FUNC> VAL KnuthYao(int N, const FUNC &f) {
    VAL INF = numeric_limits<VAL>::max() / 2;
    vector<vector<VAL>> dp(N+1, vector<VAL>(N+1, INF));
    vector<vector<int>> K(N+1, vector<int>(N+1, -1));

    for (int i = 0; i <= N; i++) {
        dp[i][i] = 0, K[i][i] = i;
        if (i < N) dp[i][i+1] = f(i, i+1), K[i][i+1] = i;
    }
    for (int between = 2; between <= N; between++) {
        for (int i = 0; i + between <= N; i++) {
            int j = i + between;
            for (int k = K[i][j-1]; k <= K[i+1][j]; k++) {
                VAL tmp = dp[i][k] + dp[k][j] + f(i, j);
                if (dp[i][j] > tmp) {
                    dp[i][j] = tmp;
                    K[i][j] = k;
                }   
            }
        }
    }
    return dp[0][N];
}
#line 3 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/monge_min_plus_composition.hpp.html"
#include <cassert>
using namespace std;

// C[i][j] = min_{i <= k < j} (A[i][k] + B[k][j])
// A, B: 上三角 (N+1) x (N+1) Monge
template<class VAL, class FUNCA, class FUNCB> vector<vector<VAL>> min_plus_composition
(int N, const FUNCA &A, const FUNCB &B) {
    VAL INF = numeric_limits<VAL>::max() / 2;
    vector<vector<VAL>> res(N+1, vector<VAL>(N+1, INF));
    vector<int> argmin(N+1);
    for (int i = 0; i <= N; i++) res[i][i] = A(i, i) + B(i, i), argmin[i] = i;
    for (int s = 1; s <= N; s++) {
        vector<int> argmin2(N + 1 - s);
        for (int i = 0; i <= N - s; i++) {
            int j = i + s, p = argmin[i], q = argmin[i + 1];
            for (int k = p; k <= q; k++) {
                if (res[i][j] > A(i, k) + B(k, j)) {
                    res[i][j] = A(i, k) + B(k, j);
                    argmin2[i] = k;
                }
            }
        }
        swap(argmin, argmin2);
    }
    return res;
}
#line 14 "sample.cpp"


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

// noshi's simple LARSH による解法
vector<int> solve_by_simple_larsch(int N, long long C, const vector<long long> &H) {
    // 辺の向きと頂点番号を反転
    auto func = [&](int i, int j) -> long long {
        return (H[j] - H[i]) * (H[j] - H[i]) + C;
    };
    auto g = [&](int i, int j) -> long long {
        return func(N - 1 - j, N - 1 - i);
    };

    // 反転後の頂点番号について最大 ID を優先
    SimpleLARSCH<long long, false> solver;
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
    assert(solve_by_simple_larsch(8, 5, input) == correct);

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
        auto res_simple_larsch = solve_by_simple_larsch(N, C, H);
        //cerr << iter << ": " << res_monotone_cht << ", " << res_monotone_minima << endl;
        assert(res_monotone_minima == res_monotone_cht);
        assert(res_smawk == res_monotone_cht);
        assert(res_simple_larsch == res_monotone_cht);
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
