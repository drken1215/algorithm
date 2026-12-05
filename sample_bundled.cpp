#line 1 "sample.cpp"
#define PROBLEM "https://judge.yosupo.jp/problem/aplusb"

#include <bits/stdc++.h>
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
        int id = -1;  // function id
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
    VAL INF = numeric_limits<VAL>::max() / 2;
    int iter = 0;
    deque<Line> lines;
    optional<X> last_x;

    // 左側の直線と右側の直線の評価値を比較し、左側の直線を優先すべきかを判定する
    static bool prefer_left(LARGE lval, LARGE rval) {
        if constexpr (PREFER_SMALL_ID) return lval <= rval;
        else return lval < rval;
    }

    // 直線 $l$ 挿入時に、直前に挿入した 2 直線 $p, q$ との位置関係を比較して、$q$ が不要であるかを判定する
    static bool is_redundant(const Line &p, const Line &q, const Line &l) {
        return (LARGE(p.a) - LARGE(q.a)) * (LARGE(l.b) - LARGE(q.b)) 
            <= (LARGE(q.a) - LARGE(l.a)) * (LARGE(q.b) - LARGE(p.b));
    }
};
#line 8 "sample.cpp"

vector<int> solve(int N, long long C, vector<long long> H) {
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
    for (int v = 0; v != -1; v = nxt[v]) {
        path.push_back(v);
    }
    return path;
}

void my_test() {
    assert(solve(8, 5, vector<long long>({1, 3, 4, 5, 10, 11, 12, 13})) 
        == vector<int>({-1, 1, 3, 4, 7}));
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
