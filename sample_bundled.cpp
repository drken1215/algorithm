#line 1 "sample.cpp"
#define PROBLEM "https://atcoder.jp/contests/dp/tasks/dp_z"

#line 2 "https://drken1215.github.io/algorithm/Others/infty.hpp.html"
#include <bits/stdc++.h>
#include <cassert>
using namespace std;

template<class T> constexpr T INFTY = [] {
    static_assert(!std::is_same_v<T, T>, "INFTY<T> is not defined");
    return T{};
}();
template<> constexpr int INFTY<int> = numeric_limits<int>::max() / 2;
template<> constexpr long long INFTY<long long> = numeric_limits<long long>::max() / 2;
template<> constexpr __int128 INFTY<__int128> = numeric_limits<__int128>::max() / 2;
template<> constexpr uint32_t INFTY<uint32_t> = (uint32_t)INFTY<int>;
template<> constexpr uint64_t INFTY<uint64_t> = (uint64_t)INFTY<long long>;
template<> constexpr unsigned __int128 INFTY<unsigned __int128> = INFTY<__int128>;
template<> constexpr double INFTY<double> = (double)INFTY<__int128>;
template<> constexpr long double INFTY<long double> = (long double)INFTY<__int128>;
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
    - query(x): min_i{a[i]*x + b}, O(log N)
    - query_monotone(x): min_i{a[i]*x + b}, ならし O(1), x も単調増加 (単調非減少) であることを仮定
*/
template<
class VAL, 
class X = long long, 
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
            // 傾きが等しい場合には切片が小さい直線だけを残す
            if (lines.back().b <= b) return;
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
            if (lines[mid].eval(x) >= lines[mid + 1].eval(x)) low = mid + 1;
            else high = mid;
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
            if (val < nval) break;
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

    static bool is_redundant(const Line &p, const Line &q, const Line &l) {
        return (LARGE(p.a) - LARGE(q.a)) * (LARGE(l.b) - LARGE(q.b)) 
            <= (LARGE(q.a) - LARGE(l.a)) * (LARGE(q.b) - LARGE(p.b));
    }
};
#line 5 "sample.cpp"

// AtCoder EDPC Z - Frog 3
/*
    H は単調増加数列
    chmin(dp[j], dp[i] + (H[j] - H[i])^2 + C)
    i -> j のコスト：(H[j] - H[i])^2 ...... 差の凸関数は Monge
    スタート: 0, ゴール: N-1
*/
int main() {
    long long N, C;
    cin >> N >> C;
    vector<long long> H(N), dp2(N, INFTY<long long>);
    for (int i = 0; i < N; i++) cin >> H[i];

    /*
    　　dp[i] = min_j(dp[j] + (H[j] - H[i])² + C)
    　　dp2[i] = dp[i] + H[i]² とすると
    　　dp2[i] = min_j(-2 H[j] × H[i] + dp2[j]) + 2 H[i]² + C
    */
    dp2[0] = H[0] * H[0];
    MonotoneConvexHullTrick<long long> cht;
    cht.insert(-H[0] * 2, dp2[0]);
    for (int i = 1; i < N; i++) {
        auto [val, id] = cht.query_monotone(H[i]);
        dp2[i] = min(dp2[i], val + H[i] * H[i] * 2 + C);
        cht.insert(-H[i] * 2, dp2[i]);
    }
    long long res = dp2[N-1] - H[N-1] * H[N-1];
    cout << res << endl;
}
