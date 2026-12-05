#pragma once
#include <cassert>
#include <deque>
#include <limits>
#include <optional>
#include <type_traits>
using namespace std;

// Convex Hull Trick
/*
    追加クエリの直線の傾きが単調減少 (単調非増加) の場合
 
    - insert(a, b): add y = ax + b, ならし O(1)
    - query(x): min_i{a[i]*x + b}, O(log N)
    - query_monotone(x): min_i{a[i]*x + b}, ならし O(1), x も単調増加 (単調非減少) であることを仮定
*/
template<class VAL, class X = long long, class LARGE = __int128_t> struct MonotoneConvexHullTrick {
    struct Line {
        VAL a, b;
        int id = -1;  // function id
        Line(VAL a, VAL b, int id = -1) : id(id), a(a), b(b) {}
        LARGE eval(X x) const { return LARGE(a) * x + b; }
    };

    // inner values
    VAL INF = numeric_limits<VAL>::max() / 2;
    int iter = 0;
    deque<Line> lines;
    optional<X> last_x;
    
    // constructors
    explicit MonotoneConvexHullTrick(VAL inf = numeric_limits<VAL>::max() / 2) : INF(inf) {}

    // basic functions
    bool empty() const { return lines.empty(); }
    int size() const { return (int)lines.size(); }
    void clear() { iter = 0, lines.clear(), last_x.reset(); }
    
    // insert(ax + b), in amotized O(1)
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
    
    // クエリの単調性も成り立つ場合, in amotized O(1)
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
        return {val, lines[0].id};
    }

private:
    static bool is_redundant(const Line &p, const Line &q, const Line &l) {
        return (LARGE(p.a) - q.a) * (LARGE(l.b) - q.b) <= (LARGE(q.a) - l.a) * (LARGE(q.b) - p.b);
    }
};
