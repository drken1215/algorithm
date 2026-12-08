#line 1 "sample.cpp"
#define PROBLEM "https://atcoder.jp/contests/dp/tasks/dp_z"

#include <bits/stdc++.h>
using namespace std;

#line 2 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/larsch.hpp.html"
#include <cassert>
#line 7 "https://drken1215.github.io/algorithm/DiscreteConvexity/Monge/larsch.hpp.html"
using namespace std;

// LARSCH, in O(N)
// vertex: 0, 1, 2, ..., N
// f(i, j) must be triangular totally monotone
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
#line 7 "sample.cpp"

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
    vector<long long> H(N);
    for (long long i = 0; i < N; i++) cin >> H[i];
    auto func = [&](int i, int j) -> long long {
        return (H[j] - H[i]) * (H[j] - H[i]) + C;
    };
    LARSCH<long long> opt;
    auto res = opt.solve(N-1, func);
    cout << res[N-1].first << endl;
}
