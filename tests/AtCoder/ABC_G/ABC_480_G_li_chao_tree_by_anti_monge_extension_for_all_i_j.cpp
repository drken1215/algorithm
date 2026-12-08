#define PROBLEM "https://atcoder.jp/contests/abc480/tasks/abc480_g"

#include <bits/stdc++.h>
using namespace std;

#include "sparse_table.hpp"
#include "monge_shortest_path_by_cht.hpp"

// Li Chao Tree の内部で区間挿入を用いず、普通の挿入を用いる
// func(i, j) の定義域全体に anti-Monge 性を拡張する方針の解法
// たとえ query で参照されるのが j >= start[i] のみであったとしても、
// j < start[i] や j < i を満たす i, j に対しても anti-Monge でなければならない
// 計算量は O(N log N)
int main() {
    int N;
    cin >> N;
    long long INF = numeric_limits<long long>::max() / 2;
    long long M = numeric_limits<long long>::max() / (N * 3);
    vector<long long> A(N);
    for (int i = 0; i < N; ++i) cin >> A[i];
    SparseTable<long long> stmi(A);
    SparseTable<long long> stma(A, [&](long long p, long long q){return max(p, q);});

    // Li Chao Tree は、通常、全定義域に anti-Monge 性を拡張する必要がある！！
    // もしくは、定義域を制限した区間挿入を使う
    auto func = [&](int l, int r) -> long long { 
        if (r < l + 2) return -M * ((l + 1 - r) * 2 + 1);
        else return stma.get(l, r) - stmi.get(l, r);
    };
    //assert(is_anti_monge(N + 1, N + 1, func));
    
    vector<int> start(N);
    for (int i = 0; i < N; i++) start[i] = i + 2;  // 辺 (i, i + 1) は禁止
    MongeShortestPathByCHT<long long> opt;
    auto res = opt.solve(N, func, start);
    cout << res.back().first << endl;
}
