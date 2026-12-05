#define PROBLEM "https://judge.yosupo.jp/problem/aplusb"

#include <bits/stdc++.h>
#include <cassert>
using namespace std;

#include "monotone_convex_hull_trick.hpp"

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
        == vector<int>({0, 1, 3, 4, 7}));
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
