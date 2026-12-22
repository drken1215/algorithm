#define PROBLEM "https://atcoder.jp/contests/abc256/tasks/abc256_e"

#include <bits/stdc++.h>
using namespace std;

#include "functional_graph.hpp"

int main() {
    int N;
    cin >> N;
    long long res = 0;
    Graph<long long> G(N);
    vector<long long> X(N), C(N);
    for (int i = 0; i < N; i++) cin >> X[i], X[i]--;
    for (int i = 0; i < N; i++) cin >> C[i];
    for (int i = 0; i < N; i++) G.add_edge(i, X[i], C[i]);
    FunctionalGraph fg(G);
    for (const auto &cycle : fg.cycles) {
        long long sub = 1LL << 60;
        for (const auto &e : cycle) sub = min(sub, e.val);
        res += sub;
    }
    cout << res << endl;
}
