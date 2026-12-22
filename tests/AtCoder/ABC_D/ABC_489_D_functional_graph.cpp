#define PROBLEM "https://atcoder.jp/contests/abc489/tasks/abc489_d"

#include <bits/stdc++.h>
using namespace std;

#include "functional_graph.hpp"

int main() {
    int N;
    cin >> N;
    vector<int> A(N);
    Graph G(N);
    for (int i = 0; i < N; i++) {
        cin >> A[i], A[i]--;
        G.add_edge(i, A[i]);
    }
    FunctionalGraph fg(G);
    int res = 0;
    for (auto cycle : fg.cycles) res += cycle.size();
    cout << res << endl;
}
