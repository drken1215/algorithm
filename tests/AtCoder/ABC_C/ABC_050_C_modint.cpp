#define PROBLEM "https://atcoder.jp/contests/abc050/tasks/arc066_a"

#include <bits/stdc++.h>
using namespace std;

#include "modint.hpp"

int main() {
    // modint
    using mint = Fp<1000000007>;

    // 入力を受け取り、A をソートする
    int N;
    cin >> N;
    vector<int> A(N);
    for (int i = 0; i < N; i++) cin >> A[i];
    sort(A.begin(), A.end());

    // A をソートしたときにどうなるべきであるかは N のみによって決まる。それを満たすかを判定する
    vector<int> correct;
    if (N % 2 == 1) correct.push_back(0);
    int val = (N % 2 == 0 ? 1 : 2);
    for (int i = 0; i < N / 2; i++, val += 2) {
        correct.push_back(val);
        correct.push_back(val);
    }
    if (A != correct) cout << 0 << endl;
    else cout << mint(2).pow(N / 2) << endl;
}
