#define PROBLEM "https://atcoder.jp/contests/abc127/tasks/abc127_f"

#include <bits/stdc++.h>
using namespace std;

#include "slope_trick.hpp"

int main() {
    SlopeTrick<long long> st;
    long long Q, typ, a, b;
    cin >> Q;
    for (int iter = 0; iter < Q; iter++) {
        cin >> typ;
        if (typ == 1) {
            cin >> a >> b;
            st.add_abs(a), st.add_const(b);
        } else {
            cout << st.get_argmin().first << " " << st.get_min() << endl;
        }
    }
}