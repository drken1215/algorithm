#define PROBLEM "https://yukicoder.me/problems/no/3888"

#include <bits/stdc++.h>
using namespace std;

#include "stl_container_stream.hpp"

int main() {
    int T;
    cin >> T;
    while (T--) {
        int M, D, h, m;
        cin >> M >> D >> h >> m;
        Yes(M == 12 && (D == 23 || D == 24) && h >= 18 && h < 22);
    }
}
