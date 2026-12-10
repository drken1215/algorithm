#define PROBLEM "https://yukicoder.me/problems/no/225"

#include <bits/stdc++.h>
using namespace std;

#include "edit_distance.hpp"

int main() {
    int N, M;
    string S, T;
    cin >> N >> M >> S >> T;
    cout << find_edit_distance(S, T) << endl;
}
