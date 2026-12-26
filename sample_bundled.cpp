#line 1 "sample.cpp"
#include <bits/stdc++.h>
using namespace std;

#line 3 "https://drken1215.github.io/algorithm/DataStructure/BIT/bit.hpp.html"
#include <cassert>
using namespace std;

// BIT
template <class Abel> struct BIT {
    Abel UNITY_SUM = 0;
    vector<Abel> dat;
    
    // [0, n)
    BIT(int n, Abel unity = 0) : UNITY_SUM(unity), dat(n, unity) { }
    void init(int n) {
        dat.assign(n, UNITY_SUM);
    }
    int size() const {
        return (int)dat.size();
    }
    
    // a is 0-indexed
    inline void add(int a, Abel x) {
        for (int i = a; i < (int)dat.size(); i |= i + 1)
            dat[i] = dat[i] + x;
    }
    
    // [0, a), a is 0-indexed, [a, b), a and b are 0-indexed
    inline Abel sum(int a) const {
        Abel res = UNITY_SUM;
        for (int i = a - 1; i >= 0; i = (i & (i + 1)) - 1)
            res = res + dat[i];
        return res;
    }
    inline Abel sum(int a, int b) const {
        return sum(b) - sum(a);
    }
    inline Abel operator [] (int i) const {
        return sum(i, i + 1);
    }
    
    // debug
    friend ostream& operator << (ostream &s, const BIT &bit) {
        for (int i = 0; i < (int)bit.size(); ++i) s << bit[i] << " ";
        return s;
    }
};
#line 5 "sample.cpp"

int main() {
    using pll = pair<long long, long long>;
    
    // 入力
    long long N, M, res = 0;
    cin >> N >> M;
    vector<pll> sorted_by_S, sorted_by_T;
    for (int i = 0; i < N; i++) {
        long long S, L; cin >> S >> L, S--;
        sorted_by_S.emplace_back(S, S + L);
        sorted_by_T.emplace_back(S, S + L);
    }
    sort(sorted_by_S.begin(), sorted_by_S.end());
    sort(sorted_by_T.begin(), sorted_by_T.end(), [](pll a, pll b){return a.second < b.second;});

    /* 平面走査 */
    BIT<long long> bit(M * 2);  // bit[r] := 終点が r であるような区間の個数
    int j = 0;  // 区間 j の index
    for (int i = 0; i < N; i++) {
        auto [S, T] = sorted_by_T[i];

        // 始点 S[j] が 0 <= S[j] <= T[i] の範囲にある区間 j の情報を挿入していく
        while (j < N && sorted_by_S[j].first <= T) {
            // 区間 j の終点 sorted_by_S[j].second についての bit の値を 1 増やす
            bit.add(sorted_by_S[j].second, 1);
            j++;
        }

        // 始点 S[j] が 0 <= S[j] <= T[i] の範囲にある区間 j のうち、
        // 終点が [S + M, 2M) の範囲にあるものの個数を足していく
        res += bit.sum(S + M, M * 2);
    }
    cout << res << endl;
}
