//
// Slope Trick
//
// reference:
//   maspy: slope trick (1) 解説編
//     https://maspypy.com/slope-trick-1-%E8%A7%A3%E8%AA%AC%E7%B7%A8
//
// verified
//   AtCoder ABC 217 H - Snuketoon (for slide(-dt, dt), +max(0, a-x) など)
//     https://atcoder.jp/contests/abc217/tasks/abc217_h
//
//   AtCoder ARC 070 E - NarrowRectangle (for slide(a, b))
//     https://atcoder.jp/contests/arc070/tasks/arc070_c
//
//   AtCoder ARC 123 D - Inc, Dec - Decomposition
//     https://atcoder.jp/contests/arc123/tasks/arc123_d
//
//   KUPC 2016 H - 壁壁壁壁壁壁壁 (for slide(-INF, A[i]-B[i]), eval(x) など)
//     https://atcoder.jp/contests/kupc2016/tasks/kupc2016_h
//
//   UTPC 2012 L - じょうしょうツリー (for add(g))
//     https://atcoder.jp/contests/utpc2012/tasks/utpc2012_12
//
//   APIO 2016 Republic of Korea B - Fireworks (for min_plus_convolution(g))
//     https://qoj.ac/contest/259/problem/3
//



// AtCoder ABC 217 H - Snuketoon
/*
    dp[x] := 最後の攻撃の時に位置 x にいる場合の、これまでの総ダメージの最小値

    Di = 0 のとき
        nex[x] = min_{x-dt <= y <= x+dt} dp[y] + max(0, Xi - x)
    Di = 1 のとき
        nex[x] = min_{x-dt <= y <= x+dt} dp[y] + max(0, x - Xi)
*/
void ABC_217_H() {
    int N;
    cin >> N;
    vector<long long> T(N), D(N), X(N);
    for (int i = 0; i < N; i++) cin >> T[i] >> D[i] >> X[i];
    SlopeTrick<long long> dp;
    for (int i = 0; i < N * 5; i++) dp.add_abs(0);  // 擬似的に x = 0 以外を ∞ にする
    long long prev = 0;
    for (int i = 0; i < N; i++) {
        long long dt = T[i] - prev;
        prev = T[i];
        dp.slide(-dt, dt);
        if (D[i] == 0) dp.add_irelu(X[i]);
        else dp.add_relu(X[i]);
    }
    long long res = dp.min_f;
    cout << res << endl;
}


// AtCoder ARC 070 E - NarrowRectangle
/*
    nex[x] = min_{x-(R[i-1]-L[i-1]) <= y <= x+(R[i]-L[i])} (dp[y]) + |x - L[i]|
*/
void ARC_070_E() {
    long long N;
    cin >> N;
    vector<long long> L(N), R(N);
    for (int i = 0; i < N; i++) cin >> L[i] >> R[i];
    SlopeTrick<long long> dp;
    dp.add_abs(L[0]);
    for (int i = 1; i < N; i++) {
        dp.slide(-(R[i]-L[i]), R[i-1]-L[i-1]);
        dp.add_abs(L[i]);
    }
    cout << dp.get_min() << endl;
}


// AtCoder ARC 123 D - Inc, Dec - Decomposition
/*
    dp[x] := 最初の i 項目までについて、正数列 B の末項が x である場合の操作回数の最小値
        y = B[i-1], x = B[i] を満たす条件は
        ・y <= x
        ・A[i-1] - y >= A[i] - x 　⇔  y <= x - (A[i] - A[i-1])
    nex[x] = min_{y <= x - max(0, A[i]-A[i-1])} dp[y] + |x| + |x - A[i]|
*/
void ARC_123_D() {
    long long N;
    cin >> N;
    vector<long long> A(N);
    for (int i = 0; i < N; i++) cin >> A[i];
    SlopeTrick<long long> dp;
    dp.add_abs(0), dp.add_abs(A[0]);
    for (int i = 1; i < N; i++) {
        dp.slide(max(0LL, A[i]-A[i-1]), dp.INF);
        dp.add_abs(0), dp.add_abs(A[i]);
    }
    auto res = dp.get_min();
    cout << res << endl;
}


// KUPC 2016 H - 壁壁壁壁壁壁壁
/*
    dp[x] := その時点で、はみ出し枚数が x のときのコストの最小値 (最後のはみ出しを含む)
    nex[x] = min_{x - (A[i] - B[i]) <= y} (dp[y]) + |x|
*/
void KUPC_2016_H() {
    long long N;
    cin >> N;
    vector<long long> A(N), B(N);
    for (int i = 0; i < N; i++) cin >> A[i];
    for (int i = 0; i < N; i++) cin >> B[i];
    SlopeTrick<long long> dp;
    for (int i = 0; i < N * 2; i++) dp.add_abs(0);
    for (int i = 0; i < N; i++) {
        dp.slide(-dp.INF, A[i]-B[i]);
        dp.add_abs(0);
    }
    long long res = dp.eval(0);
    cout << res << endl;
}


// UTPC 2012 L - じょうしょうツリー
/*
    深さを足しておくことで、条件を x[p] >= x[c] と表せる状態にしておく

    dp_v[x] = Σ_{c}(min_{y <= x}(dp_c[y])) + |x - A[v]|
*/
void UTPC_2012_L() {
    int N;
    cin >> N;
    vector<vector<int>> tree(N);
    vector<long long> P(N, -1), A(N);
    cin >> A[0];
    for (int i = 1; i < N; i++) {
        cin >> P[i] >> A[i], P[i]--;
        tree[P[i]].emplace_back(i);
    }
    vector<SlopeTrick<long long>> dp(N);
    auto rec = [&](auto &&rec, int v, int depth = 0) -> void {
        A[v] += depth;
        for (auto c : tree[v]) {
            rec(rec, c, depth + 1);
            dp[c].clear_right();
            dp[v].add(dp[c]);
        }
        dp[v].add_abs(A[v]);
    };
    rec(rec, 0);
    cout << dp[0].get_min() << endl;
}


// APIO 2016 Republic of Korea B - Fireworks
/*
    dp[v][x] := 頂点 v を根とする根付き木について、そこから上に飛び出ている分も含めて長さを x にする最小コスト

    dp[p][x+y] = min_{x, y>=0}(sum_{c}(dp[c][x])) + |y-L|) <- min-plus convolution
*/
void APIO_2016_B() {
    int N, M;
    cin >> N >> M;
    vector<pair<int, long long>> P(N + M, {-1, 0});
    vector<vector<int>> tree(N + M);
    for (int i = 1; i < N + M; i++) {
        cin >> P[i].first >> P[i].second, P[i].first--;
        tree[P[i].first].emplace_back(i);
    }
    vector<SlopeTrick<long long>> dp(N + M);
    auto rec = [&](auto &&rec, int v) -> void {
        for (auto c : tree[v]) rec(rec, c), dp[v].add(dp[c]);
        if (tree[v].empty()) dp[v].add_abs(P[v].second);
        else if (v > 0) dp[v].min_plus_convolution_abs(P[v].second);
    };
    rec(rec, 0);
    cout << dp[0].get_min() << endl;
}


int main() {
    //DWANGO_2nd_prelims_E();
    //AWC_0100_N();
    //ABC_217_H();
    //ARC_070_E();
    //ARC_123_D();
    //KUPC_2016_H();
    //UTPC_2012_L();
    APIO_2016_B();
}