#pragma once
#include <cassert>
#include <functional>
#include <numeric>
#include <utility>
#include <vector>
#include <algorithm>
using namespace std;

// find min_j f(i, j) for all i, by SMAWK, in O(H + W)
// f(i, j) must be totally monotone with respect to COMP and PREFER_SMALL_ID
// X: row indices (increasing), Y: col indices (increasing)
// slide access NG
template<
    class VAL,
    bool PREFER_SMALL_ID = true,
    class COMP = less<VAL>,
    class FUNC
> 
void SMAWKRec(const vector<int> &X, const vector<int> &Y, 
const FUNC &f, vector<pair<VAL, int>> &res, const COMP &cmp = COMP()) {
    if (X.empty()) return;
    assert(!Y.empty());

    // 右側がより優れているかを判定する関数
    auto better = [&](const VAL &rval, const VAL &lval) {
        if constexpr (PREFER_SMALL_ID) return cmp(rval, lval);
        else return !cmp(lval, rval);
    };

    // Reduce Step
    vector<int> X2, Y2;
    X2.reserve(X.size() / 2);
    Y2.reserve(min(X.size(), Y.size()));
    for (auto y : Y) {
        while (!Y2.empty()) {
            int py = Y2.back(), x = X[(int)Y2.size() - 1];
            if (!better(f(x, y), f(x, py))) break;
            Y2.pop_back();
        }
        if (Y2.size() < X.size()) Y2.emplace_back(y);
    }

    // Recurse Step
    for (int i = 1; i < (int)X.size(); i += 2) X2.emplace_back(X[i]);
    SMAWKRec<VAL, PREFER_SMALL_ID>(X2, Y2, f, res, cmp);

    // Interpolate Step
    int p = 0;
    for (int i = 0; i < (int)X.size(); i += 2) {
        int x = X[i];
        int lim = (i + 1 < (int)X.size() ? res[X[i + 1]].second : Y2.back());
        int best = Y2[p];
        VAL val = f(x, best);
        while (Y2[p] < lim) {
            p++;
            VAL nval = f(x, Y2[p]);
            if (better(nval, val)) best = Y2[p], val = nval;
        }
        res[x] = {val, best};
    }
}

template<
    class VAL,
    bool PREFER_SMALL_ID = true,
    class COMP = less<VAL>,
    class FUNC
> 
vector<pair<VAL, int>> SMAWK(int H, int W, const FUNC &f, const COMP &cmp = COMP()) {
    assert(H >= 0 && W >= 0);
    assert(H == 0 || W > 0);    
    if (H == 0) return {};
    vector<pair<VAL, int>> res(H);
    vector<int> X(H), Y(W);
    iota(X.begin(), X.end(), 0);
    iota(Y.begin(), Y.end(), 0);
    SMAWKRec<VAL, PREFER_SMALL_ID>(X, Y, f, res, cmp);
    return res;
}
