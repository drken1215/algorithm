#pragma once
#include <cassert>
#include <functional>
#include <utility>
#include <vector>
using namespace std;

// find min_j f(i, j) for all i, by Monotone Minima, in O(H + W log H)
// f(i, j) must be monotone with respect to COMP and PREFER_SMALL_ID
// slide access OK
template<
    class VAL, 
    bool PREFER_SMALL_ID = true,
    class COMP = less<VAL>,
    class FUNC
> 
void MonotoneMinimaRec(int hl, int hr, int wl, int wr, 
const FUNC &f, vector<pair<VAL, int>> &res, const COMP &cmp = COMP()) {
    if (hr - hl <= 0) return;
    assert(wl < wr);
    int hm = hl + (hr - hl) / 2, pos = wl;
    VAL best = f(hm, wl);
    for (int j = wl + 1; j < wr; j++) {
        VAL val = f(hm, j);
        bool update = true;
        if constexpr (PREFER_SMALL_ID) update = cmp(val, best);
        else update = !cmp(best, val);
        if (update) best = val, pos = j;
    }
    res[hm] = {best, pos};
    MonotoneMinimaRec<VAL, PREFER_SMALL_ID>(hl, hm, wl, pos + 1, f, res, cmp);
    MonotoneMinimaRec<VAL, PREFER_SMALL_ID>(hm + 1, hr, pos, wr, f, res, cmp);
}

template<
    class VAL, 
    bool PREFER_SMALL_ID = true,
    class COMP = less<VAL>,
    class FUNC
> 
vector<pair<VAL, int>> MonotoneMinima(int H, int W, const FUNC &f, const COMP &cmp = COMP()) {
    assert(H >= 0 && W >= 0);
    assert(H == 0 || W > 0);    
    vector<pair<VAL, int>> res(H);
    MonotoneMinimaRec<VAL, PREFER_SMALL_ID>(0, H, 0, W, f, res, cmp);
    return res;
}
