#pragma once
#include <bits/stdc++.h>
#include <cassert>
using namespace std;

#include "segment_tree.hpp"
#include "bit_vector.hpp"

// Segment Tree on Wavelet Matrix
/*
 　クエリ先読みを前提として、一点更新のみ可能にしたウェーブレット行列
 　　・更新クエリが発生する座標 (x, y) をあらかじめ wm.add_point(x, y) を用いて登録する
 　　・取得クエリが発生する区間 (lx, rx, ly, ry) の登録は不要 (内部で自動的に座標圧縮される)
 　　・登録後に wm.build() する (以後、add_point(x, y) は使用不可)
 
 　　・その後は、以下のクエリを O(log N) で実行
 　　　　・一点更新クエリ set(x, y, w)
 　　　　・区間取得クエリ prod(lx, rx, ly, ry)
 
 　　セグメント木に載せられるデータ構造は「アーベル群」、可換かつ逆元をもつこと
 */
template<class POS, class Abel> struct SegmentTreeOnWaveletMatrix {
    using Func = function<Abel(Abel, Abel)>;
    using InvFunc = function<Abel(Abel)>;
    using Point = pair<POS, POS>;
    Func OP;
    InvFunc IOP;
    Abel IDENTITY;
    int n, height;
    vector<BitVector> bv;
    vector<Point> ps;
    vector<POS> ys;
    vector<SegmentTree> seg;

    // constructor (sigma: the number of characters)
    // add_point() cannot be used after build()
    SegmentTreeOnWaveletMatrix() {}
    SegmentTreeOnWaveletMatrix(const vector<Point> &vec) {
        for (auto [x, y] : vec) add_point(x, y);
    }
    SegmentTreeOnWaveletMatrix(const vector<Point> &vec,
                               const Func &op, const InvFunc &iop, const Abel &identity) {
        for (auto [x, y] : vec) add_point(x, y);
        build(op, iop, identity);
    }
    void add_point(POS x, POS y) {
        ps.emplace_back(x, y);
        ys.emplace_back(y);
    }
    int xid(POS x) const {
        return lower_bound(ps.begin(), ps.end(), Point(x, 0)) - ps.begin();
    }
    int yid(POS y) const {
        return lower_bound(ys.begin(), ys.end(), y) - ys.begin();
    }
    void build(const Func &op, const InvFunc &iop, const Abel &identity) {
        OP = op, IOP = iop, IDENTITY = identity;
        sort(ps.begin(), ps.end());
        ps.erase(unique(ps.begin(), ps.end()), ps.end());
        n = (int)ps.size();
        sort(ys.begin(), ys.end());
        ys.erase(unique(ys.begin(), ys.end()), ys.end());
        vector<int> v(n), left(n), right(n), ord(n);
        int mv = 1;
        for (int i = 0; i < n; ++i) {
            v[i] = yid(ps[i].second);
            mv = max(mv, v[i]);
        }
        for (height = 1; mv != 0; mv >>= 1) ++height;
        iota(ord.begin(), ord.end(), 0);
        bv.assign(height, BitVector(n));
        seg.assign(height + 1, SegmentTree(n, op, identity));
        for (int h = height - 1; h >= 0; --h) {
            int l = 0, r = 0;
            for (int i = 0; i < n; ++i) {
                if ((v[ord[i]] >> h) & 1) {
                    bv[h].set(i);
                    right[r++] = ord[i];
                } else {
                    left[l++] = ord[i];
                }
            }
            bv[h].build();
            ord.swap(left);
            for (int i = 0; i < r; ++i) ord[i + l] = right[i];
        }
    }
    
    // set
    void set(const POS x, const POS y, const Abel val) {
        int i = lower_bound(ps.begin(), ps.end(), Point(x, y)) - ps.begin();
        int j = yid(y);
        for (int h = height - 1; h >= 0; --h) {
            int i0 = bv[h].rank0(i);
            if ((j >> h) & 1) {
                i += bv[h].rank0() - i0;
            } else {
                i = i0;
            }
            seg[h].set(i, val);
        }
    }
    
    // prod
    Abel inner_prod(int l, int r, int upper) {
        assert(0 <= l && r <= n);
        Abel res = IDENTITY;
        for (int h = height - 1; h >= 0; --h) {
            int l0 = bv[h].rank0(l), r0 = bv[h].rank0(r);
            if ((upper >> h) & 1) {
                l += bv[h].rank0() - l0;
                r += bv[h].rank0() - r0;
                res = OP(res, seg[h].prod(l0, r0));
            } else {
                l = l0;
                r = r0;
            }
        }
        return res;
    }
    Abel prod(const POS lx, const POS rx, const POS ly, const POS ry) {
        int l = xid(lx), r = xid(rx);
        return OP(inner_prod(l, r, yid(ry)), IOP(inner_prod(l, r, yid(ly))));
    }
};
