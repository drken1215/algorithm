#pragma once
#include <cassert>
#include <concepts>
#include <compare>
#include <iostream>
#include <numeric>
#include <utility>
using namespace std;

// modint
template<int MOD = 998244353> struct Fp {
    static_assert(MOD >= 2);

private:
    // inner value
    unsigned int val;

public:
    // constructors
    constexpr Fp() : val(0) { }

    template<class T>
        requires (std::signed_integral<T> || std::same_as<T, __int128>)
    constexpr Fp(T v) {
        long long tmp = static_cast<long long>(v % static_cast<long long>(get_umod()));
        if (tmp < 0) tmp += get_umod();
        val = static_cast<unsigned int>(tmp);
    }

    template<class T>
        requires (std::unsigned_integral<T> || std::same_as<T, unsigned __int128>)
    constexpr Fp(T v) {
        val = static_cast<unsigned int>(v % get_umod());
    }

    // construct from a normalized value
    static constexpr Fp raw(unsigned int v) {
        assert(v < get_umod());
        Fp res;
        res.val = v;
        return res;
    }

    // getters
    constexpr long long get() const { return val; }
    static constexpr int get_mod() { return MOD; }
    static constexpr unsigned int get_umod() { return MOD; }
    
    // arithmetic operators
    constexpr Fp operator + () const { return Fp(*this); }
    constexpr Fp operator - () const { return Fp() - Fp(*this); }
    friend constexpr Fp operator + (Fp l, const Fp &r) { return l += r; }
    friend constexpr Fp operator - (Fp l, const Fp &r) { return l -= r; }
    friend constexpr Fp operator * (Fp l, const Fp &r) { return l *= r; }
    friend constexpr Fp operator / (Fp l, const Fp &r) { return l /= r; }
    constexpr Fp& operator += (const Fp &r) {
        val += r.val;
        if (val >= get_umod()) val -= get_umod();
        return *this;
    }
    constexpr Fp& operator -= (const Fp &r) {
        val -= r.val;
        if (val >= get_umod()) val += get_umod();
        return *this;
    }
    constexpr Fp& operator *= (const Fp &r) {
        unsigned long long tmp = val;
        tmp *= r.val;
        val = static_cast<unsigned int>(tmp % get_umod());
        return *this;
    }
    constexpr Fp& operator /= (const Fp &r) {
        return *this *= r.inv(); 
    }

    // pow, inv
    template<class T> constexpr Fp pow(T N) const {
        assert(N >= 0);
        Fp res = 1, mul = *this;
        while (N) {
            if (N & 1) res *= mul;
            mul *= mul;
            N >>= 1;
        }
        return res;
    }
    constexpr Fp inv() const {
        int a = MOD, b = static_cast<int>(val), u = 0, v = 1;
        while (b > 0) {
            int t = a / b;
            a -= t * b, swap(a, b);
            u -= t * v, swap(u, v);
        }
        assert(a == 1);
        if (u < 0) u += MOD;
        return raw(static_cast<unsigned int>(u));
    }
    template<class T> friend constexpr Fp pow(const Fp &x, T N) {
        return x.pow(N);
    }
    friend constexpr Fp inv(const Fp &x) {
        return x.inv();
    }

    // other operators
    friend constexpr auto operator <=> (const Fp &, const Fp &) = default;
    constexpr Fp& operator ++ () {
        ++val;
        if (val == get_umod()) val = 0;
        return *this;
    }
    constexpr Fp& operator -- () {
        if (val == 0) val = get_umod();
        --val;
        return *this;
    }
    constexpr Fp operator ++ (int) {
        Fp res = *this;
        ++*this;
        return res;
    }
    constexpr Fp operator -- (int) {
        Fp res = *this;
        --*this;
        return res;
    }
    friend constexpr istream& operator >> (istream &is, Fp &x) {
        long long tmp = 1;
        if (is >> tmp) x = Fp(tmp);
        return is;
    }
    friend constexpr ostream& operator << (ostream &os, const Fp &x) {
        return os << x.val;
    }
};
