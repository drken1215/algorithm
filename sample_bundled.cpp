#line 1 "sample.cpp"
#define PROBLEM "https://judge.yosupo.jp/problem/aplusb"

#include <bits/stdc++.h>
using namespace std;

#line 2 "https://drken1215.github.io/algorithm/EnumerativeCombinatorics/Modint/modint.hpp.html"
#include <cassert>
#include <concepts>
#include <compare>
#line 8 "https://drken1215.github.io/algorithm/EnumerativeCombinatorics/Modint/modint.hpp.html"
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
#line 7 "sample.cpp"

void my_test() {
    const int MOD = 998244353;
    using mint = Fp<MOD>;
    
    auto check = [&](mint val, mint res) -> void {
        //cout << val << endl;
        assert(val == res);
    };
    
    // arithmetic operation
    mint a = -3;
    mint b = 5;
    check(a + b, 2);
    check(a - b, 998244345);  // -8
    check(a * b, 998244338);  // -15
    a += b;
    check(a, 2);
    a -= 3;
    check(a, 998244352);  // -1
    a *= 6;
    check(a, 998244347);  // -6
    a /= 2;
    check(a, 998244350);  // -3

    // increment
    check(++a, 998244351);  // -2
    check(a, 998244351);  // -2
    check(--a, 998244350);  // -3
    check(a, 998244350);  // -3
    check(b++, 5);
    check(b, 6);
    check(b--, 6);
    check(b, 5);
    
    // division
    a = 6, b = 2;
    check(a / b, 3);
    mint c = b / a;
    check(c, 332748118);
    check(c * a, 2);
    
    // pow, inv
    check(b.pow(20), 1048576);
    check(b.inv(), 499122177);

    // get
    static_assert(mint(-1).get() == 998244352);
    static_assert((mint(0) - 1).get() == 998244352);
    static_assert((mint(998244352) + 1).get() == 0);
    static_assert(mint(2).pow(10).get() == 1024);
    static_assert(mint(2).inv().get() == 499122177);

    // 合成数 mod
    using mint2 = Fp<2>;
    static_assert((mint2(1) + 1).get() == 0);
    static_assert(mint2(1).inv().get() == 1);
    using mint12 = Fp<12>;
    static_assert(mint12(5).inv().get() == 5);
    static_assert((mint12(7) / 5).get() == 11);
}

void librarychecker() {
    int A, B;
    cin >> A >> B;
    cout << A + B << endl;
}

int main() {
    my_test();
    librarychecker();
}
