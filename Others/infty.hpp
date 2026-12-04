#pragma once
#include <bits/stdc++.h>
#include <cassert>
using namespace std;

template<class T> constexpr T INF = [] {
    static_assert(false, "INF<T> is not defined");
    return T{};
}();
template<> constexpr int INF<int> = numeric_limits<int>::max() / 2;
template<> constexpr long long INF<long long> = numeric_limits<long long>::max() / 2;
template<> constexpr __int128 INF<__int128> = numeric_limits<__int128>::max() / 2;
template<> constexpr uint32_t INF<uint32_t> = (uint32_t)INF<int>;
template<> constexpr uint64_t INF<uint64_t> = (uint64_t)INF<long long>;
template<> constexpr unsigned __int128 INF<unsigned __int128> = INF<__int128>;
template<> constexpr double INF<double> = (double)INF<__int128>;
template<> constexpr long double INF<long double> = (long double)INF<__int128>;
