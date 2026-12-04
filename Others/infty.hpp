#pragma once
#include <bits/stdc++.h>
#include <cassert>
using namespace std;

template<class T> constexpr T INFTY = [] {
    static_assert(!std::is_same_v<T, T>, "INFTY<T> is not defined");
    return T{};
}();
template<> constexpr int INFTY<int> = numeric_limits<int>::max() / 2;
template<> constexpr long long INFTY<long long> = numeric_limits<long long>::max() / 2;
template<> constexpr __int128 INFTY<__int128> = numeric_limits<__int128>::max() / 2;
template<> constexpr uint32_t INFTY<uint32_t> = (uint32_t)INFTY<int>;
template<> constexpr uint64_t INFTY<uint64_t> = (uint64_t)INFTY<long long>;
template<> constexpr unsigned __int128 INFTY<unsigned __int128> = INFTY<__int128>;
template<> constexpr double INFTY<double> = (double)INFTY<__int128>;
template<> constexpr long double INFTY<long double> = (long double)INFTY<__int128>;
