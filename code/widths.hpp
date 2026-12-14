#pragma once
#include <limits>
static_assert(std::numeric_limits<int>::digits >= 31);
static_assert(std::numeric_limits<long>::digits >= 63);
static_assert(std::numeric_limits<long long>::digits >= 63);
