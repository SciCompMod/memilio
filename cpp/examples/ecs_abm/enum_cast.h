/*
* Copyright (C) 2020-2026 MEmilio
*
* Authors: Rene Schmieding
*
* Contact: Martin J. Kuehn <Martin.Kuehn@DLR.de>
*
* Licensed under the Apache License, Version 2.0 (the "License");
* you may not use this file except in compliance with the License.
* You may obtain a copy of the License at
*
*     http://www.apache.org/licenses/LICENSE-2.0
*
* Unless required by applicable law or agreed to in writing, software
* distributed under the License is distributed on an "AS IS" BASIS,
* WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
* See the License for the specific language governing permissions and
* limitations under the License.
*/
#include <concepts>
#include <limits>

namespace details
{

enum class TestSafeConversionResult
{
    Safe,
    Underflow,
    Overflow
};

template <std::integral T>
constexpr TestSafeConversionResult test_safe_conversion([[maybe_unused]] std::integral auto x)
{
    using enum TestSafeConversionResult;
    using S = decltype(x); // Source, Target
    // note to the sizeof checks: if S is smaller than T, converting T's limits to S could cause trouble; however,
    // in that case S cannot reach the limits anyways.
    // equal sizeof is only interesting for upper bound when S unsigned and T signed.

    // same signs
    if constexpr (std::is_signed_v<S> == std::is_signed_v<T>) {
        if constexpr (sizeof(S) > sizeof(T)) {
            if (x > static_cast<S>(std::numeric_limits<T>::max())) {
                return Overflow;
            }
            if (x < static_cast<S>(std::numeric_limits<T>::min())) {
                return Underflow;
            }
        }
    }
    // only S signed
    else if constexpr (std::is_signed_v<S> && std::is_unsigned_v<T>) {
        // cannot accept negative values
        if (x < S{0}) {
            return Underflow;
        }
        if constexpr (sizeof(S) > sizeof(T)) {
            if (x > static_cast<S>(std::numeric_limits<T>::max())) {
                return Overflow;
            }
        }
    }
    // only T signed
    else if constexpr (std::is_unsigned_v<S> && std::is_signed_v<T>) {
        // lower bound is always safe
        if constexpr (sizeof(S) >= sizeof(T)) {
            if (x > static_cast<S>(std::numeric_limits<T>::max())) {
                return Overflow;
            }
        }
    }
    return Safe;
}

} // namespace details

// Statically casts between enum and integral types, using template deduction and implicit conversion.
// Checks for underflows and overflows during conversion to another enum, integral type, or EnumCast object.
template <std::integral Int>
struct EnumCast {
    constexpr explicit EnumCast(Int i)
        : value(i)
    {
    }

    template <class Enum>
        requires std::is_enum_v<Enum>
    constexpr explicit EnumCast(Enum e)
        : value(static_cast<std::underlying_type_t<Enum>>(e))
    {
    }

    template <class Enum>
        requires std::is_enum_v<Enum>
    constexpr operator Enum() const
    {
        using enum details::TestSafeConversionResult;
        assert(details::test_safe_conversion<std::underlying_type_t<Enum>>(value) != Underflow);
        assert(details::test_safe_conversion<std::underlying_type_t<Enum>>(value) != Overflow);
        return static_cast<Enum>(static_cast<std::underlying_type_t<Enum>>(value));
    }

    template <std::integral Integral>
    constexpr operator Integral() const
    {
        using enum details::TestSafeConversionResult;
        assert(details::test_safe_conversion<Integral>(value) != Underflow);
        assert(details::test_safe_conversion<Integral>(value) != Overflow);
        return static_cast<Integral>(value);
    }

    template <std::integral Integral>
    constexpr operator EnumCast<Integral>() const
    {
        using enum details::TestSafeConversionResult;
        assert(details::test_safe_conversion<Integral>(value) != Underflow);
        assert(details::test_safe_conversion<Integral>(value) != Overflow);
        return EnumCast<Integral>(static_cast<Integral>(value));
    }

    Int value;
};

template <class Enum>
    requires std::is_enum_v<Enum>
EnumCast(Enum e) -> EnumCast<std::underlying_type_t<Enum>>;
