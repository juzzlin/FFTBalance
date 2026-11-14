// MIT License
//
// Copyright (c) 2025 Jussi Lind
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in all
// copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.


#ifndef TEST_HELPERS_HPP
#define TEST_HELPERS_HPP

// Don't compile asserts away
#ifdef NDEBUG
    #undef NDEBUG
#endif

#include "fft_balance.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <iostream>
#include <numbers>
#include <random>
#include <stdexcept>
#include <string>

#include <unistd.h>

namespace test {

using SampleVector = FFTBalance::SampleVector;

constexpr double SampleRate { 44100.0 };

inline void assertNear(double actual, double expected, double tolerance, const std::string & what)
{
    if (!(std::abs(actual - expected) <= tolerance)) {
        std::cerr << "FAILED: " << what << ": expected " << expected << " +- " << tolerance << ", got " << actual << std::endl;
        std::abort();
    }
}

inline void assertTrue(bool condition, const std::string & what)
{
    if (!condition) {
        std::cerr << "FAILED: " << what << std::endl;
        std::abort();
    }
}

//! Asserts that @p function throws std::runtime_error, optionally containing @p messagePart.
inline void assertThrows(const std::function<void()> & function, const std::string & what, const std::string & messagePart = {})
{
    try {
        function();
    } catch (const std::runtime_error & e) {
        assertTrue(std::string { e.what() }.find(messagePart) != std::string::npos,
                   what + ": unexpected message '" + e.what() + "'");
        return;
    }
    assertTrue(false, what + ": expected an exception");
}

inline SampleVector sine(double frequency, double amplitude, size_t length, double samplerate = SampleRate)
{
    SampleVector result(length);
    for (size_t i = 0; i < length; ++i) {
        result[i] = amplitude * std::sin(2.0 * std::numbers::pi * frequency * static_cast<double>(i) / samplerate);
    }
    return result;
}

inline SampleVector noise(double amplitude, size_t length, unsigned int seed = 42)
{
    std::mt19937 generator { seed };
    std::uniform_real_distribution<double> distribution { -amplitude, amplitude };
    SampleVector result(length);
    for (auto && sample : result) {
        sample = distribution(generator);
    }
    return result;
}

inline SampleVector add(const SampleVector & a, const SampleVector & b)
{
    SampleVector result(std::max(a.size(), b.size()), 0.0);
    for (size_t i = 0; i < a.size(); ++i) {
        result[i] += a[i];
    }
    for (size_t i = 0; i < b.size(); ++i) {
        result[i] += b[i];
    }
    return result;
}

inline SampleVector concat(const SampleVector & a, const SampleVector & b)
{
    SampleVector result { a };
    result.insert(result.end(), b.begin(), b.end());
    return result;
}

inline SampleVector scale(SampleVector data, double factor)
{
    for (auto && sample : data) {
        sample *= factor;
    }
    return data;
}

//! Interleaves the given channels, which must have equal lengths.
inline SampleVector interleave(const std::vector<SampleVector> & channels)
{
    SampleVector result;
    for (size_t i = 0; i < channels.at(0).size(); ++i) {
        for (auto && channel : channels) {
            result.push_back(channel.at(i));
        }
    }
    return result;
}

inline SampleVector channel(const SampleVector & interleaved, size_t channelCount, size_t channelIndex)
{
    SampleVector result;
    for (size_t i = channelIndex; i < interleaved.size(); i += channelCount) {
        result.push_back(interleaved[i]);
    }
    return result;
}

inline double rms(const SampleVector & data, size_t begin, size_t end)
{
    double sum = 0.0;
    for (size_t i = begin; i < end; ++i) {
        sum += data[i] * data[i];
    }
    return end > begin ? std::sqrt(sum / static_cast<double>(end - begin)) : 0.0;
}

inline double peak(const SampleVector & data, size_t begin, size_t end)
{
    double result = 0.0;
    for (size_t i = begin; i < end; ++i) {
        result = std::max(result, std::abs(data[i]));
    }
    return result;
}

inline double peak(const SampleVector & data)
{
    return peak(data, 0, data.size());
}

inline double maxAbsDiff(const SampleVector & a, const SampleVector & b)
{
    assertTrue(a.size() == b.size(), "maxAbsDiff: size mismatch");
    double result = 0.0;
    for (size_t i = 0; i < a.size(); ++i) {
        result = std::max(result, std::abs(a[i] - b[i]));
    }
    return result;
}

//! Index of the band that contains @p frequency.
inline size_t bandOf(const std::vector<Band> & bands, double frequency)
{
    for (size_t b = 0; b < bands.size(); ++b) {
        if (frequency >= bands[b].low && frequency < bands[b].high) {
            return b;
        }
    }
    throw std::runtime_error("No band for frequency " + std::to_string(frequency));
}

//! A unique path in the temp directory that is removed when this goes out of scope.
class TempFile
{
public:
    explicit TempFile(const std::string & name)
      : m_path { std::filesystem::temp_directory_path() / ("fft_balance_test_" + std::to_string(::getpid()) + "_" + name) }
    {
        std::filesystem::remove(m_path);
    }

    ~TempFile()
    {
        std::error_code error;
        std::filesystem::remove(m_path, error);
    }

    std::string path() const
    {
        return m_path.string();
    }

private:
    std::filesystem::path m_path;
};

} // namespace test

#define RUN_TEST(function)                                    \
    do {                                                      \
        std::cout << "Running " << #function << "..." << std::endl; \
        function();                                           \
    } while (false)

#endif // TEST_HELPERS_HPP
