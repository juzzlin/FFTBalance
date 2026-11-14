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


#include "test_helpers.hpp"

using namespace test;

namespace {

double dbToGain(double db)
{
    return std::pow(10.0, db / 20.0);
}

} // namespace

void testCalculateGains_IdenticalSpectra_ShouldGiveUnityGains()
{
    const SampleVector amplitudes { 1.0, 2.0, 0.5, 3.0 };
    const auto result = FFTBalance::calculateGains(amplitudes, amplitudes, 3.0, 3.0);
    assert(result.gains.size() == 4);
    for (auto && gain : result.gains) {
        assertNear(gain, 1.0, 1e-12, "gain");
    }
    assertNear(result.levelMatchFactor, 1.0, 1e-12, "level match factor");
}

void testCalculateGains_ScaledReference_ShouldBeLevelMatched()
{
    const SampleVector input { 1.0, 2.0, 0.5, 3.0 };
    const auto result = FFTBalance::calculateGains(input, scale(input, 7.0), 3.0, 3.0);
    for (auto && gain : result.gains) {
        assertNear(gain, 1.0, 1e-12, "gain");
    }
    assertNear(result.levelMatchFactor, 1.0 / 7.0, 1e-12, "level match factor");
    assertNear(result.inputOverallAmp, 1.625, 1e-12, "input overall amplitude");
    assertNear(result.refOverallAmp, 7.0 * 1.625, 1e-12, "reference overall amplitude");
}

void testCalculateGains_ShouldMatchShape()
{
    // Reference mean is 1.25 -> level match 0.8 -> targets 1.6, 0.8, 0.8, 0.8
    const auto result = FFTBalance::calculateGains({ 1.0, 1.0, 1.0, 1.0 }, { 2.0, 1.0, 1.0, 1.0 }, 20.0, 20.0);
    assertNear(result.gains[0], 1.6, 1e-12, "gain 0");
    assertNear(result.gains[1], 0.8, 1e-12, "gain 1");
    assertNear(result.gains[2], 0.8, 1e-12, "gain 2");
    assertNear(result.gains[3], 0.8, 1e-12, "gain 3");
}

void testCalculateGains_ShouldClampToLimits()
{
    const auto result = FFTBalance::calculateGains({ 1.0, 1.0, 1.0 }, { 100.0, 1.0, 0.01 }, 3.0, 6.0);
    assertNear(result.gains[0], dbToGain(3.0), 1e-12, "boost limit");
    assertNear(result.gains[2], dbToGain(-6.0), 1e-12, "cut limit");
    for (auto && gain : result.gains) {
        assertTrue(gain <= dbToGain(3.0) + 1e-12 && gain >= dbToGain(-6.0) - 1e-12, "gain within limits");
    }
}

void testCalculateGains_ZeroLimits_ShouldGiveUnityGains()
{
    const auto result = FFTBalance::calculateGains({ 1.0, 5.0, 0.1 }, { 9.0, 0.2, 3.0 }, 0.0, 0.0);
    for (auto && gain : result.gains) {
        assertNear(gain, 1.0, 1e-12, "gain");
    }
}

void testCalculateGains_SilentReference_ShouldGiveUnityGains()
{
    const auto result = FFTBalance::calculateGains({ 1.0, 2.0, 3.0 }, { 0.0, 0.0, 0.0 }, 3.0, 3.0);
    for (auto && gain : result.gains) {
        assertNear(gain, 1.0, 0.0, "gain");
    }
}

void testCalculateGains_SilentInput_ShouldGiveUnityGains()
{
    const auto result = FFTBalance::calculateGains({ 0.0, 0.0, 0.0 }, { 1.0, 2.0, 3.0 }, 3.0, 3.0);
    for (auto && gain : result.gains) {
        assertNear(gain, 1.0, 0.0, "gain");
    }
}

void testCalculateGains_EmptyBandInInput_ShouldBeFiniteAndClamped()
{
    const auto result = FFTBalance::calculateGains({ 0.0, 1.0, 1.0 }, { 1.0, 1.0, 1.0 }, 3.0, 3.0);
    assertTrue(std::isfinite(result.gains[0]), "gain is finite");
    assertNear(result.gains[0], dbToGain(3.0), 1e-12, "boost limit");
}

void testCalculateGains_Empty_ShouldReturnEmpty()
{
    assert(FFTBalance::calculateGains({}, {}, 3.0, 3.0).gains.empty());
}

void testCalculateGains_SizeMismatch_ShouldThrow()
{
    assertThrows([] { FFTBalance::calculateGains({ 1.0, 2.0 }, { 1.0 }, 3.0, 3.0); }, "size mismatch", "mismatch");
}

int main()
{
    RUN_TEST(testCalculateGains_IdenticalSpectra_ShouldGiveUnityGains);
    RUN_TEST(testCalculateGains_ScaledReference_ShouldBeLevelMatched);
    RUN_TEST(testCalculateGains_ShouldMatchShape);
    RUN_TEST(testCalculateGains_ShouldClampToLimits);
    RUN_TEST(testCalculateGains_ZeroLimits_ShouldGiveUnityGains);
    RUN_TEST(testCalculateGains_SilentReference_ShouldGiveUnityGains);
    RUN_TEST(testCalculateGains_SilentInput_ShouldGiveUnityGains);
    RUN_TEST(testCalculateGains_EmptyBandInInput_ShouldBeFiniteAndClamped);
    RUN_TEST(testCalculateGains_Empty_ShouldReturnEmpty);
    RUN_TEST(testCalculateGains_SizeMismatch_ShouldThrow);
    return EXIT_SUCCESS;
}
