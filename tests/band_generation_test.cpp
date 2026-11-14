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

void testGenerateBands_ZeroBands_ShouldThrow()
{
    assertThrows([] { FFTBalance::generateBands(SampleRate, 0); }, "zero bands", "at least 1");
}

void testGenerateBands_8BandsAt48k_ShouldMatchKnownEdges()
{
    // Same edges as reported in issue #1
    const auto bands = FFTBalance::generateBands(48000, 8);
    const std::vector<double> edges { 20, 47, 110, 260, 620, 1500, 3600, 8500, 20000 };
    assert(bands.size() == 8);
    for (size_t b = 0; b < bands.size(); ++b) {
        assertNear(bands[b].low, edges[b], 0.0, "low edge of band " + std::to_string(b));
        assertNear(bands[b].high, edges[b + 1], 0.0, "high edge of band " + std::to_string(b));
    }
}

void testGenerateBands_16BandsAt44k_ShouldMatchKnownEdges()
{
    // Same edges as reported in issue #1
    const auto bands = FFTBalance::generateBands(44100, 16);
    const std::vector<double> edges { 20, 31, 48, 74, 110, 170, 260, 400, 620, 950, 1500, 2300, 3500, 5400, 8300, 12800, 20000 };
    assert(bands.size() == 16);
    for (size_t b = 0; b < bands.size(); ++b) {
        assertNear(bands[b].low, edges[b], 0.0, "low edge of band " + std::to_string(b));
        assertNear(bands[b].high, edges[b + 1], 0.0, "high edge of band " + std::to_string(b));
    }
}

void testGenerateBands_AllCounts_ShouldBeContiguousIncreasingAndCoverRange()
{
    for (const double samplerate : { 22050.0, 32000.0, 44100.0, 48000.0, 96000.0 }) {
        for (size_t count = 1; count <= 30; ++count) {
            const auto bands = FFTBalance::generateBands(samplerate, count);
            const std::string what = std::to_string(count) + " bands at " + std::to_string(samplerate);
            assertTrue(bands.size() == count, what + ": band count");
            assertNear(bands.front().low, 20.0, 0.0, what + ": first edge");
            assertNear(bands.back().high, std::min(20000.0, samplerate / 2.0 - 1.0), 0.0, what + ": last edge");
            for (size_t b = 0; b < bands.size(); ++b) {
                assertTrue(bands[b].high > bands[b].low, what + ": band " + std::to_string(b) + " is empty");
                assertTrue(bands[b].high < samplerate / 2.0, what + ": band above Nyquist");
                if (b > 0) {
                    assertNear(bands[b].low, bands[b - 1].high, 0.0, what + ": gap between bands");
                }
            }
        }
    }
}

void testGenerateBands_InteriorEdges_ShouldBeRounded()
{
    const auto bands = FFTBalance::generateBands(48000, 30);
    for (size_t b = 0; b + 1 < bands.size(); ++b) {
        const double edge = bands[b].high;
        const double step = edge < 100.0 ? 1.0 : (edge < 1000.0 ? 10.0 : 100.0);
        assertNear(std::fmod(edge, step), 0.0, 0.0, "edge " + std::to_string(edge) + " is not rounded");
    }
}

void testGenerateBands_CenterFrequency_ShouldBeGeometricMean()
{
    for (auto && band : FFTBalance::generateBands(SampleRate, 12)) {
        assertNear(band.fCenter, std::sqrt(band.low * band.high), 1e-9, "center frequency");
        assertTrue(band.fCenter > band.low && band.fCenter < band.high, "center inside band");
    }
    assertNear(FFTBalance::getBandCenterFrequency(100, 400), 200.0, 1e-12, "center of 100-400 Hz");
}

void testGenerateBands_LowSampleRate_ShouldStopBelowNyquist()
{
    const auto bands = FFTBalance::generateBands(8000, 8);
    assert(bands.size() == 8);
    assertNear(bands.back().high, 3999.0, 0.0, "last edge at 8 kHz");
}

void testGenerateBands_TooLowSampleRate_ShouldReturnSingleBandOrNone()
{
    const auto single = FFTBalance::generateBands(41, 8);
    assert(single.size() == 1);
    assertNear(single.front().low, 20.0, 0.0, "single band low");
    assertNear(single.front().high, 20.5, 0.0, "single band high");

    assert(FFTBalance::generateBands(40, 8).empty());
    assert(FFTBalance::generateBands(10, 8).empty());
}

int main()
{
    RUN_TEST(testGenerateBands_ZeroBands_ShouldThrow);
    RUN_TEST(testGenerateBands_8BandsAt48k_ShouldMatchKnownEdges);
    RUN_TEST(testGenerateBands_16BandsAt44k_ShouldMatchKnownEdges);
    RUN_TEST(testGenerateBands_AllCounts_ShouldBeContiguousIncreasingAndCoverRange);
    RUN_TEST(testGenerateBands_InteriorEdges_ShouldBeRounded);
    RUN_TEST(testGenerateBands_CenterFrequency_ShouldBeGeometricMean);
    RUN_TEST(testGenerateBands_LowSampleRate_ShouldStopBelowNyquist);
    RUN_TEST(testGenerateBands_TooLowSampleRate_ShouldReturnSingleBandOrNone);
    return EXIT_SUCCESS;
}
