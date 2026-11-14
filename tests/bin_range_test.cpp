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

void testFreqToBin_ShouldRoundToNearestBin()
{
    assert(FFTBalance::freqToBin(1000, 48000, 4800) == 100);
    assert(FFTBalance::freqToBin(1004, 48000, 4800) == 100);
    assert(FFTBalance::freqToBin(1006, 48000, 4800) == 101);
    assert(FFTBalance::freqToBin(24000, 48000, 4800) == 2400);
}

void testFreqToBin_InvalidInput_ShouldReturnZero()
{
    assert(FFTBalance::freqToBin(1000, 48000, 0) == 0);
    assert(FFTBalance::freqToBin(1000, 0, 4800) == 0);
    assert(FFTBalance::freqToBin(-1000, 48000, 4800) == 0);
}

void testBandBinRange_AdjacentBands_ShouldBeContiguousAndNotOverlap()
{
    for (const size_t frameSize : { FFTBalance::EqFrameSize, FFTBalance::AnalysisFrameSize }) {
        for (const size_t count : { 2u, 8u, 16u, 30u }) {
            const auto bands = FFTBalance::generateBands(SampleRate, count);
            for (size_t b = 0; b < bands.size(); ++b) {
                const auto [start, end] = FFTBalance::bandBinRange(bands, b, SampleRate, frameSize);
                assertTrue(start <= end, "start <= end");
                if (b > 0) {
                    const auto previous = FFTBalance::bandBinRange(bands, b - 1, SampleRate, frameSize);
                    assertTrue(previous.second == start, "band " + std::to_string(b) + " is not contiguous with the previous one");
                }
            }
        }
    }
}

void testBandBinRange_ShouldCoverBandEdges()
{
    const auto bands = FFTBalance::generateBands(48000, 8);
    const size_t frameSize = 4800; // 10 Hz per bin
    const auto first = FFTBalance::bandBinRange(bands, 0, 48000, frameSize);
    assert(first.first == 2); // 20 Hz
    assert(first.second == 5); // 47 Hz -> bin 4.7 -> 5, exclusive
    const auto last = FFTBalance::bandBinRange(bands, bands.size() - 1, 48000, frameSize);
    assert(last.first == 850); // 8500 Hz
    assert(last.second == 2001); // 20000 Hz inclusive
}

void testBandBinRange_ShouldNotExceedNyquistBin()
{
    const std::vector<Band> bands { { 20, 1000, 0 }, { 1000, 100000, 0 } };
    const size_t frameSize = 1024;
    const auto [start, end] = FFTBalance::bandBinRange(bands, 1, SampleRate, frameSize);
    assert(start < end);
    assert(end == frameSize / 2 + 1);

    const std::vector<Band> aboveNyquist { { 30000, 40000, 0 } };
    const auto range = FFTBalance::bandBinRange(aboveNyquist, 0, SampleRate, frameSize);
    assert(range.first == range.second);
}

void testBandBinRange_InvalidIndex_ShouldThrow()
{
    const auto bands = FFTBalance::generateBands(SampleRate, 4);
    bool thrown = false;
    try {
        FFTBalance::bandBinRange(bands, 4, SampleRate, 1024);
    } catch (const std::out_of_range &) {
        thrown = true;
    }
    assert(thrown);
}

int main()
{
    RUN_TEST(testFreqToBin_ShouldRoundToNearestBin);
    RUN_TEST(testFreqToBin_InvalidInput_ShouldReturnZero);
    RUN_TEST(testBandBinRange_AdjacentBands_ShouldBeContiguousAndNotOverlap);
    RUN_TEST(testBandBinRange_ShouldCoverBandEdges);
    RUN_TEST(testBandBinRange_ShouldNotExceedNyquistBin);
    RUN_TEST(testBandBinRange_InvalidIndex_ShouldThrow);
    return EXIT_SUCCESS;
}
