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

void testFindNonSilentRange_Empty_ShouldReturnNothing()
{
    assert(!FFTBalance::findNonSilentRange({}, 2));
}

void testFindNonSilentRange_AllSilent_ShouldReturnNothing()
{
    assert(!FFTBalance::findNonSilentRange(SampleVector(1000, 0.0), 2));
    assert(!FFTBalance::findNonSilentRange(SampleVector(1000, FFTBalance::SilenceThreshold), 2));
    assert(!FFTBalance::findNonSilentRange(SampleVector(1000, -FFTBalance::SilenceThreshold), 1));
}

void testFindNonSilentRange_ZeroChannels_ShouldReturnNothing()
{
    assert(!FFTBalance::findNonSilentRange(SampleVector(10, 1.0), 0));
}

void testFindNonSilentRange_Mono_ShouldReturnFirstAndLastFrame()
{
    SampleVector data(100, 0.0);
    data[10] = 0.5;
    data[42] = -0.5;
    const auto range = FFTBalance::findNonSilentRange(data, 1);
    assert(range);
    assert(range->first == 10);
    assert(range->second == 42);
}

void testFindNonSilentRange_SingleSample_ShouldReturnSameFrameTwice()
{
    SampleVector data(100, 0.0);
    data[77] = 1.0;
    const auto range = FFTBalance::findNonSilentRange(data, 1);
    assert(range && range->first == 77 && range->second == 77);
}

void testFindNonSilentRange_Stereo_ShouldConsiderAllChannels()
{
    SampleVector left(10, 0.0);
    SampleVector right(10, 0.0);
    right[3] = 0.1; // Sound starts on the right channel
    left[7] = 0.1; // ...and ends on the left channel
    const auto range = FFTBalance::findNonSilentRange(interleave({ left, right }), 2);
    assert(range);
    assert(range->first == 3);
    assert(range->second == 7);
}

void testFindNonSilentRange_NoSilence_ShouldReturnWholeRange()
{
    const auto range = FFTBalance::findNonSilentRange(SampleVector(30, 0.25), 3);
    assert(range && range->first == 0 && range->second == 9);
}

int main()
{
    RUN_TEST(testFindNonSilentRange_Empty_ShouldReturnNothing);
    RUN_TEST(testFindNonSilentRange_AllSilent_ShouldReturnNothing);
    RUN_TEST(testFindNonSilentRange_ZeroChannels_ShouldReturnNothing);
    RUN_TEST(testFindNonSilentRange_Mono_ShouldReturnFirstAndLastFrame);
    RUN_TEST(testFindNonSilentRange_SingleSample_ShouldReturnSameFrameTwice);
    RUN_TEST(testFindNonSilentRange_Stereo_ShouldConsiderAllChannels);
    RUN_TEST(testFindNonSilentRange_NoSilence_ShouldReturnWholeRange);
    return EXIT_SUCCESS;
}
