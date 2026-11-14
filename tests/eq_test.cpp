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

const auto bands = FFTBalance::generateBands(SampleRate, 8);
const size_t seconds = static_cast<size_t>(SampleRate);

SampleVector uniformGains(double gain)
{
    return SampleVector(bands.size(), gain);
}

SampleVector alternatingGains(double gain)
{
    SampleVector gains(bands.size());
    for (size_t b = 0; b < gains.size(); ++b) {
        gains[b] = b % 2 ? 1.0 / gain : gain;
    }
    return gains;
}

} // namespace

void testApplyEq_Empty_ShouldReturnEmpty()
{
    assert(FFTBalance::applyEq({}, SampleRate, bands, uniformGains(2.0)).empty());
}

void testApplyEq_GainCountMismatch_ShouldThrow()
{
    assertThrows([] { FFTBalance::applyEq(SampleVector(100, 0.1), SampleRate, bands, SampleVector(3, 1.0)); }, "gain count mismatch", "mismatch");
}

void testApplyEq_ShouldPreserveLength()
{
    const size_t eq = FFTBalance::EqFrameSize;
    for (const size_t length : { size_t { 1 }, size_t { 2 }, size_t { 100 }, eq / 2 - 1, eq / 2, eq / 2 + 1, eq - 1, eq, eq + 1, 3 * eq + 17, size_t { 100000 } }) {
        const auto output = FFTBalance::applyEq(noise(0.5, length), SampleRate, bands, alternatingGains(2.0));
        assertTrue(output.size() == length, "output length for input length " + std::to_string(length));
    }
}

void testApplyEq_UnityGains_ShouldReconstructInputExactly()
{
    const size_t eq = FFTBalance::EqFrameSize;
    for (const size_t length : { size_t { 1 }, size_t { 1000 }, eq / 2 + 3, eq, 5 * eq + 123 }) {
        const auto input = noise(0.9, length, static_cast<unsigned int>(length));
        const auto output = FFTBalance::applyEq(input, SampleRate, bands, uniformGains(1.0));
        assertNear(maxAbsDiff(input, output), 0.0, 1e-12, "reconstruction error for length " + std::to_string(length));
    }
}

void testApplyEq_UnityGains_ShouldReconstructEdgesExactly()
{
    // Issue #1: the first and last samples used to be blown up by the WOLA normalization
    const auto input = scale(SampleVector(3 * seconds, 1.0), 0.8);
    const auto output = FFTBalance::applyEq(input, SampleRate, bands, uniformGains(1.0));
    assertNear(output.front(), 0.8, 1e-12, "first sample");
    assertNear(output.back(), 0.8, 1e-12, "last sample");
}

void testApplyEq_UniformGain_ShouldScaleInBandContent()
{
    // A uniform gain scales everything that is inside the bands (20 Hz - 20 kHz). The very beginning
    // is excluded, because the abrupt start also has energy below 20 Hz, which is not in any band.
    const auto input = add(sine(100, 0.3, 2 * seconds), sine(2000, 0.3, 2 * seconds));
    const auto output = FFTBalance::applyEq(input, SampleRate, bands, uniformGains(0.5));
    const auto expected = scale(input, 0.5);
    const size_t margin = FFTBalance::EqFrameSize;
    assertNear(maxAbsDiff({ output.begin() + margin, output.end() - margin }, { expected.begin() + margin, expected.end() - margin }), 0.0, 1e-4, "uniformly scaled output");
}

void testApplyEq_ShouldApplyGainOfTheRightBand()
{
    for (const double frequency : { 60.0, 440.0, 1000.0, 6000.0, 12000.0 }) {
        const size_t band = bandOf(bands, frequency);
        SampleVector gains = uniformGains(0.5);
        gains[band] = 2.0;
        const auto input = sine(frequency, 0.25, 3 * seconds);
        const auto output = FFTBalance::applyEq(input, SampleRate, bands, gains);
        const size_t begin = seconds / 2;
        const size_t end = input.size() - seconds / 2;
        assertNear(rms(output, begin, end) / rms(input, begin, end), 2.0, 0.02, "gain at " + std::to_string(frequency) + " Hz");
    }
}

void testApplyEq_ShouldNotTouchOutOfBandContent()
{
    // Nothing above the last band edge is in any band
    const auto input = sine(21000, 0.25, 3 * seconds);
    const auto output = FFTBalance::applyEq(input, SampleRate, bands, uniformGains(0.25));
    const size_t begin = seconds / 2;
    const size_t end = input.size() - seconds / 2;
    assertNear(rms(output, begin, end) / rms(input, begin, end), 1.0, 0.02, "out-of-band gain");
}

void testApplyEq_AbruptStartAndEnd_ShouldNotPop()
{
    // Issue #1: full-scale content starting and ending abruptly with strong EQ caused a huge spike
    const auto input = noise(0.5, 5 * seconds);
    const auto output = FFTBalance::applyEq(input, SampleRate, bands, alternatingGains(4.0));
    const double bodyPeak = peak(output, seconds, output.size() - seconds);
    const double headPeak = peak(output, 0, 512);
    const double tailPeak = peak(output, output.size() - 512, output.size());
    assertTrue(headPeak < 1.5 * bodyPeak, "head peak " + std::to_string(headPeak) + " vs body peak " + std::to_string(bodyPeak));
    assertTrue(tailPeak < 1.5 * bodyPeak, "tail peak " + std::to_string(tailPeak) + " vs body peak " + std::to_string(bodyPeak));
}

void testApplyEq_ShortInputs_ShouldNotPop()
{
    for (const size_t length : { size_t { 10 }, size_t { 1000 }, FFTBalance::EqFrameSize }) {
        const auto input = noise(0.5, length);
        const auto output = FFTBalance::applyEq(input, SampleRate, bands, alternatingGains(2.0));
        assertTrue(peak(output) < 4.0 * peak(input), "peak for length " + std::to_string(length));
    }
}

void testApplyEq_ShouldBeLinear()
{
    const auto a = noise(0.3, seconds, 1);
    const auto b = noise(0.3, seconds, 2);
    const auto gains = alternatingGains(1.7);
    const auto sumOfOutputs = add(FFTBalance::applyEq(a, SampleRate, bands, gains), FFTBalance::applyEq(b, SampleRate, bands, gains));
    const auto outputOfSum = FFTBalance::applyEq(add(a, b), SampleRate, bands, gains);
    assertNear(maxAbsDiff(sumOfOutputs, outputOfSum), 0.0, 1e-12, "linearity");
}

int main()
{
    RUN_TEST(testApplyEq_Empty_ShouldReturnEmpty);
    RUN_TEST(testApplyEq_GainCountMismatch_ShouldThrow);
    RUN_TEST(testApplyEq_ShouldPreserveLength);
    RUN_TEST(testApplyEq_UnityGains_ShouldReconstructInputExactly);
    RUN_TEST(testApplyEq_UnityGains_ShouldReconstructEdgesExactly);
    RUN_TEST(testApplyEq_UniformGain_ShouldScaleInBandContent);
    RUN_TEST(testApplyEq_ShouldApplyGainOfTheRightBand);
    RUN_TEST(testApplyEq_ShouldNotTouchOutOfBandContent);
    RUN_TEST(testApplyEq_AbruptStartAndEnd_ShouldNotPop);
    RUN_TEST(testApplyEq_ShortInputs_ShouldNotPop);
    RUN_TEST(testApplyEq_ShouldBeLinear);
    return EXIT_SUCCESS;
}
