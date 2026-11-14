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

const size_t seconds = static_cast<size_t>(SampleRate);
const int Rate = static_cast<int>(SampleRate);

FFTBalance::AudioData stereo(const SampleVector & left, const SampleVector & right)
{
    return FFTBalance::makeAudioData(interleave({ left, right }), 2, Rate);
}

FFTBalance::AudioData mono(const SampleVector & data, int samplerate = Rate)
{
    return FFTBalance::makeAudioData(data, 1, samplerate);
}

} // namespace

void testProcess_SampleRateMismatch_ShouldThrow()
{
    FFTBalance balancer { 8, 3.0, 3.0 };
    assertThrows([&] { balancer.setTracks(mono(noise(0.1, 1000), 44100), mono(noise(0.1, 1000), 48000)); }, "sample rate mismatch", "same sample rate");
}

void testProcess_ZeroBands_ShouldThrow()
{
    FFTBalance balancer { 0, 3.0, 3.0 };
    balancer.setTracks(mono(noise(0.1, 1000)), mono(noise(0.1, 1000)));
    assertThrows([&] { balancer.process(); }, "zero bands");
}

void testProcess_TooLowSampleRate_ShouldThrow()
{
    FFTBalance balancer { 8, 3.0, 3.0 };
    balancer.setTracks(mono(noise(0.1, 1000), 30), mono(noise(0.1, 1000), 30));
    assertThrows([&] { balancer.process(); }, "too low sample rate", "valid frequency bands");
}

void testProcess_SilentInput_ShouldReturnSilence()
{
    FFTBalance balancer { 8, 3.0, 3.0 };
    balancer.setTracks(stereo(SampleVector(seconds, 0.0), SampleVector(seconds, 0.0)), mono(noise(0.5, seconds)));
    const auto output = balancer.process();
    assert(output.size() == 2 * seconds);
    assert(peak(output) == 0.0);
    for (auto && gain : balancer.gains()) {
        assert(gain == 1.0);
    }
}

void testProcess_SameInputAndReference_ShouldNotChangeAudio()
{
    const auto left = add(sine(100, 0.3, 4 * seconds), noise(0.2, 4 * seconds, 1));
    const auto right = add(sine(3000, 0.3, 4 * seconds), noise(0.2, 4 * seconds, 2));
    const auto input = stereo(left, right);
    FFTBalance balancer { 16, 3.0, 3.0 };
    balancer.setTracks(input, input);
    const auto output = balancer.process();
    assert(balancer.bands().size() == 16);
    for (auto && gain : balancer.gains()) {
        assertNear(gain, 1.0, 1e-12, "gain");
    }
    assertNear(balancer.outputScale(), 1.0, 0.0, "output scale");
    assertNear(maxAbsDiff(output, input.fullBuffer), 0.0, 1e-12, "output vs input");
}

void testProcess_ShouldMoveSpectrumTowardsReference()
{
    // Input has equal low and high content, reference has much more high end
    const auto input = mono(add(sine(100, 0.3, 4 * seconds), sine(5000, 0.3, 4 * seconds)));
    const auto reference = mono(add(sine(100, 0.1, 4 * seconds), sine(5000, 0.5, 4 * seconds)));
    FFTBalance balancer { 8, 6.0, 6.0 };
    balancer.setTracks(input, reference);
    const auto output = balancer.process();

    const auto & bands = balancer.bands();
    const double lowGain = balancer.gains()[bandOf(bands, 100)];
    const double highGain = balancer.gains()[bandOf(bands, 5000)];
    assertTrue(lowGain < 1.0, "low band should be cut");
    assertTrue(highGain > 1.0, "high band should be boosted");

    const auto inputAmps = FFTBalance::calculateBandAmplitudes(input.monoData, SampleRate, bands);
    const auto outputAmps = FFTBalance::calculateBandAmplitudes(output, SampleRate, bands);
    const double inputRatio = inputAmps[bandOf(bands, 5000)] / inputAmps[bandOf(bands, 100)];
    const double outputRatio = outputAmps[bandOf(bands, 5000)] / outputAmps[bandOf(bands, 100)];
    assertNear(outputRatio / inputRatio, highGain / lowGain, 0.02 * highGain / lowGain, "high/low ratio change");
}

void testProcess_Clipping_ShouldBeScaledBelowFullScale()
{
    // The 1 kHz band gets boosted and the 100 Hz band cut, so the peak goes from ~0.98 to ~1.06
    const auto input = mono(add(sine(1000, 0.49, 3 * seconds), sine(100, 0.49, 3 * seconds)));
    const auto reference = mono(add(sine(1000, 1.0, 3 * seconds), sine(100, 0.2, 3 * seconds)));
    FFTBalance balancer { 8, 6.0, 6.0 };
    balancer.setTracks(input, reference);
    const auto output = balancer.process();
    assertTrue(balancer.outputScale() < 1.0, "output scale should be below one");
    assertNear(peak(output), 1.0, 1e-9, "output peak");
}

void testProcess_ShouldPreserveLeadingAndTrailingSilence()
{
    const auto content = noise(0.5, 3 * seconds);
    const auto input = mono(concat(concat(SampleVector(seconds, 0.0), content), SampleVector(seconds, 0.0)));
    FFTBalance balancer { 8, 6.0, 6.0 };
    balancer.setTracks(input, mono(sine(1000, 0.5, 3 * seconds)));
    const auto output = balancer.process();
    assert(output.size() == input.fullBuffer.size());
    assert(peak(output, 0, seconds) == 0.0);
    assert(peak(output, 4 * seconds, output.size()) == 0.0);
    assertTrue(peak(output, seconds, seconds + 100) > 0.0, "content starts where it did");
}

void testProcess_StartingWithFullScale_ShouldNotPop()
{
    // Issue #1: the output scaling factor dropped to 0.015 because of a pop at the beginning
    const auto input = stereo(noise(0.7, 5 * seconds, 1), noise(0.7, 5 * seconds, 2));
    const auto reference = mono(add(sine(60, 0.5, 5 * seconds), noise(0.05, 5 * seconds, 3)));
    FFTBalance balancer { 16, 3.0, 3.0 };
    balancer.setTracks(input, reference);
    const auto output = balancer.process();
    assertTrue(balancer.outputScale() > 0.5, "output scale is " + std::to_string(balancer.outputScale()));
    const auto left = channel(output, 2, 0);
    assertTrue(peak(left, 0, 512) < 1.5 * peak(left, seconds, 4 * seconds), "no pop at the beginning");
}

void testProcess_ReferenceShorterThanInput_ShouldWork()
{
    FFTBalance balancer { 8, 3.0, 3.0 };
    balancer.setTracks(mono(noise(0.5, 10 * seconds)), mono(noise(0.5, seconds)));
    assert(balancer.process().size() == 10 * seconds);
}

void testProcess_ReferenceLongerThanInput_ShouldUseWholeReference()
{
    // The reference has its content only after the length of the input
    const auto reference = concat(SampleVector(4 * seconds, 0.0), add(sine(100, 0.5, 4 * seconds), sine(5000, 0.05, 4 * seconds)));
    FFTBalance balancer { 8, 6.0, 6.0 };
    balancer.setTracks(mono(add(sine(100, 0.3, 2 * seconds), sine(5000, 0.3, 2 * seconds))), mono(reference));
    balancer.process();
    const auto & bands = balancer.bands();
    assertTrue(balancer.gains()[bandOf(bands, 100)] > 1.0, "low band should be boosted");
    assertTrue(balancer.gains()[bandOf(bands, 5000)] < 1.0, "high band should be cut");
}

void testProcess_DifferentChannelCounts_ShouldWork()
{
    FFTBalance balancer { 8, 3.0, 3.0 };
    balancer.setTracks(stereo(noise(0.5, seconds, 1), noise(0.5, seconds, 2)), mono(noise(0.5, 2 * seconds, 3)));
    const auto output = balancer.process();
    assert(output.size() == 2 * seconds);
}

int main()
{
    RUN_TEST(testProcess_SampleRateMismatch_ShouldThrow);
    RUN_TEST(testProcess_ZeroBands_ShouldThrow);
    RUN_TEST(testProcess_TooLowSampleRate_ShouldThrow);
    RUN_TEST(testProcess_SilentInput_ShouldReturnSilence);
    RUN_TEST(testProcess_SameInputAndReference_ShouldNotChangeAudio);
    RUN_TEST(testProcess_ShouldMoveSpectrumTowardsReference);
    RUN_TEST(testProcess_Clipping_ShouldBeScaledBelowFullScale);
    RUN_TEST(testProcess_ShouldPreserveLeadingAndTrailingSilence);
    RUN_TEST(testProcess_StartingWithFullScale_ShouldNotPop);
    RUN_TEST(testProcess_ReferenceShorterThanInput_ShouldWork);
    RUN_TEST(testProcess_ReferenceLongerThanInput_ShouldUseWholeReference);
    RUN_TEST(testProcess_DifferentChannelCounts_ShouldWork);
    return EXIT_SUCCESS;
}
