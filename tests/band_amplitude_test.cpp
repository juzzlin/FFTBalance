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

double sumOfSquares(const SampleVector & amplitudes)
{
    double sum = 0.0;
    for (auto && amplitude : amplitudes) {
        sum += amplitude * amplitude;
    }
    return sum;
}

} // namespace

void testBandAmplitudes_Empty_ShouldReturnZeros()
{
    const auto amplitudes = FFTBalance::calculateBandAmplitudes({}, SampleRate, bands);
    assert(amplitudes.size() == bands.size());
    for (auto && amplitude : amplitudes) {
        assert(amplitude == 0.0);
    }
}

void testBandAmplitudes_Silence_ShouldReturnZeros()
{
    for (auto && amplitude : FFTBalance::calculateBandAmplitudes(SampleVector(5 * seconds, 0.0), SampleRate, bands)) {
        assert(amplitude == 0.0);
    }
}

void testBandAmplitudes_Sine_ShouldConcentrateInItsBand()
{
    for (const double frequency : { 35.0, 80.0, 440.0, 1000.0, 5000.0, 15000.0 }) {
        const auto amplitudes = FFTBalance::calculateBandAmplitudes(sine(frequency, 0.5, 3 * seconds), SampleRate, bands);
        const size_t band = bandOf(bands, frequency);
        const double share = amplitudes[band] * amplitudes[band] / sumOfSquares(amplitudes);
        assertTrue(share > 0.99, "energy share of " + std::to_string(frequency) + " Hz in its band is " + std::to_string(share));
    }
}

void testBandAmplitudes_ShouldBeLinearInAmplitude()
{
    const auto signal = add(sine(100, 0.2, 3 * seconds), sine(3000, 0.2, 3 * seconds));
    const auto amplitudes = FFTBalance::calculateBandAmplitudes(signal, SampleRate, bands);
    const auto doubled = FFTBalance::calculateBandAmplitudes(scale(signal, 2.0), SampleRate, bands);
    for (size_t b = 0; b < bands.size(); ++b) {
        assertNear(doubled[b], 2.0 * amplitudes[b], 1e-9 * amplitudes[b] + 1e-12, "band " + std::to_string(b));
    }
}

void testBandAmplitudes_ShouldBeIndependentOfLength()
{
    const auto shortAmps = FFTBalance::calculateBandAmplitudes(sine(1000, 0.5, 5 * seconds), SampleRate, bands);
    const auto longAmps = FFTBalance::calculateBandAmplitudes(sine(1000, 0.5, 20 * seconds), SampleRate, bands);
    const size_t band = bandOf(bands, 1000);
    assertNear(longAmps[band] / shortAmps[band], 1.0, 0.02, "long vs short track");
}

void testBandAmplitudes_ShouldReflectRmsOfMixture()
{
    // Two tones in the same band: the band level should be the power sum, not the amplitude sum.
    const auto one = FFTBalance::calculateBandAmplitudes(sine(1000, 0.3, 5 * seconds), SampleRate, bands);
    const auto two = FFTBalance::calculateBandAmplitudes(add(sine(1000, 0.3, 5 * seconds), sine(1200, 0.3, 5 * seconds)), SampleRate, bands);
    const size_t band = bandOf(bands, 1000);
    assert(band == bandOf(bands, 1200));
    assertNear(two[band] / one[band], std::sqrt(2.0), 0.02, "power sum of two tones");
}

void testBandAmplitudes_SilenceGate_ShouldIgnoreSilentAndQuietParts()
{
    const auto tone = sine(1000, 0.5, 10 * seconds);
    const auto reference = FFTBalance::calculateBandAmplitudes(tone, SampleRate, bands);

    // Long digital silence and very quiet noise in the middle and at the end
    auto gappy = concat(tone, SampleVector(10 * seconds, 0.0));
    gappy = concat(gappy, noise(0.001, 10 * seconds)); // About -65 dBFS RMS
    gappy = concat(gappy, tone);
    gappy = concat(gappy, SampleVector(10 * seconds, 0.0));
    const auto gated = FFTBalance::calculateBandAmplitudes(gappy, SampleRate, bands);

    const size_t band = bandOf(bands, 1000);
    // Without the gate this would drop to about sqrt(20 / 50) = 0.63
    assertNear(gated[band] / reference[band], 1.0, 0.05, "gated level vs continuous tone");
}

void testBandAmplitudes_QuietTrack_ShouldFallBackToAllFrames()
{
    // Quiet all the way: nothing passes the gate, but the result must still be meaningful
    const auto loud = FFTBalance::calculateBandAmplitudes(sine(1000, 0.5, 3 * seconds), SampleRate, bands);
    const auto quiet = FFTBalance::calculateBandAmplitudes(sine(1000, 0.0005, 3 * seconds), SampleRate, bands);
    for (size_t b = 0; b < bands.size(); ++b) {
        assertNear(quiet[b], loud[b] * 0.001, 1e-6 * loud[b] + 1e-15, "band " + std::to_string(b));
    }
    assert(quiet[bandOf(bands, 1000)] > 0.0);
}

void testBandAmplitudes_ShortTrack_ShouldBeAnalyzed()
{
    // Shorter than one analysis frame
    const auto amplitudes = FFTBalance::calculateBandAmplitudes(sine(1000, 0.5, 2000), SampleRate, bands);
    const size_t band = bandOf(bands, 1000);
    assert(amplitudes[band] > 0.0);
    assertTrue(amplitudes[band] * amplitudes[band] / sumOfSquares(amplitudes) > 0.9, "short tone energy share");
}

void testBandAmplitudes_ShouldNotDependOnFrameAlignment()
{
    // Leading silence shifts the frame grid, the result should not change noticeably
    const auto tone = sine(440, 0.5, 5 * seconds);
    const auto aligned = FFTBalance::calculateBandAmplitudes(tone, SampleRate, bands);
    const auto shifted = FFTBalance::calculateBandAmplitudes(concat(SampleVector(3000, 0.0), tone), SampleRate, bands);
    const size_t band = bandOf(bands, 440);
    assertNear(shifted[band] / aligned[band], 1.0, 0.02, "shifted vs aligned");
}

int main()
{
    RUN_TEST(testBandAmplitudes_Empty_ShouldReturnZeros);
    RUN_TEST(testBandAmplitudes_Silence_ShouldReturnZeros);
    RUN_TEST(testBandAmplitudes_Sine_ShouldConcentrateInItsBand);
    RUN_TEST(testBandAmplitudes_ShouldBeLinearInAmplitude);
    RUN_TEST(testBandAmplitudes_ShouldBeIndependentOfLength);
    RUN_TEST(testBandAmplitudes_ShouldReflectRmsOfMixture);
    RUN_TEST(testBandAmplitudes_SilenceGate_ShouldIgnoreSilentAndQuietParts);
    RUN_TEST(testBandAmplitudes_QuietTrack_ShouldFallBackToAllFrames);
    RUN_TEST(testBandAmplitudes_ShortTrack_ShouldBeAnalyzed);
    RUN_TEST(testBandAmplitudes_ShouldNotDependOnFrameAlignment);
    return EXIT_SUCCESS;
}
