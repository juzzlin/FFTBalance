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
const double Quantization16Bit = 1.0 / 32768.0;

void writeWav(const std::string & path, const SampleVector & interleaved, int channels, int samplerate)
{
    FFTBalance::writeFile(path, interleaved, FFTBalance::makeAudioData(interleaved, channels, samplerate).info);
}

} // namespace

void testMakeAudioData_ShouldDeriveMonoAndInfo()
{
    const auto data = FFTBalance::makeAudioData({ 1.0, 0.0, 0.5, -0.5, -1.0, -0.5 }, 2, 48000);
    assert(data.info.channels == 2);
    assert(data.info.samplerate == 48000);
    assert(data.info.frames == 3);
    assert(data.fullBuffer.size() == 6);
    assert(data.monoData.size() == 3);
    assertNear(data.monoData[0], 0.5, 1e-12, "mono 0");
    assertNear(data.monoData[1], 0.0, 1e-12, "mono 1");
    assertNear(data.monoData[2], -0.75, 1e-12, "mono 2");
}

void testMakeAudioData_PartialFrame_ShouldBeDropped()
{
    const auto data = FFTBalance::makeAudioData({ 1.0, 2.0, 3.0, 4.0, 5.0 }, 2, 44100);
    assert(data.info.frames == 2);
    assert(data.fullBuffer.size() == 4);
}

void testMakeAudioData_InvalidInfo_ShouldThrow()
{
    assertThrows([] { FFTBalance::makeAudioData({ 1.0 }, 0, 44100); }, "zero channels");
    assertThrows([] { FFTBalance::makeAudioData({ 1.0 }, 1, 0); }, "zero sample rate");
}

void testReadFile_NonExistent_ShouldThrow()
{
    assertThrows([] { FFTBalance::readFile("/nonexistent/path/fft_balance.wav"); }, "non-existent file", "Error opening file");
}

void testWriteFile_InvalidPath_ShouldThrow()
{
    const auto data = FFTBalance::makeAudioData({ 0.1, 0.2 }, 1, 44100);
    assertThrows([&] { FFTBalance::writeFile("/nonexistent/path/fft_balance.wav", data.fullBuffer, data.info); }, "invalid output path", "Error opening output file");
}

void testWriteAndReadFile_ShouldRoundTrip()
{
    const TempFile file { "round_trip.wav" };
    const auto interleaved = interleave({ sine(440, 0.5, seconds), noise(0.5, seconds) });
    writeWav(file.path(), interleaved, 2, 48000);

    const auto data = FFTBalance::readFile(file.path());
    assert(data.info.channels == 2);
    assert(data.info.samplerate == 48000);
    assert(static_cast<size_t>(data.info.frames) == seconds);
    assertNear(maxAbsDiff(data.fullBuffer, interleaved), 0.0, Quantization16Bit, "round trip error");
    for (size_t i = 0; i < data.monoData.size(); ++i) {
        assertNear(data.monoData[i], (data.fullBuffer[2 * i] + data.fullBuffer[2 * i + 1]) / 2.0, 1e-12, "mono");
    }
}

void testLoadTracks_SampleRateMismatch_ShouldThrow()
{
    const TempFile input { "rate_input.wav" };
    const TempFile reference { "rate_reference.wav" };
    writeWav(input.path(), noise(0.5, 1000), 1, 44100);
    writeWav(reference.path(), noise(0.5, 1000), 1, 48000);
    FFTBalance balancer { 8, 3.0, 3.0 };
    assertThrows([&] { balancer.loadTracks(input.path(), reference.path()); }, "sample rate mismatch", "same sample rate");
}

void testProcessAndWrite_ShouldWriteBalancedFile()
{
    const TempFile input { "pw_input.wav" };
    const TempFile reference { "pw_reference.wav" };
    const TempFile output { "pw_output.wav" };
    writeWav(input.path(), interleave({ noise(0.5, 3 * seconds, 1), noise(0.5, 3 * seconds, 2) }), 2, 44100);
    writeWav(reference.path(), add(sine(100, 0.5, 2 * seconds), noise(0.1, 2 * seconds, 3)), 1, 44100);

    FFTBalance balancer { 8, 3.0, 3.0 };
    balancer.loadTracks(input.path(), reference.path());
    balancer.processAndWrite(output.path());

    const auto inputData = FFTBalance::readFile(input.path());
    const auto outputData = FFTBalance::readFile(output.path());
    assert(outputData.info.channels == 2);
    assert(outputData.info.samplerate == 44100);
    assert(outputData.info.frames == inputData.info.frames);
    assert(outputData.info.format == inputData.info.format);
    assertTrue(peak(outputData.fullBuffer) <= 1.0, "output does not clip");
    assertTrue(maxAbsDiff(outputData.fullBuffer, inputData.fullBuffer) > 0.01, "output was processed");
}

int main()
{
    RUN_TEST(testMakeAudioData_ShouldDeriveMonoAndInfo);
    RUN_TEST(testMakeAudioData_PartialFrame_ShouldBeDropped);
    RUN_TEST(testMakeAudioData_InvalidInfo_ShouldThrow);
    RUN_TEST(testReadFile_NonExistent_ShouldThrow);
    RUN_TEST(testWriteFile_InvalidPath_ShouldThrow);
    RUN_TEST(testWriteAndReadFile_ShouldRoundTrip);
    RUN_TEST(testLoadTracks_SampleRateMismatch_ShouldThrow);
    RUN_TEST(testProcessAndWrite_ShouldWriteBalancedFile);
    return EXIT_SUCCESS;
}
