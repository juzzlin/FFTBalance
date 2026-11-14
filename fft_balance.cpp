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


#include "fft_balance.hpp"

#include <fftw3.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numbers>
#include <numeric>
#include <stdexcept>

namespace {

//! Owns the FFTW buffers and plans of one frame size.
class FftFrame
{
public:
    explicit FftFrame(size_t frameSize)
      : m_frameSize { frameSize }
      , m_time(frameSize, 0.0)
      , m_freq { reinterpret_cast<fftw_complex *>(fftw_malloc(sizeof(fftw_complex) * (frameSize / 2 + 1))) }
      , m_forward { fftw_plan_dft_r2c_1d(static_cast<int>(frameSize), m_time.data(), m_freq, FFTW_ESTIMATE) }
      , m_backward { fftw_plan_dft_c2r_1d(static_cast<int>(frameSize), m_freq, m_time.data(), FFTW_ESTIMATE) }
    {
    }

    ~FftFrame()
    {
        fftw_destroy_plan(m_forward);
        fftw_destroy_plan(m_backward);
        fftw_free(m_freq);
    }

    FftFrame(const FftFrame &) = delete;
    FftFrame & operator=(const FftFrame &) = delete;

    double * time()
    {
        return m_time.data();
    }

    fftw_complex * freq()
    {
        return m_freq;
    }

    void forward()
    {
        fftw_execute(m_forward);
    }

    //! Inverse transform, normalized so that forward() followed by backward() is the identity.
    void backward()
    {
        fftw_execute(m_backward);
        for (auto && sample : m_time) {
            sample /= static_cast<double>(m_frameSize);
        }
    }

private:
    size_t m_frameSize;
    std::vector<double> m_time;
    fftw_complex * m_freq;
    fftw_plan m_forward;
    fftw_plan m_backward;
};

double roundToNiceFrequency(double frequency)
{
    if (frequency < 100.0) {
        return std::round(frequency);
    } else if (frequency < 1000.0) {
        return std::round(frequency / 10.0) * 10.0;
    } else {
        return std::round(frequency / 100.0) * 100.0;
    }
}

} // namespace

FFTBalance::FFTBalance(int bandCount, double maxBoostDb, double maxCutDb)
  : m_bandCount { bandCount }
  , m_maxBoostDb { maxBoostDb }
  , m_maxCutDb { maxCutDb }
{
}

void FFTBalance::loadTracks(const std::string & infile, const std::string & reffile)
{
    std::cout << "Loading input track: " << infile << "..." << std::endl;
    auto input = readFile(infile);

    std::cout << "Loading reference track: " << reffile << "..." << std::endl;
    auto reference = readFile(reffile);

    setTracks(std::move(input), std::move(reference));
}

void FFTBalance::setTracks(AudioData input, AudioData reference)
{
    if (input.info.samplerate != reference.info.samplerate) {
        throw std::runtime_error("Error: Input and Reference files must have the same sample rate!");
    }
    m_inputData = std::move(input);
    m_referenceData = std::move(reference);
}

FFTBalance::SampleVector FFTBalance::process()
{
    const double samplerate = m_inputData.info.samplerate;
    m_bands = generateBands(samplerate, static_cast<size_t>(std::max(m_bandCount, 0)));
    if (m_bands.empty()) {
        throw std::runtime_error("Error: Failed to generate valid frequency bands for the given sample rate.");
    }

    const size_t channelCount = static_cast<size_t>(m_inputData.info.channels);
    const size_t frameCount = m_inputData.monoData.size();
    std::cout << "Spectral analysis parameters: Sample Rate=" << m_inputData.info.samplerate
              << " Hz, Channels=" << channelCount << ", Frames=" << frameCount
              << ", Bands=" << m_bands.size() << std::endl;

    m_gains.assign(m_bands.size(), 1.0);
    m_outputScale = 1.0;

    const auto inputRange = findNonSilentRange(m_inputData.fullBuffer, channelCount);
    if (!inputRange) {
        std::cout << "Input track is completely silent. Skipping processing." << std::endl;
        return m_inputData.fullBuffer;
    }

    const auto inputBandAmp = calculateBandAmplitudes(m_inputData.monoData, samplerate, m_bands);
    const auto refBandAmp = calculateBandAmplitudes(m_referenceData.monoData, samplerate, m_bands);

    std::cout << "Spectral analysis complete. Calculating gains..." << std::endl;
    const auto gainResult = calculateGains(inputBandAmp, refBandAmp, m_maxBoostDb, m_maxCutDb);
    m_gains = gainResult.gains;

    std::cout << "Input Overall Avg Band RMS: " << gainResult.inputOverallAmp << std::endl;
    std::cout << "Reference Overall Avg Band RMS: " << gainResult.refOverallAmp << std::endl;
    if (gainResult.refOverallAmp <= 0.0) {
        std::cout << "Warning: Reference track is silent. Using unity gains." << std::endl;
    }
    std::cout << "Applying level match factor (Ref * " << gainResult.levelMatchFactor << ") to normalize spectra before EQ." << std::endl;
    std::cout << "Using Dynamic Amplitude Floor: " << gainResult.amplitudeFloor << std::endl;
    std::cout << "Using Gain Limits: Boost=" << m_maxBoostDb << " dB (factor " << std::pow(10.0, m_maxBoostDb / 20.0)
              << "), Cut=" << m_maxCutDb << " dB (factor " << std::pow(10.0, -m_maxCutDb / 20.0) << ")." << std::endl;
    for (size_t b = 0; b < m_bands.size(); ++b) {
        std::cout << "Band " << b + 1 << " (" << m_bands[b].low << " Hz - " << m_bands[b].high
                  << " Hz): Gain = " << 20.0 * std::log10(m_gains[b]) << " dB" << std::endl;
    }

    std::cout << "Applying EQ to " << channelCount << " channels..." << std::endl;

    // Leading and trailing silence is copied as-is, only the part in between is processed.
    auto output = m_inputData.fullBuffer;
    const auto [first, last] = *inputRange;
    SampleVector channelData(last - first + 1);
    for (size_t channelIndex = 0; channelIndex < channelCount; ++channelIndex) {
        for (size_t i = 0; i < channelData.size(); ++i) {
            channelData[i] = m_inputData.fullBuffer[(first + i) * channelCount + channelIndex];
        }
        const auto processed = applyEq(channelData, samplerate, m_bands, m_gains);
        for (size_t i = 0; i < processed.size(); ++i) {
            output[(first + i) * channelCount + channelIndex] = processed[i];
        }
    }

    double peak = 0.0;
    for (auto && sample : output) {
        peak = std::max(peak, std::abs(sample));
    }
    m_outputScale = peak > 1.0 ? 1.0 / peak : 1.0;
    std::cout << "Applying final output scaling factor: " << m_outputScale << std::endl;
    for (auto && sample : output) {
        sample *= m_outputScale;
    }

    return output;
}

void FFTBalance::processAndWrite(const std::string & outfile)
{
    const auto output = process();
    writeFile(outfile, output, m_inputData.info);
    std::cout << "Successfully matched spectral balance and wrote to: " << outfile << std::endl;
}

const std::vector<Band> & FFTBalance::bands() const
{
    return m_bands;
}

const FFTBalance::SampleVector & FFTBalance::gains() const
{
    return m_gains;
}

double FFTBalance::outputScale() const
{
    return m_outputScale;
}

FFTBalance::AudioData FFTBalance::readFile(const std::string & filepath)
{
    SF_INFO info {};
    const auto inFile = sf_open(filepath.c_str(), SFM_READ, &info);
    if (!inFile) {
        throw std::runtime_error("Error opening file " + filepath + ": " + sf_strerror(nullptr));
    }
    if (info.frames <= 0 || info.channels <= 0 || info.samplerate <= 0) {
        sf_close(inFile);
        throw std::runtime_error("Error: Invalid file info for " + filepath);
    }
    SampleVector buffer(static_cast<size_t>(info.frames * info.channels));
    const auto framesRead = sf_readf_double(inFile, buffer.data(), info.frames);
    sf_close(inFile);
    buffer.resize(static_cast<size_t>(std::max<sf_count_t>(framesRead, 0) * info.channels));

    auto audioData = makeAudioData(std::move(buffer), info.channels, info.samplerate);
    audioData.info = info;
    audioData.info.frames = static_cast<sf_count_t>(audioData.monoData.size());
    return audioData;
}

void FFTBalance::writeFile(const std::string & filepath, const SampleVector & interleaved, const SF_INFO & info)
{
    SF_INFO outInfo { info };
    const auto outFile = sf_open(filepath.c_str(), SFM_WRITE, &outInfo);
    if (!outFile) {
        throw std::runtime_error("Error opening output file: " + std::string(sf_strerror(nullptr)));
    }
    const auto frameCount = static_cast<sf_count_t>(interleaved.size() / static_cast<size_t>(info.channels));
    const auto written = sf_writef_double(outFile, interleaved.data(), frameCount);
    sf_close(outFile);
    if (written != frameCount) {
        throw std::runtime_error("Error writing output file: " + filepath);
    }
}

FFTBalance::AudioData FFTBalance::makeAudioData(SampleVector interleaved, int channelCount, int samplerate)
{
    if (channelCount <= 0 || samplerate <= 0) {
        throw std::runtime_error("Error: Invalid channel count or sample rate.");
    }

    AudioData audioData;
    const auto channels = static_cast<size_t>(channelCount);
    const size_t frameCount = interleaved.size() / channels;
    interleaved.resize(frameCount * channels);
    audioData.fullBuffer = std::move(interleaved);
    audioData.monoData.resize(frameCount);
    for (size_t frameIndex = 0; frameIndex < frameCount; frameIndex++) {
        double sum = 0;
        for (size_t channelIndex = 0; channelIndex < channels; channelIndex++) {
            sum += audioData.fullBuffer[frameIndex * channels + channelIndex];
        }
        audioData.monoData[frameIndex] = sum / static_cast<double>(channels);
    }

    audioData.info.frames = static_cast<sf_count_t>(frameCount);
    audioData.info.channels = channelCount;
    audioData.info.samplerate = samplerate;
    audioData.info.format = SF_FORMAT_WAV | SF_FORMAT_PCM_16;
    return audioData;
}

std::vector<Band> FFTBalance::generateBands(double samplerate, size_t bandCount)
{
    if (bandCount < 1) {
        throw std::runtime_error { "Error: Number of bands must be at least 1." };
    }

    const double startFreq = 20.0;
    const double nyquist = samplerate / 2.0;
    const double endFreq = std::min(20000.0, nyquist - 1.0);

    std::vector<Band> bands;
    if (endFreq <= startFreq) {
        std::cerr << "Warning: Samplerate is too low to define full spectral range." << std::endl;
        if (nyquist > startFreq) {
            bands.push_back({ startFreq, nyquist, getBandCenterFrequency(startFreq, nyquist) });
        }
        return bands;
    }

    const double multiplier = std::pow(endFreq / startFreq, 1.0 / static_cast<double>(bandCount));
    double low = startFreq;
    for (size_t bandIndex = 0; bandIndex < bandCount; bandIndex++) {
        // The last band always ends exactly at the end frequency.
        double high = bandIndex == bandCount - 1 ? endFreq : roundToNiceFrequency(low * multiplier);
        if (high <= low) {
            high = low + 1.0;
        }
        bands.push_back({ low, high, getBandCenterFrequency(low, high) });
        low = high;
    }
    return bands;
}

double FFTBalance::getBandCenterFrequency(double low, double high)
{
    return std::sqrt(low * high);
}

size_t FFTBalance::freqToBin(double frequency, double samplerate, size_t frameSize)
{
    if (frameSize == 0 || samplerate < 0.001 || frequency <= 0.0) {
        return 0;
    }
    return static_cast<size_t>(std::round(frequency / samplerate * static_cast<double>(frameSize)));
}

std::pair<size_t, size_t> FFTBalance::bandBinRange(const std::vector<Band> & bands, size_t bandIndex, double samplerate, size_t frameSize)
{
    // The last band is inclusive of its upper edge.
    const auto & band = bands.at(bandIndex);
    const size_t binCount = frameSize / 2 + 1;
    const size_t start = std::min(freqToBin(band.low, samplerate, frameSize), binCount);
    size_t end = freqToBin(band.high, samplerate, frameSize);
    if (bandIndex == bands.size() - 1) {
        end++;
    }
    end = std::min(end, binCount);
    return { start, std::max(start, end) };
}

std::optional<FFTBalance::FrameRange> FFTBalance::findNonSilentRange(const SampleVector & interleaved, size_t channelCount)
{
    if (channelCount == 0) {
        return {};
    }
    const auto isSound = [](double sample) { return std::abs(sample) > SilenceThreshold; };
    const auto first = std::find_if(interleaved.begin(), interleaved.end(), isSound);
    if (first == interleaved.end()) {
        return {};
    }
    const auto last = std::find_if(interleaved.rbegin(), interleaved.rend(), isSound);
    const auto firstIndex = static_cast<size_t>(std::distance(interleaved.begin(), first));
    const auto lastIndex = interleaved.size() - 1 - static_cast<size_t>(std::distance(interleaved.rbegin(), last));
    return FrameRange { firstIndex / channelCount, lastIndex / channelCount };
}

FFTBalance::SampleVector FFTBalance::calculateBandAmplitudes(const SampleVector & monoData, double samplerate, const std::vector<Band> & bands)
{
    const size_t frameSize = AnalysisFrameSize;
    const size_t hopSize = frameSize / 2;
    const size_t binCount = frameSize / 2 + 1;

    // Zero-pad so that also the tail and tracks shorter than one frame get analyzed.
    const size_t frameCount = monoData.size() > frameSize ? 1 + (monoData.size() - frameSize + hopSize - 1) / hopSize : 1;
    SampleVector paddedData(monoData);
    paddedData.resize((frameCount - 1) * hopSize + frameSize, 0.0);

    SampleVector window(frameSize);
    for (size_t i = 0; i < frameSize; ++i) {
        window[i] = 0.5 * (1.0 - std::cos(2.0 * std::numbers::pi * static_cast<double>(i) / static_cast<double>(frameSize)));
    }

    // Power is summed separately over the frames that pass the gate and over all frames that
    // contain any sound, the latter being the fallback for tracks that are quiet all the way.
    const double gateRms = std::pow(10.0, SilenceGateDb / 20.0);
    SampleVector gatedPowerSum(binCount, 0.0);
    SampleVector allPowerSum(binCount, 0.0);
    size_t gatedFrames = 0;
    size_t allFrames = 0;

    FftFrame fft { frameSize };
    for (size_t frameIndex = 0; frameIndex < frameCount; ++frameIndex) {
        const auto frameStart = paddedData.begin() + static_cast<long>(frameIndex * hopSize);
        const double sumSquares = std::inner_product(frameStart, frameStart + static_cast<long>(frameSize), frameStart, 0.0);
        if (sumSquares <= 0.0) {
            continue;
        }
        const bool passesGate = std::sqrt(sumSquares / static_cast<double>(frameSize)) >= gateRms;

        for (size_t i = 0; i < frameSize; ++i) {
            fft.time()[i] = frameStart[static_cast<long>(i)] * window[i];
        }
        fft.forward();

        for (size_t k = 0; k < binCount; ++k) {
            const double power = fft.freq()[k][0] * fft.freq()[k][0] + fft.freq()[k][1] * fft.freq()[k][1];
            allPowerSum[k] += power;
            if (passesGate) {
                gatedPowerSum[k] += power;
            }
        }
        allFrames++;
        if (passesGate) {
            gatedFrames++;
        }
    }

    SampleVector bandAmplitudes(bands.size(), 0.0);
    const auto & powerSum = gatedFrames ? gatedPowerSum : allPowerSum;
    const size_t averagedFrames = gatedFrames ? gatedFrames : allFrames;
    if (!averagedFrames) {
        return bandAmplitudes;
    }

    for (size_t b = 0; b < bands.size(); ++b) {
        const auto [start, end] = bandBinRange(bands, b, samplerate, frameSize);
        double bandPower = 0.0;
        for (size_t k = start; k < end; ++k) {
            bandPower += powerSum[k];
        }
        bandAmplitudes[b] = std::sqrt(bandPower / static_cast<double>(averagedFrames));
    }
    return bandAmplitudes;
}

FFTBalance::GainResult FFTBalance::calculateGains(const SampleVector & inputBandAmp, const SampleVector & refBandAmp, double maxBoostDb, double maxCutDb)
{
    if (inputBandAmp.size() != refBandAmp.size()) {
        throw std::runtime_error("Error: Band count mismatch between input and reference.");
    }

    GainResult result;
    result.gains.assign(inputBandAmp.size(), 1.0);
    if (inputBandAmp.empty()) {
        return result;
    }

    result.inputOverallAmp = std::accumulate(inputBandAmp.begin(), inputBandAmp.end(), 0.0) / static_cast<double>(inputBandAmp.size());
    result.refOverallAmp = std::accumulate(refBandAmp.begin(), refBandAmp.end(), 0.0) / static_cast<double>(refBandAmp.size());
    result.amplitudeFloor = std::max(std::max(result.inputOverallAmp, result.refOverallAmp) * 1e-7, 1e-12);
    if (result.refOverallAmp <= 0.0 || result.inputOverallAmp <= 0.0) {
        return result; // Nothing to match against
    }

    result.levelMatchFactor = result.inputOverallAmp / result.refOverallAmp;

    const double maxGain = std::pow(10.0, maxBoostDb / 20.0);
    const double minGain = std::pow(10.0, -maxCutDb / 20.0);
    for (size_t b = 0; b < inputBandAmp.size(); ++b) {
        const double target = std::max(refBandAmp[b] * result.levelMatchFactor, result.amplitudeFloor);
        const double current = std::max(inputBandAmp[b], result.amplitudeFloor);
        result.gains[b] = std::clamp(target / current, minGain, maxGain);
    }
    return result;
}

FFTBalance::SampleVector FFTBalance::applyEq(const SampleVector & channelData, double samplerate, const std::vector<Band> & bands, const SampleVector & gains)
{
    if (bands.size() != gains.size()) {
        throw std::runtime_error("Error: Band count mismatch between bands and gains.");
    }
    if (channelData.empty()) {
        return {};
    }

    // A periodic sqrt-Hann (sine) window is used for both analysis and synthesis: with 50% overlap
    // the squared windows sum exactly to one, so no normalization is needed. The data is padded with
    // one hop of zeros at both ends so that every real sample is covered by two overlapping windows.
    // Otherwise the first/last samples would only be covered by the near-zero tail of a single
    // window, which causes a loud pop (issue #1).
    const size_t frameSize = EqFrameSize;
    const size_t hopSize = frameSize / 2;
    const size_t padding = hopSize;
    const size_t frameCount = (channelData.size() + padding + hopSize - 1) / hopSize;
    const size_t paddedSize = (frameCount - 1) * hopSize + frameSize;

    SampleVector window(frameSize);
    for (size_t i = 0; i < frameSize; ++i) {
        window[i] = std::sin(std::numbers::pi * static_cast<double>(i) / static_cast<double>(frameSize));
    }

    SampleVector paddedData(paddedSize, 0.0);
    std::copy(channelData.begin(), channelData.end(), paddedData.begin() + static_cast<long>(padding));
    SampleVector processed(paddedSize, 0.0);

    std::vector<std::pair<size_t, size_t>> binRanges;
    for (size_t b = 0; b < bands.size(); ++b) {
        binRanges.push_back(bandBinRange(bands, b, samplerate, frameSize));
    }

    FftFrame fft { frameSize };
    for (size_t frameStart = 0; frameStart + frameSize <= paddedSize; frameStart += hopSize) {
        for (size_t i = 0; i < frameSize; ++i) {
            fft.time()[i] = paddedData[frameStart + i] * window[i];
        }
        fft.forward();
        for (size_t b = 0; b < bands.size(); ++b) {
            for (size_t k = binRanges[b].first; k < binRanges[b].second; ++k) {
                fft.freq()[k][0] *= gains[b];
                fft.freq()[k][1] *= gains[b];
            }
        }
        fft.backward();
        for (size_t i = 0; i < frameSize; ++i) {
            processed[frameStart + i] += fft.time()[i] * window[i];
        }
    }

    return { processed.begin() + static_cast<long>(padding), processed.begin() + static_cast<long>(padding + channelData.size()) };
}
