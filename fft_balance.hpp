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


#ifndef FFTBALANCE_HPP
#define FFTBALANCE_HPP

#include <sndfile.h>

#include <cstddef>
#include <optional>
#include <string>
#include <utility>
#include <vector>

struct Band
{
    double low;
    double high;
    double fCenter;
};

class FFTBalance
{
public:
    using SampleVector = std::vector<double>;

    struct AudioData
    {
        //! Channel average of every frame.
        SampleVector monoData;
        //! Interleaved samples as read from the file.
        SampleVector fullBuffer;
        SF_INFO info {};
    };

    //! First and last frame (inclusive) that are not silent.
    using FrameRange = std::pair<size_t, size_t>;

    struct GainResult
    {
        SampleVector gains;
        double inputOverallAmp { 0.0 };
        double refOverallAmp { 0.0 };
        double levelMatchFactor { 1.0 };
        double amplitudeFloor { 0.0 };
    };

    //! Long enough to resolve the lowest bands: at 44.1 kHz this is about 2.7 Hz per bin.
    static constexpr size_t AnalysisFrameSize { 16384 };
    //! Shorter than the analysis frame to keep the time smearing of the EQ small.
    static constexpr size_t EqFrameSize { 8192 };
    //! Analysis frames quieter than this (RMS, dBFS) are ignored so that silence, fades and
    //! quiet intros don't drag the measured spectrum down.
    static constexpr double SilenceGateDb { -40.0 };
    //! Samples at or below this are considered digital silence.
    static constexpr double SilenceThreshold { 1e-9 };

    FFTBalance(int bandCount, double maxBoostDb, double maxCutDb);

    void loadTracks(const std::string & infile, const std::string & reffile);
    void setTracks(AudioData input, AudioData reference);

    //! Analyzes the tracks, applies the EQ and returns the interleaved output.
    SampleVector process();
    void processAndWrite(const std::string & outfile);

    const std::vector<Band> & bands() const;
    const SampleVector & gains() const;
    double outputScale() const;

    static AudioData readFile(const std::string & filepath);
    static void writeFile(const std::string & filepath, const SampleVector & interleaved, const SF_INFO & info);
    static AudioData makeAudioData(SampleVector interleaved, int channelCount, int samplerate);

    static std::vector<Band> generateBands(double samplerate, size_t bandCount);
    static double getBandCenterFrequency(double low, double high);
    static size_t freqToBin(double frequency, double samplerate, size_t frameSize);
    //! Half-open bin range [first, second) of the given band. Adjacent bands never share a bin.
    static std::pair<size_t, size_t> bandBinRange(const std::vector<Band> & bands, size_t bandIndex, double samplerate, size_t frameSize);

    static std::optional<FrameRange> findNonSilentRange(const SampleVector & interleaved, size_t channelCount);

    //! Average RMS magnitude of every band over the frames that pass the silence gate.
    static SampleVector calculateBandAmplitudes(const SampleVector & monoData, double samplerate, const std::vector<Band> & bands);

    static GainResult calculateGains(const SampleVector & inputBandAmp, const SampleVector & refBandAmp, double maxBoostDb, double maxCutDb);

    //! Applies the band gains to a single channel using Weighted Overlap-Add. Output has the same length.
    static SampleVector applyEq(const SampleVector & channelData, double samplerate, const std::vector<Band> & bands, const SampleVector & gains);

private:
    int m_bandCount;
    double m_maxBoostDb;
    double m_maxCutDb;

    AudioData m_inputData;
    AudioData m_referenceData;

    std::vector<Band> m_bands;
    SampleVector m_gains;
    double m_outputScale { 1.0 };
};

#endif // FFTBALANCE_HPP
