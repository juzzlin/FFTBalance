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


#include "application.hpp"
#include "fft_balance.hpp"

#include <cstdlib>
#include <iostream>
#include <stdexcept>

namespace {

template<typename T, typename Parser>
T parseNumber(const std::string & text, Parser parser)
{
    size_t parsedLength = 0;
    T value {};
    try {
        value = parser(text, &parsedLength);
    } catch (const std::exception &) {
        throw std::runtime_error("Invalid numeric argument: '" + text + "'");
    }
    if (parsedLength != text.size()) {
        throw std::runtime_error("Invalid numeric argument: '" + text + "'");
    }
    return value;
}

int parseInt(const std::string & text)
{
    return parseNumber<int>(text, [](const std::string & s, size_t * pos) { return std::stoi(s, pos); });
}

double parseDouble(const std::string & text)
{
    return parseNumber<double>(text, [](const std::string & s, size_t * pos) { return std::stod(s, pos); });
}

} // namespace

Application::Application(int argc, char ** argv)
  : Application { std::vector<std::string> { argv, argv + argc } }
{
}

Application::Application(const std::vector<std::string> & args)
{
    if (args.size() < 4 || args.size() > 7) {
        printUsage(args.empty() ? "fft_balance" : args.at(0));
        throw std::runtime_error("Invalid number of arguments.");
    }

    m_settings.inFile = args.at(1);
    m_settings.refFile = args.at(2);
    m_settings.outFile = args.at(3);

    if (args.size() >= 5) {
        m_settings.bandCount = parseInt(args.at(4));
        if (m_settings.bandCount < 2 || m_settings.bandCount > 30) {
            std::cerr << "Warning: Number of bands should be between 2 and 30. Using default 8." << std::endl;
            m_settings.bandCount = 8;
        }
    }

    if (args.size() >= 6) {
        m_settings.maxBoostDb = parseDouble(args.at(5));
        if (m_settings.maxBoostDb < 0.0) {
            std::cerr << "Warning: Max boost dB cannot be negative. Using default 3.0." << std::endl;
            m_settings.maxBoostDb = 3.0;
        }
    }

    if (args.size() == 7) {
        m_settings.maxCutDb = parseDouble(args.at(6));
        if (m_settings.maxCutDb < 0.0) {
            std::cerr << "Warning: Max cut dB cannot be negative. Using default 3.0." << std::endl;
            m_settings.maxCutDb = 3.0;
        }
    }
}

const Application::Settings & Application::settings() const
{
    return m_settings;
}

void Application::printUsage(const std::string & applicationName) const
{
    std::cout << "Usage: " << applicationName << " input.wav reference.wav output.wav [num_bands (default 8)] "
                                                 "[max_boost_db (default 3.0)] [max_cut_db (default 3.0)]"
              << std::endl;
    std::cout << std::endl
              << "This tool balances the N-band spectral RMS of input.wav to match reference.wav." << std::endl;
}

int Application::run()
{
    FFTBalance balancer { m_settings.bandCount, m_settings.maxBoostDb, m_settings.maxCutDb };
    balancer.loadTracks(m_settings.inFile, m_settings.refFile);
    balancer.processAndWrite(m_settings.outFile);
    return EXIT_SUCCESS;
}
