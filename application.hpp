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


#ifndef APPLICATION_HPP
#define APPLICATION_HPP

#include <string>
#include <vector>

class Application
{
public:
    struct Settings
    {
        std::string inFile;
        std::string refFile;
        std::string outFile;
        int bandCount { 8 };
        double maxBoostDb { 3.0 };
        double maxCutDb { 3.0 };
    };

    Application(int argc, char ** argv);
    explicit Application(const std::vector<std::string> & args);

    const Settings & settings() const;

    int run();

private:
    void printUsage(const std::string & applicationName) const;

    Settings m_settings;
};

#endif // APPLICATION_HPP
