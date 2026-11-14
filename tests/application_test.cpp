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

#include "application.hpp"

using namespace test;

namespace {

Application makeApplication(std::vector<std::string> args)
{
    args.insert(args.begin(), "fft_balance");
    return Application { args };
}

} // namespace

void testApplication_TooFewArguments_ShouldThrow()
{
    assertThrows([] { makeApplication({}); }, "no arguments", "Invalid number of arguments");
    assertThrows([] { makeApplication({ "in.wav", "ref.wav" }); }, "two arguments", "Invalid number of arguments");
    assertThrows([] { Application { std::vector<std::string> {} }; }, "empty argument list", "Invalid number of arguments");
}

void testApplication_TooManyArguments_ShouldThrow()
{
    assertThrows([] { makeApplication({ "in.wav", "ref.wav", "out.wav", "8", "3", "3", "extra" }); }, "too many arguments", "Invalid number of arguments");
}

void testApplication_RequiredArgumentsOnly_ShouldUseDefaults()
{
    const auto settings = makeApplication({ "in.wav", "ref.wav", "out.wav" }).settings();
    assert(settings.inFile == "in.wav");
    assert(settings.refFile == "ref.wav");
    assert(settings.outFile == "out.wav");
    assert(settings.bandCount == 8);
    assert(settings.maxBoostDb == 3.0);
    assert(settings.maxCutDb == 3.0);
}

void testApplication_AllArguments_ShouldBeParsed()
{
    const auto settings = makeApplication({ "in.wav", "ref.wav", "out.wav", "16", "6.5", "1.5" }).settings();
    assert(settings.bandCount == 16);
    assert(settings.maxBoostDb == 6.5);
    assert(settings.maxCutDb == 1.5);
}

void testApplication_ArgcArgvConstructor_ShouldBeParsed()
{
    const char * argv[] { "fft_balance", "a.wav", "b.wav", "c.wav", "10" };
    const Application application { 5, const_cast<char **>(argv) };
    assert(application.settings().inFile == "a.wav");
    assert(application.settings().bandCount == 10);
}

void testApplication_BandCountOutOfRange_ShouldUseDefault()
{
    assert(makeApplication({ "in.wav", "ref.wav", "out.wav", "1" }).settings().bandCount == 8);
    assert(makeApplication({ "in.wav", "ref.wav", "out.wav", "31" }).settings().bandCount == 8);
    assert(makeApplication({ "in.wav", "ref.wav", "out.wav", "2" }).settings().bandCount == 2);
    assert(makeApplication({ "in.wav", "ref.wav", "out.wav", "30" }).settings().bandCount == 30);
}

void testApplication_NegativeLimits_ShouldUseDefaults()
{
    const auto settings = makeApplication({ "in.wav", "ref.wav", "out.wav", "8", "-1", "-2" }).settings();
    assert(settings.maxBoostDb == 3.0);
    assert(settings.maxCutDb == 3.0);
    assert(makeApplication({ "in.wav", "ref.wav", "out.wav", "8", "0", "0" }).settings().maxBoostDb == 0.0);
}

void testApplication_InvalidNumbers_ShouldThrow()
{
    assertThrows([] { makeApplication({ "in.wav", "ref.wav", "out.wav", "abc" }); }, "non-numeric band count", "Invalid numeric argument: 'abc'");
    assertThrows([] { makeApplication({ "in.wav", "ref.wav", "out.wav", "8abc" }); }, "trailing garbage", "Invalid numeric argument: '8abc'");
    assertThrows([] { makeApplication({ "in.wav", "ref.wav", "out.wav", "99999999999" }); }, "overflow", "Invalid numeric argument");
    assertThrows([] { makeApplication({ "in.wav", "ref.wav", "out.wav", "8", "x" }); }, "non-numeric boost", "Invalid numeric argument: 'x'");
    assertThrows([] { makeApplication({ "in.wav", "ref.wav", "out.wav", "8", "3", "" }); }, "empty cut", "Invalid numeric argument");
}

void testApplication_Run_ShouldWriteOutput()
{
    const TempFile input { "app_input.wav" };
    const TempFile reference { "app_reference.wav" };
    const TempFile output { "app_output.wav" };
    const auto inputData = FFTBalance::makeAudioData(noise(0.5, 50000, 1), 1, 44100);
    FFTBalance::writeFile(input.path(), inputData.fullBuffer, inputData.info);
    FFTBalance::writeFile(reference.path(), noise(0.3, 50000, 2), inputData.info);

    auto application = makeApplication({ input.path(), reference.path(), output.path(), "12" });
    assert(application.run() == EXIT_SUCCESS);
    assert(FFTBalance::readFile(output.path()).info.frames == 50000);
}

void testApplication_Run_MissingInput_ShouldThrow()
{
    auto application = makeApplication({ "/nonexistent/in.wav", "/nonexistent/ref.wav", "/nonexistent/out.wav" });
    assertThrows([&] { application.run(); }, "missing input", "Error opening file");
}

int main()
{
    RUN_TEST(testApplication_TooFewArguments_ShouldThrow);
    RUN_TEST(testApplication_TooManyArguments_ShouldThrow);
    RUN_TEST(testApplication_RequiredArgumentsOnly_ShouldUseDefaults);
    RUN_TEST(testApplication_AllArguments_ShouldBeParsed);
    RUN_TEST(testApplication_ArgcArgvConstructor_ShouldBeParsed);
    RUN_TEST(testApplication_BandCountOutOfRange_ShouldUseDefault);
    RUN_TEST(testApplication_NegativeLimits_ShouldUseDefaults);
    RUN_TEST(testApplication_InvalidNumbers_ShouldThrow);
    RUN_TEST(testApplication_Run_ShouldWriteOutput);
    RUN_TEST(testApplication_Run_MissingInput_ShouldThrow);
    return EXIT_SUCCESS;
}
