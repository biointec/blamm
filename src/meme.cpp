// SPDX-License-Identifier: GPL-3.0-or-later
// DNA motifs in the MEME minimal text format.

#include "motif.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>

using namespace std;

namespace {

// Databases often publish rounded frequencies. Normalize small rounding
// errors while rejecting counts, negative values and incomplete rows.
template<typename T>
bool normalize(array<T, 4>& values)
{
        const T sum = accumulate(values.begin(), values.end(), T(0));
        if (!isfinite(sum) || abs(sum - 1.0) > 0.01)
                return false;
        for (auto& value : values) {
                if (value < 0 || value > 1)
                        return false;
                value /= sum;
        }
        return true;
}

} // namespace

void MotifContainer::loadMemeMotifs(const string& filename, vector<Motif>& result)
{
        ifstream input(filename);
        if (!input)
                throw runtime_error("Could not open file: " + filename);

        size_t lineNumber = 0;
        auto error = [&](const string& reason) {
                return runtime_error(filename + ":" + to_string(lineNumber) + ": " + reason);
        };

        bool version = false, inMatrix = false, readingBackground = false;
        size_t width = 0, backgroundIndex = 0;
        double sites = 20;
        set<string> identifiers;
        auto finishMotif = [&]() {
                if (result.empty())
                        return;
                const auto& motif = result.back();
                if (motif.size() == 0)
                        throw error("Missing letter-probability matrix for " + motif.getName());
                if (width && motif.size() != width)
                        throw error("Incorrect matrix width for " + motif.getName());
                inMatrix = false;
        };

        string line;
        while (getline(input, line)) {
                ++lineNumber;
                const auto start = line.find_first_not_of(" \t\r");
                if (start == string::npos || line[start] == '#')
                        continue;
                line.erase(0, start);
                istringstream fields(line);
                string key;
                fields >> key;
                if (!version) {
                        string label, number;
                        if (key != "MEME" || !(fields >> label >> number) || label != "version")
                                throw error("Expected a MEME version line");
                        version = true;
                } else if (readingBackground) {
                        istringstream pairs(line);
                        string base;
                        while (pairs >> base) {
                                if (base[0] == '#')
                                        break;
                                if (backgroundIndex >= 4 || base.size() != 1 ||
                                    base[0] != "ACGT"[backgroundIndex] ||
                                    !(pairs >> memeBackground[backgroundIndex]))
                                        throw error("Expected background frequencies in A C G T order");
                                ++backgroundIndex;
                        }
                        if (backgroundIndex == 4) {
                                if (!normalize(memeBackground) ||
                                    static_cast<float>(*min_element(memeBackground.begin(), memeBackground.end())) <= 0)
                                        throw error("Invalid MEME background frequencies");
                                readingBackground = false;
                        }
                } else if (line.find("ALPHABET") == 0) {
                        const auto equal = line.find('=');
                        string alphabet;
                        if (equal != string::npos)
                                istringstream(line.substr(equal + 1)) >> alphabet;
                        if (alphabet != "ACGT")
                                throw error("Only the ACGT DNA alphabet is supported");
                } else if (line.find("Background letter frequencies") == 0) {
                        if (backgroundIndex || !result.empty())
                                throw error("Unexpected MEME background section");
                        readingBackground = true;
                } else if (key == "MOTIF") {
                        finishMotif();
                        string id;
                        if (!(fields >> id) || !identifiers.insert(id).second)
                                throw error("Missing or duplicate MEME motif identifier: " + id);
                        result.emplace_back(id);
                        width = 0;
                } else if (key == "letter-probability") {
                        string matrix;
                        if (result.empty() || inMatrix || result.back().size() ||
                            !(fields >> matrix) || matrix != "matrix:")
                                throw error("Unexpected letter-probability matrix");

                        // All header parameters are optional. MEME defaults to
                        // 20 sites, and the number of rows can imply the width.
                        sites = 20;
                        string params = line.substr(line.find(':') + 1);
                        replace(params.begin(), params.end(), '=', ' ');
                        istringstream pairs(params);
                        string parameter, value;
                        while (pairs >> parameter) {
                                if (parameter[0] == '#')
                                        break;
                                if (!(pairs >> value))
                                        throw error("Missing value for " + parameter);
                                if (parameter != "nsites" && parameter != "w" && parameter != "alength")
                                        continue;
                                istringstream number(value);
                                double n;
                                if (!(number >> n) || !number.eof() || !isfinite(n) || n <= 0)
                                        throw error("Invalid " + parameter + " for " + result.back().getName());
                                if (parameter == "alength" && n != 4)
                                        throw error("Expected alength=4 for DNA motifs");
                                if (parameter == "w") {
                                        if (n != floor(n) || n > numeric_limits<int>::max())
                                                throw error("Invalid MEME matrix width");
                                        width = static_cast<size_t>(n);
                                }
                                if (parameter == "nsites") {
                                        if (n > numeric_limits<float>::max())
                                                throw error("MEME nsites is too large");
                                        sites = n;
                                }
                        }
                        inMatrix = true;
                } else if (key == "URL" || key == "log-odds") {
                        if (inMatrix)
                                finishMotif();
                } else if (inMatrix) {
                        auto& motif = result.back();
                        if (width && motif.size() >= width)
                                throw error("Too many matrix rows for " + motif.getName());
                        istringstream row(line);
                        array<double, 4> values;
                        string extra;
                        if (!(row >> values[0] >> values[1] >> values[2] >> values[3]) ||
                            ((row >> extra) && extra[0] != '#') || !normalize(values))
                                throw error("Expected four DNA probabilities summing to one for " + motif.getName());
                        for (double& value : values)
                                value *= sites;
                        motif.addFrequencies(values);
                }
        }
        if (input.bad())
                throw error("Error reading MEME file");
        if (readingBackground)
                throw error("Incomplete MEME background frequencies");
        if (result.empty())
                throw error("No MEME motifs found");
        finishMotif();
        sort(result.begin(), result.end());
}
