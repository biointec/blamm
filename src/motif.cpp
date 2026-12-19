/***************************************************************************
 *   Copyright (C) 2017-2018 Jan Fostier (jan.fostier@ugent.be)            *
 *   This file is part of Blamm                                            *
 *                                                                         *
 *   This program is free software; you can redistribute it and/or modify  *
 *   it under the terms of the GNU General Public License as published by  *
 *   the Free Software Foundation; either version 3 of the License, or     *
 *   (at your option) any later version.                                   *
 *                                                                         *
 *   This program is distributed in the hope that it will be useful,       *
 *   but WITHOUT ANY WARRANTY; without even the implied warranty of        *
 *   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the         *
 *   GNU General Public License for more details.                          *
 *                                                                         *
 *   You should have received a copy of the GNU General Public License     *
 *   along with this program; if not, write to the                         *
 *   Free Software Foundation, Inc.,                                       *
 *   59 Temple Place - Suite 330, Boston, MA  02111-1307, USA.             *
 ***************************************************************************/

#include <fstream>
#include <sstream>
#include <set>
#include <cmath>
#include <iostream>
#include <algorithm>
#include <numeric>
#include <limits>
#include <cerrno>
#include <cctype>

#include "motif.h"
#include "parse_number.h"
#include "count_checksum.h"
#include "species.h"

using namespace std;

// ============================================================================
// SCORE HISTOGRAM
// ============================================================================

float ScoreHistogram::getAverage() const
{
        double sum = 0.0, total = 0.0;
        for (size_t i = 0; i < numBins; i++) {
                sum += ((0.5 + i) * width + minScore) * counts[i];
                total += counts[i];
        }

        return sum / total;
}

float ScoreHistogram::getScoreCutoff(float pvalue) const
{
        // Handle endpoints before dividing by bin counts. A zero p-value
        // accepts nothing, even when the highest bin contains observations.
        if (pvalue == 0.0f)
                return numeric_limits<float>::infinity();
        if (pvalue == 1.0f)
                return minScore;

        // A constant score has upper-tail probability 1. Smaller p-values
        // cannot accept any observations, so use an explicit no-match cutoff.
        if (minScore == maxScore)
                return numeric_limits<float>::infinity();

        // count the total number of observations in the histogram
        double totObs = 0.0;
        for (size_t i = 0; i < numBins; i++)
                totObs += counts[i];

        if (totObs == 0.0)
                throw runtime_error("Cannot compute a p-value threshold: histogram has no observations.");

        // compute the fraction of best observations
        double bestObs = pvalue * totObs;

        double curr = bestObs;
        for (ssize_t i = numBins-1; i >= 0; i--) {
                if (counts[i] == 0)
                        continue;
                if (counts[i] < curr)
                        curr -= counts[i];
                else {
                        double frac = curr / counts[i];
                        float cutoffi = frac * i + (1.0-frac) * (i+1);
                        return cutoffi * width + minScore;
                }
        }

        return maxScore;
}

void ScoreHistogram::writeGNUPlotFile(const string& dir,
                                      const string& baseFilename,
                                      const string& label, const string& model,
                                      const string& sample) const
{
        string filename = dir + baseFilename + ".dat";
        ofstream ofs(filename.c_str());
        if (!ofs)
                throw runtime_error("Error: cannot write to file " + filename);

        ofs.precision(numeric_limits<float>::max_digits10);
        ofs << numBins << "\t" << minScore << "\t" << maxScore << "\n";
        uLong checksum = 0;
        for (size_t i = 0; i < numBins; i++) {
                const size_t count = counts[i];
                checksum = updateCountChecksum(checksum, count);
                ofs << (0.5 + i) * width + minScore << "\t" << count << "\n";
        }
        // A trailing comment keeps the numeric header and bins readable by older tools.
        ofs << "# BLAMM-v2 " << checksum << ' ' << model << (sample.empty() ? " theoretical-grid2" : " empirical" + sample) << "\n";
        ofs.close();
        if (!ofs)
                throw runtime_error("Error writing histogram: " + filename);

        size_t maxy = 0;
        for (size_t i = 0; i < numBins; i++)
                maxy = max<size_t>(maxy, counts[i]);
        maxy *= 1.1;

        filename = dir + baseFilename + ".gnu";
        ofs.open(filename.c_str());
        if (!ofs)
                throw runtime_error("Error: cannot write to file " + filename);

        ofs << "set output \"" << baseFilename << ".ps\"\n";
        ofs << "set key autotitle columnhead\n";
        ofs << "set terminal postscript landscape\n";
        ofs << "set terminal postscript noenhanced\n";
        ofs << "set xrange [" << minScore << ":" << maxScore << "]\n";
        ofs << "set yrange [" << 0 << ":" << maxy << "]\n";
        ofs << "set xlabel \'PWM score\'" << endl;
        ofs << "set ylabel \'count\'" << endl;
        ofs << "plot \"" << baseFilename << ".dat\" using 1:2 title \'"
            << label << "\' with boxes\n";

        ofs.close();
        if (!ofs)
                throw runtime_error("Error writing plot script: " + filename);
}

void ScoreHistogram::addTheoretical(const Motif& motif, const array<float, 4>& background,
                                    size_t length)
{
        map<long long, double> spectrum;
        motif.computeTheoreticalSpectrum(numBins, background, spectrum);
        // Round cumulative tail counts, so fractional contributions are
        // carried into the next bin and the total is exactly length.
        long double total = 0;
        for (const auto& entry : spectrum)
                total += entry.second;
        long double tail = 0;
        size_t assigned = 0;
        for (auto it = spectrum.rbegin(); it != spectrum.rend(); ++it) {
                const size_t bin = it->first <= 0 ? 0 : min<size_t>(it->first, numBins - 1);
                tail += it->second;
                const size_t target = it->first == spectrum.begin()->first ? length :
                        min(length, static_cast<size_t>(round(length * tail / total)));
                counts[bin].fetch_add(target - assigned);
                assigned = target;
        }
}

ScoreHistogram::LoadResult ScoreHistogram::loadHistogram(const string& filename,
                                                         const string& model, const string& sample,
                                                         const Motif& motif)
{
        ifstream ifs(filename.c_str());
        if (!ifs) {
                if (errno == ENOENT)
                        return LoadResult::Missing;
                throw runtime_error("Cannot read histogram: " + filename);
        }

        // Each bin requires at least a center, a count and two separators.
        ifs.seekg(0, ios::end);
        const streamoff bytes = ifs.tellg();
        ifs.seekg(0);
        if (!readSize(ifs, numBins) || numBins < 2 || numBins > maxBins ||
            bytes / 4 < static_cast<streamoff>(numBins) ||
            !(ifs >> minScore >> maxScore) || !isfinite(minScore) || !isfinite(maxScore) ||
            !isfinite(maxScore - minScore) || maxScore < minScore)
                throw runtime_error("Invalid histogram header: " + filename);
        width = (maxScore - minScore) / (float)numBins;
        auto* storage = new std::atomic<size_t>[numBins];
        delete [] counts;
        counts = storage;

        uLong checksum = 0;
        bool validGrid = minScore == motif.getMinScore() && maxScore == motif.getMaxScore();
        size_t total = 0;
        for (size_t i = 0; i < numBins; i++) {
                double bin;
                size_t val;
                if (!(ifs >> bin) || !isfinite(bin) || !readSize(ifs, val) ||
                    val > numeric_limits<size_t>::max() - total)
                        throw runtime_error("Invalid histogram data: " + filename);
                // Centers are serialized with nine significant digits.
                const double expected = (0.5 + i) * width + minScore;
                if (abs(bin - expected) > 5.1e-9 * abs(expected))
                        validGrid = false;
                checksum = updateCountChecksum(checksum, val);
                total += val;
                counts[i] = val;
        }
        string metadata;
        getline(ifs >> ws, metadata);
        if (ifs.bad())
                throw runtime_error("Cannot read histogram: " + filename);
        const string prefix = "# BLAMM-v2 " + to_string(checksum) + " " + model;
        if (metadata != prefix + " theoretical-grid2" && metadata != prefix + " empirical" + sample)
                return LoadResult::Incompatible;
        if (!validGrid)
                throw runtime_error("Invalid histogram score grid: " + filename);
        return LoadResult::Loaded;
}

// ============================================================================
// MOTIF
// ============================================================================

size_t char2idx(char c)
{
        if (c == 'A' || c == 'a')
                return 0;
        if (c == 'C' || c == 'c')
                return 1;
        if (c == 'G' || c == 'g')
                return 2;
        if (c == 'T' || c == 't')
                return 3;
        return 4;
}

// Keep the highest distinct scores without quantizing. A discarded prefix
// cannot re-enter the top ranks: every better prefix can take a zero-loss
// extension. Merge the four sorted extensions, summing all ties at each step.
bool PvalueTable::buildExactTail(const array<double, 4>& prob)
{
        const size_t limit = 1024;
        using State = pair<double, double>; // loss, probability mass
        vector<State> current(1, State(0.0, 1.0)), next;
        bool complete = true;
        for (const auto& row : losses) {
                next.clear();
                array<size_t, 4> pos = {};
                array<double, 4> head = row;
                while (true) {
                        const double loss = *min_element(head.begin(), head.end());
                        if (!isfinite(loss))
                                break;
                        if (next.size() == limit) {
                                complete = false;
                                break;
                        }
                        double mass = 0;
                        for (size_t b = 0; b < 4; ++b) {
                                while (head[b] == loss) {
                                        mass += current[pos[b]].second * prob[b];
                                        ++pos[b];
                                        head[b] = pos[b] == current.size() ? numeric_limits<double>::infinity()
                                                                           : current[pos[b]].first + row[b];
                                }
                        }
                        next.emplace_back(loss, mass);
                }
                current.swap(next);
        }
        double tail = 0;
        for (const auto& state : current) {
                exactLosses.push_back(state.first);
                tail += state.second;
                cumulative.push_back(min(tail, 1.0));
        }
        if (complete)
                cumulative.back() = 1.0;
        return complete;
}

PvalueTable::PvalueTable(const Motif& motif, const array<double, 4>& prob, double pseudocount)
{
        // The scanned word is always in reference orientation. For minus hits
        // the PWM has already been reverse-complemented, so use the same
        // reference base probabilities on both strands.
        for (size_t b = 0; b < 4; ++b) {
                if (!isfinite(prob[b]) || prob[b] <= 0)
                        throw runtime_error("Invalid nucleotide background for --pvalues. Use a positive PSEUDOCOUNT.");
        }

        // Recompute the PWM in double precision so rounding individual
        // FP32 weights cannot split tied words. The row normalization
        // cancels when subtracting the best weight. As in PFM2PWM, only
        // the score denominator is complemented for the reverse strand.
        const auto& pfm = motif.getPFM();
        double range = 0;
        losses.resize(motif.size());
        for (size_t i = 0; i < motif.size(); ++i) {
                array<double, 4> row;
                for (size_t b = 0; b < 4; ++b) {
                        const double bg = prob[motif.isRevCompl() ? 3 - b : b];
                        row[b] = log2((pfm[i][b] + pseudocount) / bg);
                        if (!isfinite(row[b]))
                                throw runtime_error("--pvalues requires finite PWM weights for " +
                                                    motif.getName() + ". Use a positive PSEUDOCOUNT.");
                }
                auto bounds = minmax_element(row.begin(), row.end());
                range += *bounds.second - *bounds.first;
                for (size_t b = 0; b < 4; ++b)
                        losses[i][b] = *bounds.second - row[b];
        }
        bins.resize(motif.size());
        if (buildExactTail(prob))
                return;

        // For the remaining scores use a bounded grid, independent of the
        // filtering histogram. Accumulate from best to worst to retain tiny tails.
        const double scale = 16384.0 / range;
        vector<double> distribution(1, 1.0), next;
        for (size_t i = 0; i < motif.size(); ++i) {
                auto& bin = bins[i];
                for (size_t b = 0; b < 4; ++b)
                        bin[b] = lround(losses[i][b] * scale);
                next.assign(distribution.size() + *max_element(bin.begin(), bin.end()), 0.0);
                for (size_t b = 0; b < 4; ++b)
                        for (size_t j = 0; j < distribution.size(); ++j)
                                next[j + bin[b]] += distribution[j] * prob[b];
                distribution.swap(next);
        }
        partial_sum(distribution.begin(), distribution.end(), distribution.begin());
        // Less significant hits cannot have smaller p-values than the
        // last exact score, even if a nearby score rounds across the boundary.
        const double lastExact = cumulative.back();
        cumulative.reserve(cumulative.size() + distribution.size());
        for (double p : distribution)
                cumulative.push_back(max(lastExact, p / distribution.back()));
}

unsigned int PvalueTable::index(const char* window) const
{
        static const auto baseIndex = [] {
                array<unsigned char, 256> lookup;
                for (size_t i = 0; i < lookup.size(); ++i)
                        lookup[i] = char2idx(static_cast<char>(i));
                return lookup;
        }();

        // Match the discretization of the null. Rounding the final FP32
        // sum instead can exclude the hit's own probability mass.
        double loss = 0;
        unsigned int bin = 0;
        for (size_t i = 0; i < losses.size(); ++i) {
                const size_t base = baseIndex[static_cast<unsigned char>(window[i])];
                assert(base < 4); // FastaBatch splits blocks at ambiguous bases.
                loss += losses[i][base];
                bin += bins[i][base];
        }
        if (loss <= exactLosses.back()) {
                // Include ties that differ only by roundoff in the log sum.
                const double tolerance = 16 * numeric_limits<double>::epsilon() * (loss + 1) * losses.size();
                return upper_bound(exactLosses.begin(), exactLosses.end(), loss + tolerance) - exactLosses.begin() - 1;
        }
        return exactLosses.size() + bin;
}

void Motif::computeTheoreticalSpectrum(size_t numBins, const array<float, 4>& background,
                                       map<long long, double>& spectrum) const
{
        spectrum.clear();
        const double lo = getMinScore(), hi = getMaxScore();
        if (lo == hi) {
                spectrum[0] = 1.0;
                return;
        }

        // Rounding each row directly to the output grid can turn every
        // weight into zero on long motifs. Allow at least eight grid steps
        // per position on average, then bin the completed sums only once.
        const double scale = max(numBins, 8 * size()) / (hi - lo);
        vector<double> current(1, 1.0), next;
        for (size_t pos = 0; pos < size(); ++pos) {
                // Use canonical order but keep reference-base probabilities.
                const auto& row = PWM[revComp ? size() - pos - 1 : pos];
                const double minimum = *min_element(row.begin(), row.end());
                array<size_t, 4> delta;
                for (size_t b = 0; b < 4; ++b)
                        delta[b] = llround((row[b] - minimum) * scale);
                next.assign(current.size() + *max_element(delta.begin(), delta.end()), 0.0);
                for (size_t k = 0; k < 4; ++k) {
                        const size_t base = revComp ? 3 - k : k;
                        for (size_t j = 0; j < current.size(); ++j)
                                next[j + delta[base]] += current[j] * background[base];
                }
                current.swap(next);
        }

        // Row rounding also moves the maximum. Anchor both ends of the
        // integer grid to the actual extrema before merging probability mass.
        const size_t span = current.size() - 1;
        for (size_t i = 0; i <= span; ++i)
                if (current[i] > 0)
                        spectrum[(i * numBins + span / 2) / span] += current[i];
}

void Motif::PFM2PWM(array<float, 4> bgProb, float pseudoCount)
{
        // if the motif is a reverse-complementary motif, also complement the bgProb
        if (revComp) {
                swap<float>(bgProb[0], bgProb[3]);
                swap<float>(bgProb[1], bgProb[2]);
        }

        // compute the PWM
        PWM.resize(PFM.size());
        PPM.resize(PFM.size());
        for (size_t i = 0; i < PFM.size(); i++) {
                float totCounts = (float)accumulate(PFM[i].begin(), PFM[i].end(), 0.0);
                totCounts += 4.0f * pseudoCount;

                for (size_t j = 0; j < 4; j++) {
                        // compute the PPM
                        PPM[i][j] = (float(PFM[i][j]) + pseudoCount) / totCounts;
                        // and convert to PWM
                        PWM[i][j] = log2(PPM[i][j] / bgProb[j]);
                        if (!isfinite(PWM[i][j]))
                                throw runtime_error("Non-finite PWM weight for " + name +
                                                    ". Check background frequencies and PSEUDOCOUNT.");
                }
        }
}

float Motif::getScore(const std::string& pattern) const
{
        // make sure the pattern and motif have the same size
        if (pattern.size() < size())
                return getMinScore();

        float score = 0.0f;
        for (size_t i = 0; i < size(); i++) {
                size_t j = char2idx(pattern[i]);
                if (j < 4)      // if ACTG character
                        score += PWM[i][j];
        }

        return score;
}

void Motif::prepareScoreCheck(const array<double, 4>& background, double pseudocount)
{
        precisePWM.resize(size());
        double magnitude = 0, conversion = 0;
        for (size_t i = 0; i < size(); ++i) {
                const double total = accumulate(PFM[i].begin(), PFM[i].end(), 4 * pseudocount);
                double largest = 0, error = 0;
                for (size_t b = 0; b < 4; ++b) {
                        const double bg = background[revComp ? 3 - b : b];
                        const double weight = log2((PFM[i][b] + pseudocount) / total / bg);
                        precisePWM[i][b] = weight;
                        largest = max(largest, abs(double(PWM[i][b])));
                        error = max(error, abs(weight - PWM[i][b]));
                }
                magnitude += largest;
                conversion += error;
        }
        // A one-hot window contributes one rounded weight per position.
        // Bound both the weight error and any order of FP32 addition.
        const double nu = size() * numeric_limits<float>::epsilon() / 2.0;
        scoreError = nu >= 1 ? numeric_limits<float>::infinity() :
                nextafterf(conversion + magnitude * nu / (1 - nu), numeric_limits<float>::infinity());
}

float Motif::checkedScore(const char* window) const
{
        double score = 0, magnitude = 0;
        for (size_t pos = 0; pos < size(); ++pos) {
                const size_t i = revComp ? size() - pos - 1 : pos;
                const double weight = precisePWM[i][char2idx(window[i])];
                score += weight;
                magnitude += abs(weight);
        }
        // Cancellation of opposite log odds can leave a double-precision
        // residual. Preserve the inclusive zero boundary for those ties.
        const double residual = numeric_limits<double>::epsilon() * (size() + 2) * magnitude;
        return abs(score) <= residual ? 0.0f : static_cast<float>(score);
}

void Motif::prepareMaximumBases(const array<double, 4>& background, double pseudocount)
{
        // Row normalization and log2 preserve rank. Compare odds before
        // converting weights to FP32, which can merge distinct maxima.
        maximumBases.resize(size());
        for (size_t i = 0; i < size(); ++i) {
                array<double, 4> odds;
                for (size_t b = 0; b < 4; ++b)
                        odds[b] = (PFM[i][b] + pseudocount) / background[revComp ? 3 - b : b];
                const double best = *max_element(odds.begin(), odds.end());
                for (size_t b = 0; b < 4; ++b)
                        maximumBases[i][b] = best - odds[b] <= 4 * numeric_limits<double>::epsilon() * best;
        }
}

bool Motif::hasMaximumScore(const std::string& pattern) const
{
        if (pattern.size() < size())
                return false;

        for (size_t i = 0; i < size(); i++) {
                size_t j = char2idx(pattern[i]);
                if (j >= 4 || !isMaximumBase(i, j))
                        return false;
        }
        return true;
}

float Motif::getMaxScore() const
{
        double maxScore = 0.0;

        for (auto& pos : PWM) {
                float maxAC = max<float>(pos[0], pos[1]);
                float maxGT = max<float>(pos[2], pos[3]);
                maxScore += max<float>(maxAC, maxGT);
        }

        return maxScore;
}

float Motif::getMinScore() const
{
        double minScore = 0.0;

        for (auto& pos : PWM) {
                float minAC = min<float>(pos[0], pos[1]);
                float minGT = min<float>(pos[2], pos[3]);
                minScore += min<float>(minAC, minGT);
        }

        return minScore;
}

void Motif::revCompl()
{
        // reverse complement the position frequency matrix
        reverse(PFM.begin(), PFM.end());

        for (auto& row : PFM)
                reverse(row.begin(), row.end());

        // reverse complement the position weight matrix
        reverse(PWM.begin(), PWM.end());

        for (size_t i = 0; i < PWM.size(); i++) {
                array<float, 4> copy = PWM[i];
                PWM[i] = array<float, 4>{copy[3], copy[2], copy[1], copy[0]};
        }

        revComp = !revComp;
}

void Motif::writeMOODSFile(const std::string& filename) const
{
        ofstream ofs(filename.c_str());

        for (size_t i = 0; i < 4; i++) {
                ofs << PFM[0][i];
                for (size_t j = 1; j < PFM.size(); j++)
                        ofs << "\t" << PFM[j][i];
                ofs << "\n";
        }
}

ostream& operator<< (ostream& os, const Motif& m)
{
        cout.precision(2);
        os << m.name << "\n";
        for (auto pos : m.PWM)
                os << fixed << pos[0] << " ";
        os << "\n";
        for (auto pos : m.PWM)
                os << fixed << pos[1] << " ";
        os << "\n";
        for (auto pos : m.PWM)
                os << fixed << pos[2] << " ";
        os << "\n";
        for (auto pos : m.PWM)
                os << fixed << pos[3] << " ";
        os << "\n";
        return os;
}

// ============================================================================
// MOTIF CONTAINER
// ============================================================================

void MotifContainer::load(const string& filename, bool loadPermutations, bool useFileBackground)
{
        vector<Motif> allMotifs;

        const auto dot = filename.find_last_of('.');
        string extension = dot == string::npos ? "" : filename.substr(dot);
        for (char& c : extension)
                c = static_cast<char>(tolower(static_cast<unsigned char>(c)));
        memeFormat = extension == ".meme";
        // Some collections distribute minimal MEME files with a .txt suffix.
        if (extension == ".txt") {
                ifstream input(filename);
                string first, second;
                if (input >> first >> second)
                        memeFormat = first == "MEME" && second == "version";
        }
        useMemeBackground = useFileBackground;
        if (memeFormat)
                loadMemeMotifs(filename, allMotifs);
        else if (extension == ".jaspar")
                loadJasparMotifs(filename, allMotifs);
        else
                loadCBMotifs(filename, allMotifs);
        if (useMemeBackground && (!memeFormat || !memeBackground[0]))
                throw runtime_error("--meme-background requires a MEME file with background letter frequencies.");

        if (allMotifs.empty())
                throw runtime_error("No motifs found in " + filename);

        // Each identifier must unambiguously name one output and one model.
        set<string> identifiers;
        for (const auto& motif : allMotifs) {
                if (!identifiers.insert(motif.getName()).second)
                        throw runtime_error("Duplicate motif identifier " + motif.getName() + " in " + filename);
                if (memeFormat || loadPermutations || !motif.isPermutation()) {
                        motifs.push_back(motif);
                }
        }
}

string MotifContainer::histogramModel(const Motif& motif, float pseudocount) const
{
        // Record the actual FP32 model, including positional order. Equal
        // score bounds alone do not imply equal distributions.
        ostringstream model;
        model.precision(numeric_limits<float>::max_digits10);
        model << (motif.isRevCompl() ? '-' : '+') << ' ' << pseudocount;
        for (float probability : background)
                model << ' ' << probability;
        for (size_t i = 0; i < motif.size(); ++i)
                for (float weight : motif[i])
                        model << ' ' << weight;
        return model.str();
}

string MotifContainer::histogramName(const string& group, const Motif& motif) const
{
        // A permuted matrix can have a different empirical distribution.
        // Keep the full identifier, escaping path separators in filenames only.
        string id;
        for (char c : motif.getName()) {
                if (c == '/') id += "%2F";
                else if (c == '\\') id += "%5C";
                else if (c == '%') id += "%25";
                else id += c;
        }
        // An asymmetric reference background gives the two orientations
        // different null distributions, even when their score ranges agree.
        return (motif.isRevCompl() ? "hist-rc_" : "hist_") + group + "_" + id +
               (useMemeBackground ? ".meme-bg" : "");
}

void MotifContainer::loadCBMotifs(const std::string& filename,
                                  vector<Motif>& motifs)
{
        ifstream ifs(filename.c_str());
        if (!ifs)
                throw runtime_error("Could not open file: " + filename);

        string line;
        while (getline(ifs, line)) {
                if (!line.empty() && line.back() == '\r')
                        line.pop_back();
                if (line.find_first_not_of(" \t") == string::npos)
                        continue;
                if (line.front() == '>') {
                        if (line.find_first_not_of(" \t", 1) == string::npos ||
                            (!motifs.empty() && !motifs.back().size()))
                                throw runtime_error("Empty Cluster-Buster motif or identifier in " + filename);
                        motifs.emplace_back(line.substr(1));
                        continue;
                }

                istringstream row(line);
                array<size_t, 4> counts;
                string extra;
                for (auto& count : counts)
                        if (!readSize(row, count))
                                throw runtime_error("Invalid Cluster-Buster counts in " + filename);
                if (motifs.empty() || (row >> extra))
                        throw runtime_error("Invalid Cluster-Buster row in " + filename);
                motifs.back().addCharacter(counts);
        }
        if (ifs.bad() || (!motifs.empty() && !motifs.back().size()))
                throw runtime_error("Incomplete Cluster-Buster motif in " + filename);

        sort(motifs.begin(), motifs.end());
}

void MotifContainer::loadJasparMotifs(const std::string& filename,
                                      vector<Motif>& motifs)
{
        ifstream ifs(filename.c_str());
        if (!ifs)
                throw runtime_error("Could not open file: " + filename);

        string name, line;
        while (ifs >> name) {
                if (name.size() < 2 || name[0] != '>')
                        throw runtime_error("Expected a JASPAR motif identifier in " + filename);
                name.erase(0, 1);
                getline(ifs, line); // optional description

                array<vector<size_t>, 4> freq;
                for (size_t i = 0; i < freq.size(); ++i) {
                        auto invalid = [&]() {
                                return runtime_error("Invalid JASPAR row " + string(1, "ACGT"[i]) +
                                                     " for " + name + " in " + filename);
                        };
                        if (!getline(ifs, line))
                                throw invalid();
                        istringstream row(line);
                        char base, bracket;
                        if (!(row >> base >> bracket) || base != "ACGT"[i] || bracket != '[')
                                throw invalid();
                        while (row >> ws && row.peek() != ']') {
                                size_t count;
                                if (row.peek() == '-' || !(row >> count))
                                        throw invalid();
                                freq[i].push_back(count);
                        }
                        if (!(row >> bracket) || bracket != ']' || !(row >> ws).eof() ||
                            freq[i].empty() || freq[i].size() != freq[0].size())
                                throw invalid();
                }

                motifs.emplace_back(name);
                for (size_t i = 0; i < freq[0].size(); ++i)
                        motifs.back().addCharacter({freq[0][i], freq[1][i], freq[2][i], freq[3][i]});
        }
        if (ifs.bad())
                throw runtime_error("Error reading JASPAR file: " + filename);

        sort(motifs.begin(), motifs.end());
}

void MotifContainer::addReverseComplements()
{
        vector<Motif> copy = motifs;
        motifs.clear();

        for (Motif& m : copy) {
                motifs.push_back(m);
                m.revCompl();
                motifs.push_back(m);
        }
}

TilePair MotifContainer::findBestSplit(const MatrixTile& input)
{
        size_t bestZeroArea = 0;
        size_t bestJ = input.colStart + 1;

        for (size_t j = input.colStart + 1; j < input.colEnd; j++) {
                size_t numCols = j - input.colStart;
                size_t numRows = input.rowEnd - 4*motifs[j-1].size();
                size_t zeroArea = numCols * numRows;

                if (zeroArea > bestZeroArea) {
                        bestZeroArea = zeroArea;
                        bestJ = j;
                }
        }

        MatrixTile left(input.rowStart, input.colStart, 4*motifs[bestJ-1].size(), bestJ);
        MatrixTile right(input.rowStart, bestJ, input.rowEnd, input.colEnd);

        return make_pair(left, right);
}

bool MotifContainer::keepSplit(const TilePair& tilePair, size_t tileMinZeroArea)
{
        const MatrixTile& f = tilePair.first;
        const MatrixTile& s = tilePair.second;

        size_t zeroArea = (s.rowEnd - f.rowEnd) * (f.colEnd - f.colStart);
        return (zeroArea >= tileMinZeroArea);
}

void MotifContainer::generateMatrixTiles(size_t tileMinZeroArea)
{
        size_t nRows = 4 * getMaxMotifLen();
        size_t nCols = motifs.size();

        cout << "Matrix P has dimensions: " << nRows << " x " << nCols << endl;

        matrixTiles.clear();
        matrixTiles.push_back(MatrixTile(0, 0, nRows, nCols));
        while (true) {
                vector<MatrixTile> newTiles;
                bool didSomething = false;

                for (const auto& it : matrixTiles) {
                        auto res = findBestSplit(it);

                        if (it.colEnd - it.colStart > 1 && keepSplit(res, tileMinZeroArea)) {
                                // keep the split
                                didSomething = true;
                                newTiles.push_back(res.first);
                                newTiles.push_back(res.second);
                        } else {
                                // keep the original
                                newTiles.push_back(it);
                        }
                }

                matrixTiles = newTiles;

                if (!didSomething)
                        break;
        }

        auto oldPrecision = cout.precision();
        cout.precision(2);

        // compute the zero fraction
        size_t zeroElements = 0;
        for (size_t i = 0; i < nCols; i++)
                zeroElements += nRows - 4 * motifs[i].size();

        double zeroFrac = (double)zeroElements / (double)(nRows * nCols);
        cout << "Matrix P initially contains " << 100.0*zeroFrac << "% zeros\n";
        cout << "Matrix P has been partitioned into " << matrixTiles.size() << " tile(s):\n";

        for (const auto& it : matrixTiles)
                cout << "\t" << it << "\n";

        for (const auto& it : matrixTiles)
                zeroElements -= (nRows - it.rowEnd) * (it.colEnd - it.colStart);
        zeroFrac = (double)zeroElements / (double)(nRows * nCols);
        cout << "Tiled matrix P contains " << 100.0*zeroFrac << "% zeros\n";

        cout.precision(oldPrecision);

        /*ofstream ofs("hist.dat");
        for (size_t i = 0; i < height.size(); i++)
                ofs << i+1 << "\t" << height[i] << "\n";*/
}

void MotifContainer::generateWeights(const Species& species, float pseudoCount)
{
        if (useMemeBackground) {
                preciseBackground = memeBackground;
                copy(memeBackground.begin(), memeBackground.end(), background.begin());
        } else {
                background = species.getNuclProbabilities(pseudoCount);
                const auto counts = species.getNuclCounts();
                const double total = accumulate(counts.begin(), counts.end(), 4.0 * pseudoCount);
                for (size_t b = 0; b < 4; ++b)
                        preciseBackground[b] = (counts[b] + double(pseudoCount)) / total;
        }
        // compute the PWM for each motif
        for (auto& motif : motifs)
                motif.PFM2PWM(background, pseudoCount);
}

void MotifContainer::generateMatrix(const Species& species,
                                    float pseudoCount, bool maxScoreOnly)
{
        generateWeights(species, pseudoCount);

        // allocate memory for matrix P
        size_t nRows = 4 * getMaxMotifLen();
        size_t nCols = motifs.size();
        P.resize(nRows, nCols, 0.0f);

        // fill the matrix
        col2MotifID.clear();
        for (size_t i = 0; i < motifs.size(); i++) {
                Motif& fwd = motifs[i];
                if (maxScoreOnly)
                        fwd.prepareMaximumBases(preciseBackground, pseudoCount);
                for (size_t j = 0; j < fwd.size(); j++) {
                        for (size_t o = 0; o < 4; o++) {
                                // At relative threshold 1, use an exact mismatch
                                // count instead of summing rounded PWM weights.
                                // Keep the original PWM for reporting scores.
                                P(4*j+o, i) = maxScoreOnly ?
                                        (fwd.isMaximumBase(j, o) ? 0.0f : -1.0f) : fwd[j][o];
                        }
                }
                col2MotifID.push_back(i);
        }
}

void MotifContainer::writeMotifNames(const std::string& filename)
{
        ofstream ofs(filename.c_str());

        for (auto m : motifs)
                ofs << m.getName() << "\n";

        ofs.close();
}

void MotifContainer::writePossumFile(const std::string& filename)
{
        ofstream ofs(filename.c_str());
        for (auto& m : motifs) {
                ofs << "BEGIN GROUP" << endl;
                ofs << "BEGIN FLOAT" << endl;
                ofs << "ID " << m.getName() << endl;
                ofs << "AC " << "dummy" << endl;
                ofs << "DE " << "dummy description" << endl;
                ofs << "AP DNA" << endl;
                ofs << "LE " << m.size() << endl;
                for (size_t i = 0; i < m.size(); i++)
                        ofs << "MA " << m[i][0] << " " << m[i][1] << " "
                            << m[i][2] << " " << m[i][3] << endl;
                ofs << "END" << endl;
                ofs << "END" << endl;
        }
}

void MotifContainer::writeMOODSFiles()
{
        for (const auto& it : motifs)
                it.writeMOODSFile(it.getName() + ".pfm");
}

size_t MotifContainer::getMaxMotifLen() const
{
        size_t maxMotifLen = 0;
        for (const auto& it : motifs)
                maxMotifLen = max<size_t>(maxMotifLen, it.size());
        return maxMotifLen;
}

// ============================================================================
// MOTIF OCCURRENCES
// ============================================================================

ostream& operator<< (ostream& os, const MotifOccurrence& m)
{
        os << m.getMotifID() << "\t" << m.getSpeciesID() << "\t"
           << m.getSequenceID() << "\t" << m.getSequencePos() << "\t"
           << m.getStrand() << "\t" << m.getScore();
        return os;
}
