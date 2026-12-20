// SPDX-License-Identifier: GPL-3.0-or-later
// Inclusive theoretical PWM tails for filtering and annotation.

#include "motif.h"

#include <algorithm>
#include <cmath>
#include <utility>

using namespace std;

// A discarded prefix cannot re-enter the top ranks: every better prefix
// can take a zero-loss extension. Merge all ties before testing the limit.
bool PvalueTable::buildExactTail(const BackgroundProbabilities& prob, size_t limit)
{
        using State = pair<double, long double>; // loss, probability mass
        vector<State> current(1, State(0.0, 1.0)), next;
        bool complete = true;
        for (const auto& row : losses) {
                next.clear();
                if (current.size() * 4 >= limit)
                        next.reserve(limit);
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
                        long double mass = 0;
                        const double tie = loss + 8 * numeric_limits<double>::epsilon() * (loss + 1);
                        for (size_t b = 0; b < 4; ++b) {
                                while (head[b] <= tie) {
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
        exactLosses.clear();
        cumulative.clear();
        exactLosses.reserve(current.size());
        cumulative.reserve(current.size());
        long double tail = 0;
        for (const auto& state : current) {
                exactLosses.push_back(state.first);
                tail += state.second;
                cumulative.push_back(min(double(tail), 1.0));
        }
        if (complete)
                cumulative.back() = 1.0;
        return complete;
}

// For true loss L and integer loss J, J <= scale * L <= J + error.
// Hence Pr[J <= floor(scale*x)] bounds Pr[L <= x] from above. Refining
// a nested grid tightens the bound. Never interpolate through a score tie.
void PvalueTable::buildBounds(const BackgroundProbabilities& prob, double range, double alpha)
{
        vector<array<size_t, 4>> steps(losses.size());
        size_t resolution = 4096;
        for (;; resolution *= 4) {
                scale = resolution / range;
                double error = 0;
                for (size_t i = 0; i < losses.size(); ++i) {
                        double worst = 0;
                        for (size_t b = 0; b < 4; ++b) {
                                const double scaled = losses[i][b] * scale;
                                steps[i][b] = static_cast<size_t>(scaled);
                                worst = max(worst, scaled - steps[i][b]);
                        }
                        error += worst;
                }
                // Refine in score units (bits), independently of the query.
                // Cap storage even if the requested precision is unattainable.
                if (error / scale <= 0.02 || resolution == 65536)
                        break;
        }

        // A coarse convolution locates the part of the fine grid we
        // need. Losses never decrease, so larger indices can be discarded
        // at every row. Use identical fine steps for all alpha values.
        auto convolve = [&](size_t divisor, size_t limit) {
                vector<double> distribution(1, 1.0), next;
                for (const auto& step : steps) {
                        const size_t largest = *max_element(step.begin(), step.end()) / divisor;
                        next.assign(min(limit, distribution.size() + largest), 0.0);
                        for (size_t b = 0; b < 4; ++b) {
                                const size_t offset = step[b] / divisor;
                                if (offset >= next.size())
                                        continue;
                                const size_t n = min(distribution.size(), next.size() - offset);
                                const double p = prob[b];
                                for (size_t j = 0; j < n; ++j)
                                        next[j + offset] += distribution[j] * p;
                        }
                        distribution.swap(next);
                }
                return distribution;
        };
        size_t limit = resolution + 1;
        if (alpha < 1) {
                const size_t divisor = 32;
                const auto coarse = convolve(divisor, limit);
                long double sum = 0;
                for (size_t j = 0; j < coarse.size(); ++j) {
                        sum += coarse[j];
                        if (sum > alpha) {
                                // Each rounded step discards at most divisor-1.
                                limit = min(limit, j * divisor + steps.size() * (divisor - 1) + 1);
                                break;
                        }
                }
        }
        const auto distribution = convolve(1, limit);
        const double lastExact = cumulative.back();
        long double tail = 0;
        cumulative.reserve(cumulative.size() + distribution.size());
        for (double mass : distribution) {
                tail += mass;
                cumulative.push_back(max(lastExact, min(1.0, double(tail))));
        }
        // The last bin either covers the whole distribution or has
        // already crossed alpha by construction.
        cumulative.back() = 1.0;
}

PvalueTable::PvalueTable(const Motif& motif, const BackgroundProbabilities& prob,
                         double alpha, bool report) : filtering(alpha < 1)
{
        // The PWM already has the requested orientation. The reference
        // word has the same sampling probabilities on both strands.
        const auto& pwm = motif.getPrecisePWM();
        assert(pwm.size() == motif.size());
        double range = 0;
        losses.resize(motif.size());
        for (size_t i = 0; i < motif.size(); ++i) {
                const auto& row = pwm[i];
                const auto bounds = minmax_element(row.begin(), row.end());
                bestScore += *bounds.second;
                range += *bounds.second - *bounds.first;
                for (size_t b = 0; b < 4; ++b)
                        losses[i][b] = *bounds.second - row[b];
        }
        tolerance = 16 * numeric_limits<double>::epsilon() * (range + 1) * motif.size();

        // Stop as soon as the first score group above alpha is known.
        // Bound the work on longer motifs, where distinct scores proliferate.
        const size_t budget = motif.size() <= 10 ? 65536 : motif.size() <= 16 ? 8192 : 2048;
        const size_t initial = motif.size() <= 10 ? 128 : motif.size() <= 16 ? 1024 : budget;
        for (size_t limit = initial; ; limit = min(budget, limit * 8)) {
                // Keep one extra group to delimit the last exact rank. An
                // ambiguous boundary must include the next group's mass.
                if (buildExactTail(prob, limit + 1) || cumulative[limit - 1] > alpha)
                        break;
                if (limit == budget) {
                        firstExcludedLoss = exactLosses.back();
                        exactLosses.pop_back();
                        cumulative.pop_back();
                        buildBounds(prob, range, alpha);
                        break;
                }
        }

        const size_t accepted = upper_bound(cumulative.begin(), cumulative.end(), alpha) - cumulative.begin();
        if (accepted)
                lastAccepted = exactLosses[min(accepted, exactLosses.size()) - 1];
        if (accepted < exactLosses.size())
                firstExcludedLoss = exactLosses[accepted];
        if (accepted > exactLosses.size())
                firstExcludedBin = accepted - exactLosses.size();

        // A filtering-only scan needs only the cutoff and the row losses
        // for borderline candidates. Keep annotations only for eligible hits.
        if (!report) {
                vector<double>().swap(exactLosses);
                vector<double>().swap(cumulative);
        } else if (filtering) {
                exactLosses.resize(min(exactLosses.size(), accepted));
                cumulative.resize(accepted);
                exactLosses.shrink_to_fit();
                cumulative.shrink_to_fit();
        }
}

float PvalueTable::cutoff() const
{
        if (lastAccepted < 0)
                return numeric_limits<float>::infinity();
        return bestScore - max(lastAccepted, firstExcludedBin ? firstExcludedBin / scale : 0.0);
}

double PvalueTable::loss(const char* window) const
{
        static const auto baseIndex = [] {
                array<unsigned char, 256> lookup;
                for (size_t i = 0; i < lookup.size(); ++i)
                        lookup[i] = char2idx(static_cast<char>(i));
                return lookup;
        }();

        double result = 0;
        for (size_t i = 0; i < losses.size(); ++i) {
                const size_t base = baseIndex[static_cast<unsigned char>(window[i])];
                assert(base < 4);
                result += losses[i][base];
        }
        return result;
}

size_t PvalueTable::bin(double loss) const
{
        return static_cast<size_t>((loss + tolerance) * scale);
}

bool PvalueTable::accepts(double loss) const
{
        return loss + tolerance < firstExcludedLoss || (firstExcludedBin && bin(loss) < firstExcludedBin);
}

void PvalueTable::normalizedLosses(double* dest) const
{
        assert(filtering);
        // accepts() is the union of an exact and an optional binned tail.
        // Every accepted window has loss strictly below the larger boundary.
        // Losses are nonnegative. If one contribution already fails accepts(),
        // adding others cannot rescue the window. Saturate it even at a tie.
        // For all other contributions keep the conservative rounding.
        const double bound = max(firstExcludedLoss, firstExcludedBin ? firstExcludedBin / scale : 0.0);
        const double upper = nextafter(bound, numeric_limits<double>::infinity());
        for (const auto& row : losses)
                for (double value : row)
                        *dest++ = bound == 0 || !accepts(value) ? 1.0 : nextafter(value / upper, 0.0);
}

unsigned int PvalueTable::index(double loss) const
{
        if (!usesBounds() || loss + tolerance < firstExcludedLoss)
                return upper_bound(exactLosses.begin(), exactLosses.end(), loss + tolerance) - exactLosses.begin() - 1;
        return min(cumulative.size() - 1, exactLosses.size() + bin(loss));
}
