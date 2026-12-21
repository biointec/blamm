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

#include <iostream>
#include <cstdio>
#if defined(__SSE__) || defined(_M_X64)
#include <xmmintrin.h>
#elif defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
#endif
#ifdef HAVE_FLOAT_TO_CHARS
#include <charconv>
#endif
#include <fstream>
#include <iomanip>
#include <thread>
#include <algorithm>
#include <sstream>
#include <future>
#include <cstring>
#include <functional>
#include <cmath>
#include <atomic>
#include <limits>
#include <cstdlib>
#include <exception>
#include <cctype>
#include <sys/stat.h>
#ifdef _WIN32
#include <io.h>
#else
#include <unistd.h>
#endif

#include "pwmscan.h"
#include "parse_number.h"
#include "sequence.h"
#include "species.h"

#ifdef HAVE_CUDA
#include "cuda/resources.h"
extern cudaError_t kernel_wrapper(float *R, int m, int n, float *threshold,
                                  int* occIdx, float* occScore, int *nOcc);
#ifdef HAVE_FUSED_CUDA
        #include "cuda/fused.h"
        #include "cuda/loss.h"
#endif
#endif

using namespace std;

void PWMScan::printUsage() const
{
        cout << "Usage: blamm scan [options] motifs.input sequences.input\n";
        cout << "Goal: find PWM matches in sequences\n\n";

        cout << " [options]\n";
        cout << "  -h\t--help\t\tdisplay help message\n";
        cout << "  -q\t--quiet\t\tsuppress progress and routine messages\n";
        cout << "  -s\t--simple\tenable simple (slower) scan algorithm\n";
        cout << "  -c\t--cuda\t\tenable the CUDA scan algorithm\n";
        cout << "  -rc\t--revcompl\talso search the reverse strand for occurrences\n";
        cout << "      \t--count\t\twrite per-group, per-motif strand counts to counts.tsv or -o FILE\n";
        cout << "      \t--pvalues\tinclude a theoretical p-value for each GFF3 match\n";
        cout << "      \t--meme-background\tuse the background frequencies in the MEME file\n";
        cout << "      \t--no-histograms\tignore saved histograms and use theoretical p-value cutoffs\n";
        cout << "      \t--require-precomputed\trequire compatible dictionaries and histograms\n\n";

        cout << " [options arg]\n";
        cout << "  -at\t--absthreshold\tset the minimal absolute score for a motif occurrence\n";
        cout << "  -rt\t--relthreshold\tset the minimal relative score [0..1] for a motif occurrence (default = 0.95)\n";
        cout << "  -pt\t--pthreshold\tset the maximum theoretical p-value [0..1] or use saved empirical cutoffs\n";
        cout << "  -t\t--numthreads\tset the number of parallel threads [default = #cores]\n\n";

        cout << " [file_options]\n";
        cout << "      \t--config FILE\tread settings only from FILE\n";
        cout << "      \t--no-config\tuse built-in settings without reading a file\n";
        cout << "      \t--thresholds-output FILE\twrite thresholds to FILE [default = PWMthresholds.txt]\n";
        cout << "      \t--no-thresholds-output\tskip the threshold table\n";
        cout << "  -H\t--histdir\tdirectory where the histogram file(s) are stored [default = .]\n";
        cout << "  -o\t--output\tfilename or - for stdout [default = occurrences.gff3]\n";
        cout << "      \t\t\t.bed and .bed.gz select BED6, otherwise GFF3\n";
        cout << "  -z\t--gzip\t\tcompress output with gzip (automatic for .gz)\n";
        cout << "  -f\t--format\tbed or gff3 (overrides filename)\n\n";

        cout << " motifs.input accepts JASPAR (.jaspar) or MEME DNA motifs (.meme).\n\n";

        cout << " sequences.input accepts FASTA (.fa, .fasta, .fna, .fas, optionally .gz)\n";
        cout << " or a manifest with a group name and FASTA filename per line.\n\n";

        cout << " Example:\n";
        cout << "  blamm scan -rc -pt 0.0001 -o matches.bed motifs.jaspar genome.fa.gz\n\n";

        cout << "Report bugs to Jan Fostier <jan.fostier@ugent.be>\n";
}

void PWMScan::selectOutputFormat(string format)
{
        const bool infer = format.empty();
        string name = outputFilename;
        for (char& c : name)
                c = static_cast<char>(tolower(static_cast<unsigned char>(c)));
        if (name.size() >= 3 && name.compare(name.size() - 3, 3, ".gz") == 0) {
                gzipOutput = true;
                name.resize(name.size() - 3);
        }
        if (outputFormat == OutputFormat::Counts) {
                if (!infer)
                        throw runtime_error("--count cannot be combined with --format.");
                if (reportPvalues)
                        throw runtime_error("--count cannot be combined with --pvalues.");
                if (outputFilename.empty())
                        outputFilename = gzipOutput ? "counts.tsv.gz" : "counts.tsv";
                return;
        }

        const auto dot = name.find_last_of('.');
        if (infer && dot != string::npos)
                format = name.substr(dot + 1);
        for (char& c : format)
                c = static_cast<char>(tolower(static_cast<unsigned char>(c)));

        if (format == "bed")
                outputFormat = OutputFormat::Bed;
        else if (!infer && format != "gff" && format != "gff3")
                throw runtime_error("Unknown output format '" + format + "'. Choose bed or gff3.");

        if (outputFilename.empty()) {
                outputFilename = outputFormat == OutputFormat::Bed ? "occurrences.bed" : "occurrences.gff3";
                if (gzipOutput)
                        outputFilename += ".gz";
        }
}

void PWMScan::openOutput()
{
        // Use zlib's transparent mode for plain text and fast compression for gzip.
        const char* mode = gzipOutput ? "wb1" : "wbT";
        if (outputFilename == "-") {
                // gzclose owns the descriptor. Keep the original stdout open.
#ifdef _WIN32
                const int fd = _dup(_fileno(stdout));
#else
                const int fd = dup(STDOUT_FILENO);
#endif
                if (fd < 0)
                        throw runtime_error("Cannot duplicate stdout.");
                output.reset(gzdopen(fd, mode));
                if (!output) {
#ifdef _WIN32
                        _close(fd);
#else
                        close(fd);
#endif
                        throw runtime_error("Cannot open stdout.");
                }
        } else {
                output.reset(gzopen(outputFilename.c_str(), mode));
                if (!output)
                        throw runtime_error("Cannot open output file: " + outputFilename);
        }
        if (outputFormat == OutputFormat::Gff3)
                writeOutput("##gff-version 3\n");
        else if (outputFormat == OutputFormat::Counts)
                writeOutput("group\tmotif\tforward\treverse\ttotal\n");
}

void PWMScan::writeOutput(const string& data)
{
        // Worker threads serialize writes under myMutex. Report errors on
        // the main thread once the workers have joined.
        if (!outputFailed && !data.empty())
                outputFailed = gzfwrite(data.data(), 1, data.size(), output.get()) != data.size();
}

// GFF3 uses different escaping rules for column 1 and attribute values.
static string escapeGff(const string& value, bool seqID)
{
        static const char hex[] = "0123456789ABCDEF";
        string result;
        for (unsigned char c : value) {
                const bool escape = seqID ? !(c && (isalnum(c) || strchr(".:^*$@!+_?-|", c)))
                                          : (c < 32 || c == 127 || strchr("%;=&,", c));
                if (escape) {
                        result += '%';
                        result += hex[c >> 4];
                        result += hex[c & 15];
                } else {
                        result += c;
                }
        }
        return result;
}

// stat follows symlinks. Device and inode also identify hard links.
static bool sameFile(const string& first, const string& second)
{
        struct stat a, b;
        return first == second ||
               (stat(first.c_str(), &a) == 0 && stat(second.c_str(), &b) == 0 &&
                a.st_dev == b.st_dev && a.st_ino == b.st_ino);
}

void PWMScan::checkOutputPaths(const string& motifs, const string& sequences) const
{
        auto protect = [&](const string& input) {
                if (!thresholdsFilename.empty() && sameFile(thresholdsFilename, input))
                        throw runtime_error(thresholdsFilename + " would overwrite input " + input);
                if (outputFilename != "-" && sameFile(outputFilename, input))
                        throw runtime_error(outputFilename + " would overwrite input " + input);
        };
        protect(motifs);
        protect(sequences);
        protect(sequences + ".dict");
        protect("settings.cfg");
        protect("settings.cnf");
        if (!settings.configPath().empty())
                protect(settings.configPath());
        for (const auto& species : speciesContainer) {
                for (const auto& file : species.getSequenceFilenames())
                        protect(file);
                if (pvalueSpecified && !allScores && pvalue > 0)
                        for (const auto& motif : motifContainer)
                                protect(histdir + motifContainer.histogramName(species.getName(), motif) + ".dat");
        }
        if (!thresholdsFilename.empty() && outputFilename != "-" && sameFile(outputFilename, thresholdsFilename))
                throw runtime_error(outputFilename + " conflicts with " + thresholdsFilename);
}

void PWMScan::checkOutputNames()
{
        for (const auto& species : speciesContainer) {
                for (const auto& name : species.getSeqNames()) {
                        if (outputFormat == OutputFormat::Bed &&
                            (name.empty() || name.size() > 255 ||
                             !all_of(name.begin(), name.end(), [](unsigned char c) {
                                     return isalnum(c) || c == '_';
                             })))
                                throw runtime_error("Invalid BED chromosome name '" + name +
                                                    "'. Use 1-255 letters, digits or underscores, or select GFF3.");
                        if (outputFormat == OutputFormat::Gff3 && (name.empty() || name == "."))
                                throw runtime_error("GFF3 requires a sequence identifier.");
                }
        }
        for (const auto& m : motifContainer) {
                const auto& name = m.getName();
                if (name.empty() || m.size() == 0)
                        throw runtime_error("Output requires named motifs of positive length.");
                if (outputFormat == OutputFormat::Counts && name.find_first_of("\t\r\n") != string::npos)
                        throw runtime_error("Count output requires motif names without tabs or newlines.");
                if (outputFormat == OutputFormat::Bed &&
                    (name.size() > 255 || !all_of(name.begin(), name.end(), [](unsigned char c) {
                            return c >= 32 && c <= 126;
                    })))
                        throw runtime_error("BED motif names must contain 1-255 printable ASCII characters.");
                if (outputFormat == OutputFormat::Gff3)
                        gffMotifNames.push_back(escapeGff(name, false));
        }
}

// Each worker accumulates accepted matches locally and merges once per group.
void PWMScan::mergeCounts(const ScanResults& results)
{
        if (results.counts.empty())
                return;
        lock_guard<mutex> lock(myMutex);
        for (size_t i = 0; i < results.counts.size(); ++i)
                groupCounts[i] += results.counts[i];
}

void PWMScan::writeCounts(const Species& species)
{
        // addReverseComplements places each reverse motif after its forward copy.
        const size_t strands = revCompl ? 2 : 1;
        const string group = species.getName();
        for (size_t i = 0; i < groupCounts.size(); i += strands) {
                const uint64_t forward = groupCounts[i];
                const uint64_t reverse = revCompl ? groupCounts[i + 1] : 0;
                totMatches += forward + reverse;
                writeOutput(group + '\t' + motifContainer[i].getName() + '\t' +
                            to_string(forward) + '\t' + to_string(reverse) + '\t' +
                            to_string(forward + reverse) + '\n');
        }
}

void PWMScan::appendOccurrence(ScanResults& results, size_t motifID,
                               size_t speciesID, const SeqPos& pos, float score,
                               const char* window) const
{
        const Motif& motif = motifContainer[motifID];
        const PvalueTable* table = pvalueTables.empty() ? nullptr : &pvalueTables[motifID];
        const bool theoretical = table && table->filters();
        if (!maxScoreOnly) {
                const double cutoff = motif.getInclusiveCutoff();
                double candidate = score;
                if (abs(score) <= motif.getScoreError() ||
                    (!allScores && abs(candidate - cutoff) <= motif.getScoreError())) {
                        const double checked = motif.checkedScore(window);
                        score = static_cast<float>(checked);
                        // Absolute and empirical cutoffs remain in FP32 score units.
                        candidate = relThSpecified ? checked : score;
                }
                if (!theoretical && !allScores && !(candidate >= cutoff))
                        return;
        }
        // Matrix thresholds are FP32 candidate filters. Decide inclusivity
        // using the same loss and ties as the reported theoretical probability.
        unsigned int index = 0;
        if (theoretical || reportPvalues) {
                const double loss = table->loss(window);
                if (theoretical && !table->accepts(loss))
                        return;
                if (reportPvalues)
                        index = table->index(loss);
        }
        if (!results.counts.empty()) {
                ++results.counts[motifID];
                return;
        }
        const char strand = motif.isRevCompl() ? '-' : '+';
        results.hits.emplace_back(motifID, speciesID, pos.getSeqIndex(), pos.getSeqPos(),
                                  strand, score, index);
}

static void appendInteger(string& data, size_t value)
{
#ifdef HAVE_FLOAT_TO_CHARS
        char digits[numeric_limits<size_t>::digits10 + 1];
        auto result = to_chars(digits, digits + sizeof(digits), value);
        data.append(digits, result.ptr);
#else
        data += to_string(value);
#endif
}

template<class T>
static void appendScore(string& data, T value)
{
        // Match defaultfloat with enough significant digits to round-trip.
        const int precision = numeric_limits<T>::max_digits10;
        char digits[64];
#ifdef HAVE_FLOAT_TO_CHARS
        auto result = to_chars(digits, digits + sizeof(digits), value, chars_format::general, precision);
        if (result.ec != errc())
                throw runtime_error("Cannot format match score");
        data.append(digits, result.ptr);
#else
        int n = snprintf(digits, sizeof(digits), "%.*g", precision, double(value));
        if (n < 0 || size_t(n) >= sizeof(digits))
                throw runtime_error("Cannot format match score");
        data.append(digits, n);
#endif
}

void PWMScan::writeOccToDisk(const vector<MotifOccurrence>& occurrences)
{
        if (occurrences.empty())
                return;
        // Flush only at record boundaries. Long identifiers can make a
        // small batch of hits much larger than its in-memory coordinates.
        const size_t chunk = 256 * 1024;
        string data;
        data.reserve(min(occurrences.size(), chunk / 80) * 80);
        size_t rows = 0;
        for (const auto& o : occurrences) {
                const auto& m = motifContainer[o.getMotifID()];
                const size_t start = o.getSequencePos(), end = start + m.size();
                if (outputFormat == OutputFormat::Gff3) {
                        data += gffSeqNames[o.getSequenceID()];
                        data += "\tblamm\tnucleotide_motif\t";
                        appendInteger(data, start + 1);
                        data += '\t';
                        appendInteger(data, end);
                        data += '\t';
                        if (isfinite(o.getScore()))
                                appendScore(data, o.getScore());
                        else
                                data += '.';
                        data += '\t';
                        data += o.getStrand();
                        data += "\t.\tName=";
                        data += gffMotifNames[o.getMotifID()];
                        if (reportPvalues) {
                                data += ";pvalue=";
                                appendScore(data, pvalueTables[o.getMotifID()].probability(o.getPvalueIndex()));
                        }
                } else {
                        const auto& range = bedScoreRanges[o.getMotifID()];
                        const double relative = range.max > range.min ?
                                (o.getScore() - range.min) / (range.max - range.min) : 0.0;
                        const long score = lround(1000 * min(1.0, max(0.0, relative)));
                        data += speciesContainer[o.getSpeciesID()].getSeqNames()[o.getSequenceID()];
                        data += '\t';
                        appendInteger(data, start);
                        data += '\t';
                        appendInteger(data, end);
                        data += '\t';
                        data += m.getName();
                        data += '\t';
                        appendInteger(data, score);
                        data += '\t';
                        data += o.getStrand();
                }
                data += '\n';
                ++rows;
                if (data.size() >= chunk || &o == &occurrences.back()) {
                        lock_guard<mutex> lock(myMutex);
                        totMatches += rows;
                        writeOutput(data);
                        if (outputFailed && cudaMode) {
                                cudaCancelled = true;
                                return;
                        }
                        data.clear();
                        rows = 0;
                }
        }
}

float PWMScan::getMatrixThreshold(const Motif& motif) const
{
        if (maxScoreOnly)
                return 0.0f;
        if (allScores)
                return -numeric_limits<float>::infinity();
        // Include possible ties in both CPU and CUDA candidate lists.
        const double cutoff = motif.getInclusiveCutoff();
        if (!isfinite(cutoff))
                return cutoff;
        return nextafterf(cutoff - motif.getScoreError(), -numeric_limits<float>::infinity());
}

void PWMScan::extractOccurrences(const Matrix& R, const MatrixTile& tile,
                                 const vector<float>& thresholds, size_t offset,
                                 size_t speciesID, SeqMatrix& sm, ScanResults& results)
{
        const size_t rows = sm.getNumOccRow();
        for (size_t j = tile.colStart; j < tile.colEnd; ++j) {
                const float* scores = R.getData() + (j - tile.colStart) * R.nRows();
                const float threshold = thresholds[j];
                for (size_t i = 0; i < rows;) {
                        // Most groups have no candidates. Use the same inclusive
                        // comparison for SIMD rejection and the scalar tail.
                        if (rows - i >= 16) {
#if defined(__SSE__) || defined(_M_X64)
                                const __m128 cutoff = _mm_set1_ps(threshold);
                                __m128 mask = _mm_setzero_ps();
                                for (size_t k = 0; k < 16; k += 4) {
                                        const __m128 values = _mm_loadu_ps(scores + i + k);
                                        mask = _mm_or_ps(mask, _mm_cmpge_ps(values, cutoff));
                                }
                                if (!_mm_movemask_ps(mask)) {
                                        i += 16;
                                        continue;
                                }
#elif defined(__aarch64__) && defined(__ARM_NEON)
                                const float32x4_t cutoff = vdupq_n_f32(threshold);
                                uint32x4_t mask = vdupq_n_u32(0);
                                for (size_t k = 0; k < 16; k += 4) {
                                        const float32x4_t values = vld1q_f32(scores + i + k);
                                        mask = vorrq_u32(mask, vcgeq_f32(values, cutoff));
                                }
                                if (!vmaxvq_u32(mask)) {
                                        i += 16;
                                        continue;
                                }
#endif
                        }
                        const size_t end = min(i + 16, rows);
                        for (; i < end; ++i) {
                                float score = scores[i];
                                if (!(score >= threshold))
                                        continue;

                                const size_t motifIdx = motifContainer.getMotifIDAtCol(j);
                                const Motif& m = motifContainer[motifIdx];
                                if (m.size() > sm.getRemainingSeqLen(i, offset))
                                        continue;

                                if (maxScoreOnly)
                                        score = m.getThreshold();

                                appendOccurrence(results, motifIdx, speciesID, sm.getSeqPos(i, offset),
                                                 score, sm.getWindow(i, offset));
                        }
                }
        }
}

void PWMScan::extractOccurrences2(int LDR, const map<int, int>& offset_v,
                                  int *occIdx, float *occScore, size_t speciesID,
                                  SeqMatrix& sm, ScanResults& results,
                                  const function<void()>& flush)
{
        int idx = 0;
        for (const auto& it: offset_v) {
                int thisOcc = it.second;

                for (int c = 0; c < thisOcc; c++, idx++) {
                        float thisScore;
                        int i = occIdx[idx] % LDR;        // row in R
                        // Fused kernels pack the offset within the batch above
                        // the motif index. cuBLAS emits one offset at a time.
                        size_t column = occIdx[idx] / LDR;
                        size_t offset = it.first + column / motifContainer.size();
                        size_t motifIdx = motifContainer.getMotifIDAtCol(column % motifContainer.size());
                        const Motif& m = motifContainer[motifIdx];
                        if (m.size() > sm.getRemainingSeqLen(i, offset))
                                continue;

                        // Theoretical filtering decides acceptance solely from the
                        // loss. Counts need neither coordinates nor a reported score.
                        if (cudaFastCount && !results.counts.empty() && !pvalueTables.empty()
                            && pvalueTables[motifIdx].filters()) {
                                const auto& table = pvalueTables[motifIdx];
                                if (table.accepts(table.loss(sm.getWindow(i, offset))))
                                        ++results.counts[motifIdx];
                                continue;
                        }

                        SeqPos seqPos = sm.getSeqPos(i, offset);
                        const char* window = sm.getWindow(i, offset);
                        if (maxScoreOnly) {
                                thisScore = m.getThreshold();
                        } else if (!occScore) {
                                // FP16 only selected this window. Reproduce the FP32
                                // dot product before checking ties and reporting scores.
                                thisScore = m.scoreWindow(window);
                        } else {
                                thisScore = occScore[idx];
                        }
                        appendOccurrence(results, motifIdx, speciesID, seqPos, thisScore, window);
                        if (results.hits.size() >= 65536)
                                flush();
                }
        }
}

void PWMScan::scanThreadNaive(size_t speciesID,
                              ProgressIndicator& progInd,
                              FastaBatch& seqBatch)
{
        ScanResults results(groupCounts.size());
        auto& occurrences = results.hits;

        // we're reading the fasta files in blocks that overlap
        SeqBlock block;
        size_t overlap = motifContainer.getMaxMotifLen() - 1;
        size_t payload = settings.matrix_S_h_cpu * settings.matrix_S_w;

        while (seqBatch.getNextOverlappingBlock(block, payload, overlap)) {
                for (size_t i = 0; i < min<size_t>(block.size(), payload); i++) {
                        for (size_t j = 0; j < motifContainer.size(); j++) {
                                const Motif& m = motifContainer[j];
                                SeqPos seqPos = block.getSeqPos(i);
                                size_t remSeqLen = block.getRemainingSeqLen(i);

                                if (m.size() > remSeqLen)
                                        continue;

                                string pattern = block.substr(i, m.size());
                                float thisScore;
                                if (maxScoreOnly) {
                                        if (!m.hasMaximumScore(pattern))
                                                continue;
                                        thisScore = m.getThreshold();
                                } else {
                                        thisScore = m.getScore(pattern);
                                        if (!(thisScore >= getMatrixThreshold(m)))
                                                continue;
                                }

                                appendOccurrence(results, j, speciesID, seqPos, thisScore, pattern.data());
                        }

                        if (occurrences.size() > settings.flushOutput) {
                                writeOccToDisk(occurrences);
                                occurrences.clear();
                        }
                }

                writeOccToDisk(occurrences);
                occurrences.clear();

                progInd.printMessage(seqBatch.getProgressPerc());
        }
        mergeCounts(results);
}

void PWMScan::scanPWMNaive(size_t speciesID, FastaBatch& seqBatch)
{
        // start scan threads
        ProgressIndicator progInd;
        vector<future<void>> workers(numThreads);
        for (auto& worker : workers)
                worker = async(launch::async, &PWMScan::scanThreadNaive, this,
                               speciesID, ref(progInd), ref(seqBatch));

        // Propagate FASTA read errors to the command-line error handler.
        for (auto& worker : workers)
                worker.get();

        progInd.finalize();
}

void PWMScan::scanThreadBLAS(size_t speciesID,
                             ProgressIndicator& progInd,
                             FastaBatch& seqBatch)
{
        size_t overlap = motifContainer.getMaxMotifLen() - 1;
        size_t w = settings.matrix_S_w;
        size_t h = settings.matrix_S_h_cpu;

        // pattern matrix
        const Matrix& P = motifContainer.getMatrix();

        // sequence matrix
        SeqMatrix sm(h, w, overlap);

        // Process all offsets of one motif tile before moving to the next.
        // Reuse its score storage and keep the original GEMM dimensions so
        // the BLAS library need not change its floating-point reduction order.
        const auto& tiles = motifContainer.getMatrixTiles();
        size_t maxCols = 0;
        for (const auto& t : tiles)
                maxCols = max(maxCols, t.colEnd - t.colStart);
        Matrix R(h, maxCols);
        vector<float> thresholds(P.nCols());
        for (size_t j = 0; j < P.nCols(); ++j) {
                const size_t motifID = motifContainer.getMotifIDAtCol(j);
                thresholds[j] = getMatrixThreshold(motifContainer[motifID]);
        }

        SgemmBatchParams p(1);
        p.m[0] = p.LDA[0] = p.LDC[0] = h;
        p.LDB[0] = P.nRows();
        p.alpha[0] = 1.0f;
        p.beta[0] = 0.0f;
        p.C_array[0] = R.getData();

        ScanResults results(groupCounts.size());
        auto& occurrences = results.hits;
        while (sm.getNextSeqMatrix(seqBatch)) {
                for (const auto& tile : tiles) {
                        p.k[0] = tile.rowEnd;
                        p.n[0] = tile.colEnd - tile.colStart;
                        p.B_array[0] = P.getData() + tile.colStart * P.nRows();
                        for (size_t offset = 0; offset < w; ++offset) {
                                p.A_array[0] = sm.getData() + 4 * offset * h;
                                Matrix::sgemm_batch(p);
                                extractOccurrences(R, tile, thresholds, offset,
                                                   speciesID, sm, results);
                                if (occurrences.size() > settings.flushOutput) {
                                        writeOccToDisk(occurrences);
                                        occurrences.clear();
                                }
                        }
                }

                // write the occurrences to disk
                writeOccToDisk(occurrences);
                occurrences.clear();

                progInd.printMessage(seqBatch.getProgressPerc());
        }
        mergeCounts(results);
}

void PWMScan::scanPWMBLAS(size_t speciesID,
                          FastaBatch& seqBatch)
{
        // start scan threads
        ProgressIndicator progInd;
        vector<future<void>> workers(numThreads);
        for (auto& worker : workers)
                worker = async(launch::async, &PWMScan::scanThreadBLAS, this,
                               speciesID, ref(progInd), ref(seqBatch));

        // Propagate FASTA read errors to the command-line error handler.
        for (auto& worker : workers)
                worker.get();

        progInd.finalize();
}

#ifdef HAVE_FUSED_CUDA
// A packed filter is shared by all workers and groups. Any incompatible
// cutoff or device leaves auto on the FP32 paths selected during setup.
void PWMScan::selectCudaFilter(const vector<vector<Cutoff>>& cutoffs, bool automatic)
{
        const bool integer = cudaFilter == CudaFilter::INT8Loss;
        const bool counts = outputFormat == OutputFormat::Counts;
        // Explicit FP16 per-hit scans already have their score filter.
        if (!counts && !automatic && !integer)
                return;
        if (simpleMode || cutoffs.empty() || (counts && !cudaFastCount) || (integer && !counts)) {
                if (integer)
                        throw runtime_error("INT8 requires GPU --count with 0 < -pt < 1 and fast counting enabled.");
                return;
        }
        for (const auto& group : cutoffs) {
                if (any_of(group.begin(), group.end(), [](const Cutoff& c) { return c.empirical; })) {
                        if (integer)
                                throw runtime_error("INT8 requires theoretical cutoffs for every motif. "
                                                    "Use --no-histograms to ignore empirical cutoffs.");
                        return;
                }
        }
        if (counts && (motifContainer.getMaxMotifLen() > LossInputs::maxLength ||
                       settings.matrix_S_h_gpu % LossInputs::rowBlock != 0)) {
                if (integer)
                        throw runtime_error("INT8 requires motifs up to 128 bases and MATRIX_S_H_GPU "
                                            "a multiple of 128.");
                return;
        }
        if (integer)
                return; // Already checked the requested backend on every device.

        for (int device = 0; device < numDevices; ++device) {
                if (!fusedDevices[device])
                        return;
                const auto status = counts ? initializeLossFilter(device) : initializeFused(device, true);
                if (status != cudaSuccess) {
                        cudaGetLastError(); // Clear the optional probe's error before falling back.
                        return;
                }
        }
        if (!counts)
                cudaFilter = CudaFilter::FP16;
        else
                cudaFilter = automatic ? CudaFilter::INT8Loss : CudaFilter::FP16Loss;
}
#endif

#ifdef HAVE_CUDA
void PWMScan::scanThreadCUBLAS(int devID, size_t writers, size_t speciesID,
                               ProgressIndicator& progInd, FastaBatch& seqBatch)
{
        const size_t overlap = motifContainer.getMaxMotifLen() - 1;
        const size_t w = settings.matrix_S_w;
        const size_t h = settings.matrix_S_h_gpu;
        const bool fused = fusedDevices[devID];
        const bool packed = cudaFilter != CudaFilter::Scores;
        const bool useLoss = cudaFilter == CudaFilter::FP16Loss || cudaFilter == CudaFilter::INT8Loss;

        checkCuda(cudaSetDevice(devID), "cudaSetDevice");
        CudaResources resources;
        cublasHandle_t handle = fused ? nullptr : resources.createBlas();

        const Matrix& P = motifContainer.getMatrix();
        SeqMatrix sm(h, w, overlap);
        float *d_P = nullptr, *d_S = nullptr;
#ifdef HAVE_FUSED_CUDA
        FP16Inputs inputs;
        LossInputs lossInputs;
        if (useLoss) {
                vector<double> normalized(P.nRows() * P.nCols(), 0.0);
                for (size_t j = 0; j < P.nCols(); ++j)
                        pvalueTables[motifContainer.getMotifIDAtCol(j)].normalizedLosses(
                                normalized.data() + j * P.nRows());
                lossInputs.prepare(resources, normalized.data(), P.nCols(), P.nRows(), h, w,
                                   cudaFilter == CudaFilter::INT8Loss);
        } else if (packed) {
                inputs.prepare(resources, P.getData(), P.nRows(), P.nCols(), h, w);
        }
#endif
        const size_t sequenceSize = 4 * (w + overlap) * h;
        if (!packed) {
                const size_t patternSize = P.nRows() * P.nCols();
                d_P = resources.allocate<float>(patternSize, "cudaMalloc motifs");
                checkCuda(cudaMemcpy(d_P, P.getData(), patternSize * sizeof(float), cudaMemcpyHostToDevice),
                          "cudaMemcpy motifs");
                d_S = resources.allocate<float>(sequenceSize, "cudaMalloc sequence");
        }

        // The occurrence buffer holds two full score matrices.
        const int matrixSize = h * P.nCols();
        const int capacity = 2 * matrixSize;
        float *d_R = nullptr, *d_threshold = nullptr;
        if (!useLoss) {
                d_R = resources.allocate<float>(matrixSize, "cudaMalloc score matrix");
                vector<float> threshold(P.nCols());
                for (size_t i = 0; i < P.nCols(); ++i)
                        threshold[i] = getMatrixThreshold(motifContainer[motifContainer.getMotifIDAtCol(i)]);
                d_threshold = resources.allocate<float>(P.nCols(), "cudaMalloc thresholds");
                checkCuda(cudaMemcpy(d_threshold, threshold.data(), P.nCols() * sizeof(float), cudaMemcpyHostToDevice),
                          "cudaMemcpy thresholds");
        }

        ScanResults results(groupCounts.size());
        auto& occurrences = results.hits;
        unique_ptr<float[]> occScore(packed ? nullptr : new float[capacity]);
        unique_ptr<int[]> occIdx(new int[capacity]);
        float* d_occScore = packed ? nullptr : resources.allocate<float>(capacity, "cudaMalloc scores");
        int* d_occIdx = resources.allocate<int>(capacity, "cudaMalloc indices");
        int* d_nOcc = resources.allocate<int>(1, "cudaMalloc occurrence count");
        int nOcc = 0;
        checkCuda(cudaMemset(d_nOcc, 0, sizeof(int)), "cudaMemset occurrence count");

        // set the BLAS parameters
        const auto matrixTiles = motifContainer.getMatrixTiles();
        SgemmBatchParams p(matrixTiles.size());

        for (size_t i = 0; i < matrixTiles.size(); i++) {
                p.m[i] = h;
                p.k[i] = matrixTiles[i].rowEnd;
                p.n[i] = matrixTiles[i].colEnd-matrixTiles[i].colStart;
                p.LDA[i] = h;
                p.LDB[i] = P.nRows();
                p.LDC[i] = h;
                p.alpha[i] = 1.0f;
                p.beta[i] = 0.0f;
                if (!packed) p.B_array[i] = d_P + matrixTiles[i].colStart*p.LDB[i];
                if (!useLoss) p.C_array[i] = d_R + matrixTiles[i].colStart*p.LDC[i];
        }

        map<int, int> offset_v;

        // A writer owns its batch until its future completes. Recycle the
        // buffers in order and apply backpressure when all slots are busy.
        vector<vector<MotifOccurrence>> pending(writers);
        vector<future<void>> tasks(writers);
        size_t next = 0;
        const auto writeBatch = [this](const vector<MotifOccurrence>& batch) {
                try {
                        if (!cudaCancelled)
                                writeOccToDisk(batch);
                } catch (...) {
                        cudaCancelled = true;
                        throw;
                }
        };
        const function<void()> flush = [&]() {
                if (occurrences.empty())
                        return;
                if (!writers) {
                        writeBatch(occurrences);
                        occurrences.clear();
                        return;
                }
                if (tasks[next].valid())
                        tasks[next].get();
                occurrences.swap(pending[next]);
                occurrences.clear();
                tasks[next] = async(launch::async, writeBatch, cref(pending[next]));
                next = (next + 1) % writers;
        };

        // Batch independent offsets to amortize kernel launches and count
        // readbacks. The packed (offset, motif, row) index must fit in an int.
        size_t batch = fused ? min(128, numeric_limits<int>::max() / matrixSize) : 1;
        while (!cudaCancelled && (packed ? seqBatch.getNextOverlappingBlock(sm.block, h * w, overlap)
                                       : sm.getNextSeqMatrix(seqBatch))) {
                if (cudaCancelled)
                        break;
#ifdef HAVE_FUSED_CUDA
                if (useLoss)
                        lossInputs.upload(sm.block.data(), sm.block.size());
                else if (packed)
                        inputs.upload(sm.block.data(), sm.block.size());
                else
#endif
                        checkCuda(cudaMemcpy(d_S, sm.S.getData(), sequenceSize * sizeof(float),
                                             cudaMemcpyHostToDevice), "cudaMemcpy sequence");

                for (size_t offset = 0; offset < w;) {
                        if (cudaCancelled)
                                break;
                        size_t steps = min(batch, w - offset);
                        if (!packed)
                                for (size_t i = 0; i < matrixTiles.size(); i++)
                                        p.A_array[i] = d_S + 4*offset*p.LDA[i];

#ifdef HAVE_FUSED_CUDA
                        if (fused) {
                                for (size_t i = 0; i < matrixTiles.size(); i++) {
                                        if (useLoss) {
                                                auto status = lossInputs.filter(offset, steps, matrixTiles[i].colStart,
                                                        p.n[i], p.k[i], d_occIdx, d_nOcc, capacity);
                                                checkCuda(status, "CUDA loss filter");
                                                continue;
                                        }
                                        cudaError_t status = packed ? inputs.filter(
                                                offset, steps, matrixTiles[i].colStart, p.n[i], p.k[i],
                                                d_R, d_threshold, d_occIdx, d_nOcc, capacity)
                                            : fusedFP32GemmFilter(
                                                p.A_array[i], p.B_array[i], h, p.n[i], p.k[i], p.LDB[i],
                                                matrixTiles[i].colStart, d_R, d_threshold,
                                                d_occIdx, d_occScore, d_nOcc, capacity, steps);
                                        checkCuda(status, packed ? "Fused FP16 GEMM" : "Fused FP32 GEMM");
                                }
                        } else
#endif
                        {
                                checkBlas(Matrix::sgemm_batch_cuda(handle, p), "cublasSgemm");
                                checkCuda(kernel_wrapper(d_R, h, P.nCols(), d_threshold,
                                                        d_occIdx, d_occScore, d_nOcc), "filterScore kernel");
                        }
                        int prevOcc = nOcc;
                        // The blocking read also checks completion of the preceding kernels.
                        checkCuda(cudaMemcpy(&nOcc, d_nOcc, sizeof(int), cudaMemcpyDeviceToHost),
                                  "cudaMemcpy occurrence count");
                        if (fused && nOcc > capacity && steps > 2) {
                                // Dense matches: retry this batch in pairs, which
                                // always fit even if every window is a candidate.
                                batch = 2;
                                nOcc = 0;
                                checkCuda(cudaMemset(d_nOcc, 0, sizeof(int)), "cudaMemset occurrence count");
                                continue;
                        }
                        if (nOcc < prevOcc || nOcc > capacity)
                                throw runtime_error("CUDA occurrence buffer overflow");
                        offset_v[offset] = nOcc - prevOcc;
                        offset += steps;
                        if (!fused && nOcc <= matrixSize && offset < w)
                                continue;

                        if (nOcc > 0) {
                                if (!packed)
                                        checkCuda(cudaMemcpy(occScore.get(), d_occScore, nOcc * sizeof(float),
                                                             cudaMemcpyDeviceToHost), "cudaMemcpy scores");
                                checkCuda(cudaMemcpy(occIdx.get(), d_occIdx, nOcc * sizeof(int),
                                                     cudaMemcpyDeviceToHost), "cudaMemcpy indices");
                                extractOccurrences2(h, offset_v, occIdx.get(), occScore.get(),
                                                    speciesID, sm, results, flush);
                        }
                        offset_v.clear();
                        nOcc = 0;
                        checkCuda(cudaMemset(d_nOcc, 0, sizeof(int)), "cudaMemset occurrence count");
                }

                if (!cudaCancelled)
                        progInd.printMessage(seqBatch.getProgressPerc());
        }

        if (!cudaCancelled)
                flush();
        for (auto& task : tasks)
                if (task.valid())
                        task.get();

        resources.close();
        mergeCounts(results);
}

size_t PWMScan::automaticCudaWorkers(size_t speciesID) const
{
        // For per-hit scans leave room for one writer per worker. Avoid
        // allocating extra copies of the matrices for small sequence groups.
        const size_t h = settings.matrix_S_h_gpu, w = settings.matrix_S_w;
        const size_t blocks = speciesContainer[speciesID].getTotalSeqLength() / (h * w);
        const size_t budget = groupCounts.empty() ? numThreadsPerDevice / 2 : numThreadsPerDevice;
        size_t workers = min({size_t(3), budget, blocks / numDevices});
        if (workers < 2)
                return 1;

        // Budget for the largest buffers across backends: FP32 scores, two
        // matrices each of indices and hit scores, padded inputs and thresholds.
        // Leave a quarter of free memory for the runtime and other allocations.
        const size_t motifs = motifContainer.size(), length = motifContainer.getMaxMotifLen();
        const size_t bytes = sizeof(float) * (5 * h * motifs + motifs +
                4 * (length + 7) * (motifs + 31) + 4 * (w + length + 7) * (h + 7));
        for (int device = 0; device < numDevices; ++device) {
                size_t freeBytes, totalBytes;
                if (cudaSetDevice(device) != cudaSuccess ||
                    cudaMemGetInfo(&freeBytes, &totalBytes) != cudaSuccess) {
                        cudaGetLastError();
                        return 1;
                }
                workers = min(workers, (freeBytes - freeBytes / 4) / bytes);
        }
        return max(size_t(1), workers);
}

void PWMScan::scanPWMCUBLAS(size_t speciesID,
                            FastaBatch& seqBatch)
{
        // Each worker owns its CUDA buffers and takes blocks from the shared
        // input queue. Futures also join launched workers if a launch fails.
        ProgressIndicator progInd;
        const size_t workerCount = requestedCudaWorkers ? requestedCudaWorkers : automaticCudaWorkers(speciesID);
        cout << "Using " << workerCount << " scan worker(s) per GPU device" << endl;
        vector<future<void>> workers(numDevices * workerCount);
        // Reserve one host thread per scan worker. Distribute the remaining
        // writer slots evenly, retaining the four-slot cap per worker.
        const size_t slots = groupCounts.empty() ?
                min(4 * workerCount, numThreadsPerDevice - workerCount) : 0;
        cout << "Using " << slots << " output writer slot(s) per GPU device\n";
        if (cudaFastCount && !groupCounts.empty() &&
            any_of(pvalueTables.begin(), pvalueTables.end(), [](const PvalueTable& t) { return t.filters(); }))
                cout << "Using fast counting for theoretical p-value thresholds\n";
        // A late-starting task can run during stack unwinding after another
        // worker failed. Keep its assigned budget alive until the task exits.
        auto scan = [this, slots, workerCount, speciesID, &progInd, &seqBatch](size_t i) {
                try {
                        const size_t writers = slots / workerCount + (i / numDevices < slots % workerCount);
                        scanThreadCUBLAS(i % numDevices, writers, speciesID, progInd, seqBatch);
                } catch (...) {
                        // Signal peers here, even if the caller is waiting on a different future.
                        cudaCancelled = true;
                        throw;
                }
        };
        try {
                for (size_t i = 0; i < workers.size() && !cudaCancelled; ++i)
                        workers[i] = async(launch::async, scan, i);
        } catch (...) {
                cudaCancelled = true;
                throw;
        }

        for (size_t i = 0; i < workers.size() && workers[i].valid(); ++i) {
                try {
                        workers[i].get();
                } catch (const exception& e) {
                        throw runtime_error("GPU " + to_string(i % numDevices) + ": " + e.what());
                }
        }

        if (!cudaCancelled)
                progInd.finalize();
}
#endif

vector<PWMScan::Cutoff> PWMScan::histogramCutoffs(const Species& species, bool requirePrecomputed) const
{
        vector<Cutoff> result;
        const string sample = species.sourceStamp();
        for (const auto& motif : motifContainer) {
                const string filename = histdir + motifContainer.histogramName(species.getName(), motif) + ".dat";
                const string model = motifContainer.histogramModel(motif, settings.pseudocount);
                ScoreHistogram hist;
                const auto status = hist.loadHistogram(filename, model, sample, motif);
                if (status == ScoreHistogram::LoadResult::Empirical) {
                        result.push_back({true, hist.getScoreCutoff(pvalue)});
                        continue;
                }
                if (requirePrecomputed && status != ScoreHistogram::LoadResult::Theoretical) {
                        const string reason = status == ScoreHistogram::LoadResult::Missing ?
                                              "Missing histogram: " : "Incompatible histogram: ";
                        throw runtime_error(reason + filename + ". Run blamm hist first.");
                }
                // A saved theoretical histogram validates the model in strict
                // mode. Its plotting bins never determine a theoretical cutoff.
                result.push_back({false, 0});
        }
        return result;
}

void PWMScan::preparePvalues(const vector<Cutoff>& cutoffs)
{
        pvalueTables.clear();
        pvalueTables.resize(motifContainer.size());
        const auto& background = motifContainer.getPreciseBackground();
        atomic<size_t> next(0);
        auto build = [&]() {
                for (size_t i; (i = next.fetch_add(1)) < motifContainer.size(); ) {
                        const bool filter = !cutoffs.empty() && !cutoffs[i].empirical;
                        if (filter || reportPvalues)
                                pvalueTables[i] = PvalueTable(motifContainer[i], background,
                                                              filter ? pvalue : 1.0, reportPvalues);
                }
        };
        // Build once per group. Workers own disjoint tables and all join
        // before any scan or output worker can access them.
        const size_t count = min(numThreads, motifContainer.size());
        vector<future<void>> workers;
        for (size_t i = 1; i < count; ++i)
                workers.push_back(async(launch::async, build));
        build();
        for (auto& worker : workers)
                worker.get();

        size_t bounded = 0;
        for (const auto& table : pvalueTables)
                if (table.usesBounds())
                        ++bounded;
        if (bounded)
                cout << "Using conservative p-value bounds for " << bounded << " oriented motif(s).\n";
}

PWMScan::PWMScan(int argc, char ** argv) : simpleMode(false), cudaMode(false),
        totMatches(0),
        absThSpecified(false), absThreshold(0.0), relThSpecified(false),
        relThreshold(0.95), pvalueSpecified(false), pvalue(0.0001),
        maxScoreOnly(false), allScores(false),
        numThreads(max(1u, thread::hardware_concurrency())), revCompl(false)
{
        // check for sufficient arguments
        if (argc == 3 && (string(argv[2]) == "-h" || string(argv[2]) == "--help")) {
                printUsage();
                exit(EXIT_SUCCESS);
        }
        if (argc < 4)
                throw runtime_error("Expected motifs and sequences. Run 'blamm scan --help' for usage.");

        string format;
        bool requirePrecomputed = false;
        bool noHistograms = false;
        bool thresholdsSpecified = false;
        bool quiet = false;
        bool useMemeBackground = false;
        // process optional arguments
        for (int i = 2; i < argc-2; i++) {
                string arg(argv[i]);

                if ((arg == "-h") || (arg == "--help")) {
                        printUsage();
                        exit(EXIT_SUCCESS);
                } else if (arg == "-q" || arg == "--quiet") {
                        quiet = true;
                } else if (settings.parseConfigOption(i, argc-2, argv)) {
                        continue;
                } else if (arg == "--thresholds-output" || arg == "--no-thresholds-output") {
                        if (thresholdsSpecified)
                                throw runtime_error("Specify only one of --thresholds-output FILE or --no-thresholds-output.");
                        thresholdsSpecified = true;
                        if (arg == "--no-thresholds-output") {
                                thresholdsFilename.clear();
                        } else {
                                if (i+1 >= argc-2 || !*argv[i+1] || argv[i+1][0] == '-')
                                        throw runtime_error("Expected a file path after --thresholds-output.");
                                thresholdsFilename = argv[++i];
                        }
                } else if (arg == "--no-histograms") {
                        noHistograms = true;
                } else if ((arg == "-rc") || (arg == "--revcompl")) {
                        revCompl = true;
                } else if (arg == "--count") {
                        outputFormat = OutputFormat::Counts;
                } else if (arg == "--pvalues") {
                        reportPvalues = true;
                } else if (arg == "--require-precomputed") {
                        requirePrecomputed = true;
                } else if (arg == "--meme-background") {
                        useMemeBackground = true;
                } else if (arg == "-z" || arg == "--gzip") {
                        gzipOutput = true;
                } else if ((arg == "-s") || (arg == "--simple")) {
                        simpleMode = true;
                } else if ((arg == "-c") || (arg == "--cuda")) {
                        cudaMode = true;
                } else if (((arg == "-at") || (arg == "--absthreshold")) && (i+1 < argc-2)) {
                        absThSpecified = true;
                        if (!parseFloat(argv[i+1], absThreshold))
                                throw runtime_error("The absolute threshold must be a finite number.");
                        i++;
                } else if (((arg == "-rt") || (arg == "--relthreshold")) && (i+1 < argc-2)) {
                        relThSpecified = true;
                        // Keep the existing FP32 input range while retaining the
                        // full fraction for interpolation and boundary checks.
                        if (!parseFloat(argv[i+1], relThreshold, 1.0) || relThreshold < 0.0 ||
                            (relThreshold != 0 && static_cast<float>(relThreshold) == 0))
                                throw runtime_error("The relative threshold should be in range [0..1].");
                        i++;
                } else if (((arg == "-pt") || (arg == "--pthreshold")) && (i+1 < argc-2)) {
                        pvalueSpecified = true;
                        if (!parseFloat(argv[i+1], pvalue, 1.0) || pvalue < 0.0)
                                throw runtime_error("The p-value should be in range [0..1].");
                        i++;
                } else if (((arg == "-t") || (arg == "--numthreads")) && (i+1 < argc-2)) {
                        numThreads = Settings::parseThreadCount(argv[i+1]);
                        i++;
                } else if (((arg == "-H") || (arg == "--histdir")) && (i+1 < argc-2)) {
                        histdir = string(argv[i+1]);
                        if (histdir.empty())
                                throw runtime_error("Histogram directory cannot be empty.");
                        if (histdir.back() != '/')
                                histdir.push_back('/');
                        i++;
                } else if (((arg == "-o") || (arg == "--output")) && (i+1 < argc-2)) {
                        outputFilename = string(argv[i+1]);
                        if (outputFilename.empty())
                                throw runtime_error("Output filename cannot be empty.");
                        i++;
                } else if ((arg == "-f") || (arg == "--format")) {
                        if (i+1 >= argc-2 || !*argv[i+1])
                                throw runtime_error("Expected a format after " + arg);
                        format = argv[i+1];
                        i++;
                } else {
                        throw runtime_error("Unknown or incomplete scan option: " + arg +
                                            ". Run 'blamm scan --help' for usage.");
                }
        }

        if (noHistograms && (requirePrecomputed || !histdir.empty()))
                throw runtime_error("--no-histograms cannot be combined with --require-precomputed or --histdir.");
        selectOutputFormat(format);
        // All modules use cout for diagnostics, including the final message
        // in main(). Reserve the stdout descriptor for matches in pipe mode.
        if (quiet)
                cout.rdbuf(nullptr);
        else if (outputFilename == "-")
                cout.rdbuf(cerr.rdbuf());
        if (reportPvalues && outputFormat != OutputFormat::Gff3)
                throw runtime_error("Per-hit p-values require GFF3 output. Use -f gff3.");

        // If none of the thresholds is specified, default to relative threshold
        if (!(absThSpecified || relThSpecified || pvalueSpecified))
                relThSpecified = true;

        // Don't specify multiple thresholds
        if (absThSpecified && relThSpecified)
                throw runtime_error("Specify either the absolute or relative threshold, not both.");
        if (absThSpecified && pvalueSpecified)
                throw runtime_error("Specify either the absolute or p-value threshold, not both.");
        if (relThSpecified && pvalueSpecified)
                throw runtime_error("Specify either the relative or p-value threshold, not both.");

        maxScoreOnly = relThSpecified && relThreshold == 1.0f;
        allScores = (relThSpecified && relThreshold == 0.0f) ||
                    (pvalueSpecified && pvalue == 1.0f);

        settings.load();
        cout << "Welcome to blamm -- PWM scan module" << endl;

        settings.printSettings();

        // Validate motifs before making a potentially expensive pass over the genome.
        string motifFilename = string(argv[argc-2]);
        motifContainer.load(motifFilename, true, useMemeBackground);
        using DictionaryMode = SpeciesContainer::DictionaryMode;
        speciesContainer.prepare(argv[argc-1], requirePrecomputed ? DictionaryMode::Require : DictionaryMode::Auto);
        cout << "Loaded " << motifContainer.size() << " motifs from disk\n";
        cout << "Maximum motif size: " << motifContainer.getMaxMotifLen() << endl;

        if (revCompl) {
                motifContainer.addReverseComplements();
                cout << "Scanning both forward and reverse strand of the input sequence(s)" << endl;
        } else {
                cout << "Scanning only the forward strand of the input sequence(s)" << endl;
        }

        settings.validateMatrices(motifContainer.getMaxMotifLen(), motifContainer.size(), cudaMode && !simpleMode);
        // compute the matrix tiles
        motifContainer.generateMatrixTiles(settings.matrix_P_tile_min_zero_area);

        // write some information about the threshold
        if (absThSpecified)
                cout << "Absolute motif score threshold set to: " << absThreshold << endl;
        else if (relThSpecified)
                cout << "Relative motif score threshold set to: " << relThreshold << endl;
        else if (pvalueSpecified)
                cout << "P-value motif score threshold set to: " << pvalue << endl;

        // Validate identifiers before truncating either output file.
        checkOutputNames();
        checkOutputPaths(motifFilename, argv[argc-1]);

        // Every threshold mode needs finite PWM weights in every group.
        // Validate them before truncating files or writing a pipe header.
        vector<vector<Cutoff>> cutoffs;
        for (const auto& species : speciesContainer) {
                motifContainer.generateWeights(species, settings.pseudocount);
                if (!pvalueSpecified || allScores || pvalue == 0)
                        continue;
                if (noHistograms)
                        cutoffs.emplace_back(motifContainer.size(), Cutoff{false, 0});
                else
                        cutoffs.push_back(histogramCutoffs(species, requirePrecomputed));
        }

        if (cudaMode) {
#ifdef HAVE_CUDA
                cudaError_t status = cudaGetDeviceCount(&numDevices);
                if (status != cudaSuccess)
                        throw runtime_error("CUDA error: cannot query devices: " +
                                            string(cudaGetErrorString(status)));

                if (numDevices == 0)
                        throw runtime_error("CUDA error: no devices found.");

                cout << "Using " << numDevices << " GPU devices" << endl;

                // CUDA indices, cuBLAS dimensions, and the occurrence counter are signed ints.
                const size_t height = settings.matrix_S_h_gpu;
                if (motifContainer.size() > size_t(numeric_limits<int>::max()) / 2 / height)
                        throw runtime_error("CUDA matrix dimensions exceed the supported range");

                const char* backendEnv = getenv("BLAMM_CUDA_BACKEND");
                string backend = backendEnv ? backendEnv : "auto";
                const bool fp16 = backend == "fp16", integer = backend == "int8";
                if (!fp16 && !integer && backend != "auto" && backend != "fused" && backend != "cublas")
                        throw runtime_error("BLAMM_CUDA_BACKEND must be auto, fused, fp16, int8, or cublas");
                if (fp16) cudaFilter = CudaFilter::FP16;
                if (integer) cudaFilter = CudaFilter::INT8Loss;
                fusedDevices.assign(numDevices, false);
                for (int device = 0; device < numDevices; device++) {
                        string unavailable = "not enabled in this build";
#ifdef HAVE_FUSED_CUDA
                        if (backend != "cublas") {
                                // The grid y dimension is limited to 65535 blocks.
                                cudaError_t available = cudaErrorInvalidValue;
                                if (height <= 128 * 65535)
                                        available = integer ? initializeLossFilter(device) : initializeFused(device, fp16);
                                fusedDevices[device] = available == cudaSuccess;
                                if (available != cudaSuccess) {
                                        unavailable = cudaGetErrorString(available);
                                        cudaGetLastError(); // Do not leave an optional probe's error pending.
                                }
                        }
#endif
                        if (integer && !fusedDevices[device])
                                throw runtime_error("INT8 CUDA backend unavailable on GPU " + to_string(device) +
                                                    " (requires an SM 80+ fused build and GPU): " + unavailable);
                        if (fp16 && !fusedDevices[device])
                                throw runtime_error("Fused FP16 CUDA backend unavailable on GPU " +
                                                    to_string(device) + ": " + unavailable);
                        if (backend == "fused" && !fusedDevices[device])
                                throw runtime_error("Fused FP32 CUDA backend unavailable on GPU " +
                                                    to_string(device) + ": " + unavailable);
                }

                numThreadsPerDevice = max<int>(numThreads / numDevices, 1);
                if (const char* value = getenv("BLAMM_CUDA_WORKERS")) {
                        if (!parseSize(value, requestedCudaWorkers) || requestedCudaWorkers == 0 ||
                            requestedCudaWorkers > size_t(numThreadsPerDevice))
                                throw runtime_error("BLAMM_CUDA_WORKERS must be between 1 and " +
                                                    to_string(numThreadsPerDevice) + " per GPU");
                }
                if (const char* value = getenv("BLAMM_CUDA_FAST_COUNT")) {
                        if (string(value) != "0" && string(value) != "1")
                                throw runtime_error("BLAMM_CUDA_FAST_COUNT must be 0 or 1");
                        cudaFastCount = string(value) == "1";
                }
#ifdef HAVE_FUSED_CUDA
                if (backend == "auto" || fp16 || integer)
                        selectCudaFilter(cutoffs, backend == "auto");
#endif
                for (int device = 0; device < numDevices; ++device) {
                        cout << "GPU " << device << ": "
                             << (cudaFilter == CudaFilter::INT8Loss ? "INT8 loss" :
                                 cudaFilter == CudaFilter::FP16Loss ? "FP16 loss filter" :
                                 cudaFilter == CudaFilter::FP16 ? "fused FP16" :
                                 fusedDevices[device] ? "fused FP32" : "cuBLAS FP32") << endl;
                }
                cout << "Using " << numThreadsPerDevice << " CPU threads per GPU device" << endl;
#else
                throw runtime_error("CUDA support not enabled. "
                                    "Please recompile with CUDA support enabled.");
#endif
        } else {
                cout << "Using " << numThreads << " thread(s)" << endl;
        }

        // C) scan the sequences
        ofstream ofsCutoff;
        if (!thresholdsFilename.empty()) {
                ofsCutoff.open(thresholdsFilename);
                if (!ofsCutoff)
                        throw runtime_error("Cannot open output file: " + thresholdsFilename);
                ofsCutoff.precision(numeric_limits<float>::max_digits10);

                // A previously dangling symlink may now resolve to the new threshold file.
                if (outputFilename != "-" && sameFile(outputFilename, thresholdsFilename))
                        throw runtime_error(outputFilename + " conflicts with " + thresholdsFilename);
        }
        openOutput();
        const string destination = outputFilename == "-" ? "stdout" : outputFilename;

        size_t speciesID = 0;
        for (auto species : speciesContainer) {
                cout << "Scanning species: " << species.getName();
                if (useMemeBackground)
                        cout << " (MEME background)\n";
                else
                        species.writeNuclProbabilities(settings.pseudocount);

                // compute PWMs and generate the pattern matrix
                motifContainer.generateMatrix(species, settings.pseudocount, maxScoreOnly);

                // Use the same double-precision weights for borderline
                // candidates and for the theoretical score distribution.
                if (!maxScoreOnly || reportPvalues)
                        for (auto& motif : motifContainer)
                                motif.prepareScoreCheck(motifContainer.getPreciseBackground(), settings.pseudocount);

                if (!cutoffs.empty())
                        preparePvalues(cutoffs[speciesID]);
                else if (reportPvalues && !(pvalueSpecified && pvalue == 0))
                        preparePvalues({});

                // set or compute the thresholds
                if (absThSpecified) {
                        for (auto& motif : motifContainer) {
                                motif.setThreshold(absThreshold);
                        }
                } else if (relThSpecified) {
                        for (auto& motif : motifContainer) {
                                if (maxScoreOnly)
                                        motif.setThreshold(motif.getMaxScore());
                                else if (allScores)
                                        motif.setThreshold(motif.getMinScore());
                                else
                                        motif.setRelativeThreshold(relThreshold);
                        }
                } else if (pvalueSpecified) {
                        size_t i = 0;
                        for (auto& motif : motifContainer) {
                                if (allScores)
                                        motif.setThreshold(motif.getMinScore());
                                else if (pvalue == 0)
                                        motif.setThreshold(numeric_limits<float>::infinity());
                                else
                                        motif.setThreshold(pvalueTables[i].filters() ? pvalueTables[i].cutoff() :
                                                           cutoffs[speciesID][i].score);
                                ++i;
                        }
                }

                // Prepare immutable output metadata before starting this group's workers.
                if (outputFormat == OutputFormat::Gff3) {
                        gffSeqNames.clear();
                        for (const auto& name : species.getSeqNames())
                                gffSeqNames.push_back(escapeGff(name, true));
                }
                if (outputFormat == OutputFormat::Counts)
                        groupCounts.assign(motifContainer.size(), 0);
                bedScoreRanges.clear();
                // write the thresholds to disk
                for (auto& motif : motifContainer) {
                        const float minScore = motif.getMinScore(), maxScore = motif.getMaxScore();
                        if (outputFormat == OutputFormat::Bed)
                                bedScoreRanges.push_back({minScore, maxScore});
                        if (ofsCutoff.is_open())
                                ofsCutoff << species.getName() << "\t" << motif.getName() << "\t"
                                          << minScore << "\t" << motif.getThreshold()
                                          << "\t" << maxScore << endl;
                }
                if (ofsCutoff.is_open() && !ofsCutoff)
                        throw runtime_error("Cannot write output file: " + thresholdsFilename);

                FastaBatch seqBatch(species);

                // scan the sequences for PWM occurrences
                if (simpleMode) {
                        scanPWMNaive(speciesID++, seqBatch);
                } else if (cudaMode) {
#ifdef HAVE_CUDA
                        scanPWMCUBLAS(speciesID++, seqBatch);
#endif
                } else {
                        scanPWMBLAS(speciesID++, seqBatch);
                }

                if (outputFormat == OutputFormat::Counts)
                        writeCounts(species);

                // All scan and output workers have joined before checking the stream.
                if (outputFailed)
                        throw runtime_error("Cannot write output file: " + destination);
        }

        // Closing flushes buffered data and can also fail.
        if (gzclose(output.release()) != Z_OK)
                throw runtime_error("Cannot finish writing output file: " + destination);

        if (ofsCutoff.is_open()) {
                ofsCutoff.close();
                if (!ofsCutoff)
                        throw runtime_error("Cannot finish writing output file: " + thresholdsFilename);
        }

        if (outputFormat == OutputFormat::Counts)
                cout << "\nCounted " << totMatches << " matches. Wrote counts to " << destination << ".\n";
        else
                cout << "\nWrote " << totMatches << " matches to " << destination << ".\n";
}
