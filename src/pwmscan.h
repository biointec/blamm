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

#ifndef PWMSCAN_H
#define PWMSCAN_H

#include <array>
#include <atomic>
#include <cstdint>
#include <functional>
#include <memory>
#include <vector>
#include <zlib.h>

#include "matrix.h"
#include "motif.h"
#include "sequence.h"
#include "settings.h"
#include "species.h"

// ============================================================================
// CLASS PROTOTYPES
// ============================================================================

class SpeciesContainer;

// ============================================================================
// PROGRESS INDICATOR
// ============================================================================

class ProgressIndicator
{
private:
        std::string message;            // message to print
        float tolerance;                // only print if progress exceeds tolerance
        float progress;
        std::mutex myMutex;

public:
        /**
         * Constructor
         * @param message Message to print
         * @param tolerance Only print message when delta progress > tolerance
         */
        ProgressIndicator(const std::string& message = "Progress...",
                          float tolerance = 0.003f) : message(message),
                          tolerance(tolerance), progress(0.0f) {}

        /**
         * Print progress to standard output (thread safe)
         * @param currProgress Current progress (0...1)
         */
        void printMessage(float currProgress) {
                // try and lock if the mutex.
                std::unique_lock<std::mutex> lock(myMutex, std::try_to_lock);
                if (!lock.owns_lock())
                        return;  // mutex wasn't locked.

                // if there is insufficient progress... get out
                if (currProgress - progress < tolerance)
                        return;

                auto oldPrec = std::cout.precision(1);
                std::cout << message << " " << std::fixed << 100.0f*currProgress  << "%\r";
                std::cout.flush();
                std::cout.precision(oldPrec);
                progress = currProgress;
        }

        /**
         * Final message to print (100%)
         */
        void finalize() {
                std::cout << message << " " << 100 << "%  " << std::endl;
        }
};

// ============================================================================
// PWMSCAN
// ============================================================================

class PWMScan
{
private:
        Settings settings;              // settings object
        MotifContainer motifContainer;  // motif container
        SpeciesContainer speciesContainer;      // species container

        bool simpleMode;                // naive algorithm (non-BLAS)
        bool cudaMode;                  // CUDA version

        std::mutex myMutex;             // mutex object
        std::uint64_t totMatches;       // total number of matches
        enum class OutputFormat { Gff3, Bed, Counts };
        struct ScanResults {
                std::vector<MotifOccurrence> hits;
                std::vector<std::uint64_t> counts;
                explicit ScanResults(size_t n) : counts(n) {}
        };
        std::vector<std::uint64_t> groupCounts; // one per oriented motif in count mode
        OutputFormat outputFormat = OutputFormat::Gff3;
        std::vector<std::string> gffSeqNames, gffMotifNames;
        bool reportPvalues = false;
        std::vector<PvalueTable> pvalueTables;
        struct ScoreRange { double min, max; };
        std::vector<ScoreRange> bedScoreRanges;
        std::string outputFilename;     // occurrences filename
        std::string thresholdsFilename = "PWMthresholds.txt"; // empty disables the table
        bool gzipOutput = false;
        std::unique_ptr<gzFile_s, decltype(&gzclose)> output{nullptr, gzclose};
        bool outputFailed = false;      // checked after joining the workers

        bool absThSpecified;            // absolute PWM threshold specified
        float absThreshold;             // asbolute PWM threshold

        bool relThSpecified;            // relative PWM threshold specified
        double relThreshold;            // relative PWM threshold

        bool pvalueSpecified;           // p-value threshold specified
        double pvalue;                   // p-value threshold

        bool maxScoreOnly;               // exact maximum-weight windows (-rt 1)
        bool allScores;                  // every valid window (-rt 0 or -pt 1)

        std::string histdir;            // histogram directory

        size_t numThreads;              // number of threads used
        bool revCompl;                  // scan both directions (fwd/bwd)

#ifdef HAVE_CUDA
        int numDevices;                 // number of CUDA devices
        std::vector<bool> fusedDevices;  // chosen CUDA backend for each device
        enum class CudaFilter { Scores, FP16, FP16Loss, INT8Loss };
        CudaFilter cudaFilter = CudaFilter::Scores;
        size_t requestedCudaWorkers = 0; // zero selects automatically per group
        int numThreadsPerDevice;        // number of threads per device
#endif
        bool cudaFastCount = true;      // skip unused scores for theoretical counts
        std::atomic<bool> cudaCancelled{false}; // a failed scan aborts the entire command

        /**
         * Print module instructions
         */
        void printUsage() const;

        void selectOutputFormat(std::string format);
        void openOutput();
        void writeOutput(const std::string& data);
        void checkOutputNames();
        struct Cutoff { bool empirical; float score; };
        std::vector<Cutoff> histogramCutoffs(const Species& species, bool requirePrecomputed) const;
        void preparePvalues(const std::vector<Cutoff>& cutoffs);
#ifdef HAVE_FUSED_CUDA
        void selectCudaFilter(const std::vector<std::vector<Cutoff>>& cutoffs, bool automatic);
#endif
        void checkOutputPaths(const std::string& motifs, const std::string& sequences) const;
        void mergeCounts(const ScanResults& results);
        void writeCounts(const Species& species);
        void appendOccurrence(ScanResults& results, size_t motifID,
                              size_t speciesID, const SeqPos& pos, float score,
                              const char* window) const;

        /**
         * Matrix filtering threshold; reported thresholds stay in PWM units.
         */
        float getMatrixThreshold(const Motif& motif) const;

        /**
         * Write the occurrences to the selected destination
         * @param occurrences Occurrences to write (const-ref)
         */
        void writeOccToDisk(const std::vector<MotifOccurrence>& occurrences);

        /**
         * Given a result matrix, extract the PWM occurrences
         * @param R Scores for a contiguous group of motif columns
         * @param tile Columns of P represented in R
         * @param thresholds Filter thresholds in matrix column order
         * @param offset Offset of the sequence window
         * @param speciesID Species identifier
         * @param sm Sequence matrix
         * @param results Worker-local occurrences or counts
         */
        void extractOccurrences(const Matrix& R, const MatrixTile& tile,
                                const std::vector<float>& thresholds, size_t offset,
                                size_t speciesID, SeqMatrix& sm,
                                ScanResults& results);

        /**
         * Given a compacted occurrence stream, extract the PWM occurrences
         * @param LDR Leading dimension of matrix R
         * @param offset_v Vector with offsets
         * @param occIdx Occurrence index (in R)
         * @param occScore Occurrence PWM occScore
         * @param speciesID Species identifier
         * @param sm Sequence matrix
         * @param results Worker-local occurrences or counts
         * @param flush Submit a full batch and clear the hit buffer for reuse
         */
        void extractOccurrences2(int LDR, const std::map<int, int>& offset_v,
                                 int *occIdx, float *occScore, size_t speciesID,
                                 SeqMatrix& sm, ScanResults& results,
                                 const std::function<void()>& flush);

        /**
         * Thread function that does the actual scanning (BLAS algorithm)
         * @param speciesID Species identifier
         * @param progInd Progress indicator
         * @param seqBatch Fasta sequence batch
         */
        void scanThreadBLAS(size_t speciesID,
                            ProgressIndicator& progInd,
                            FastaBatch& seqBatch);

        /**
         * Thread function that does the actual scanning (naive algorithm)
         * @param speciesID Species identifier
         * @param progInd Progress indicator
         * @param seqBatch Fasta sequence batch
         */
        void scanThreadNaive(size_t speciesID,
                             ProgressIndicator& progInd,
                             FastaBatch& seqBatch);

        /**
         * Scan sequences for PWM occurrences using BLAS
         * @param seqBatch Fasta sequence batch
         */
        void scanPWMBLAS(size_t speciesID,
                         FastaBatch& seqBatch);

        /**
         * Scan sequences for PWM occurrences using the naive algorithm
         * @param seqBatch Fasta sequence batch
         */
        void scanPWMNaive(size_t speciesID,
                          FastaBatch& seqBatch);

#ifdef HAVE_CUDA
        size_t automaticCudaWorkers(size_t speciesID) const;

        /**
         * Thread function that does the actual scanning (CUBLAS algorithm)
         * @param devID Device ID
         * @param writers Number of asynchronous output slots for this worker
         * @param speciesID Species identifier
         * @param progInd Progress indicator
         * @param seqBatch Fasta sequence batch
         */
        void scanThreadCUBLAS(int devID, size_t writers, size_t speciesID,
                              ProgressIndicator& progInd,
                              FastaBatch& seqBatch);

        /**
         * Scan sequences for PWM occurrences using CUBLAS
         * @param seqBatch Fasta sequence batch
         */
        void scanPWMCUBLAS(size_t speciesID,
                           FastaBatch& seqBatch);
#endif

public:
        /**
         * Constructor (run scan module)
         * @param argc Command line argument count
         * @param argv Command line argument values
         */
        PWMScan(int argc, char **argv);
};

#endif
