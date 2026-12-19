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
#include <thread>
#include <future>
#include <algorithm>
#include <cmath>
#include <functional>

#include "hist.h"
#include "parse_number.h"
#include "motif.h"
#include "sequence.h"
#include "matrix.h"
#include "species.h"
#include "output_paths.h"

using namespace std;

void Histogram::printUsage() const
{
        cout << "Usage: blamm hist [options] motifs.input sequences.input\n";
        cout << "Goal: compute PWM score histograms\n\n";

        cout << " [options]\n";
        cout << "  -e\t--empirical\tcompute empirical histograms\n";
        cout << "  -q\t--quiet\t\tsuppress progress and routine messages\n";
        cout << "      \t--meme-background\tuse the background frequencies in the MEME file\n";
        cout << "  -h\t--help\t\tdisplay help message\n\n";

        cout << " [options arg]\n";
        cout << "  -b\t--numbins\tnumber of bins per histogram [default = 250]\n";
        cout << "  -t\t--numthreads\tset the number of parallel threads [default = #cores]\n";
        cout << "  -l\t--length\tlength of sequence data to analyze [default = 10000000]\n\n";

        cout << " [file_options]\n";
        cout << "      \t--config FILE\tread settings only from FILE\n";
        cout << "      \t--no-config\tuse built-in settings without reading a file\n";
        cout << "  -H\t--histdir\toutput directory for the histogram file(s) [default = .]\n\n";

        cout << " motifs.input accepts JASPAR (.jaspar) or MEME DNA motifs (.meme).\n\n";

        cout << " sequences.input accepts FASTA (.fa, .fasta, .fna, .fas, optionally .gz)\n";
        cout << " or a manifest with a group name and FASTA filename per line.\n\n";

        cout << " Example:\n";
        cout << "  blamm hist motifs.input sequences.input\n\n";

        cout << "Report bugs to Jan Fostier <jan.fostier@ugent.be>\n";
}

void Histogram::extractObsScore(const Matrix& R, size_t offset,
                          const SeqMatrix& sm,
                          const MotifContainer& motifContainer,
                          vector<ScoreHistogram>& histContainer)
{
        for (size_t j = 0; j < R.nCols(); j++) {

                // get the motif information
                size_t motifIdx = motifContainer.getMotifIDAtCol(j);
                const Motif& m = motifContainer[motifIdx];

                for (size_t i = 0; i < sm.getNumOccRow(); i++) {
                        float thisScore = R(i,j);

                        // at this point an occurrence is found
                        size_t remSeqLen = sm.getRemainingSeqLen(i, offset);

                        if (m.size() > remSeqLen)
                                continue;

                        histContainer[motifIdx].addObservation(thisScore);
                }
        }
}

void Histogram::histThread(const MotifContainer& motifContainer,
                           FastaBatch& seqBatch,
                           vector<ScoreHistogram>& histContainer)
{
        size_t overlap = motifContainer.getMaxMotifLen() - 1;
        size_t w = settings.matrix_S_w;
        size_t h = settings.matrix_S_h_cpu;

        // pattern matrix
        const Matrix& P = motifContainer.getMatrix();

        // sequence matrix
        SeqMatrix sm(h, w, overlap);

        // result matrix
        Matrix R(h, P.nCols());

        // sgemm batch parameters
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
                p.B_array[i] = P.getData() + matrixTiles[i].colStart*p.LDB[i];
                p.C_array[i] = R.getData() + matrixTiles[i].colStart*p.LDC[i];
        }

        while (sm.getNextSeqMatrix(seqBatch)) {
                for (size_t offset = 0; offset < w; offset++) {
                        for (size_t i = 0; i < matrixTiles.size(); i++)
                                p.A_array[i] = sm.getData() + 4*offset*p.LDA[i];

                        Matrix::sgemm_batch(p);
                        extractObsScore(R, offset, sm, motifContainer, histContainer);
                }

                cout << "."; cout.flush();
        }
}

void Histogram::generateEmpiricalHist(const Species& species,
                                      const MotifContainer& motifContainer,
                                      vector<ScoreHistogram>& histContainer)
{
        vector<string> filenames = species.getSequenceFilenames();
        FastaBatch seqBatch(filenames, maxLength);

        // start histogram threads
        vector<future<void>> workers(numThreads);
        for (auto& worker : workers)
                worker = async(launch::async, &Histogram::histThread, this,
                               cref(motifContainer), ref(seqBatch), ref(histContainer));

        // Propagate FASTA read errors to the command-line error handler.
        for (auto& worker : workers)
                worker.get();

        cout << endl;
}

void Histogram::generateTheoreticalHist(const MotifContainer& motifContainer,
                                        vector<ScoreHistogram>& histContainer)
{
        const auto& background = motifContainer.getBackground();
        for (size_t i = 0; i < motifContainer.size(); i++)
                histContainer[i].addTheoretical(motifContainer[i], background, maxLength);
}

Histogram::Histogram(int argc, char ** argv) : maxLength(ScoreHistogram::defaultLength),
        numBins(ScoreHistogram::defaultBins),
        numThreads(max(1u, thread::hardware_concurrency())), empirical(false)
{
        // check for sufficient arguments
        if (argc == 3 && (string(argv[2]) == "-h" || string(argv[2]) == "--help")) {
                printUsage();
                exit(EXIT_SUCCESS);
        }
        if (argc < 4) {
                printUsage();
                exit(EXIT_FAILURE);
        }

        bool useMemeBackground = false;
        bool quiet = false;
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
                } else if (((arg == "-l") || (arg == "--length")) && (i+1 < argc-2)) {
                        if (!parseSize(argv[i+1], maxLength) || !maxLength ||
                            maxLength > size_t(numeric_limits<ssize_t>::max()))
                                throw runtime_error("Histogram length must be a positive integer in range.");
                        i++;
                } else if (((arg == "-b") || (arg == "--numbins")) && (i+1 < argc-2)) {
                        if (!parseSize(argv[i+1], numBins) || !numBins || numBins > ScoreHistogram::maxBins)
                                throw runtime_error("Invalid histogram bin count (expected 1 to " +
                                                    to_string(ScoreHistogram::maxBins) + ").");
                        if (numBins < 2)
                                numBins = 2;
                        i++;
                } else if ((arg == "-e") || (arg == "--empirical")) {
                        empirical = true;
                } else if (arg == "--meme-background") {
                        useMemeBackground = true;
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
                } else {
                        printUsage();
                        exit(EXIT_FAILURE);
                }
        }

        if (quiet)
                cout.rdbuf(nullptr);
        settings.load();
        cout << "Welcome to blamm -- histogram module" << endl;

        string motifFilename = string(argv[argc-2]);

        MotifContainer motifContainer;
        motifContainer.load(motifFilename, true, useMemeBackground);
        SpeciesContainer speciesContainer;
        speciesContainer.prepare(argv[argc-1]);
        cout << "Loaded " << motifContainer.size() << " motifs from disk";
        cout << "\nMaximum motif size: " << motifContainer.getMaxMotifLen() << endl;

        // A sample can also be strand-biased under a symmetric background.
        motifContainer.addReverseComplements();

        OutputPaths paths(speciesContainer, argv[argc-1]);
        paths.protect(string(argv[argc-1]) + ".dict");
        paths.protect(motifFilename);
        if (!settings.configPath().empty())
                paths.protect(settings.configPath());
        for (const auto& species : speciesContainer)
                for (const auto& motif : motifContainer) {
                        const string base = histdir + motifContainer.histogramName(species.getName(), motif);
                        paths.add(base + ".dat");
                        paths.add(base + ".gnu");
                }

        // compute the matrix tiles (only for empirical)
        if (empirical) {
                settings.validateMatrices(motifContainer.getMaxMotifLen(), motifContainer.size());
                motifContainer.generateMatrixTiles(settings.matrix_P_tile_min_zero_area);
        }

        cout << "Using " << numThreads << " thread(s)" << endl;

        // C) compute the histograms
        for (auto species : speciesContainer) {
                cout << "Generating histograms for species: " << species.getName();
                if (useMemeBackground)
                        cout << " (MEME background)\n";
                else
                        species.writeNuclProbabilities(settings.pseudocount);

                if (empirical)
                        motifContainer.generateMatrix(species, settings.pseudocount);
                else
                        motifContainer.generateWeights(species, settings.pseudocount);

                const string sample = empirical ? species.sourceStamp() : "";
                // now generate score histograms for each motif
                vector<ScoreHistogram> histContainer;
                for (size_t i = 0; i < motifContainer.size(); i++) {
                        const Motif& m = motifContainer[i];
                        histContainer.push_back(ScoreHistogram(m.getMinScore(), m.getMaxScore(), numBins));
                }

                if (empirical)
                        generateEmpiricalHist(species, motifContainer, histContainer);
                else
                        generateTheoreticalHist(motifContainer, histContainer);

                // write all histograms to file
                for (size_t i = 0; i < histContainer.size(); i++)
                        histContainer[i].writeGNUPlotFile(histdir,
                                motifContainer.histogramName(species.getName(), motifContainer[i]),
                                motifContainer[i].getName() + " (" + species.getName() +
                                (motifContainer[i].isRevCompl() ? ", -)" : ", +)"),
                                motifContainer.histogramModel(motifContainer[i], settings.pseudocount), sample);
        }
}
