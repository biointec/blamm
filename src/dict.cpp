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

#include "dict.h"
#include "sequence.h"
#include "species.h"
#include "output_paths.h"

using namespace std;

void Dictionary::printUsage() const
{
        cout << "Usage: blamm dict [options] sequences.input\n";
        cout << "Goal: compute nucleotide frequencies for the input sequences "
             << "and generate a sequence dictionary file\n\n";

        cout << " [options]\n";
        cout << "  -q\t--quiet\t\tsuppress progress and routine messages\n";
        cout << "  -h\t--help\t\tdisplay help message\n\n";

        cout << " sequences.input accepts FASTA (.fa, .fasta, .fna, .fas, optionally .gz)\n";
        cout << " or a manifest with a group name and FASTA filename per line.\n\n";

        cout << " Example:\n";
        cout << "  blamm dict sequences.input\n\n";

        cout << "Report bugs to Jan Fostier <jan.fostier@ugent.be>\n";
}

Dictionary::Dictionary(int argc, char ** argv)
{
        // check for sufficient arguments
        if (argc == 3 && (string(argv[2]) == "-h" || string(argv[2]) == "--help")) {
                printUsage();
                exit(EXIT_SUCCESS);
        }
        if (argc < 3) {
                printUsage();
                exit(EXIT_FAILURE);
        }

        bool quiet = false;
        for (int i = 2; i < argc-1; i++) {
                string arg(argv[i]);

                if ((arg == "-h") || (arg == "--help")) {
                        printUsage();
                        exit(EXIT_SUCCESS);
                } else if (arg == "-q" || arg == "--quiet") {
                        quiet = true;
                } else {
                        printUsage();
                        exit(EXIT_FAILURE);
                }
        }

        if (quiet)
                cout.rdbuf(nullptr);
        cout << "Welcome to blamm -- dictionary module" << endl;

        const string input(argv[argc-1]);
        const string dictFilename = input + ".dict";
        SpeciesContainer species;
        species.prepare(input, SpeciesContainer::DictionaryMode::Rebuild);
        OutputPaths(species, input).add(dictFilename);
        species.write(dictFilename);

        cout << "Done!  Dictionary written to " << dictFilename << endl;
}
