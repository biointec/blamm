/***************************************************************************
 *   Copyright (C) 2017-2018 Jan Fostier (jan.fostier@ugent.be)            *
 *   This file is part of Blamm                                            *
 *                                                                         *
 *   This program is free software; you can redistribute it and/or modify  *
 *   it under the terms of the GNU General Public License as published by  *
 *   the Free Software Foundation; either version 2 of the License, or     *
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

#include "settings.h"
#include "parse_number.h"

#include <string>
#include <fstream>
#include <iostream>
#include <sstream>
#include <cerrno>
#include <limits>
#include <stdexcept>

using namespace std;

// ============================================================================
// SETTINGS CLASS
// ============================================================================

Settings::Settings() : matrix_S_w(250), matrix_S_h(1000),
        matrix_P_tile_min_zero_area(64*64), flushOutput(100000),
        pseudocount(0.25f), defaultVal(true)
{
        ifstream ifs("settings.cnf");
        if (!ifs)
                return;

        defaultVal = false;

        while (ifs) {
                string line;
                getline(ifs, line);

                istringstream iss(line.substr(0, line.find('#')));
                string key, extra;
                if (!(iss >> key))
                        continue;
                auto invalid = [&]() { return runtime_error("Invalid " + key + " in settings.cnf"); };

                if (key == "MATRIX_S_W" || key == "MATRIX_S_H") {
                        size_t& dimension = key == "MATRIX_S_W" ? matrix_S_w : matrix_S_h;
                        if (!readSize(iss, dimension) || !dimension || (iss >> extra))
                                throw invalid();
                } else if (key == "MATRIX_P_TILE_MIN_ZERO_AREA") {
                        if (!readSize(iss, matrix_P_tile_min_zero_area) ||
                            !matrix_P_tile_min_zero_area || (iss >> extra))
                                throw invalid();
                } else if (key == "PSEUDOCOUNT") {
                        string token;
                        if (!(iss >> token) || !parseFloat(token, pseudocount) || pseudocount < 0 ||
                            pseudocount > numeric_limits<float>::max() / 4 || (iss >> extra))
                                throw invalid();
                } else if (key == "FLUSHOUTPUT") {
                        if (!readSize(iss, flushOutput) || (iss >> extra))
                                throw invalid();
                } else {
                        cerr << "WARNING: settings.cnf contains unknown key: " << key << endl;
                }
        }
}

void Settings::validateMatrices(size_t length, size_t motifs) const
{
        // S includes the overlap. Check products by division before allocating
        // S, P and R or narrowing their indices to signed BLAS integers.
        const size_t limit = numeric_limits<int>::max();
        const size_t columns = limit / 4 / matrix_S_h;
        if (!length || !motifs || matrix_S_w > columns || length - 1 > columns - matrix_S_w ||
            length > limit / 4 / motifs || motifs > limit / matrix_S_h)
                throw runtime_error("Matrix dimensions exceed the supported range in settings.cnf");
}

size_t Settings::parseThreadCount(const char* value)
{
        char* end;
        errno = 0;
        const long count = strtol(value, &end, 10);
        if (errno || *end || count < 1 || count > numeric_limits<int>::max())
                throw runtime_error("Number of threads must be a positive integer.");
        return static_cast<size_t>(count);
}

void Settings::printSettings()
{
        if (defaultVal)
                cout << "File settings.cnf not found, using default values" << endl;
        else
                cout << "Loaded configuration from file settings.cnf" << endl;

        cout << "  MATRIX_S_W = " << matrix_S_w
             << "; MATRIX_S_H = " << matrix_S_h
             << "; MATRIX_P_TILE_MIN_ZERO_AREA = " << matrix_P_tile_min_zero_area
             << "; PSEUDOCOUNT = " << pseudocount
             << "; FLUSHOUTPUT = " << flushOutput << "\n";
}
