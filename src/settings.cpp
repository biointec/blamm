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

Settings::Settings() : matrix_S_w(250), matrix_S_h_cpu(128), matrix_S_h_gpu(3072),
        matrix_P_tile_min_zero_area(64*64), flushOutput(100000),
        pseudocount(0.25f)
{}

bool Settings::parseConfigOption(int& index, int end, char** argv)
{
        const string arg(argv[index]);
        if (arg != "--config" && arg != "--no-config")
                return false;
        if (noConfig || !filename.empty())
                throw runtime_error("Specify only one of --config FILE or --no-config.");
        if (arg == "--no-config")
                noConfig = true;
        else {
                if (index + 1 >= end || !*argv[index + 1] || argv[index + 1][0] == '-')
                        throw runtime_error("Expected a filename after --config.");
                filename = argv[++index];
        }
        return true;
}

void Settings::load()
{
        if (noConfig)
                return;
        ifstream ifs;
        if (!filename.empty()) {
                ifs.open(filename);
                if (!ifs)
                        throw runtime_error("Cannot open " + filename);
        } else {
                for (const char* path : {"settings.cfg", "settings.cnf"}) {
                        ifs.open(path);
                        if (ifs) {
                                filename = path;
                                break;
                        }
                        if (errno != ENOENT)
                                throw runtime_error(string("Cannot open ") + path);
                }
                if (filename.empty())
                        return;
        }

        string line;
        while (getline(ifs, line)) {
                istringstream iss(line.substr(0, line.find('#')));
                string key, extra;
                if (!(iss >> key))
                        continue;
                auto invalid = [&]() { return runtime_error("Invalid " + key + " in " + filename); };
                auto positiveSize = [&](size_t& value) {
                        if (!readSize(iss, value) || !value || (iss >> extra))
                                throw invalid();
                };

                if (key == "MATRIX_S_W") {
                        positiveSize(matrix_S_w);
                } else if (key == "MATRIX_S_H_CPU") {
                        positiveSize(matrix_S_h_cpu);
                } else if (key == "MATRIX_S_H_GPU") {
                        positiveSize(matrix_S_h_gpu);
                } else if (key == "MATRIX_P_TILE_MIN_ZERO_AREA") {
                        positiveSize(matrix_P_tile_min_zero_area);
                } else if (key == "PSEUDOCOUNT") {
                        string token;
                        if (!(iss >> token) || !parseFloat(token, pseudocount) || pseudocount < 0 ||
                            pseudocount > numeric_limits<float>::max() / 4 || (iss >> extra))
                                throw invalid();
                } else if (key == "FLUSHOUTPUT") {
                        if (!readSize(iss, flushOutput) || (iss >> extra))
                                throw invalid();
                } else {
                        cerr << "WARNING: " << filename << " contains unknown key: " << key << endl;
                }
        }
        if (ifs.bad())
                throw runtime_error("Cannot read " + filename);
}

void Settings::validateMatrices(size_t length, size_t motifs, bool cuda) const
{
        const size_t height = cuda ? matrix_S_h_gpu : matrix_S_h_cpu;
        // S includes the overlap. Check products by division before allocating
        // S, P and R or narrowing their indices to signed BLAS integers.
        const size_t limit = numeric_limits<int>::max();
        const size_t columns = limit / 4 / height;
        if (!length || !motifs || matrix_S_w > columns || length - 1 > columns - matrix_S_w ||
            length > limit / 4 / motifs || motifs > limit / height)
                throw runtime_error("Matrix dimensions exceed the supported range");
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

void Settings::printSettings() const
{
        if (noConfig)
                cout << "Ignoring settings files, using default values" << endl;
        else if (filename.empty())
                cout << "No settings file found, using default values" << endl;
        else
                cout << "Loaded configuration from file " << filename << endl;

        cout << "  MATRIX_S_W = " << matrix_S_w
             << "; MATRIX_S_H_CPU = " << matrix_S_h_cpu
             << "; MATRIX_S_H_GPU = " << matrix_S_h_gpu
             << "; MATRIX_P_TILE_MIN_ZERO_AREA = " << matrix_P_tile_min_zero_area
             << "; PSEUDOCOUNT = " << pseudocount
             << "; FLUSHOUTPUT = " << flushOutput << "\n";
}
