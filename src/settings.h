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

#ifndef SETTINGS_H
#define SETTINGS_H

#include <cstdlib>
#include <string>

// ============================================================================
// SETTINGS CLASS
// ============================================================================

class Settings {
        std::string filename;
        bool noConfig = false;

public:
        size_t matrix_S_w;                      // sequence positions per row
        size_t matrix_S_h_cpu;                  // rows per CPU matrix
        size_t matrix_S_h_gpu;                  // rows per GPU matrix
        size_t matrix_P_tile_min_zero_area;     // minimum area of zeros in P when tiling
        size_t flushOutput;                     // flush output
        float pseudocount;                      // pseudocount

        /**
         * Default constructor
         */
        Settings();
        // Select the configuration before opening any settings files.
        bool parseConfigOption(int& index, int end, char** argv);
        void load();
        const std::string& configPath() const { return filename; }
        void validateMatrices(size_t length, size_t motifs, bool cuda = false) const;
        static size_t parseThreadCount(const char* value);

        /**
         * Print settings to screen
         */
        void printSettings() const;
};

#endif
