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

#include <numeric>
#include <cctype>
#include <cerrno>
#include <sstream>
#include <sys/stat.h>

#include "species.h"
#include "parse_number.h"
#include "count_checksum.h"
#include "sequence.h"

using namespace std;

// ============================================================================
// SPECIES
// ============================================================================

string Species::sourceStamp() const
{
        ostringstream stamp;
        for (const auto& file : fastaFiles) {
                struct stat source;
                if (stat(file.c_str(), &source) != 0)
                        throw runtime_error("Cannot access FASTA file: " + file);
                stamp << ':' << source.st_dev << ',' << source.st_ino << ',' << source.st_size
                      << ',' << source.st_mtime << ',' << source.st_ctime;
#if defined(__linux__)
                stamp << ',' << source.st_mtim.tv_nsec << ',' << source.st_ctim.tv_nsec;
#endif
        }
        return stamp.str();
}

void Species::computeNucleotideComposition()
{
        const size_t blockSize = 65536;

        int char2Idx[256];
        for (size_t i = 0; i < 256; i++)
                char2Idx[i] = 4;
        char2Idx[(unsigned short)'A'] = 0;
        char2Idx[(unsigned short)'a'] = 0;
        char2Idx[(unsigned short)'C'] = 1;
        char2Idx[(unsigned short)'c'] = 1;
        char2Idx[(unsigned short)'G'] = 2;
        char2Idx[(unsigned short)'g'] = 2;
        char2Idx[(unsigned short)'T'] = 3;
        char2Idx[(unsigned short)'t'] = 3;

        savedSource = sourceStamp();
        nuclCounts.fill(0);

        vector<string> sequences(fastaFiles.begin(), fastaFiles.end());
        FastaBatch batch(sequences);
        SeqBlock block;

        while (batch.getNextOverlappingBlock(block, blockSize, 0))
                for (size_t i = 0; i < block.size(); i++)
                        nuclCounts[char2Idx[(unsigned short)block[i]]]++;

        totSeqLen = accumulate(nuclCounts.begin(), nuclCounts.end(), 0ull);

        seqNames = batch.getSeqNames();
}

std::array<float, 4> Species::getNuclProbabilities(float pseudoCount) const
{
        float bgTotCounts = (float)accumulate(nuclCounts.begin(), nuclCounts.end(), 0ull);
        bgTotCounts += 4.0f * pseudoCount;
        std::array<float, 4> bgProb;
        for (size_t i = 0; i < 4; i++)
                bgProb[i] = (float(nuclCounts[i]) + pseudoCount) / bgTotCounts;
        return bgProb;
}

void Species::writeNuclProbabilities(float pseudoCount) const
{
        array<float, 4> bgProb = getNuclProbabilities(pseudoCount);
        auto oldPrec = cout.precision();
        cout.precision(3);
        cout << " [A: " << 100.0f*bgProb[0] << "%, C: " << 100.0f*bgProb[1]
             << "%, G: " << 100.0f*bgProb[2] << "%, T: " << 100.0f*bgProb[3]
             << "%]\n";
        cout.precision(oldPrec);
}

static uLong compositionChecksum(const array<size_t, 4>& counts)
{
        uLong crc = 0;
        for (size_t count : counts)
                crc = updateCountChecksum(crc, count);
        return crc;
}

void Species::write(std::ofstream& ofs) const
{
        ofs << "SPECIES" << "\t" << name << "\n";
        ofs << "NUM_FASTA_FILES" << "\t" << fastaFiles.size() << "\n";

        for (const auto& file : fastaFiles)
                ofs << file << "\n";

        ofs << "SOURCE_STAMP\t" << savedSource << "\t" << compositionChecksum(nuclCounts) << "\n";
        ofs << "TOT_SEQ_LENGTH" << "\t" << getTotalSeqLength() << "\n";

        ofs << "NUCL_COUNT_ACGT" << "\t"
            << nuclCounts[0] << "\t"
            << nuclCounts[1] << "\t"
            << nuclCounts[2] << "\t"
            << nuclCounts[3] << "\n";

        ofs << "NUM_SEQUENCES" << "\t" << seqNames.size() << "\n";
        for (auto& seqName : seqNames)
                ofs << seqName << "\n";
}

void Species::load(std::ifstream& ifs, const string& directFasta)
{
        string temp;

        // species name
        if (!(ifs >> temp >> name) || temp != "SPECIES")
                throw runtime_error("Invalid dictionary species.");

        // number of fasta files
        size_t numFastaFiles = 0;
        if (!(ifs >> temp) || !readSize(ifs, numFastaFiles) || !numFastaFiles || temp != "NUM_FASTA_FILES" ||
            (!directFasta.empty() && numFastaFiles != 1))
                throw runtime_error("Invalid dictionary FASTA file count.");

        // Paths are stored one per line. A direct FASTA may have been
        // moved together with its dictionary or supplied via another path.
        getline(ifs, temp);
        for (size_t j = 0; j < numFastaFiles; j++) {
                if (!getline(ifs, temp) || temp.empty())
                        throw runtime_error("Invalid dictionary FASTA filename.");
                if (temp.back() == '\r')
                        temp.pop_back();
                fastaFiles.insert(directFasta.empty() ? temp : directFasta);
        }

        // Legacy dictionaries lack source identities. Parse them, but let
        // prepare() rebuild in memory or reject them in strict mode.
        size_t checksum = 0;
        if (ifs >> temp && temp == "SOURCE_STAMP") {
                if (!(ifs >> savedSource) || !readSize(ifs, checksum))
                        throw runtime_error("Invalid dictionary source stamp.");
                ifs >> temp;
        }
        if (temp != "TOT_SEQ_LENGTH" || !readSize(ifs, totSeqLen))
                throw runtime_error("Invalid dictionary sequence length.");

        // nucleotide composition
        if (!(ifs >> temp) || temp != "NUCL_COUNT_ACGT")
                throw runtime_error("Missing dictionary nucleotide counts.");
        size_t remaining = totSeqLen;
        for (auto& count : nuclCounts) {
                if (!readSize(ifs, count) || count > remaining)
                        throw runtime_error("Invalid dictionary nucleotide counts.");
                remaining -= count;
        }
        if (remaining != 0 || (!savedSource.empty() && checksum != compositionChecksum(nuclCounts)))
                throw runtime_error("Invalid dictionary nucleotide counts.");

        // sequence names
        size_t numSequences = 0;
        if (!(ifs >> temp) || !readSize(ifs, numSequences) || temp != "NUM_SEQUENCES")
                throw runtime_error("Invalid dictionary sequence count.");
        seqNames.clear();
        for (size_t i = 0; i < numSequences; i++) {
                if (!(ifs >> temp))
                        throw runtime_error("Missing dictionary sequence identifier.");
                seqNames.push_back(temp);
        }
}

// ============================================================================
// SPECIES CONTAINER
// ============================================================================

// Direct FASTA input is shorthand for a one-file, one-group manifest.
static string fastaGroup(const string& path)
{
        string name = path.substr(path.find_last_of("/\\") + 1);
        string lower = name;
        for (char& c : lower)
                c = static_cast<char>(tolower(static_cast<unsigned char>(c)));
        if (lower.size() >= 3 && lower.compare(lower.size() - 3, 3, ".gz") == 0)
                lower.resize(lower.size() - 3);
        const auto dot = lower.find_last_of('.');
        if (dot == string::npos)
                return "";
        const string ext = lower.substr(dot);
        if (ext != ".fa" && ext != ".fasta" && ext != ".fna" && ext != ".fas")
                return "";
        name.resize(dot);
        for (char& c : name)
                if (!isalnum(static_cast<unsigned char>(c)) && c != '-' && c != '.')
                        c = '_';
        return name.empty() ? "default" : name;
}

static bool sourceIsCurrent(const string& input, const struct stat& cached)
{
        struct stat source;
        if (stat(input.c_str(), &source) != 0)
                throw runtime_error("Cannot access input file: " + input);
        // A replacement may retain the original length and modification time.
#if defined(__linux__)
        if ((source.st_mtime == cached.st_mtime && source.st_mtim.tv_nsec > cached.st_mtim.tv_nsec) ||
            (source.st_ctime == cached.st_mtime && source.st_ctim.tv_nsec > cached.st_mtim.tv_nsec))
                return false;
#endif
        return source.st_mtime <= cached.st_mtime && source.st_ctime <= cached.st_mtime;
}

void SpeciesContainer::prepare(const string& input, DictionaryMode mode)
{
        const string group = fastaGroup(input);
        const string dict = input + ".dict";
        // The current input determines the groups and file list, even with a dictionary.
        if (!group.empty()) {
                addSeqFile(group, input);
        } else {
                ifstream manifest(input);
                if (!manifest)
                        throw runtime_error("Could not open file: " + input);
                string line;
                while (getline(manifest, line)) {
                        istringstream row(line);
                        string name, path;
                        if (!(row >> name))
                                continue;
                        string extra;
                        if (!(row >> path) || ((row >> extra) && extra.front() != '#'))
                                throw runtime_error("Expected a group and FASTA filename in " + input);
                        addSeqFile(name, path);
                }
                if (manifest.bad() || speciesContainer.empty())
                        throw runtime_error("Cannot read sequence manifest: " + input);
        }

        if (mode != DictionaryMode::Rebuild) {
                struct stat cached;
                if (stat(dict.c_str(), &cached) == 0) {
                        if (sourceIsCurrent(input, cached)) {
                                SpeciesContainer saved;
                                saved.load(dict, group.empty() ? "" : input);
                                bool current = size() == saved.size();
                                for (size_t i = 0; current && i < size(); ++i) {
                                        const auto& species = speciesContainer[i];
                                        const auto files = species.getSequenceFilenames();
                                        current = species.getName() == saved[i].getName() &&
                                                  files == saved[i].getSequenceFilenames() &&
                                                  saved[i].matchesSource(species);
                                        for (const auto& file : files)
                                                current = current && sourceIsCurrent(file, cached);
                                }
                                if (current) {
                                        speciesContainer.swap(saved.speciesContainer);
                                        return;
                                }
                        }
                } else if (errno != ENOENT) {
                        throw runtime_error("Cannot access dictionary: " + dict);
                }
                if (mode == DictionaryMode::Require)
                        throw runtime_error("Missing or outdated dictionary: " + dict + ". Run blamm dict first.");
        }
        computeNucleotideComposition();
}

void SpeciesContainer::addSeqFile(const string& speciesName,
                                  const string& fastaFilename)
{
        // create a new species if necessary
        size_t idx;
        auto it = name2Idx.find(speciesName);
        if (it == name2Idx.end()) {
                idx = speciesContainer.size();
                name2Idx[speciesName] = idx;
                speciesContainer.push_back(Species(speciesName));
        } else {
                idx = it->second;
        }

        speciesContainer[idx].addFile(fastaFilename);
}

void SpeciesContainer::computeNucleotideComposition()
{
        for (auto& species : speciesContainer) {
                cout << "Computing nucleotide composition for " << species.getName() << " ...";
                cout.flush();
                species.computeNucleotideComposition();
                cout << "\n";
        }
}

void SpeciesContainer::write(const std::string& filename)
{
        ofstream ofs(filename.c_str());
        if (!ofs)
                throw runtime_error("Cannot write to file: " + filename);

        ofs << "NUM_SPECIES" << "\t" << speciesContainer.size() << "\n";

        for (auto it : speciesContainer)
                it.write(ofs);

        ofs.close();
        if (!ofs)
                throw runtime_error("Error writing dictionary: " + filename);
}

void SpeciesContainer::load(const string& filename, const string& directFasta)
{
        ifstream ifs(filename.c_str());
        if (!ifs)
                throw runtime_error("Cannot open file: " + filename);

        // number of species
        string temp; size_t numSpecies = 0;
        if (!(ifs >> temp) || !readSize(ifs, numSpecies) || temp != "NUM_SPECIES" || !numSpecies ||
            (!directFasta.empty() && numSpecies != 1))
                throw runtime_error("Invalid dictionary: " + filename);

        for (size_t i = 0; i < numSpecies; i++) {
                speciesContainer.push_back(Species("dummy"));
                speciesContainer.back().load(ifs, directFasta);
        }

        if (!(ifs >> ws).eof() || ifs.bad())
                throw runtime_error("Unexpected dictionary data: " + filename);
}
