#ifndef BLAMM_OUTPUT_PATHS_H
#define BLAMM_OUTPUT_PATHS_H

#include "species.h"
#include <cerrno>
#include <map>
#include <stdexcept>
#include <sys/stat.h>

// Check the entire batch before truncating any destination. stat follows
// symlinks and the device/inode pair also catches hard links.
class OutputPaths {
        std::map<std::pair<dev_t, ino_t>, std::string> files;
        std::set<std::string> names;

        void record(const std::string& path, bool output) {
                if (!names.insert(path).second && output)
                        throw std::runtime_error("Conflicting output path: " + path);
                struct stat info;
                if (stat(path.c_str(), &info) == 0) {
                        auto entry = files.emplace(std::make_pair(info.st_dev, info.st_ino), path);
                        if (!entry.second && output)
                                throw std::runtime_error(path + " would overwrite " + entry.first->second);
                } else if (errno != ENOENT || (output && lstat(path.c_str(), &info) == 0)) {
                        // A dangling link could point at another future output.
                        throw std::runtime_error("Cannot resolve path: " + path);
                }
        }

public:
        OutputPaths(const SpeciesContainer& groups, const std::string& input) {
                protect(input);
                protect("settings.cfg");
                protect("settings.cnf");
                for (const auto& group : groups)
                        for (const auto& file : group.getSequenceFilenames())
                                protect(file);
        }

        void protect(const std::string& path) { record(path, false); }
        void add(const std::string& path) { record(path, true); }
};

#endif
