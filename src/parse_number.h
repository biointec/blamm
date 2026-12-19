#ifndef BLAMM_PARSE_NUMBER_H
#define BLAMM_PARSE_NUMBER_H

#include <cstdlib>
#include <cerrno>
#include <istream>
#include <limits>
#include <string>

// Unsigned stream extraction alone accepts negative values and numeric prefixes.
inline bool parseSize(const std::string& token, size_t& value)
{
        if (token.empty() || token.find_first_not_of("0123456789") != std::string::npos)
                return false;
        errno = 0;
        const auto n = std::strtoull(token.c_str(), nullptr, 10);
        if (errno || n > std::numeric_limits<size_t>::max())
                return false;
        value = static_cast<size_t>(n);
        return true;
}

inline bool readSize(std::istream& input, size_t& value)
{
        std::string token;
        return (input >> token) && parseSize(token, value);
}

#endif
