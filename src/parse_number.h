#ifndef BLAMM_PARSE_NUMBER_H
#define BLAMM_PARSE_NUMBER_H

#include <cstdlib>
#include <cmath>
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

template<typename T>
inline bool parseFloat(const std::string& token, T& value,
                       double maximum = std::numeric_limits<T>::max())
{
        char* end = nullptr;
        errno = 0;
        const double n = std::strtod(token.c_str(), &end);
        if (errno || token.empty() || end != token.c_str() + token.size() ||
            !std::isfinite(n) || n > maximum || n < -std::numeric_limits<T>::max())
                return false;
        value = static_cast<T>(n);
        return n == 0 || value != 0;
}

#endif
