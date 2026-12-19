#ifndef BLAMM_COUNT_CHECKSUM_H
#define BLAMM_COUNT_CHECKSUM_H

#include <cstddef>
#include <cstdint>
#include <zlib.h>

// CRC of an ordered sequence of counts. Use fixed-width little-endian
// values so files can be checked across host architectures.
inline uLong updateCountChecksum(uLong crc, std::uint64_t count)
{
        Bytef bytes[8];
        for (auto& byte : bytes) {
                byte = static_cast<Bytef>(count);
                count >>= 8;
        }
        return crc32(crc, bytes, sizeof(bytes));
}

#endif
