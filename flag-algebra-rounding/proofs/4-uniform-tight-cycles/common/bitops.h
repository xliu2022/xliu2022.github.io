#pragma once
#include <cstdint>

// Extract or deposit bits in order, starting at the least significant bit.
#if defined(__x86_64__) && defined(__BMI2__)
#include <immintrin.h>
inline uint64_t extract_bits(uint64_t x, uint64_t mask) {
    return _pext_u64(x, mask);
}
inline uint64_t deposit_bits(uint64_t x, uint64_t mask) {
    return _pdep_u64(x, mask);
}
#else
inline uint64_t extract_bits(uint64_t x, uint64_t mask) {
    uint64_t out=0;
    for (uint64_t b=1; mask; b<<=1, mask&=mask-1)
        if (x & (mask & -mask)) out |= b;
    return out;
}
inline uint64_t deposit_bits(uint64_t x, uint64_t mask) {
    uint64_t out=0;
    for (; mask; x>>=1, mask&=mask-1)
        if (x & 1) out |= mask & -mask;
    return out;
}
#endif
