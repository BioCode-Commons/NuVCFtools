#ifndef NUVCF_QUALITY_DEPTH_FIELDS_H
#define NUVCF_QUALITY_DEPTH_FIELDS_H

#include "format_scan.h"
#include <algorithm>

// Decode DP from a sample with a known end.
namespace quality_depth_fields
{
inline int two_digits(const char* token)
{
    const unsigned a = static_cast<unsigned char>(token[0])-'0';
    const unsigned b = static_cast<unsigned char>(token[1])-'0';
    return (a <= 9 && b <= 9) ? static_cast<int>(10*a+b) : -1;
}

inline bool depth(const char* begin, const char* end, int dp_column, int& depth)
{

#if defined(__SSE2__)
    // Typical GT:AD:DP:GQ and GT:AB:AD:DP:GQ samples contain two-digit DP
    // values. Match the delimiter positions without constraining the
    // contents of unused fields. Other widths and spellings use integer().
    const bool extra = dp_column == 3;
    const int dp = extra ? 11 : 9;
    if (end-begin >= 16) {
        const __m128i word = _mm_loadu_si128(reinterpret_cast<const __m128i*>(begin));
        const unsigned colons = _mm_movemask_epi8(_mm_cmpeq_epi8(word, _mm_set1_epi8(':')));
        const unsigned expected = extra ? ((1u<<3)|(1u<<5)|(1u<<10)|(1u<<13))
                                        : ((1u<<3)|(1u<<8)|(1u<<11));
        if ((colons & ((1u<<(dp+3))-1)) == expected) {
            depth = two_digits(begin+dp);
            if (depth >= 0) return true;
        }
    }
#endif
    const char* start = begin;
    for (int i=0; i<dp_column; ++i) {
        const char* colon = static_cast<const char*>(std::memchr(start, ':', end-start));
        if (!colon) { depth = -1; return true; }
        start = colon+1;
    }
    const char* colon = static_cast<const char*>(std::memchr(start, ':', end-start));
    return vcf_format_scan::integer(start, colon ? colon : end, depth);
}

}
#endif
