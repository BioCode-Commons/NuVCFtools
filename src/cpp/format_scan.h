#ifndef NUVCF_FORMAT_SCAN_H
#define NUVCF_FORMAT_SCAN_H

#include <cstddef>
#include <cstring>
#include <limits>
#if defined(__SSE2__)
#include <emmintrin.h>
#endif

// Read-only helpers for ordinary FORMAT fields. They never allocate or read
// outside a row; unsupported integer spellings retain the legacy decoder.
namespace vcf_format_scan
{
inline bool integer(const char* begin, const char* end, int& value)
{
    value = -1;
    const std::ptrdiff_t length = end-begin;
    if (length == 0 || (length == 1 && *begin == '.')) return true;

    // DP and GQ commonly contain one or two decimal digits.
    if (length == 1) {
        const unsigned int digit = static_cast<unsigned char>(begin[0])-'0';
        if (digit > 9) return false;
        value = static_cast<int>(digit);
        return true;
    }
    if (length == 2) {
        const unsigned int first = static_cast<unsigned char>(begin[0])-'0';
        const unsigned int second = static_cast<unsigned char>(begin[1])-'0';
        if (first > 9 || second > 9) return false;
        value = static_cast<int>(first*10+second);
        return true;
    }

    unsigned int number = 0;
    if (length <= std::numeric_limits<int>::digits10) {
        for (const char* p = begin; p < end; ++p) {
            const unsigned int digit = static_cast<unsigned char>(*p)-'0';
            if (digit > 9) return false;
            number = number*10+digit;
        }
    } else {
        // Keep overflow checks for long values, including leading zeros.
        for (const char* p = begin; p < end; ++p) {
            const unsigned int digit = static_cast<unsigned char>(*p)-'0';
            if (digit > 9 || number > (static_cast<unsigned int>(std::numeric_limits<int>::max())-digit)/10)
                return false;
            number = number*10+digit;
        }
    }
    value = static_cast<int>(number);
    return true;
}

inline const char* field_end(const char* begin, const char* row_end,
    const char*& sample_end)
{
    // Common fields end within a few bytes. For a long AD/PL field, use libc
    // searches and cache the sample boundary instead of rescanning its tail.
    const size_t remaining = row_end-begin;
    const char* prefix_end = begin + (remaining < 16 ? remaining : 16);
    const char* p = begin;
    for (; p < prefix_end; ++p)
        if (*p == ':' || *p == '\t') return p;
    if (!sample_end) {
        const char* tab = static_cast<const char*>(std::memchr(p, '\t', row_end-p));
        sample_end = tab ? tab : row_end;
    }
    const char* colon = static_cast<const char*>(std::memchr(p, ':', sample_end-p));
    return colon ? colon : sample_end;
}

inline const char* sample_tab(const char* tail, const char* row_end,
    const char* sample_end)
{
    if (sample_end) return sample_end == row_end ? NULL : sample_end;
    return static_cast<const char*>(std::memchr(tail, '\t', row_end-tail));
}

// The caller must provide 16 readable bytes. Bit i describes byte i in the
// input, so neither unaligned addresses nor host byte order affect the mask.
inline unsigned sample_delimiters(const char* bytes, unsigned& tabs)
{
#if defined(__SSE2__)
    __m128i word;
    std::memcpy(&word, bytes, sizeof(word));
    tabs = static_cast<unsigned>(_mm_movemask_epi8(_mm_cmpeq_epi8(word, _mm_set1_epi8('\t'))));
    return tabs | static_cast<unsigned>(_mm_movemask_epi8(_mm_cmpeq_epi8(word, _mm_set1_epi8(':'))));
#else
    tabs = 0;
    unsigned colons = 0;
    for (unsigned i=0; i<16; ++i) {
        if (bytes[i] == '\t') tabs |= 1u << i;
        if (bytes[i] == ':') colons |= 1u << i;
    }
    return tabs | colons;
#endif
}

inline unsigned first_delimiter(unsigned mask)
{
    // Callers only pass a nonzero mask.
#if defined(__GNUC__) || defined(__clang__)
    return static_cast<unsigned>(__builtin_ctz(mask));
#else
    unsigned index = 0;
    while (!(mask & 1)) { mask >>= 1; ++index; }
    return index;
#endif
}

// Fields must be consumed in order. Cache delimiters from at most the first
// 32 bytes of a sample; long fields and unused tails keep the libc search path.
class sample_prefix
{
    const char *end, *prefix_end, *cursor, *boundary;
    unsigned pending;
public:
    sample_prefix(const char* sample, const char* row_end)
        : end(row_end), prefix_end(sample + (row_end-sample < 32 ? row_end-sample : 32)),
          cursor(sample), boundary(NULL), pending(0) {}

    const char* field_end(const char* begin)
    {
#if defined(__SSE2__)
        for (;;) {
            if (pending) {
                const char* delimiter = cursor-16+first_delimiter(pending);
                pending &= pending-1;
                return delimiter;
            }
            if (prefix_end-cursor < 16) break;
            unsigned tabs;
            pending = sample_delimiters(cursor, tabs);
            if (tabs) boundary = cursor+first_delimiter(tabs);
            cursor += 16;
        }
        // The word above has already proved the skipped bytes contain no
        // delimiter. Short tails still use the original bounded scalar scan.
        const char* unscanned = begin > cursor ? begin : cursor;
        return vcf_format_scan::field_end(unscanned, end, boundary);
#else
        // No ISA flags are required. Unsupported targets retain the original
        // field scanner, including its cached boundary for long AD/PL values.
        return vcf_format_scan::field_end(begin, end, boundary);
#endif
    }

    const char* sample_tab(const char* tail) const
    {
        return vcf_format_scan::sample_tab(tail, end, boundary);
    }
};
// Read one sample's DP field without materializing the preceding fields.
// The generic path also defines behavior for uncommon FORMAT layouts.
inline bool sample_depth_generic(const char* sample, const char* row_end,
    int dp_index, int& value, const char*& tab)
{
    value = -1;
    const char* token = sample;
    sample_prefix delimiters(sample, row_end);
    for (int column=0; column<=dp_index; ++column) {
        const char* token_end = delimiters.field_end(token);
        if (column == dp_index && !integer(token, token_end, value))
            return false;
        token = token_end;
        if (token == row_end || *token != ':') break;
        ++token;
    }
    tab = delimiters.sample_tab(token);
    return true;
}

#if defined(__SSE2__)
// Common FORMAT layouts place DP after two or three other fields. Locate
// both DP boundaries from a mask instead of walking each preceding field.
// A TAB ends this sample even if the vector also contains following samples.
template<unsigned Index>
inline bool sample_depth_prefix(const char* sample, const char* row_end,
    int& value, const char*& tab)
{
    static_assert(Index == 2 || Index == 3, "Unsupported DP prefix");
    const size_t remaining = row_end-sample;
    if (remaining < 16)
        return sample_depth_generic(sample, row_end, Index, value, tab);

    unsigned tabs;
    unsigned delimiters = sample_delimiters(sample, tabs);
    for (unsigned width=16; ; width=32) {
        unsigned within_sample = delimiters;
        const char* boundary = NULL;
        if (tabs) {
            const unsigned first_tab = tabs & (0u-tabs);
            within_sample &= first_tab | (first_tab-1);
            boundary = sample+first_delimiter(tabs);
        }

        // Keep the second (or third) delimiter and the delimiter after it.
        // Clearing zero is safe; first_delimiter is only used on nonzero masks.
        unsigned previous = within_sample & (within_sample-1);
        if (Index == 3) previous &= previous-1;
        const unsigned following = previous & (previous-1);
        if (following) {
            const char* begin = sample+first_delimiter(previous)+1;
            const char* end = sample+first_delimiter(following);
            if (!integer(begin, end, value)) return false;
            tab = vcf_format_scan::sample_tab(end, row_end, boundary);
            return true;
        }
        if (boundary) {
            // The sample ended before its DP field. Do not read the next one.
            value = -1;
            tab = boundary;
            return true;
        }
        if (width == 32 || remaining < 32) break;

        unsigned next_tabs;
        delimiters |= sample_delimiters(sample+16, next_tabs) << 16;
        tabs |= next_tabs << 16;
    }
    // A long preceding field or DP value retains the original bounded scanner.
    return sample_depth_generic(sample, row_end, Index, value, tab);
}

// Recognize a frequent hom-reference sample with two-digit DP and GQ.
// The unused AD field only establishes the offsets; DP is read independently.
inline bool homref_depth_quality(const char* sample, const char* row_end,
    int depth_index, int& depth, int& quality, const char*& tab)
{
    const int prefix = depth_index == 3 ? 6 : 4;
    if (row_end-sample < prefix+16 || std::memcmp(sample, "0/0:", 4) != 0 ||
        (depth_index == 3 && std::memcmp(sample+4, ".:", 2) != 0)) return false;

    // In "dd,0:dd:dd:" each digit accepts '0'..'9' and each
    // punctuation byte must match exactly. The final five lanes are unused.
    const char* ad = sample+prefix;
    const __m128i low = _mm_setr_epi8('0','0',',','0',':','0','0',':','0','0',':',0,0,0,0,0);
    const __m128i range = _mm_setr_epi8(9,9,0,0,0,9,9,0,9,9,0,-1,-1,-1,-1,-1);
    const __m128i bytes = _mm_loadu_si128(reinterpret_cast<const __m128i*>(ad));
    const __m128i offset = _mm_sub_epi8(bytes, low);
    const __m128i excess = _mm_subs_epu8(offset, range);
    if (_mm_movemask_epi8(_mm_cmpeq_epi8(excess, _mm_setzero_si128())) != 0xffff) return false;

    depth = (ad[5]-'0')*10 + (ad[6]-'0');
    quality = (ad[8]-'0')*10 + (ad[9]-'0');
    const char* tail = ad+11;
    if (row_end-tail >= 16) {
        const __m128i suffix = _mm_loadu_si128(reinterpret_cast<const __m128i*>(tail));
        const unsigned tabs = _mm_movemask_epi8(_mm_cmpeq_epi8(suffix, _mm_set1_epi8('\t')));
        if (tabs) { tab = tail+first_delimiter(tabs); return true; }
        tail += 16;
    }
    tab = static_cast<const char*>(std::memchr(tail, '\t', row_end-tail));
    return true;
}

struct sample_gt_dp_gq_spans
{
    const char *gt_end, *dp_begin, *dp_end;
    const char *gq_begin, *gq_end, *tab;
};

// Common layouts: GT:AD:DP:GQ or GT:AB:AD:DP:GQ, with optional tails.
// Locate boundaries only; the caller retains all existing value validation.
template<unsigned DepthIndex>
inline bool sample_gt_dp_gq_prefix(const char* sample, const char* row_end,
    sample_gt_dp_gq_spans& spans)
{
    static_assert(DepthIndex == 2 || DepthIndex == 3, "Unsupported DP/GQ prefix");
    const size_t remaining = row_end-sample;
    if (remaining < 16) return false;

    unsigned tabs;
    unsigned delimiters = sample_delimiters(sample, tabs);
    for (unsigned width=16; ; width=32) {
        unsigned within_sample = delimiters;
        const char* boundary = NULL;
        if (tabs) {
            const unsigned first_tab = tabs & (0u-tabs);
            within_sample &= first_tab | (first_tab-1);
            boundary = sample+first_delimiter(tabs);
        }

        // Retain the delimiter before DP, after DP, and after GQ.
        // Clearing a zero mask is safe; ctz is used only after all exist.
        unsigned before_dp = within_sample & (within_sample-1);
        if (DepthIndex == 3) before_dp &= before_dp-1;
        const unsigned after_dp = before_dp & (before_dp-1);
        const unsigned after_gq = after_dp & (after_dp-1);
        if (after_gq) {
            spans.gt_end = sample+first_delimiter(within_sample);
            spans.dp_begin = sample+first_delimiter(before_dp)+1;
            spans.dp_end = sample+first_delimiter(after_dp);
            spans.gq_begin = spans.dp_end+1;
            spans.gq_end = sample+first_delimiter(after_gq);
            const char* tail = spans.gq_end;
            if (*tail == ':') ++tail;
            spans.tab = vcf_format_scan::sample_tab(tail, row_end, boundary);
            return true;
        }
        // A TAB ends this sample even if a loaded word contains the next one.
        // Missing fields and longer prefixes keep the existing generic path.
        if (boundary || width == 32 || remaining < 32) return false;
        unsigned next_tabs;
        delimiters |= sample_delimiters(sample+16, next_tabs) << 16;
        tabs |= next_tabs << 16;
    }
}

#endif

inline bool sample_depth(const char* sample, const char* row_end,
    int dp_index, int& value, const char*& tab)
{
#if defined(__SSE2__)
    if (dp_index == 2) return sample_depth_prefix<2>(sample, row_end, value, tab);
    if (dp_index == 3) return sample_depth_prefix<3>(sample, row_end, value, tab);
#endif
    return sample_depth_generic(sample, row_end, dp_index, value, tab);
}

}
#endif
