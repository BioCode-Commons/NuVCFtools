#ifndef NUVCF_DEPTH_SCAN_H
#define NUVCF_DEPTH_SCAN_H

#include "format_scan.h"

// A bounded reader for ordinary FORMAT/DP values. It does not allocate or
// retain a row. Any unsupported spelling or incomplete sample layout returns
// false so the caller can replay the row through the legacy entry decoder.
namespace vcf_depth_scan
{
class reader
{
    const char *end, *sample;
    unsigned int remaining;
    int dp_index;
    size_t offset;
public:
    reader() : end(NULL), sample(NULL), remaining(0), dp_index(-1), offset(0) {}

    bool reset(const char* row, size_t size, unsigned int samples)
    {
        remaining = 0;
        if (!samples || size < samples) return false;
        end = row+size;
        const char* format = row;
        for (unsigned int i=0; i<8; ++i) {
            const char* tab = static_cast<const char*>(std::memchr(format, '\t', end-format));
            if (!tab) return false;
            format = tab+1;
        }
        const char* format_end = static_cast<const char*>(std::memchr(format, '\t', end-format));
        if (!format_end) return false;
        dp_index = -1;
        unsigned int field = 0;
        for (const char* token=format; token<=format_end; ++field) {
            const char* colon = static_cast<const char*>(std::memchr(token, ':', format_end-token));
            const char* token_end = colon ? colon : format_end;
            if (token_end-token == 2 && token[0]=='D' && token[1]=='P') {
                if (dp_index >= 0) return false; // Duplicate keys use the original map semantics.
                dp_index = static_cast<int>(field);
            }
            if (!colon) break;
            token = colon+1;
        }
        sample = format_end+1;
        offset = sample-row;
        remaining = samples;
        return true;
    }

    int depth_column() const { return dp_index; }
    size_t samples_offset() const { return offset; }

    bool next(int& value)
    {
        if (!remaining) return false;
        const char* tab = NULL;
        if (!vcf_format_scan::sample_depth(sample, end, dp_index, value, tab)) return false;
        if ((remaining > 1) != (tab != NULL)) return false;
        sample = tab ? tab+1 : end;
        --remaining;
        return true;
    }
};

// Read DP and an active GQ filter together. Rejected depths become missing
// values for depth statistics; GT is deliberately not parsed by these tools.
class filtered_reader
{
    const char *end, *sample;
    unsigned int remaining;
    int dp_index, gq_index, min_depth, max_depth;
    double min_quality;
    size_t offset;
public:
    filtered_reader() : end(NULL), sample(NULL), remaining(0), dp_index(-1),
        gq_index(-1), min_depth(-1), max_depth(std::numeric_limits<int>::max()),
        min_quality(-1), offset(0) {}

    bool reset(const char* row, size_t size, unsigned int samples,
        double minimum_quality, int minimum_depth, int maximum_depth)
    {
        remaining = 0;
        if (!samples || size < samples) return false;
        end = row+size;
        const char* format = row;
        for (unsigned int i=0; i<8; ++i) {
            const char* tab = static_cast<const char*>(std::memchr(format, '\t', end-format));
            if (!tab) return false;
            format = tab+1;
        }
        const char* format_end = static_cast<const char*>(std::memchr(format, '\t', end-format));
        if (!format_end) return false;
        dp_index = gq_index = -1;
        int field = 0;
        for (const char* token=format; token<=format_end; ++field) {
            const char* colon = static_cast<const char*>(std::memchr(token, ':', format_end-token));
            const char* token_end = colon ? colon : format_end;
            int* index = NULL;
            if (token_end-token == 2) {
                if (token[0]=='D' && token[1]=='P') index = &dp_index;
                else if (token[0]=='G' && token[1]=='Q') index = &gq_index;
            }
            if (index) {
                if (*index >= 0) return false;
                *index = field;
            }
            if (!colon) break;
            token = colon+1;
        }
        min_quality = minimum_quality;
        min_depth = minimum_depth;
        max_depth = maximum_depth;
        sample = format_end+1;
        offset = sample-row;
        remaining = samples;
        return true;
    }

    size_t samples_offset() const { return offset; }

    bool next(int& value)
    {
        if (!remaining) return false;
        const char* tab = NULL;
        const bool filter_quality = min_quality > 0 && gq_index >= 0;
        int quality = -1;
        value = -1;
        // DP and GQ are read from their own columns. Depth statistics ignore GT
        // for every layout, including samples that do not match this shortcut.
#if defined(__SSE2__)
        const bool common = filter_quality && (dp_index == 2 || dp_index == 3) &&
            gq_index == dp_index+1 &&
            vcf_format_scan::homref_depth_quality(sample, end, dp_index, value, quality, tab);
#else
        const bool common = false;
#endif
        if (!filter_quality) {
            if (!vcf_format_scan::sample_depth(sample, end, dp_index, value, tab)) return false;
        } else if (!common) {
            const int last_field = dp_index > gq_index ? dp_index : gq_index;
            const char* token = sample;
            vcf_format_scan::sample_prefix delimiters(sample, end);
            for (int field=0; token<=end && field<=last_field; ++field) {
                const char* token_end = delimiters.field_end(token);
                if (field == dp_index) {
                    if (!vcf_format_scan::integer(token, token_end, value)) return false;
                } else if (field == gq_index) {
                    if (!vcf_format_scan::integer(token, token_end, quality)) return false;
                }
                token = token_end;
                if (token == end || *token != ':') break;
                ++token;
            }
            tab = delimiters.sample_tab(token);
        }
        if ((remaining > 1) != (tab != NULL)) return false;
        // Match the original GQ setter. Decimal/scientific GQ spellings retain
        // the legacy double parser instead of changing its rounding behavior.
        if (quality > 99) quality = 99;
        if ((filter_quality && quality < min_quality) ||
            value < min_depth || value > max_depth) value = -1;
        // An absent DP key already yields -1 and cannot contribute to depth.
        sample = tab ? tab+1 : end;
        --remaining;
        return true;
    }
};
}
#endif
