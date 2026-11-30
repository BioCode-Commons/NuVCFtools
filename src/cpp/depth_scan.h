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
}
#endif
