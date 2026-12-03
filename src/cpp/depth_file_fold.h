#ifndef NUVCF_DEPTH_FILE_FOLD_H
#define NUVCF_DEPTH_FILE_FOLD_H

#include "stats_record.h"
#include "sample_spans.h"
#include "quality_depth_fields.h"

namespace depth_file_fold
{

// Each slot owns its counters. No partially decoded row can change the
// published result because a failure discards all slots for the file.
struct partial
{
    std::vector<uint64_t> sums;
    std::vector<unsigned int> counts;
    unsigned int sites;
    stats_site_fields site;

    explicit partial(unsigned int samples) : sums(samples, 0), counts(samples, 0), sites(0) {}

    template <typename Reader>
    bool add_depths(Reader &reader)
    {
        // This also bounds each sum to INT_MAX squared, which fits uint64_t.
        if (sites == std::numeric_limits<int>::max()) return false;
        ++sites;
        for (size_t sample=0; sample<counts.size(); ++sample)
        {
            int value;
            if (!reader.next(value)) return false;
            if (value >= 0)
            {
                sums[sample] += static_cast<unsigned int>(value);
                ++counts[sample];
            }
        }
        return true;
    }

    bool add_row(const char *row, size_t size, unsigned int samples,
        const parameters &params, bool filtered)
    {
        if (!size || !stats_site_probe(row, size, site, true)) return false;
        if (filtered) {
            vcf_depth_scan::filtered_reader reader;
            return reader.reset(row, size, samples, params.min_genotype_quality,
                params.min_genotype_depth, params.max_genotype_depth) && add_depths(reader);
        }
        vcf_depth_scan::reader reader;
        if (!reader.reset(row, size, samples)) return false;
        const int dp_column = reader.depth_column();
        size_t sample = 0;
        auto visit = [&](const char* begin, const char* end) {
            int value;
            if (sample == sums.size() || !quality_depth_fields::depth(begin,end,dp_column,value)) return false;
            if (value >= 0) {
                sums[sample] += static_cast<unsigned>(value);
                ++counts[sample];
            }
            ++sample;
            return true;
        };
        static const auto scan = sample_spans::select<decltype(visit)>();
        if (!scan || (dp_column != 2 && dp_column != 3)) return add_depths(reader);
        const size_t offset = reader.samples_offset();
        if (sites == std::numeric_limits<int>::max()) return false;
        ++sites;
        return scan(row+offset, row+size, visit) && sample == sums.size();
    }
};

inline bool finish(const std::vector<partial> &parts, const std::vector<bool> &included,
    std::vector<double> &sums, std::vector<int> &counts, unsigned int &sites)
{
    std::vector<double> merged_sums(included.size(), 0);
    std::vector<int> merged_counts(included.size(), 0);
    unsigned int merged_sites = 0;
    for (const partial &part : parts)
    {
        if (part.sites > std::numeric_limits<unsigned int>::max()-merged_sites) return false;
        merged_sites += part.sites;
        for (size_t sample=0; sample<included.size(); ++sample)
        {
            if (!included[sample]) continue;
            if (!depth_batch_merge_is_exact(merged_sums[sample], merged_counts[sample],
                part.sums[sample], part.counts[sample])) return false;
            merged_sums[sample] += static_cast<double>(part.sums[sample]);
            merged_counts[sample] += static_cast<int>(part.counts[sample]);
        }
    }
    sums.swap(merged_sums);
    counts.swap(merged_counts);
    sites = merged_sites;
    return true;
}
}
#endif
