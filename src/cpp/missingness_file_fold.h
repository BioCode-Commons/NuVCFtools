#ifndef NUVCF_MISSINGNESS_FILE_FOLD_H
#define NUVCF_MISSINGNESS_FILE_FOLD_H

#include "stats_record.h"

namespace missingness_file_fold
{
struct partial
{
    std::vector<unsigned int> called, missing;
    std::vector<int> codes;
    unsigned int sites, shared_sites;
    stats_site_fields site;

    explicit partial(unsigned int samples) : called(samples,0), missing(samples,0), sites(0), shared_sites(0) {}

    bool add_row(const char *bytes, size_t size, const parameters &params,
        const std::vector<bool> &included, bool all_samples_unfiltered)
    {
        // Individual missingness depends on GT and active DP/GQ filters.
        // The original path never needs allele names or their numbering.
        stats_filtered_counts totals;
        bool sparse = false;
        if (!probe_filtered_stats_record(bytes, size, params, included, site, totals,
            false, &codes, NULL, NULL, NULL, all_samples_unfiltered, &sparse)) return false;
        ++sites;
        if (sparse) {
            ++shared_sites;
            for (int sample : codes) ++missing[sample];
            return true;
        }
        for (size_t i=0; i<codes.size(); ++i)
        {
            // The shared parser marks filtered or excluded samples with -1.
            // A partial genotype is missing if and only if its first allele is missing.
            if (codes[i] < 0) continue;
            ++called[i];
            missing[i] += static_cast<unsigned int>(codes[i]);
        }
        return true;
    }
};
}
#endif
