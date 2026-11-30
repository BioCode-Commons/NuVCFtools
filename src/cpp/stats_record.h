#ifndef NUVCF_STATS_RECORD_H
#define NUVCF_STATS_RECORD_H

#include "entry.h"
#include "parameters.h"
#include "hwe_parallel.h"
#include "format_scan.h"
#include "depth_scan.h"
#include <cstring>
#include <cmath>
#include <limits>
#include <sstream>

// Every filter below must be inactive before bypassing entry::apply_filters.
// Filtered and unusual records continue through the original ordered decoder.
inline bool unfiltered_stats_records(const parameters& p)
{
    return !p.keep_only_indels && !p.remove_indels &&
        p.snps_to_keep.empty() && p.snps_to_keep_file.empty() && p.snps_to_exclude_file.empty() &&
        p.site_filter_flags_to_exclude.empty() && p.site_filter_flags_to_keep.empty() &&
        !p.remove_all_filtered_sites && p.chrs_to_keep.empty() && p.chrs_to_exclude.empty() &&
        p.positions_file.empty() && p.exclude_positions_file.empty() &&
        p.positions_overlap_file.empty() && p.exclude_positions_overlap_file.empty() &&
        p.BED_file.empty() && p.min_alleles <= 0 && p.max_alleles == std::numeric_limits<int>::max() &&
        p.site_INFO_flags_to_remove.empty() && p.site_INFO_flags_to_keep.empty() &&
        p.min_quality < 0 && p.min_mean_depth <= 0 &&
        p.max_mean_depth == std::numeric_limits<double>::max() && p.mask_file.empty() &&
        !p.phased_only && p.min_genotype_quality <= 0 && p.min_genotype_depth <= 0 &&
        p.max_genotype_depth == std::numeric_limits<int>::max() &&
        p.geno_filter_flags_to_exclude.empty() && !p.remove_all_filtered_genotypes &&
        p.min_maf <= 0 && p.max_maf >= 1 && p.min_site_call_rate <= 0 &&
        p.min_non_ref_af <= 0 && p.max_non_ref_af >= 1 &&
        p.min_non_ref_af_any <= 0 && p.max_non_ref_af_any >= 1 &&
        p.min_mac <= 0 && p.max_mac == std::numeric_limits<int>::max() &&
        p.min_non_ref_ac <= 0 && p.max_non_ref_ac == std::numeric_limits<int>::max() &&
        p.min_non_ref_ac_any <= 0 && p.max_non_ref_ac_any == std::numeric_limits<int>::max() &&
        p.max_missing_call_count == std::numeric_limits<int>::max() &&
        p.min_HWE_pvalue <= 0 && p.min_interSNP_distance < 1 && !p.derived;
}

struct stats_site_fields
{
    std::string chrom, reference, alternate;
    int position;
};

inline bool stats_sequence(const char* begin, const char* end, std::string& text)
{
    if (begin == end) return false;
    text.assign(begin, end);
    for (char& c : text) {
        if (c >= 'a' && c <= 'z') c = c - 'a' + 'A';
        if (c != 'A' && c != 'C' && c != 'G' && c != 'T' && c != 'N') return false;
    }
    return true;
}

inline bool stats_site_probe(const char* row, size_t size, stats_site_fields& site,
    bool missingness_only = false)
{
    const char* fields[9];
    fields[0] = row;
    for (unsigned i = 0; i < 8; ++i) {
        const char* tab = static_cast<const char*>(std::memchr(fields[i], '\t', row+size-fields[i]));
        if (!tab || tab == fields[i]) return false;
        fields[i+1] = tab+1;
    }
    // Bound retained output strings in every fixed queue slot. Unusually long
    // allele/chromosome names use the serial path without changing their output.
    if ((fields[1]-fields[0]) + (fields[4]-fields[3]) + (fields[5]-fields[4]) > 4096) return false;
    for (const char* p = fields[0]; p < fields[1]-1; ++p)
        if (static_cast<unsigned char>(*p) <= 32 || static_cast<unsigned char>(*p) >= 127) return false;
    int position = 0;
    for (const char* p = fields[1]; p < fields[2]-1; ++p) {
        const unsigned digit = static_cast<unsigned char>(*p)-'0';
        if (digit > 9 || position > (std::numeric_limits<int>::max()-static_cast<int>(digit))/10)
            return false;
        position = position*10+digit;
    }
    // QUAL is not used by these unfiltered statistics, but the legacy basic
    // parser still converts it. Accept only ordinary nonnegative decimal text.
    const char* q = fields[5], *end = fields[6]-1;
    if (!(end == q+1 && *q == '.')) {
        bool digit = false, point = false;
        for (; q < end; ++q) {
            if (*q >= '0' && *q <= '9') digit = true;
            else if (*q == '.' && !point) point = true;
            else if (missingness_only && digit && (*q == 'e' || *q == 'E')) {
                // This statistic ignores QUAL. Permit common finite scientific
                // notation without weakening the proof used by other tools.
                ++q;
                if (q < end && (*q == '+' || *q == '-')) ++q;
                if (end-fields[5] > 64 || end-q < 1 || end-q > 2) return false;
                for (; q < end; ++q)
                    if (*q < '0' || *q > '9') return false;
                break;
            }
            else return false;
        }
        if (!digit) return false;
    }
    if (!missingness_only) {
        if (!stats_sequence(fields[3], fields[4]-1, site.reference) ||
            !stats_sequence(fields[4], fields[5]-1, site.alternate)) return false;
    } else {
        // Missingness never reads allele values when site filters are inactive.
        // Keep non-ASCII/control text in the original parser, but permit ordinary
        // multiallelic and symbolic records without constructing allele strings.
        for (unsigned int field=3; field<=4; ++field)
            for (const char* p=fields[field]; p<fields[field+1]-1; ++p)
                if (static_cast<unsigned char>(*p)<=32 || static_cast<unsigned char>(*p)>=127)
                    return false;
    }
    site.chrom.assign(fields[0], fields[1]-1);
    site.position = position;
    return true;
}


struct stats_depth_totals
{
    unsigned int sum, sumsq, count;
    stats_depth_totals() : sum(0), sumsq(0), count(0) {}
};

// Decode directly into one site's sufficient statistics. No per-sample DP
// vector is needed. Totals are published only after the entire row is valid.
inline bool stats_depth_probe(const char* bytes, size_t size,
    const std::vector<bool>& included, stats_depth_totals& totals)
{
    if (included.size() > std::numeric_limits<unsigned int>::max()) return false;
    vcf_depth_scan::reader reader;
    if (!reader.reset(bytes, size, static_cast<unsigned int>(included.size()))) return false;
    stats_depth_totals pending;
    for (size_t sample=0; sample<included.size(); ++sample) {
        int value;
        if (!reader.next(value)) return false;
        if (!included[sample] || value < 0) continue;
        // The original product is signed int, then added to unsigned int.
        // Preserve those widths and send unsafe products to the legacy path.
        if (value > 46340) return false;
        pending.sum += value;
        pending.sumsq += value*value;
        ++pending.count;
    }
    totals = pending;
    return true;
}

// The first filtered fast path supports only genotype quality/depth filters.
// All site filters retain the original decoder and its ordered state changes.
inline bool quality_depth_filters_only(const parameters& p)
{
    if (!std::isfinite(p.min_genotype_quality)) return false;
    if (p.min_genotype_quality <= 0 && p.min_genotype_depth <= 0 &&
        p.max_genotype_depth == std::numeric_limits<int>::max()) return false;
    parameters without_genotype_filters(p);
    without_genotype_filters.min_genotype_quality = -1;
    without_genotype_filters.min_genotype_depth = -1;
    without_genotype_filters.max_genotype_depth = std::numeric_limits<int>::max();
    return unfiltered_stats_records(without_genotype_filters);
}

inline void format_filtered_missingness_record(const char* bytes, size_t size,
    const parameters& params, const std::vector<bool>& included, hwe_record_result& record,
    std::ios_base::fmtflags flags, std::streamsize precision, const std::locale& locale)
{
    record.output_valid = false;
    if (!size || size > hwe_parallel::batch_bytes || included.empty() ||
        included.size() > std::numeric_limits<unsigned int>::max()/2) return;
    stats_site_fields site;
    if (!stats_site_probe(bytes, size, site, true)) return;

    const char* end = bytes+size;
    const char* format = bytes;
    for (unsigned int field=0; field<8; ++field) {
        const char* tab = static_cast<const char*>(std::memchr(format, '\t', end-format));
        if (!tab) return;
        format = tab+1;
    }
    const char* format_end = static_cast<const char*>(std::memchr(format, '\t', end-format));
    if (!format_end) return;
    int gt_index=-1, gq_index=-1, dp_index=-1, field=0;
    for (const char* token=format; token<=format_end; ++field) {
        const char* colon = static_cast<const char*>(std::memchr(token, ':', format_end-token));
        const char* token_end = colon ? colon : format_end;
        int* index = NULL;
        if (token_end-token == 2) {
            if (token[0]=='G' && token[1]=='T') index=&gt_index;
            else if (token[0]=='G' && token[1]=='Q') index=&gq_index;
            else if (token[0]=='D' && token[1]=='P') index=&dp_index;
        }
        if (index) {
            if (*index >= 0) return; // Duplicate keys have legacy map semantics.
            *index = field;
        }
        if (!colon) break;
        token = colon+1;
    }
    if (gt_index < 0) return;
    // A missing FORMAT key disables its filter; a missing sample value does not.
    const bool filter_gq = params.min_genotype_quality > 0 && gq_index >= 0;
    const bool filter_dp = (params.min_genotype_depth > 0 ||
        params.max_genotype_depth != std::numeric_limits<int>::max()) && dp_index >= 0;
    int last_field = gt_index;
    if (filter_gq && gq_index > last_field) last_field = gq_index;
    if (filter_dp && dp_index > last_field) last_field = dp_index;

    unsigned int total=0, missing=0, filtered=0;
    const char* sample = format_end+1;
    for (size_t i=0; i<included.size(); ++i) {
        const char* gt = NULL;
        int quality=-1, depth=-1;
        const char* token = sample;
        vcf_format_scan::sample_prefix delimiters(sample, end);
        field = 0;
        // Scan the required FORMAT prefix only once. The unused tail (often
        // long PL values) is skipped with memchr after the last needed field.
        for (; token<=end && field<=last_field; ++field) {
            const char* token_end = delimiters.field_end(token);
            const bool has_colon = token_end < end && *token_end == ':';
            if (field == gt_index) {
                if (token_end-token != 3 ||
                    (token[1]!='/' && token[1]!='|') ||
                    (token[0]!='.' && (token[0]<'0' || token[0]>'9')) ||
                    (token[2]!='.' && (token[2]<'0' || token[2]>'9'))) return;
                gt = token;
            } else if (filter_gq && field == gq_index) {
                if (!vcf_format_scan::integer(token, token_end, quality)) return;
            } else if (filter_dp && field == dp_index) {
                if (!vcf_format_scan::integer(token, token_end, depth)) return;
            }
            token = token_end;
            if (!has_colon) break;
            ++token;
        }
        const char* tab = delimiters.sample_tab(token);
        if ((i+1 < included.size()) != (tab != NULL)) return;
        if (!gt) return;
        // set_indv_GQUALITY clamps every present value above99.
        if (quality > 99) quality = 99;
        if (included[i]) {
            if ((filter_gq && quality < params.min_genotype_quality) ||
                (filter_dp && (depth < params.min_genotype_depth || depth > params.max_genotype_depth))) {
                ++filtered;
            } else {
                total += 2;
                missing += (gt[0]=='.') + (gt[2]=='.');
                // Preserve the legacy phased-missing interpretation. Haploid
                // and negative-allele tokens never enter this fast path.
                if (gt[1]=='|' && gt[2]=='.') {
                    --total;
                    --missing;
                }
            }
        }
        sample = tab ? tab+1 : end;
    }
    std::ostringstream text;
    text.imbue(locale); text.flags(flags); text.precision(precision);
    text << site.chrom << '\t' << site.position << '\t' << total << '\t'
         << filtered << '\t' << missing << '\t' << double(missing)/double(total) << '\n';
    record.output_text = text.str();
    record.output_valid = true;
}

enum class stats_output_kind { frequency, counts, site_pi, site_missing, individual_missing };

inline void format_stats_record(const char* bytes, size_t size, hwe_record_result& record,
    stats_output_kind kind, bool suppress_alleles, std::ios_base::fmtflags flags,
    std::streamsize precision, const std::locale& locale)
{
    if (!record.counts_valid) return;
#ifndef __GLIBCXX__
    // Unflushed frequency output needs the original numeric insertion boundaries.
    // libstdc++ writes each numeric token with sputn, as the publisher below does.
    // Other stream libraries retain the original numeric insertion path.
    if (kind == stats_output_kind::frequency || kind == stats_output_kind::counts) return;
#endif
    stats_site_fields site;
    if (!stats_site_probe(bytes, size, site)) return;
    const int reference = record.counts.reference, alternate = record.counts.alternate;
    const unsigned int total = reference+alternate;
    if (kind == stats_output_kind::site_pi && total > 46340) return;
    if ((kind == stats_output_kind::site_missing || kind == stats_output_kind::individual_missing) &&
        total != 2*record.counts.samples) return;
    if (kind == stats_output_kind::individual_missing) {
        record.output_valid = true;
        return;
    }
    std::ostringstream text;
    text.imbue(locale); text.flags(flags); text.precision(precision);
    text << site.chrom << '\t' << site.position << '\t';
    if (kind == stats_output_kind::site_pi) {
        // Match the original integer operations and floating division exactly.
        int mismatches = 0;
        int other = total-reference;
        mismatches += reference*other;
        other = total-alternate;
        mismatches += alternate*other;
        int pairs = total*(total-1);
        double pi = mismatches/static_cast<double>(pairs);
        text << pi << '\n';
    } else if (kind == stats_output_kind::site_missing) {
        text << total << "\t0\t0\t" << 0.0/static_cast<double>(total) << '\n';
    } else {
        text << 2 << '\t' << total << '\t';
        if (!suppress_alleles) text << site.reference << ':';
        if (kind == stats_output_kind::counts) text << reference;
        else text << reference/static_cast<double>(total);
        text << '\t';
        if (!suppress_alleles) text << site.alternate << ':';
        if (kind == stats_output_kind::counts) text << alternate;
        else text << alternate/static_cast<double>(total);
        text << '\n';
    }
    record.output_text = text.str();
    record.output_valid = true;
}

// Preserve the original insertion boundaries for unflushed frequency output.
// A later fatal record exits without destroying its file stream, so combining
// writes can change the prefix that has already reached the file.
inline void publish_frequency_record(std::ostream& out, const std::string& text)
{
    size_t start = 0;
    unsigned int fields = 0;
    for (size_t i = 0; i < text.size(); ++i) {
        const char c = text[i];
        if (c != '\t' && c != '\n' && !(c == ':' && fields >= 4)) continue;
        if (i != start) out.write(text.data()+start, i-start);
        out.write(text.data()+i, 1);
        if (c == '\t') ++fields;
        start = i+1;
    }
}

// Borrow rows while their immutable batch is alive. Only its final fast row
// needs an owned copy. Before a serial fallback, restore precisely the legacy
// entry state that a truncated row may inherit from its predecessor.
class stats_pending_entry
{
    entry* e;
    const parameters* genotype_filters;
    const char* data = NULL;
    size_t size = 0;
    std::vector<char> saved;
public:
    explicit stats_pending_entry(entry* value, const parameters* filters = NULL)
        : e(value), genotype_filters(filters) {}
    void remember(const char* bytes, size_t length, const hwe_record_result& record) {
        size = length;
        if (record.last_in_batch) {
            saved.assign(bytes, bytes+length);
            data = saved.data();
        } else data = bytes;
    }
    void restore() {
        if (!data) return;
        if (data != saved.data()) saved.assign(data, data+size);
        e->reset(saved);
        if (genotype_filters) {
            // Only the proven genotype-filter-only path uses this restoration.
            // Reproduce its original parsed state before a short/odd next row.
            e->apply_filters(*genotype_filters);
            e->parse_kept_genotype_entries(true);
        } else {
            e->parse_basic_entry(true);
            e->parse_genotype_entries(true);
        }
        data = NULL;
    }
};
#endif
