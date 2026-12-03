#ifndef NUVCF_STATS_RECORD_H
#define NUVCF_STATS_RECORD_H

#include "entry.h"
#include "parameters.h"
#include "hwe_parallel.h"
#include "format_scan.h"
#include "biallelic_gt_scan.h"
#include "depth_scan.h"
#include "depth_parallel.h"
#include <cstring>
#include <cmath>
#include <cfloat>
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

// Single-digit GT fields address at most ten alleles. Keep their labels and
// counts local to a worker; neither storage grows with the number of records.
struct stats_counted_alleles
{
    static const unsigned int capacity = 10;
    unsigned int size = 0;
    std::string names[capacity];
    int counts[capacity] = {};
};

inline bool stats_site_probe(const char* row, size_t size, stats_site_fields& site,
    bool missingness_only = false, stats_counted_alleles* counted = NULL)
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
    // parser still converts it. Accept ordinary nonnegative decimals and bounded
    // scientific notation that cannot overflow or become subnormal in double.
    const char* q = fields[5], *end = fields[6]-1;
    if (!(end == q+1 && *q == '.')) {
        bool digit = false, point = false;
        for (; q < end; ++q) {
            if (*q >= '0' && *q <= '9') digit = true;
            else if (*q == '.' && !point) point = true;
            else if (digit && (*q == 'e' || *q == 'E') &&
                (missingness_only || (std::numeric_limits<double>::max_exponent10 >= 163 &&
                                     std::numeric_limits<double>::min_exponent10 <= -163))) {
                // These statistics ignore QUAL. With at most 64 characters and
                // a two-digit exponent, nonzero values stay within 1e-163..1e163.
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
    if (counted) {
        counted->size = 1;
        for (int& value : counted->counts) value = 0;
        if (!stats_sequence(fields[3], fields[4]-1, counted->names[0])) return false;
        const char* end = fields[5]-1;
        for (const char* allele = fields[4]; allele <= end; ) {
            if (counted->size == stats_counted_alleles::capacity) return false;
            const char* comma = static_cast<const char*>(std::memchr(allele, ',', end-allele));
            const char* allele_end = comma ? comma : end;
            std::string& name = counted->names[counted->size];
            if (allele_end == allele+1 && *allele == '*') name = "*";
            else if (!stats_sequence(allele, allele_end, name)) return false;
            // The original parser warns about repeated ALT entries, but permits
            // an ALT equal to REF. Preserve that distinction and allele order.
            for (unsigned int previous=1; previous<counted->size; ++previous)
                if (counted->names[previous] == name) return false;
            ++counted->size;
            if (!comma) break;
            allele = comma+1;
        }
    } else if (!missingness_only) {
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

inline bool stats_filtered_depth_values(const char* bytes, size_t size,
    unsigned int samples, const parameters& params, depth_raw_values& result)
{
    vcf_depth_scan::filtered_reader reader;
    if (!reader.reset(bytes, size, samples, params.min_genotype_quality,
        params.min_genotype_depth, params.max_genotype_depth)) return false;
    result.values.resize(samples);
    result.samples_offset = reader.samples_offset();
    for (unsigned int i=0; i<samples; ++i)
        if (!reader.next(result.values[i])) return false;
    return true;
}

inline bool stats_filtered_depth_probe(const char* bytes, size_t size,
    const parameters& params, const std::vector<bool>& included, stats_depth_totals& totals)
{
    if (included.size() > std::numeric_limits<unsigned int>::max()) return false;
    vcf_depth_scan::filtered_reader reader;
    if (!reader.reset(bytes, size, static_cast<unsigned int>(included.size()),
        params.min_genotype_quality, params.min_genotype_depth,
        params.max_genotype_depth)) return false;
    stats_depth_totals pending;
    for (size_t sample=0; sample<included.size(); ++sample) {
        int value;
        if (!reader.next(value)) return false;
        if (!included[sample] || value < 0) continue;
        if (value > 46340) return false;
        pending.sum += value;
        pending.sumsq += value*value;
        ++pending.count;
    }
    totals = pending;
    return true;
}

// The row and file paths share the exact legacy widths and evaluation order.
// Unsigned sums wrap normally; the probes decline unsafe signed DP squares.
inline bool format_stats_depth_record(const char* bytes, size_t size,
    const parameters& params, const std::vector<bool>& included,
    bool filtered, bool mean_output, std::ios_base::fmtflags flags,
    std::streamsize precision, const std::locale& locale, std::string& formatted)
{
    if (mean_output && FLT_EVAL_METHOD != 0) return false;
    stats_depth_totals totals;
    stats_site_fields site;
    const bool valid = filtered
        ? stats_filtered_depth_probe(bytes, size, params, included, totals)
        : stats_depth_probe(bytes, size, included, totals);
    if (!valid || !stats_site_probe(bytes, size, site, true)) return false;
    const unsigned int sum=totals.sum, sumsq=totals.sumsq, n=totals.count;
    std::ostringstream text;
    text.imbue(locale); text.flags(flags); text.precision(precision);
    text << site.chrom << '\t' << site.position << '\t';
    if (mean_output) {
        const double mean = double(sum)/n;
        const double var = ((double(sumsq)/n)-(mean*mean))*double(n)/double(n-1);
        text << mean << '\t' << var << '\n';
    } else text << sum << '\t' << sumsq << '\n';
    formatted = text.str();
    return formatted.size() <= 8192;
}

struct stats_filtered_counts
{
    unsigned int total=0, missing=0, filtered=0;
    int reference=0, alternate=0;
};

// The alternate allele dosage of a complete biallelic diploid call is 0, 1 or 2.
// A missing, filtered or excluded genotype contributes to neither Fst nor heterozygosity.
const unsigned char missing_diploid_dosage = biallelic_gt_scan::missing_dosage;

// A fully selected biallelic cohort needs only two local allele counters.
// No sample mask lookup or data-dependent count-array update is required.
inline bool count_unfiltered_biallelic_samples(const char* sample, const char* end,
    size_t samples, stats_filtered_counts& totals, stats_counted_alleles& alleles,
    std::vector<unsigned char>* dosages)
{
    static const biallelic_gt_scan::kernel scan = biallelic_gt_scan::select();
    biallelic_gt_scan::counts result;
    if (dosages) {
        static const biallelic_gt_scan::dosage_kernel scan_dosages = biallelic_gt_scan::select_dosages();
        dosages->resize(samples);
        if (!scan_dosages(sample, end, samples, result, dosages->data())) return false;
    } else if (!scan(sample, end, samples, result)) return false;
    const int called = result.called;
    alleles.counts[0] = totals.reference = called-result.alternate;
    alleles.counts[1] = totals.alternate = result.alternate;
    totals.total = static_cast<unsigned int>(2*samples)-result.phased_missing;
    totals.missing = totals.total-static_cast<unsigned int>(called);
    totals.filtered = 0;
    return true;
}

// Share the validated FORMAT scan while keeping allele-count arithmetic
// separate from missingness's special handling of phased missing copies.
inline bool probe_filtered_stats_record(const char* bytes, size_t size,
    const parameters& params, const std::vector<bool>& included,
    stats_site_fields& site, stats_filtered_counts& totals, bool count_alleles,
    std::vector<int>* individual_codes = NULL, stats_counted_alleles* counted = NULL,
    hwe_filtered_counts* hardy = NULL,
    std::vector<unsigned char>* genotype_codes = NULL, bool all_samples_selected = false,
    bool* sparse_missing_ids = NULL)
{
    if (sparse_missing_ids) *sparse_missing_ids = false;
    if ((counted && !count_alleles) ||
        (hardy && (!count_alleles || counted)) ||
        (genotype_codes && !count_alleles)) return false;
    if (!size || size > hwe_parallel::batch_bytes || included.empty() ||
        included.size() > std::numeric_limits<unsigned int>::max()/2) return false;
    if (count_alleles && included.size() >
        static_cast<size_t>(std::numeric_limits<int>::max()/2)) return false;
    if (!stats_site_probe(bytes, size, site, !count_alleles, counted)) return false;
    const unsigned int n_alleles = counted ? counted->size : 2;
    // Alternate dosage is defined only for biallelic calls. A caller can
    // request allele counts for all sites and dosages for biallelic sites.
    if (n_alleles != 2) genotype_codes = NULL;
    const char* end = bytes+size;
    const char* format = bytes;
    for (unsigned int field=0; field<8; ++field) {
        const char* tab = static_cast<const char*>(std::memchr(format, '\t', end-format));
        if (!tab) return false;
        format = tab+1;
    }
    const char* format_end = static_cast<const char*>(std::memchr(format, '\t', end-format));
    if (!format_end) return false;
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
            if (*index >= 0) return false; // Duplicate keys have legacy map semantics.
            *index = field;
        }
        if (!colon) break;
        token = colon+1;
    }
    if (gt_index < 0) return false;
    // A missing FORMAT key disables its filter; a missing sample value does not.
    const bool filter_gq = params.min_genotype_quality > 0 && gq_index >= 0;
    const bool filter_dp = (params.min_genotype_depth > 0 ||
        params.max_genotype_depth != std::numeric_limits<int>::max()) && dp_index >= 0;
    int last_field = gt_index;
    if (filter_gq && gq_index > last_field) last_field = gq_index;
    if (filter_dp && dp_index > last_field) last_field = dp_index;
    const bool first_gt_only = gt_index == 0 && !filter_gq && !filter_dp;
    if (all_samples_selected && first_gt_only && counted && !genotype_codes &&
        !individual_codes && !hardy && !included.empty() &&
        static_cast<size_t>(end-format_end)/included.size() >= 8) {
        static const biallelic_gt_scan::allele_kernel scan = biallelic_gt_scan::select_alleles();
        if (scan) {
            biallelic_gt_scan::counts result;
            if (!scan(format_end+1, end, included.size(), result, counted->counts, n_alleles)) return false;
            int reference = result.called;
            for (unsigned i=1; i<n_alleles; ++i) reference -= counted->counts[i];
            counted->counts[0] = totals.reference = reference;
            totals.alternate = counted->counts[1];
            totals.total = static_cast<unsigned>(2*included.size())-result.phased_missing;
            totals.missing = totals.total-static_cast<unsigned>(result.called);
            totals.filtered = 0;
            return true;
        }
    }

    if (all_samples_selected && first_gt_only && counted && n_alleles == 2 &&
        !individual_codes && !hardy)
        return count_unfiltered_biallelic_samples(format_end+1, end, included.size(), totals, *counted, genotype_codes);

    if (all_samples_selected && first_gt_only && !counted && !genotype_codes &&
        included.size() <= static_cast<size_t>(std::numeric_limits<int>::max()/2) &&
        ((!count_alleles && !hardy) || (hardy && !individual_codes))) {
        biallelic_gt_scan::counts calls;
        if (hardy) {
            static const auto scan = biallelic_gt_scan::select_genotypes();
            biallelic_gt_scan::genotype_counts g;
            if (scan && scan(format_end+1, end, included.size(), calls, g)) {
                totals.total = static_cast<unsigned>(2*included.size())-calls.phased_missing;
                totals.missing = totals.total-static_cast<unsigned>(calls.called);
                totals.filtered = 0;
                totals.reference = calls.called-calls.alternate;
                totals.alternate = calls.alternate;
                *hardy = {totals.reference, totals.alternate, g.hom_reference, g.heterozygous, g.hom_alternate};
                return true;
            }
        } else {
            if (individual_codes && sparse_missing_ids) {
                static const auto sparse = biallelic_gt_scan::select_missing();
                if (sparse && sparse(format_end+1,end,included.size(),calls,*individual_codes)) {
                    totals.total = static_cast<unsigned>(2*included.size())-calls.phased_missing;
                    totals.missing = totals.total-static_cast<unsigned>(calls.called);
                    totals.filtered = 0;
                    *sparse_missing_ids = true;
                    return true;
                }
                calls = biallelic_gt_scan::counts();
            }
            static const auto scan = biallelic_gt_scan::select();
            if (scan(format_end+1, end, included.size(), calls) &&
                (!individual_codes || static_cast<unsigned>(calls.called) == 2*included.size())) {
                totals.total = static_cast<unsigned>(2*included.size())-calls.phased_missing;
                totals.missing = totals.total-static_cast<unsigned>(calls.called);
                totals.filtered = 0;
                if (individual_codes) individual_codes->assign(included.size(), 0);
                return true;
            }
        }
        // Other allele indices, partial calls needing sample identities, or
        // unavailable SIMD kernels retain the per-sample parser below.
    }

#if defined(__SSE2__)
    // A certified hom-reference prefix has only one possible allele count.
    const bool only_alleles = all_samples_selected && counted && !hardy && !individual_codes && !genotype_codes;
    const bool direct_quality_depth = filter_dp && filter_gq && gt_index == 0 &&
        (dp_index == 2 || dp_index == 3) && gq_index == dp_index+1;
#endif

    unsigned passing_homref = 0;
    unsigned int total=0, missing=0, filtered=0;
    int reference=0, alternate=0;
    hwe_filtered_counts pending_hwe = {0, 0, 0, 0, 0};
    if (individual_codes) individual_codes->assign(included.size(), -1);
    if (genotype_codes) genotype_codes->assign(included.size(), missing_diploid_dosage);
    const char* sample = format_end+1;
    for (size_t i=0; i<included.size(); ++i) {
        const char* gt = NULL;
        int quality=-1, depth=-1;
        const char* tab = NULL;
#if defined(__SSE2__)
        vcf_format_scan::sample_gt_dp_gq_spans spans;
        const bool homref = direct_quality_depth &&
            vcf_format_scan::homref_depth_quality(sample, end, dp_index, depth, quality, tab);
        const bool direct = !homref && direct_quality_depth &&
            (dp_index == 2
                ? vcf_format_scan::sample_gt_dp_gq_prefix<2>(sample, end, spans)
                : vcf_format_scan::sample_gt_dp_gq_prefix<3>(sample, end, spans));
        if (homref && only_alleles) {
            if ((i+1 < included.size()) != (tab != NULL)) return false;
            if (quality < params.min_genotype_quality ||
                depth < params.min_genotype_depth || depth > params.max_genotype_depth) ++filtered;
            else ++passing_homref;
            sample = tab ? tab+1 : end;
            continue;
        }
        if (homref) {
            gt = sample;
        } else if (direct) {
            // Validate GT before DP/GQ, exactly as the generic field order.
            if (spans.gt_end-sample != 3 ||
                (sample[1]!='/' && sample[1]!='|') ||
                (sample[0]!='.' && (sample[0]<'0' || sample[0]>'9')) ||
                (sample[2]!='.' && (sample[2]<'0' || sample[2]>'9'))) return false;
            gt = sample;
            if (!vcf_format_scan::integer(spans.dp_begin, spans.dp_end, depth) ||
                !vcf_format_scan::integer(spans.gq_begin, spans.gq_end, quality)) return false;
            tab = spans.tab;
        } else
#endif
        // Active DP/GQ prefix matches above do not enter this branch.
        // Other GT lengths and incomplete prefixes retain the generic reader.
        if (first_gt_only && end-sample >= 4 && (sample[3]==':' || sample[3]=='\t')) {
            if ((sample[1]!='/' && sample[1]!='|') ||
                (sample[0]!='.' && (sample[0]<'0' || sample[0]>'9')) ||
                (sample[2]!='.' && (sample[2]<'0' || sample[2]>'9'))) return false;
            gt = sample;
            tab = sample[3]=='\t' ? sample+3 :
                static_cast<const char*>(std::memchr(sample+4, '\t', end-(sample+4)));
        } else
        {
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
                        (token[2]!='.' && (token[2]<'0' || token[2]>'9'))) return false;
                    gt = token;
                } else if (filter_gq && field == gq_index) {
                    if (!vcf_format_scan::integer(token, token_end, quality)) return false;
                } else if (filter_dp && field == dp_index) {
                    if (!vcf_format_scan::integer(token, token_end, depth)) return false;
                }
                token = token_end;
                if (!has_colon) break;
                ++token;
            }
            tab = delimiters.sample_tab(token);
        }
        if ((i+1 < included.size()) != (tab != NULL)) return false;
        if (!gt) return false;
        if (count_alleles &&
            ((gt[0]!='.' && static_cast<unsigned int>(gt[0]-'0') >= n_alleles) ||
             (gt[2]!='.' && static_cast<unsigned int>(gt[2]-'0') >= n_alleles))) return false;
        // set_indv_GQUALITY clamps every present value above99.
        if (quality > 99) quality = 99;
        if (all_samples_selected || included[i]) {
            if ((filter_gq && quality < params.min_genotype_quality) ||
                (filter_dp && (depth < params.min_genotype_depth || depth > params.max_genotype_depth))) {
                ++filtered;
            } else {
                // Individual missingness uses the first allele only.
                // Negative codes are excluded by the integer batch reducer.
                if (individual_codes) (*individual_codes)[i] = gt[0]=='.' ? 1 : 0;
                // Both population counts and individual heterozygosity use complete calls.
                if (genotype_codes && gt[0]!='.' && gt[2]!='.')
                    (*genotype_codes)[i] = (gt[0]-'0') + (gt[2]-'0');
                // Allele counts ignore missing copies independently of phase.
                if (counted) {
                    if (gt[0]!='.') ++counted->counts[gt[0]-'0'];
                    if (gt[2]!='.') ++counted->counts[gt[2]-'0'];
                } else if (count_alleles) {
                    reference += (gt[0]=='0') + (gt[2]=='0');
                    alternate += (gt[0]=='1') + (gt[2]=='1');
                }
                if (hardy) {
                    // Partial calls contribute to allele frequency, but only
                    // complete calls contribute to observed genotype counts.
                    pending_hwe.hom_reference += (gt[0]=='0') & (gt[2]=='0');
                    pending_hwe.hom_alternate += (gt[0]=='1') & (gt[2]=='1');
                    pending_hwe.heterozygous +=
                        (gt[0]!='.') & (gt[2]!='.') & (gt[0]!=gt[2]);
                }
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
    if (passing_homref) {
        counted->counts[0] += static_cast<int>(2*passing_homref);
        total += 2*passing_homref;
    }
    if (counted) { reference=counted->counts[0]; alternate=counted->counts[1]; }
    totals.total=total; totals.missing=missing; totals.filtered=filtered;
    totals.reference=reference; totals.alternate=alternate;
    if (hardy) {
        pending_hwe.reference = reference;
        pending_hwe.alternate = alternate;
        *hardy = pending_hwe;
    }
    return true;
}

inline void format_filtered_missingness_record(const char* bytes, size_t size,
    const parameters& params, const std::vector<bool>& included, hwe_record_result& record,
    std::ios_base::fmtflags flags, std::streamsize precision, const std::locale& locale,
    bool all_samples_selected = false)
{
    record.output_valid = false;
    stats_site_fields site;
    stats_filtered_counts counts;
    if (!probe_filtered_stats_record(bytes, size, params, included, site, counts, false,
        NULL, NULL, NULL, NULL, all_samples_selected)) return;
    const unsigned int total=counts.total, missing=counts.missing, filtered=counts.filtered;
    std::ostringstream text;
    text.imbue(locale); text.flags(flags); text.precision(precision);
    text << site.chrom << '\t' << site.position << '\t' << total << '\t'
         << filtered << '\t' << missing << '\t' << double(missing)/double(total) << '\n';
    record.output_text = text.str();
    record.output_valid = true;
}

inline const char* hwe_output_header()
{
    return "CHR\tPOS\tOBS(HOM1/HET/HOM2)\tE(HOM1/HET/HOM2)\tChiSq_HWE\tP_HWE\tP_HET_DEFICIT\tP_HET_EXCESS";
}

enum class stats_output_kind { frequency, counts, site_pi, site_missing, individual_missing, site_depth, site_mean_depth, hardy, projection };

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

// Scanned aggregates are only for complete formatted output. Never expose
// them as raw genotype counts to an entry's general decoder or fallback.
inline void format_filtered_count_record(const char* bytes, size_t size,
    const parameters& params, const std::vector<bool>& included, hwe_record_result& record,
    stats_output_kind kind, bool suppress_alleles, std::ios_base::fmtflags flags,
    std::streamsize precision, const std::locale& locale, bool all_samples_selected = false)
{
    record.output_valid = false;
    // Preserve genuine raw counts previously established by the input probe.
    if (kind != stats_output_kind::frequency && kind != stats_output_kind::counts &&
        kind != stats_output_kind::site_pi) return;
#ifndef __GLIBCXX__
    // The ordered frequency publisher relies on libstdc++ insertion boundaries.
    if (kind == stats_output_kind::frequency || kind == stats_output_kind::counts) return;
#endif
    stats_site_fields site;
    stats_filtered_counts totals;
    stats_counted_alleles alleles;
    if (!probe_filtered_stats_record(bytes, size, params, included, site, totals,
        true, NULL, &alleles, NULL, NULL, all_samples_selected)) return;
    unsigned int total = 0;
    for (unsigned int allele=0; allele<alleles.size; ++allele)
        total += alleles.counts[allele];
    if (kind == stats_output_kind::site_pi && total > 46340) return;

    std::ostringstream text;
    text.imbue(locale); text.flags(flags); text.precision(precision);
    text << site.chrom << '\t' << site.position << '\t';
    if (kind == stats_output_kind::site_pi) {
        // Preserve the original per-allele order and integer operations.
        int mismatches = 0;
        for (unsigned int allele=0; allele<alleles.size; ++allele) {
            int other = total-alleles.counts[allele];
            mismatches += alleles.counts[allele]*other;
        }
        int pairs = total*(total-1);
        double pi = mismatches/static_cast<double>(pairs);
        text << pi << '\n';
    } else {
        text << alleles.size << '\t' << total;
        for (unsigned int allele=0; allele<alleles.size; ++allele) {
            text << '\t';
            if (!suppress_alleles) text << alleles.names[allele] << ':';
            if (kind == stats_output_kind::counts) text << alleles.counts[allele];
            else text << alleles.counts[allele]/static_cast<double>(total);
        }
        text << '\n';
    }
    record.output_text = text.str();
    if (record.output_text.size() > 8192) return;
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
    bool restore_all_genotypes, restore_basic_only;
    const char* data = NULL;
    size_t size = 0;
    std::vector<char> saved;
public:
    explicit stats_pending_entry(entry* value, const parameters* filters = NULL,
        bool all_genotypes = false, bool basic_only = false)
        : e(value), genotype_filters(filters), restore_all_genotypes(all_genotypes),
          restore_basic_only(basic_only) {}
    void remember(const char* bytes, size_t length, const hwe_record_result& record) {
        remember(bytes, length, record.last_in_batch);
    }
    void remember(const char* bytes, size_t length, bool last_in_batch) {
        size = length;
        if (last_in_batch) {
            saved.assign(bytes, bytes+length);
            data = saved.data();
        } else data = bytes;
    }
    // Preserve a predecessor before its immutable batch slot is released.
    void own() {
        if (data && data != saved.data()) {
            saved.assign(data, data+size);
            data = saved.data();
        }
    }
    void clear() { data = NULL; }
    void restore() {
        if (!data) return;
        own();
        e->reset(saved);
        if (genotype_filters) {
            // Only the proven genotype-filter-only path uses this restoration.
            // Reproduce its original parsed state before a short/odd next row.
            e->apply_filters(*genotype_filters);
            if (restore_basic_only) e->parse_basic_entry(true);
            else if (restore_all_genotypes) {
                e->parse_basic_entry(true);
                e->parse_genotype_entries(true);
            } else e->parse_kept_genotype_entries(true);
        } else {
            e->parse_basic_entry(true);
            e->parse_genotype_entries(true);
        }
        data = NULL;
    }
};
#endif
