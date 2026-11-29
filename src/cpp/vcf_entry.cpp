/*
 * vcf_entry.cpp
 *
 *  Created on: Aug 19, 2009
 *      Author: Adam Auton
 *      ($Revision: 230 $)
 */

#include "vcf_entry.h"
#include "depth_parallel.h"
#include <climits>
#include "hwe_parallel.h"

namespace
{
struct raw_diploid_count_result
{
	int reference, alternate;
	unsigned int hom_reference, heterozygous, hom_alternate;
	int unsupported;
};

#if defined(__GNUC__) && !defined(__clang__) && __GNUC__ >= 8
#define NUVCFTOOLS_RAW_COUNT_OPT 1
#endif
#if defined(NUVCFTOOLS_RAW_COUNT_OPT) && (defined(__i386__) || defined(__x86_64__))
#define NUVCFTOOLS_RAW_COUNT_X86 1
#endif

#if defined(NUVCFTOOLS_RAW_COUNT_OPT)
__attribute__((always_inline))
#endif
inline raw_diploid_count_result count_raw_diploid_loop(const char *samples, unsigned int n)
{
	raw_diploid_count_result result = {0, 0, 0, 0, 0, 0};
	for (unsigned int i=0; i<n; ++i)
	{
		const size_t offset = static_cast<size_t>(i)*4;
		const char first = samples[offset], second = samples[offset+2];
		result.reference += (first == '0') + (second == '0');
		result.alternate += (first == '1') + (second == '1');
		result.hom_reference += (first == '0') & (second == '0');
		result.hom_alternate += (first == '1') & (second == '1');
		result.heterozygous += (first != '.') & (second != '.') & (first != second);
		result.unsupported |= (first != '0') & (first != '1') & (first != '.');
		result.unsupported |= (second != '0') & (second != '1') & (second != '.');
	}
	return result;
}

#if defined(NUVCFTOOLS_RAW_COUNT_OPT)
__attribute__((optimize("no-tree-vectorize", "no-tree-slp-vectorize")))
#endif
raw_diploid_count_result count_raw_diploid_scalar(const char *samples, unsigned int n)
{
	return count_raw_diploid_loop(samples, n);
}

#if defined(NUVCFTOOLS_RAW_COUNT_X86)
// Local integer kernels only; GCC>=8 feature checks include OS vector state.
__attribute__((target("sse2"), optimize("O3")))
raw_diploid_count_result count_raw_diploid_sse2(const char *samples, unsigned int n)
{
	return count_raw_diploid_loop(samples, n);
}
__attribute__((target("avx2"), optimize("O3")))
raw_diploid_count_result count_raw_diploid_avx2(const char *samples, unsigned int n)
{
	return count_raw_diploid_loop(samples, n);
}
#endif

typedef raw_diploid_count_result (*raw_diploid_count_kernel)(const char *, unsigned int);

raw_diploid_count_kernel select_raw_diploid_count_kernel()
{
#if defined(NUVCFTOOLS_RAW_COUNT_X86)
	__builtin_cpu_init();
	if (__builtin_cpu_supports("avx2")) return count_raw_diploid_avx2;
	if (__builtin_cpu_supports("sse2")) return count_raw_diploid_sse2;
#endif
	return count_raw_diploid_scalar;
}

// These predicates inspect only bytes inside the already checked row width.
// Bitwise boolean operations let the compiler vectorize the pure checks.
inline bool valid_raw_GT_allele(unsigned char value)
{
	return (value == '.') | ((value >= '0') & (value <= '9'));
}

inline bool valid_raw_GT_sample(const char *sample)
{
	return valid_raw_GT_allele(sample[0]) &
		((sample[1] == '/') | (sample[1] == '|')) &
		valid_raw_GT_allele(sample[2]);
}

#if defined(NUVCFTOOLS_RAW_COUNT_OPT)
__attribute__((always_inline))
#endif
inline bool validate_raw_diploid_loop(const char *samples, unsigned int complete_samples)
{
	unsigned int invalid = 0;
	for (unsigned int i=0; i<complete_samples; ++i)
	{
		const size_t offset = static_cast<size_t>(i)*4;
		invalid |= !valid_raw_GT_sample(samples+offset) | (samples[offset+3] != '\t');
	}
	return invalid == 0;
}


#if defined(NUVCFTOOLS_RAW_COUNT_X86)
__attribute__((target("sse2"), optimize("O3")))
bool validate_raw_diploid_sse2(const char *samples, unsigned int complete_samples)
{
	return validate_raw_diploid_loop(samples, complete_samples);
}
__attribute__((target("avx2"), optimize("O3")))
bool validate_raw_diploid_avx2(const char *samples, unsigned int complete_samples)
{
	return validate_raw_diploid_loop(samples, complete_samples);
}
#endif

typedef bool (*raw_diploid_validation_kernel)(const char *, unsigned int);

raw_diploid_validation_kernel select_raw_diploid_validation_kernel()
{
#if defined(NUVCFTOOLS_RAW_COUNT_X86)
	__builtin_cpu_init();
	if (__builtin_cpu_supports("avx2")) return validate_raw_diploid_avx2;
	if (__builtin_cpu_supports("sse2")) return validate_raw_diploid_sse2;
#endif
	// No SIMD kernel: keep the original scalar loop in the caller.
	return NULL;
}
}


vcf_entry::vcf_entry(header &meta_data, vector<bool> &include_individual)
{
	N_indv = meta_data.N_indv;
	include_indv = include_individual;
	include_genotype = vector<bool>(N_indv, true);
	line_empty = true;
	basic_parsed = false; fully_parsed = false;
	parsed_ALT = false; parsed_FILTER = false;
	parsed_INFO = false; parsed_FORMAT = false;
	FORMAT_schema_valid = false;
	CHROM = ""; POS = -1; REF = ""; QUAL = -1;
	passed_filters = true; parsed_FORMAT_binary = false;
	N_INFO_removed = 0; N_FORMAT_removed = 0;
	GT_flags_written = false;
	parsed_GT = vector<bool>(N_indv, false); parsed_GQ = vector<bool>(N_indv, false);
	parsed_DP = vector<bool>(N_indv, false); parsed_FT = vector<bool>(N_indv, false);
	GT_idx = -1; GQ_idx = -1; DP_idx = -1; FT_idx = -1;
	// FORMAT encoders size their binary-index buffers when needed.
	data_stream.str("");
	entry_header = meta_data;
}

vcf_entry::~vcf_entry() {}

// Reset the VCF entry object with a new data line
void vcf_entry::reset(const vector<char> &data_line)
{
	vcf_entry::reset_span(data_line.data(), data_line.size());
}

void vcf_entry::reset_span(const char *data, size_t size)
{
	basic_parsed = false;
	fully_parsed = false;
	parsed_ALT = false;
	parsed_FILTER = false;
	parsed_INFO = false;
	parsed_FORMAT = false;
	parsed_FORMAT_binary = false;
	passed_filters = true;

	data_stream.clear();
	line_empty = size == 0;

	// Copy directly into this entry's owned row. Separate entries remain
	// independent when comparisons interleave two input files.
	if (size) fields.reset(data, data+size);
	else fields.reset(string());

	// Boolean values select the packed vector<bool> fill overload.
	fill(parsed_GT.begin(), parsed_GT.end(), false);
	GT_flags_written = false;
	fill(parsed_GQ.begin(), parsed_GQ.end(), false);
	fill(parsed_DP.begin(), parsed_DP.end(), false);
	fill(parsed_FT.begin(), parsed_FT.end(), false);
	fill(include_genotype.begin(), include_genotype.end(), true);

	N_INFO_removed = 0; N_FORMAT_removed = 0;
	FORMAT_positions.clear(); FORMAT_types.clear(); FORMAT_sizes.clear(); FORMAT_skip.clear(); FORMAT_keys.clear();
}

// Tokenize the basic information in a VCF data line (at the tab level)
void vcf_entry::parse_basic_entry(bool parse_ALT, bool parse_FILTER, bool parse_INFO)
{
	if(!basic_parsed)
	{
		fields.read(CHROM);

		fields.read(ID);
		POS = atoi(ID.c_str());
		fields.read(ID);
		fields.read(REF);
		fields.read(ALT_str);
		fields.read(QUAL_str);
		fields.read(FILTER_str);
		fields.read(INFO_str);

		QUAL = header::str2double(QUAL_str);

		// Convert to uppercase for consistency
		// Note that VCF v4.1 allows mixtures of lower/upper case in REF and ALT.
		// However, the spec specifically states that tools using VCF are not required
		// to preserve the case.
		std::transform(REF.begin(), REF.end(), REF.begin(), ::toupper);
		std::transform(ALT_str.begin(), ALT_str.end(),ALT_str.begin(), ::toupper);
	}
	basic_parsed = true;

	if (parse_ALT && !parsed_ALT)
		set_ALT(ALT_str);
	if (parse_FILTER && !parsed_FILTER)
		set_FILTER(FILTER_str);
	if (parse_INFO && !parsed_INFO)
		set_INFO(INFO_str);
}

// Tokenize the genotype information (at the 'tab' level) in the VCF entry
void vcf_entry::parse_full_entry(bool parse_FORMAT)
{
	if (fully_parsed)
		return;

	if (basic_parsed == false)
		parse_basic_entry();

	fields.read(FORMAT_str);

	if (parse_FORMAT)
		set_FORMAT(FORMAT_str);

	GENOTYPE_str.resize(N_indv);
	if (!pending_depth_text.empty())
	{
		// Restore the last complete raw row before the legacy parser reads a
		// short row, which intentionally retains sample text after EOF.
		tab_field_reader previous;
		previous.reset(pending_depth_text);
		for (unsigned int i=0; i<N_indv; ++i) previous.read(GENOTYPE_str[i]);
		string().swap(pending_depth_text);
	}
	if (!pending_GT_text.empty())
	{
		// A truncated row can retain previous sample text after EOF. Restore
		// the last raw GT-only row before applying those original read rules.
		for (unsigned int i=0; i<N_indv; ++i)
			GENOTYPE_str[i].assign(pending_GT_text, static_cast<size_t>(i)*4, 3);
		string().swap(pending_GT_text);
	}

	for (unsigned int ui=0; ui<N_indv; ui++)
		fields.read(GENOTYPE_str[ui]);

	fully_parsed = true;
}

// Tokenize a given genotype entry into it's component parts
void vcf_entry::parse_genotype_entry(unsigned int indv, bool GT, bool GQ, bool DP, bool FT)
{
	if (fully_parsed == false)
		parse_full_entry(true);

	if (parsed_FORMAT == false)
		set_FORMAT(FORMAT_str);

	static string tmpstr;
	int N_required = GT + GQ + DP + FT;
	int N_got = 0;

	int i=0, start = 0, end = 0;
	while ((end = GENOTYPE_str[indv].find(':',start)) != string::npos)
	{
		if (GT && (i == GT_idx))
		{
			tmpstr = GENOTYPE_str[indv].substr(start, end - start);
			set_indv_GENOTYPE_and_PHASE(indv, tmpstr);
			N_got++;
		}
		else if (GQ && (i == GQ_idx))
		{
			tmpstr = GENOTYPE_str[indv].substr(start, end - start);
			set_indv_GQUALITY(indv, header::str2double(tmpstr));
			N_got++;
		}
		else if (DP && (i == DP_idx))
		{
			tmpstr = GENOTYPE_str[indv].substr(start, end - start);
			set_indv_DEPTH(indv, header::str2int(tmpstr));
			N_got++;
		}
		else if (FT && (i == FT_idx))
		{
			tmpstr = GENOTYPE_str[indv].substr(start, end - start);
			set_indv_GFILTER(indv, tmpstr);
			N_got++;
		}

		if (N_got == N_required)
			break;
		i++;
		start = end + 1;
	}
	if (N_got != N_required)
	{
		if (GT && (i == GT_idx))
		{
			tmpstr = GENOTYPE_str[indv].substr(start);
			set_indv_GENOTYPE_and_PHASE(indv, tmpstr);
			N_got++;
		}
		else if (GQ && (i == GQ_idx))
		{
			tmpstr = GENOTYPE_str[indv].substr(start);
			set_indv_GQUALITY(indv, header::str2double(tmpstr));
			N_got++;
		}
		else if (DP && (i == DP_idx))
		{
			tmpstr = GENOTYPE_str[indv].substr(start);
			set_indv_DEPTH(indv, header::str2int(tmpstr));
			N_got++;
		}
		else if (FT && (i == FT_idx))
		{
			tmpstr = GENOTYPE_str[indv].substr(start);
			set_indv_GFILTER(indv, tmpstr);
			N_got++;
		}
	}

	// Set missing return values if requested a value, but couldn't find it
	if (GT && (parsed_GT[indv] == false))
	{
		set_indv_GENOTYPE_and_PHASE(indv, make_pair(-1,-1), '/');
	}
	if (GQ && (parsed_GQ[indv] == false))
	{
		set_indv_GQUALITY(indv, -1);
	}
	if (DP && (parsed_DP[indv] == false))
	{
		set_indv_DEPTH(indv, -1);
	}
	if (FT && (parsed_FT[indv] == false))
	{
		set_indv_GFILTER(indv, "");
	}
}

// Read the VCF entry and fully populate the object
void vcf_entry::parse_genotype_entries(bool GT, bool GQ, bool DP, bool FT)
{
	parse_genotype_batch(GT, GQ, DP, FT, false);
}

void vcf_entry::parse_kept_genotype_entries(bool GT, bool GQ, bool DP, bool FT)
{
	parse_genotype_batch(GT, GQ, DP, FT, true);
}

void vcf_entry::parse_genotype_batch(bool GT, bool GQ, bool DP, bool FT, bool kept_only)
{
	if (N_indv == 0)
		return;

	// With no exclusions, a kept-only request visits the same samples as the
	// ordinary batch. Subsets and cached setters retain the original path.
	if (kept_only && GT && !GQ && !DP && !FT && !fully_parsed &&
		find(include_indv.begin(), include_indv.end(), false) == include_indv.end() &&
		find(include_genotype.begin(), include_genotype.end(), false) == include_genotype.end())
	{
		if (!basic_parsed)
			parse_basic_entry();
		if (decode_raw_diploid_GT())
			return;
	}

	// Preserve the initialization performed by the first single-entry call,
	// even when no fields were requested or every requested field is cached.
	if (!kept_only && fully_parsed == false)
	{
		if (!basic_parsed)
			parse_basic_entry();
		// Statistics usually request only GT. Canonical diploid rows can be
		// decoded without constructing one temporary string for every sample.
		// Retain the general path for other fields and existing public setters.
		if (GT && !GQ && !DP && !FT && decode_raw_diploid_GT())
			return;
		parse_full_entry(true);
	}
	if (!kept_only && parsed_FORMAT == false)
		set_FORMAT(FORMAT_str);

	// A GT-only field already is the complete input to the genotype setter.
	// Avoid copying it through a temporary substring. Keep the general parser
	// for malformed extra fields and for the lazily initialized kept-only path.
	const bool gt_only = !kept_only && GT_idx == 0 && FORMAT_str == "GT";

	// Identical neighbouring sample text has identical requested fields within
	// this row's FORMAT schema. Reuse decoded values without re-tokenizing or
	// repeating setters; each sample still owns its own values and parse flags.
	unsigned int previous = N_indv;
	unsigned int previous_fields = 0;
	for (unsigned int ui=0; ui<N_indv; ui++)
	{
		if (kept_only && (!include_indv[ui] || !include_genotype[ui]))
			continue;
		// Existing values may have been set through the public API. The kept
		// path preserves its former single-call behavior for those samples.
		if (kept_only && ((GT && parsed_GT[ui]) || (GQ && parsed_GQ[ui]) ||
			(DP && parsed_DP[ui]) || (FT && parsed_FT[ui])))
		{
			parse_genotype_entry(ui, GT, GQ, DP, FT);
			previous = N_indv;
			continue;
		}
		const bool need_GT = GT && !parsed_GT[ui];
		const bool need_GQ = GQ && !parsed_GQ[ui];
		const bool need_DP = DP && !parsed_DP[ui];
		const bool need_FT = FT && !parsed_FT[ui];
		const unsigned int requested = need_GT | (need_GQ << 1) | (need_DP << 2) | (need_FT << 3);
		if (!requested)
			continue;
		if (previous < N_indv && requested == previous_fields && GENOTYPE_str[ui] == GENOTYPE_str[previous])
		{
			if (need_GT)
			{
				GENOTYPE[ui] = GENOTYPE[previous];
				PHASE[ui] = PHASE[previous];
				ploidy[ui] = ploidy[previous];
				parsed_GT[ui] = true;
				GT_flags_written = true;
			}
			if (need_GQ)
			{
				if (!GQUALITY.empty()) GQUALITY[ui] = GQUALITY[previous];
				parsed_GQ[ui] = true;
			}
			if (need_DP)
			{
				if (!DEPTH.empty()) DEPTH[ui] = DEPTH[previous];
				parsed_DP[ui] = true;
			}
			if (need_FT)
			{
				GFILTER[ui] = GFILTER[previous];
				parsed_FT[ui] = true;
			}
		}
		else if (gt_only && GENOTYPE_str[ui].find(':') == string::npos)
		{
			if (need_GT)
				set_indv_GENOTYPE_and_PHASE(ui, GENOTYPE_str[ui]);
			// The GT-only schema has no other fields. Retain the defaults and
			// parse flags produced by the general parser when they are requested.
			if (need_GQ) set_indv_GQUALITY(ui, -1);
			if (need_DP) set_indv_DEPTH(ui, -1);
			if (need_FT) set_indv_GFILTER(ui, "");
		}
		else
			parse_genotype_entry(ui, need_GT, need_GQ, need_DP, need_FT);
		previous = ui;
		previous_fields = requested;
	}
}

// A GT-only row does not need a temporary string column or a second numeric
// parser. Restrict this path to the single-digit haploid/diploid spelling that
// can be encoded directly; all other input retains the general encoder below.
bool vcf_entry::prepare_GT_only_BCF()
{
	if (encode_raw_diploid_GT_FORMAT())
		return true;
	if (!fully_parsed)
		parse_full_entry(true);
	if (!parsed_FORMAT)
		set_FORMAT(FORMAT_str);
	return encode_GT_only_FORMAT(true);
}

// Common diploid GT-only rows have one three-byte call per sample. Inspect
// the owned row directly so genotype consumers need not allocate sample strings.
// Leave the reader cursor untouched: every unsupported row uses the normal
// parser, and later text consumers can still materialize the original fields.
bool vcf_entry::find_raw_diploid_GT(size_t &samples) const
{
	if (fully_parsed || !basic_parsed || N_indv == 0 || !fields.available())
		return false;
	const string &row = fields.buffer();
	const size_t start = fields.offset();
	if (start > row.size())
		return false;
	const size_t remaining = row.size() - start;
	if (remaining < 6 || (remaining-2)%4 != 0 || (remaining-2)/4 != N_indv ||
		row.compare(start, 3, "GT\t") != 0)
		return false;
	samples = start + 3;
#if defined(NUVCFTOOLS_RAW_COUNT_X86)
	static const raw_diploid_validation_kernel validate = select_raw_diploid_validation_kernel();
	if (validate != NULL)
	{
		// The last sample has three bytes and no trailing tab. Keep it outside
		// the four-byte groups so vector loads stay inside the checked row.
		const size_t last = samples + static_cast<size_t>(N_indv-1)*4;
		if (!valid_raw_GT_sample(row.data()+last)) return false;
		return validate(row.data()+samples, N_indv-1);
	}
#endif
	for (unsigned int i=0; i<N_indv; ++i)
	{
		const size_t pos = samples + static_cast<size_t>(i)*4;
		if ((row[pos] != '.' && (row[pos] < '0' || row[pos] > '9')) ||
			(row[pos+1] != '/' && row[pos+1] != '|') ||
			(row[pos+2] != '.' && (row[pos+2] < '0' || row[pos+2] > '9')) ||
			(i+1 < N_indv && row[pos+3] != '\t'))
			return false;
	}

	return true;
}

void vcf_entry::retain_raw_diploid_GT(size_t samples)
{
	const string &row = fields.buffer();
	// Retain only the compact GT tail for a later truncated-row fallback.
	// Keeping the whole VCF row would also retain potentially large INFO data.
	pending_GT_text.assign(row, samples, row.size()-samples);
	vector<string>().swap(GENOTYPE_str);
	FORMAT_str = "GT";
	set_FORMAT(FORMAT_str);
}

hwe_raw_probe vcf_entry::get_hwe_raw_probe() const
{
 return &vcf_entry::probe_hwe_raw_record;
}

bool vcf_entry::probe_hwe_raw_record(const char *row, size_t size, unsigned int n, hwe_raw_counts &out)
{
 if (!n || n > static_cast<unsigned int>(numeric_limits<int>::max()/2)) return false;
 size_t start = 0;
 for (unsigned int field=0; field<8; ++field)
 {
  const char *tab = static_cast<const char *>(memchr(row+start, '\t', size-start));
  if (!tab) return false;
  start = static_cast<size_t>(tab-row)+1;
 }
 const size_t remaining = size-start;
 if (remaining < 6 || (remaining-2)%4 || (remaining-2)/4 != n || memcmp(row+start, "GT\t", 3)) return false;
 const size_t samples = start+3;
 static const raw_diploid_validation_kernel validate = select_raw_diploid_validation_kernel();
 if (validate != NULL)
 {
  if (!valid_raw_GT_sample(row+samples+static_cast<size_t>(n-1)*4) || !validate(row+samples,n-1)) return false;
 }
 else
 {
  for (unsigned int i=0; i<n; ++i)
  {
   const size_t pos = samples+static_cast<size_t>(i)*4;
   if ((row[pos]!='.' && (row[pos]<'0' || row[pos]>'9')) ||
       (row[pos+1]!='/' && row[pos+1]!='|') ||
       (row[pos+2]!='.' && (row[pos+2]<'0' || row[pos+2]>'9')) ||
       (i+1<n && row[pos+3]!='\t')) return false;
  }
 }
 static const raw_diploid_count_kernel count = select_raw_diploid_count_kernel();
 const raw_diploid_count_result totals = count(row+samples,n);
 if (totals.unsupported) return false;
 out.row_size=size;out.samples_offset=samples;out.samples=n;
 out.reference=totals.reference;out.alternate=totals.alternate;
 out.hom_reference=totals.hom_reference;out.heterozygous=totals.heterozygous;out.hom_alternate=totals.hom_alternate;
 return true;
}

bool vcf_entry::adopt_hwe_raw_counts(const hwe_raw_counts &result, bool inclusion_checked, bool gt_state_owned)
{
 if (!parsed_ALT || ALT.size()!=1 || !basic_parsed || fully_parsed || !fields.available() ||
     !N_indv || result.samples!=N_indv || result.row_size!=fields.buffer().size() ||
     N_indv>static_cast<unsigned int>(numeric_limits<int>::max()/2) ||
     include_indv.size()!=N_indv || include_genotype.size()!=N_indv || parsed_GT.size()!=N_indv ||
     (!inclusion_checked &&
       (find(include_indv.begin(),include_indv.end(),false)!=include_indv.end() ||
        find(include_genotype.begin(),include_genotype.end(),false)!=include_genotype.end())) ||
     (gt_state_owned ? GT_flags_written :
       find(parsed_GT.begin(),parsed_GT.end(),true)!=parsed_GT.end())) return false;
 const size_t start=fields.offset();
 if (start>result.row_size || result.row_size-start<3 || result.samples_offset!=start+3 ||
     fields.buffer().compare(start,3,"GT\t")!=0) return false;
 // The output owner reset this entry from the exact immutable job row.
 // Filters may advance parsing, but never modify the owned raw bytes.
 retain_raw_diploid_GT(result.samples_offset);
 return true;
}

bool vcf_entry::try_get_raw_biallelic_diploid_counts(vector<int> &allele_counts, unsigned int &non_missing,
	unsigned int &hom_reference, unsigned int &heterozygous, unsigned int &hom_alternate)
{
	return count_raw_biallelic_diploid(allele_counts, non_missing, hom_reference, heterozygous, hom_alternate, false);
}

bool vcf_entry::try_get_raw_biallelic_diploid_counts_all_samples(vector<int> &allele_counts, unsigned int &non_missing,
	unsigned int &hom_reference, unsigned int &heterozygous, unsigned int &hom_alternate, bool gt_state_owned)
{
	return count_raw_biallelic_diploid(allele_counts, non_missing, hom_reference, heterozygous, hom_alternate, true, gt_state_owned);
}

bool vcf_entry::count_raw_biallelic_diploid(vector<int> &allele_counts, unsigned int &non_missing,
	unsigned int &hom_reference, unsigned int &heterozygous, unsigned int &hom_alternate,
	bool inclusion_checked, bool gt_state_owned)
{
	if (!parsed_ALT || ALT.size() != 1 ||
		N_indv > static_cast<unsigned int>(numeric_limits<int>::max()/2) ||
		include_indv.size() != N_indv || include_genotype.size() != N_indv || parsed_GT.size() != N_indv ||
		(!inclusion_checked &&
			(find(include_indv.begin(), include_indv.end(), false) != include_indv.end() ||
			 find(include_genotype.begin(), include_genotype.end(), false) != include_genotype.end())) ||
		(gt_state_owned ? GT_flags_written :
		 find(parsed_GT.begin(), parsed_GT.end(), true) != parsed_GT.end()))
		return false;
	size_t samples;
	if (!find_raw_diploid_GT(samples)) return false;
	static const raw_diploid_count_kernel count = select_raw_diploid_count_kernel();
	const raw_diploid_count_result totals = count(fields.buffer().data()+samples, N_indv);
	if (totals.unsupported) return false;

	// Preserve the same previous-row text as the decoded shortcut, including
	// truncated-row carryover. Leave GT flags unset so later public parsing
	// hydrates current genotypes normally; this output needs only the totals.
	retain_raw_diploid_GT(samples);
	allele_counts.assign(2, 0);
	allele_counts[0] = totals.reference;
	allele_counts[1] = totals.alternate;
	non_missing = totals.reference + totals.alternate;
	hom_reference = totals.hom_reference;
	heterozygous = totals.heterozygous;
	hom_alternate = totals.hom_alternate;
	return true;
}

bool vcf_entry::decode_raw_diploid_GT()
{
	// A cached genotype may have been set through the public API. Let the
	// original batch path preserve its precise initialization rules.
	if (find(parsed_GT.begin(), parsed_GT.end(), true) != parsed_GT.end())
		return false;
	size_t samples;
	if (!find_raw_diploid_GT(samples))
		return false;
	retain_raw_diploid_GT(samples);
	const string &row = fields.buffer();
	GENOTYPE.resize(N_indv);
	PHASE.resize(N_indv);
	ploidy.assign(N_indv, 2);
	for (unsigned int i=0; i<N_indv; ++i)
	{
		const size_t pos = samples + static_cast<size_t>(i)*4;
		GENOTYPE[i].first = row[pos] == '.' ? -1 : row[pos]-'0';
		GENOTYPE[i].second = row[pos+2] == '.' ? -1 : row[pos+2]-'0';
		PHASE[i] = row[pos+1];
	}
	fill(parsed_GT.begin(), parsed_GT.end(), true);
	GT_flags_written = true;
	return true;
}

bool vcf_entry::encode_raw_diploid_GT_FORMAT()
{
	size_t samples;
	if (!find_raw_diploid_GT(samples))
		return false;
	map<string, int>::const_iterator key = entry_header.FORMAT_reverse_map.find("GT");
	if (key == entry_header.FORMAT_reverse_map.end())
		return false;
	retain_raw_diploid_GT(samples);
	const string &row = fields.buffer();
	ploidy.assign(N_indv, 2);
	make_typed_int(FORMAT_binary, key->second, true);
	FORMAT_binary.push_back(static_cast<char>(0x21));
	const size_t begin = FORMAT_binary.size();
	FORMAT_binary.resize(begin + static_cast<size_t>(N_indv)*2);
	for (unsigned int i=0; i<N_indv; ++i)
	{
		const size_t pos = samples + static_cast<size_t>(i)*4;
		const size_t out = begin + static_cast<size_t>(i)*2;
		FORMAT_binary[out] = row[pos] == '.' ? static_cast<char>(0x80)
			: static_cast<char>((row[pos]-'0'+1) << 1);
		FORMAT_binary[out+1] = row[pos+2] == '.' ? static_cast<char>(0x80)
			: static_cast<char>(((row[pos+2]-'0'+1) << 1) | (row[pos+1] == '|'));
	}
	FORMAT_positions.assign(1, 0);
	FORMAT_types.assign(1, 1);
	FORMAT_skip.assign(1, 2);
	parsed_FORMAT_binary = true;
	return true;
}

bool vcf_entry::encode_GT_only_FORMAT(bool infer_ploidy)
{
	if (FORMAT.size() != 1 || FORMAT[0] != "GT" || GT_idx != 0 || N_indv == 0 ||
		(!infer_ploidy && ploidy.empty()))
		return false;
	map<string, int>::const_iterator key = entry_header.FORMAT_reverse_map.find("GT");
	if (key == entry_header.FORMAT_reverse_map.end())
		return false;
	int width = infer_ploidy ? 1 : *max_element(ploidy.begin(), ploidy.end());
	if (width < 1 || width > 2)
		return false;
	for (unsigned int i=0; i<N_indv; ++i)
	{
		const string &gt = GENOTYPE_str[i];
		if (gt.empty())
			continue; // The general FORMAT splitter substitutes ".".
		if (gt[0] != '.' && (gt[0] < '0' || gt[0] > '9'))
			return false;
		if (gt.size() == 1)
			continue;
		if (gt.size() != 3 || (!infer_ploidy && width != 2) || (gt[1] != '/' && gt[1] != '|') ||
			(gt[2] != '.' && (gt[2] < '0' || gt[2] > '9')))
			return false;
		if (infer_ploidy)
			width = 2;
	}

	// The output-only path needs ploidy for masked calls, but never reads the
	// decoded genotype/phase arrays. Validate the whole row before changing it.
	if (infer_ploidy)
		ploidy.resize(N_indv);
	make_typed_int(FORMAT_binary, key->second, true);
	FORMAT_binary.push_back(static_cast<char>((width << 4) | 1));
	const size_t begin = FORMAT_binary.size();
	FORMAT_binary.resize(begin + static_cast<size_t>(N_indv)*width, static_cast<char>(0x81));
	for (unsigned int i=0; i<N_indv; ++i)
	{
		const string &gt = GENOTYPE_str[i];
		if (infer_ploidy)
			ploidy[i] = gt.size() == 3 ? 2 : 1;
		const size_t offset = begin + static_cast<size_t>(i)*width;
		FORMAT_binary[offset] = gt.empty() || gt[0] == '.' ? static_cast<char>(0x80)
			: static_cast<char>((gt[0]-'0'+1) << 1);
		if (gt.size() == 3)
			FORMAT_binary[offset+1] = gt[2] == '.' ? static_cast<char>(0x80)
				: static_cast<char>(((gt[2]-'0'+1) << 1) | (gt[1] == '|'));
	}
	FORMAT_positions.assign(1, 0);
	FORMAT_types.assign(1, 1);
	FORMAT_skip.assign(1, width);
	parsed_FORMAT_binary = true;
	return true;
}

void vcf_entry::parse_FORMAT()
{
	if (!fully_parsed)
		parse_full_entry(true);
	FORMAT_binary.resize(0);
	if (encode_GT_only_FORMAT())
		return;
	vector<char> tmp_vector;
	vector<string> tmp_split;
	vector<string::size_type> next_field;
	vector< vector<string> > format_matrix;

	unsigned int type, number, size, position=0;
	// header::split stores offsets and the initial token count in int. Keep
	// its original matrix path when those conversions can reach that boundary.
	const string::size_type split_offset_limit = (string::size_type)numeric_limits<int>::max();
	bool legacy_split = FORMAT.size() > split_offset_limit;
	for (unsigned int ui=0; ui<N_indv && !legacy_split; ui++)
		legacy_split = GENOTYPE_str[ui].size() >= split_offset_limit;
	if (legacy_split)
	{
		format_matrix.resize(N_indv);
		tmp_split.resize(FORMAT.size());
		for (unsigned int ui=0; ui<N_indv; ui++)
		{
			format_matrix[ui].resize(FORMAT.size());
			if ( (GENOTYPE_str[ui] != "") and (GENOTYPE_str[ui] != ".") )
				header::split(GENOTYPE_str[ui],':', tmp_split);
			else
				tmp_split.assign(FORMAT.size(),".");

			for (unsigned int uj=0; uj<tmp_split.size(); uj++)
				format_matrix[ui][uj] = tmp_split[uj];

			for (unsigned int uj=format_matrix[ui].size(); uj<FORMAT.size(); uj++)
				format_matrix[ui][uj] = ".";
		}
	}
	else
	{
		tmp_split.resize(N_indv);
		next_field.assign(N_indv, 0);
	}

	FORMAT_positions.resize(FORMAT.size()); FORMAT_types.resize(FORMAT.size()); FORMAT_skip.resize(FORMAT.size());

	for (unsigned int ui=0; ui<FORMAT.size(); ui++)
	{
		// Build only the current column. The original reusable split vector did
		// not clear trailing fields of a short row: retain that carry from the
		// preceding sample, including the initial empty string for each field.
		const string empty_field;
		const string *previous_field = &empty_field;
		for (unsigned int uj=0; !legacy_split && uj<N_indv; uj++)
		{
			const string &genotype = GENOTYPE_str[uj];
			if (genotype.empty() || genotype == ".")
				tmp_split[uj] = ".";
			else if (next_field[uj] != string::npos)
			{
				const string::size_type start = next_field[uj];
				const string::size_type end = genotype.find(':', start);
				tmp_split[uj].assign(genotype, start, end == string::npos ? string::npos : end-start);
				next_field[uj] = end == string::npos ? string::npos : end+1;
			}
			else
				tmp_split[uj] = *previous_field;
			previous_field = &tmp_split[uj];
		}

		if (entry_header.FORMAT_reverse_map.find(FORMAT[ui]) == entry_header.FORMAT_reverse_map.end())
		{
			LOG.one_off_warning("FORMAT value " + FORMAT[ui] + " is not defined in the header and will not be encoded.");
			N_FORMAT_removed++;
			continue;
		}
		FORMAT_positions[ui] = position;
		make_typed_int(tmp_vector, entry_header.FORMAT_reverse_map[ FORMAT[ui] ], true );
		FORMAT_binary.insert(FORMAT_binary.end(), tmp_vector.begin(), tmp_vector.end() );

		tmp_vector.resize(0);
		if (legacy_split)
			tmp_split.resize(0);

		type = entry_header.FORMAT_map[ entry_header.FORMAT_reverse_map[FORMAT[ui]] ].Type;
		number = entry_header.FORMAT_map[ entry_header.FORMAT_reverse_map[FORMAT[ui]] ].N_entries;
		if (legacy_split)
			for (unsigned int uj=0; uj<N_indv; uj++)
				tmp_split.push_back(format_matrix[uj][ui]);

		if ((int)ui == GT_idx)
			make_typed_GT_vector(tmp_vector, tmp_split );
		else if (type == Integer)
			make_typed_int_vector(tmp_vector, tmp_split, number );
		else if (type == Float)
			make_typed_float_vector(tmp_vector, tmp_split, number );
		else if ( (type == Character) or (type == String) )
			make_typed_string_vector(tmp_vector, tmp_split, number );
		else
			LOG.error("Invalid type in FORMAT definition");

		position = 0;
		get_type(&position, tmp_vector, type, size);
		FORMAT_types[ui] = type;

		if ( (type == 1) || (type == 7) )
			FORMAT_skip[ui] = size*sizeof(int8_t);
		else if (type == 2)
			FORMAT_skip[ui] = size*sizeof(int16_t);
		else if ( (type == 3) || (type == 5) )
			FORMAT_skip[ui] = size*sizeof(int32_t);

		FORMAT_binary.insert(FORMAT_binary.end(), tmp_vector.begin(), tmp_vector.end() );
		tmp_vector.resize(0);
		position = FORMAT_binary.size();
	}
	parsed_FORMAT_binary = true;
}

// Output VCF entry to output stream
void vcf_entry::print(ostream &out, const set<string> &INFO_to_keep, bool keep_all_INFO)
{
	if (fully_parsed == false)
		parse_full_entry();

	out << get_CHROM() << '\t' << POS << '\t' << get_ID() << '\t' << REF << '\t' << get_ALT();

	out << '\t' << header::double2str(QUAL);
	out << '\t' << get_FILTER();

	if (keep_all_INFO == false)
		out << '\t' << get_INFO(INFO_to_keep);
	else
		out << '\t' << INFO_str;

	pair<int, int> genotype;
	string GFILTER_tmp;
	// Adjacent equal decoded calls share their serialized GT, while every
	// sample retains independent filters and all other FORMAT fields.
	pair<int, int> previous_genotype;
	char previous_phase = 0;
	bool previous_genotype_valid = false;
	string genotype_text;
	if (FORMAT.size() > 0)
	{
		char PHASE;
		out << '\t' << get_FORMAT();

		for (unsigned int ui=0; ui<N_indv; ui++)
		{
			if (include_indv[ui] == false)
				continue;
			out << '\t';
			for (int count=0; count<(int)FORMAT.size(); count++)
			{
				if (count == GT_idx) // (FORMAT[count] == "GT")
				{
					if (count != 0)	out << ':';
					if (include_genotype[ui] == true)
					{
						get_indv_GENOTYPE_ids(ui, genotype);
						PHASE = get_indv_PHASE(ui);
						if (!previous_genotype_valid || genotype != previous_genotype || PHASE != previous_phase)
						{
							genotype_text = header::int2str(genotype.first);
							if (!((PHASE == '|') && (genotype.second == -1)))
							{
								genotype_text += PHASE;
								genotype_text += header::int2str(genotype.second);
							}
							previous_genotype = genotype;
							previous_phase = PHASE;
							previous_genotype_valid = true;
						}
						out << genotype_text;
					}
					else
						out << "./.";
				}
				else if (count == GQ_idx) //(FORMAT[count] == "GQ")
				{
					if (count != 0)	out << ':';
					out << header::double2str(get_indv_GQUALITY(ui));
				}
				else if (count == DP_idx) // (FORMAT[count] == "DP")
				{
					if (count != 0)	out << ':';
					out << header::int2str(get_indv_DEPTH(ui));
				}
				else if (count == FT_idx) // (FORMAT[count] == "FT")
				{
					if (count != 0)	out << ':';
					get_indv_GFILTER(ui, GFILTER_tmp);
					out << GFILTER_tmp;
				}
				else
				{	// Unknown FORMAT so just replicate original output
					if (count != 0)	out << ':';
					read_indv_generic_entry(ui, FORMAT[count], GFILTER_tmp);
					out << GFILTER_tmp;
				}
			}
		}
	}
	out << '\n';
}

// Output VCF entry to output stream in binary
void vcf_entry::print_bcf(BGZF* out, const set<string> &INFO_to_keep, bool keep_all_INFO)
{
	// Prepared raw GT rows already supply all FORMAT bytes and ploidy.
	if (fully_parsed == false && parsed_FORMAT_binary == false)
		parse_full_entry();

	if (parsed_FORMAT_binary == false)
		parse_FORMAT();

	vector<char> out_vector, tmp_vector;
	out_vector.resize(8*sizeof(int32_t));
	int vector_pos = 2*sizeof(uint32_t);
	string tmp_string;
	int index;
	vector<string> filter_vector;
	vector<pair< string, string > > tmp_info;

	tmp_string = get_CHROM();
	if (tmp_string == "." or tmp_string == " " or tmp_string == "")
		LOG.error("CHROM value must be defined for all entries.");

	const auto contig = entry_header.CONTIG_reverse_map.find(tmp_string);
	if (contig == entry_header.CONTIG_reverse_map.end())
		LOG.error("CHROM value " + tmp_string + " is not defined on contig dictionary.");

	int32_t chrom = (int32_t)contig->second;
	memcpy(&out_vector[vector_pos], &chrom, sizeof(chrom));
	vector_pos += sizeof(chrom);

	get_POS_binary(tmp_vector);
	memcpy(&out_vector[vector_pos], &tmp_vector[0], tmp_vector.size());
	vector_pos += tmp_vector.size();
	tmp_vector.resize(0);

	get_rlen(tmp_vector);
	memcpy(&out_vector[vector_pos], &tmp_vector[0], tmp_vector.size());
	vector_pos += tmp_vector.size();
	tmp_vector.resize(0);

	get_QUAL_binary(tmp_vector);
	memcpy(&out_vector[vector_pos], &tmp_vector[0], tmp_vector.size());
	vector_pos += tmp_vector.size();
	tmp_vector.resize(0);

	get_ID_binary(tmp_vector);
	out_vector.insert(out_vector.end(), tmp_vector.begin(), tmp_vector.end());
	tmp_vector.resize(0);

	get_ALLELES_binary(tmp_vector);
	out_vector.insert(out_vector.end(), tmp_vector.begin(), tmp_vector.end());
	tmp_vector.resize(0);

	get_FILTER_vector(filter_vector);
	if (filter_vector.empty())
		make_typed_int_vector(tmp_vector, filter_vector);
	else
	{
		vector<int> index_vector;
		for(unsigned int ui=0; ui<filter_vector.size(); ui++)
		{
			const auto filter = entry_header.FILTER_reverse_map.find(filter_vector[ui]);
			if (filter == entry_header.FILTER_reverse_map.end())
				LOG.one_off_warning("FILTER value " + filter_vector[ui] + " is not defined in the header and will not be encoded.");
			else
				index_vector.push_back(filter->second);
		}
		make_typed_int_vector(tmp_vector, index_vector );
	}

	if (tmp_vector.empty())
		make_typed_int(tmp_vector, 0, true);

	out_vector.insert(out_vector.end(), tmp_vector.begin(), tmp_vector.end());

	int map_type, number;
	tmp_info = get_INFO_vector(INFO_to_keep, keep_all_INFO);

	for(unsigned int ui=0; ui<tmp_info.size(); ui++)
	{
		const auto info = entry_header.INFO_reverse_map.find(tmp_info[ui].first);
		if (info == entry_header.INFO_reverse_map.end())
		{
			LOG.one_off_warning("INFO value " + tmp_info[ui].first + " is not defined in the header and will not be encoded.");
			N_INFO_removed++;
			continue;
		}

		tmp_vector.resize(0);
		index = info->second;
		make_typed_int(tmp_vector, index, true);
		out_vector.insert(out_vector.end(), tmp_vector.begin(), tmp_vector.end());

		tmp_vector.resize(0);
		const auto &description = entry_header.INFO_map[index];
		map_type = description.Type;
		number = description.N_entries;

		if (map_type == Integer)
			make_typed_int_vector(tmp_vector, tmp_info[ui].second, number );
		else if (map_type == Float)
			make_typed_float_vector(tmp_vector, tmp_info[ui].second, number );
		else if ( (map_type == Character) or (map_type == String) )
			make_typed_string(tmp_vector, tmp_info[ui].second, true );
		else if (map_type == Flag)
			make_typed_int(tmp_vector, 1, true );
		else
			LOG.error("Invalid type in INFO definition");

		out_vector.insert(out_vector.end(), tmp_vector.begin(), tmp_vector.end());
	}
	tmp_vector.resize(0);
	uint32_t l_shared = (uint32_t)out_vector.size() - (uint32_t)(2*sizeof(uint32_t));
	memcpy(&out_vector[0], &l_shared, sizeof(l_shared));

	tmp_vector.resize(0);
	get_n_allele_info(tmp_vector);
	memcpy(&out_vector[vector_pos], &tmp_vector[0], tmp_vector.size());
	vector_pos += tmp_vector.size();

	tmp_vector.resize(0);
	// The encoded FORMAT bytes are read-only here; do not duplicate the payload.
	assert(parsed_FORMAT_binary == true);
	const vector<char> &format_binary = FORMAT_binary;
	const bool all_samples = find(include_indv.begin(), include_indv.end(), false) == include_indv.end();
	unsigned int key_size, size, type, old_pos, out_size, format_pos = 0;
	unsigned int skip_size = 0;
	for (unsigned int ui=0; ui<(FORMAT.size()-N_FORMAT_removed); ui++)
	{
		format_pos = FORMAT_positions[ui];
		old_pos = format_pos;

		get_typed_int(&format_pos, format_binary, type, size);
		get_type(&format_pos, format_binary, type, size);
		key_size = format_pos - old_pos;
		out_size = out_vector.size();
		out_vector.resize( out_size + key_size );
		memcpy(&out_vector[out_size], &format_binary[old_pos], key_size );

		skip_size = FORMAT_skip[ui];
		// Unfiltered FORMAT columns already have the final sample order.
		// Legacy GT masking uses the FORMAT index, not the sample index. Keep
		// that compatibility behavior here; changing it is a separate fix.
		// Filtered columns still take the sample-by-sample path below.
		const size_t column_size = static_cast<size_t>(skip_size)*N_indv;
		if (all_samples && ((int)ui != GT_idx || (ui < include_genotype.size() && include_genotype[ui])) &&
			format_pos <= format_binary.size() && column_size <= format_binary.size()-format_pos)
		{
			out_vector.insert(out_vector.end(), format_binary.begin()+format_pos,
				format_binary.begin()+format_pos+column_size);
			continue;
		}
		for (unsigned int uj=0; uj<N_indv; uj++)
		{
			if (include_indv[uj] == false)
				continue;

			format_pos = FORMAT_positions[ui]+key_size+skip_size*uj;
			out_size = out_vector.size();
			out_vector.resize( out_size + skip_size );
			if ( ((int)ui == GT_idx) and (include_genotype[ui] == false) )
			{
				for (int p = 0; p < (int)skip_size; p++)
				{
					if (p < ploidy[uj])
						out_vector[out_size] = (int8_t)0x80;
					else
						out_vector[out_size] = (int8_t)0x81;
					out_size++;
				}
			}
			else
			{
				memcpy(&out_vector[out_size], &format_binary[format_pos], skip_size);
				out_size += skip_size;
			}
		}
	}
	tmp_vector.resize(0);
	get_n_fmt_sample(tmp_vector);
	memcpy(&out_vector[vector_pos], &tmp_vector[0], tmp_vector.size());

	uint32_t l_indv = (uint32_t)out_vector.size() - l_shared - (uint32_t)(2*sizeof(uint32_t));
	memcpy(&out_vector[sizeof(l_shared)], &l_indv, sizeof(l_indv));
	bgzf_write(out, &out_vector[0], out_vector.size());
}

// Set the include_genotype flag on the basis of depth
void vcf_entry::filter_genotypes_by_depth(int min_depth, int max_depth)
{
	if (fully_parsed == false)
		parse_full_entry();

	if (DP_idx != -1)
	{	// Have depth info
		int depth;
		for (unsigned int ui=0; ui<N_indv; ui++)
		{
			if (parsed_DP[ui] == false)
				parse_genotype_entry(ui, false, false, true);
			depth = get_indv_DEPTH(ui);
			if ((depth < min_depth) || (depth > max_depth))
				include_genotype[ui] = false;
		}
	}
}

// Filter specific genotypes by quality
void vcf_entry::filter_genotypes_by_quality(double min_genotype_quality)
{
	if (fully_parsed == false)
		parse_full_entry();

	if (GQ_idx != -1)
	{	// Have quality info
		double quality;
		for (unsigned int ui=0; ui<N_indv; ui++)
		{
			if (parsed_GQ[ui] == false)
				parse_genotype_entry(ui, false, true);
			quality = get_indv_GQUALITY(ui);
			if (quality < min_genotype_quality)
				include_genotype[ui] = false;
		}
	}
}

// Exclude genotypes with a filter flag.
void vcf_entry::filter_genotypes_by_filter_status(const set<string> &filter_flags_to_remove, bool remove_all)
{
	if (fully_parsed == false)
		parse_full_entry();

	vector<string> GFILTERs;
	if (FT_idx != -1)
	{	// Have GFilter info
		for (unsigned int ui=0; ui<N_indv; ui++)
		{
			if (parsed_FT[ui] == false)
				parse_genotype_entry(ui, false, false, false, true);
			get_indv_GFILTER_vector(ui, GFILTERs);

			if (remove_all == true)
			{	// If removing all filters, only keep things with label PASS
				if (!GFILTERs.empty())
					if ((GFILTERs[0] != "PASS") && (GFILTERs[0] != "."))
						include_genotype[ui] = false;
			}
			else
			{	// Only removing specific filters
				for (unsigned int uj=0; uj<GFILTERs.size(); uj++)
					if (filter_flags_to_remove.find(GFILTERs[uj]) != filter_flags_to_remove.end())
							include_genotype[ui] = false;
			}
		}
	}
}

void vcf_entry::read_indv_generic_entry(unsigned int indv, const string &FORMAT_id, string &out)
{
	if (fully_parsed == false)
		parse_full_entry(true);

	if (parsed_FORMAT == false)
		set_FORMAT(FORMAT_str);

	out = ".";

	map<string, unsigned int>::const_iterator field = FORMAT_to_idx.find(FORMAT_id);
	if (field == FORMAT_to_idx.end())
		return;

	// Locate the requested field without copying the sample or its preceding
	// fields. A missing field stays "."; an existing empty field stays empty.
	const string &genotype = GENOTYPE_str[indv];
	string::size_type start = 0;
	for (unsigned int ui=0; ui<field->second; ui++)
	{
		const string::size_type end = genotype.find(':', start);
		if (end == string::npos)
			return;
		start = end + 1;
	}
	const string::size_type end = genotype.find(':', start);
	out.assign(genotype, start, end == string::npos ? string::npos : end-start);
}


// Read only the DP token, without allocating one string for every sample.
// Unsupported numbers or incomplete rows return to the original parser.
bool vcf_entry::probe_depth_raw_record(const char *row, size_t size,
 unsigned int samples, depth_raw_values &result)
{
 if (!samples || size < samples) return false;
 const char *end = row + size;
 const char *format = row;
 for (unsigned int i=0; i<8; ++i)
 {
  const char *tab = static_cast<const char *>(memchr(format, '\t', end-format));
  if (!tab) return false;
  format = tab+1;
 }
 const char *format_end = static_cast<const char *>(memchr(format, '\t', end-format));
 if (!format_end) return false;
 int dp_index = -1;
 unsigned int field = 0;
 for (const char *token = format; token <= format_end; ++field)
 {
  const char *colon = static_cast<const char *>(memchr(token, ':', format_end-token));
  const char *token_end = colon ? colon : format_end;
  if (token_end-token == 2 && token[0] == 'D' && token[1] == 'P')
  {
   // Duplicate FORMAT keys have legacy map semantics; defer those rows.
   if (dp_index >= 0) return false;
   dp_index = static_cast<int>(field);
  }
  if (!colon) break;
  token = colon+1;
 }
 result.values.resize(samples);
 result.samples_offset = format_end+1-row;
 const char *sample = format_end+1;
 for (unsigned int i=0; i<samples; ++i)
 {
  const char *tab = static_cast<const char *>(memchr(sample, '\t', end-sample));
  const char *sample_end = tab ? tab : end;
  if ((i+1 < samples) != (tab != NULL)) return false;
  int value = -1;
  if (dp_index >= 0)
  {
   const char *token = sample;
   int column = 0;
   while (column < dp_index)
   {
    const char *colon = static_cast<const char *>(memchr(token, ':', sample_end-token));
    if (!colon) break;
    token = colon+1;
    ++column;
   }
   if (column == dp_index)
   {
    const char *colon = static_cast<const char *>(memchr(token, ':', sample_end-token));
    const char *token_end = colon ? colon : sample_end;
    if (token != token_end && !(token_end-token == 1 && *token == '.'))
    {
     unsigned int number = 0;
     for (const char *p=token; p<token_end; ++p)
     {
      const unsigned int digit = static_cast<unsigned char>(*p)-'0';
      if (digit > 9 || number > (static_cast<unsigned int>(INT_MAX)-digit)/10)
       return false;
      number = number*10+digit;
     }
     value = static_cast<int>(number);
    }
   }
  }
  result.values[i] = value;
  sample = tab ? tab+1 : end;
 }
 return true;
}

depth_raw_probe vcf_entry::get_depth_raw_probe() const
{
 return typeid(*this) == typeid(vcf_entry) ? &vcf_entry::probe_depth_raw_record : NULL;
}

bool vcf_entry::adopt_raw_depths(const depth_raw_values &result)
{
 if (fully_parsed || !pending_GT_text.empty() ||
     find(parsed_DP.begin(), parsed_DP.end(), true) != parsed_DP.end())
  return false;
 const string &row = fields.buffer();
 if (result.values.size() != N_indv || !result.samples_offset ||
     result.samples_offset > row.size()) return false;
 if (!basic_parsed) parse_basic_entry();
 const size_t format_end = result.samples_offset-1;
 const size_t format_begin = fields.offset();
 if (format_begin > format_end) return false;
 FORMAT_str.assign(row, format_begin, format_end-format_begin);
 set_FORMAT(FORMAT_str);
 pending_depth_text.assign(row, result.samples_offset, string::npos);
 return true;
}

bool vcf_entry::try_get_raw_depths(depth_raw_values &result)
{
 if (fully_parsed || !pending_GT_text.empty()) return false;
 const string &row = fields.buffer();
 return probe_depth_raw_record(row.data(), row.size(), N_indv, result) &&
        adopt_raw_depths(result);
}
