/*
	entry_getters.cpp
 *
 *  Created on: Nov 11, 2009
 *      Author: Adam Auton
 *      ($Revision: 230 $)
 */

#include "entry.h"

// Return the CHROMosome name
string entry::get_CHROM() const
{
	return CHROM;
}

// Return the CHROMosome name
void entry::get_CHROM(string &out) const
{
	out = CHROM;
}

int entry::get_POS() const
{
	return POS;
}

string entry::get_ID() const
{
	if (ID.size() == 0)
		return ".";
	return ID;
}

string entry::get_REF() const
{
	if (REF == "")
		return ".";
	else
		return REF;
}

string entry::get_ALT() const
{
	assert(parsed_ALT == true);

	string out;
	if (ALT.empty())
		out = ".";
	else if (ALT.size() == 1 && ALT[0] == "")
		out = ".";
	else
	{
		out = ALT[0];
		for (unsigned int ui=1; ui<ALT.size(); ui++)
			out += "," + ALT[ui];
	}
	return out;
}

bool entry::is_SNP() const
{
	assert(parsed_ALT == true);

	if (REF.size() != 1)
		return false;	// Reference isn't a single base

	if (ALT.empty())
		return false;	// No alternative allele

	for (unsigned int ui=0; ui<ALT.size(); ui++)
		if (ALT[ui].size() != 1)
			return false;	// Alternative allele isn't a single base

	return true;
}

bool entry::is_biallelic_SNP() const
{
	assert(parsed_ALT == true);

	if (REF.size() != 1)
		return false;	// Reference isn't a single base

	if (ALT.size() != 1)
		return false;	// Not biallelic

	if (ALT[0].size() != 1)
		return false;	// Alternative allele isn't a single base

	return true;
}

bool entry::is_diploid() const
{
	for (unsigned int ui=0; ui<N_indv; ui++)
	{
		if ((include_indv[ui] == true) && (include_genotype[ui] == true))
		{
			assert(parsed_GT[ui] == true);
			if (ploidy[ui] != 2)
				return false;
		}
	}
	return true;
}

void entry::get_allele(int allele_num, string &out) const
{
	assert(parsed_ALT == true);

	if (allele_num == -2)
		out = "";
	else if (allele_num == 0)
		out = REF;
	else if ((allele_num == -1) || (unsigned(allele_num - 1) >=  ALT.size()))
		out = ".";
	else
		out = ALT[allele_num-1];
}

string entry::get_allele(int allele_num) const
{
	assert(parsed_ALT == true);

	if (allele_num == -2)
		return "";
	else if (allele_num == 0)
		return REF;
	else if ((allele_num < 0) || (unsigned(allele_num - 1) >=  ALT.size()))
		return ".";
	else
		return ALT[allele_num-1];
}

string entry::get_ALT_allele(int allele_num) const
{
	assert(parsed_ALT == true);

	if (allele_num == -2)
		return "";
	else if ((allele_num == -1) || (unsigned(allele_num) >=  ALT.size()))
		return ".";
	return ALT[allele_num];
}

void entry::get_alleles_vector(vector<string> &out) const
{
	assert(parsed_ALT == true);
	out.resize(ALT.size()+1);
	out[0] = REF;
	copy(ALT.begin(), ALT.end(), out.begin()+1);
}

double entry::get_QUAL() const
{
	return QUAL;
}

string entry::get_FILTER() const
{
	assert(parsed_FILTER == true);

	ostringstream out;
	if (FILTER.empty())
		out << ".";
	else
	{
		out << FILTER[0];
		for (unsigned int ui=1; ui<FILTER.size(); ui++)
			out << ";" << FILTER[ui];
	}
	return out.str();
}

void entry::get_FILTER_vector(vector<string> &out) const
{
	assert(parsed_FILTER == true);
	out = FILTER;
}

string entry::get_INFO(const set<string> &INFO_to_keep, bool keep_all_INFO) const
{
	assert(parsed_INFO == true);

	ostringstream sout;
	sout.str("");
	sout.clear();

	bool first=true;
	if ( ( (!INFO.empty()) && (!INFO_to_keep.empty())  ) || keep_all_INFO )
	{
		string key;
		for (unsigned int ui=0; ui<INFO.size();ui++)
		{
			key = INFO[ui].first;
			if ( keep_all_INFO or (INFO_to_keep.find(key) != INFO_to_keep.end() ) )
			{
				if (first != true)
					sout << ";";

				sout << key;
				if (INFO[ui].second != "")
					sout << "=" << INFO[ui].second;
				first = false;
			}
		}
	}

	if (first == true)
	{	// Didn't find any INFO fields to keep
		sout.str(".");
	}
	return sout.str();
}

vector<pair<string, string> > entry::get_INFO_vector(const set<string> &INFO_to_keep, bool keep_all_INFO)
{
	assert(parsed_INFO == true);

	vector<pair<string, string> > out_vector;
	if (keep_all_INFO == true)
		return INFO;

	if ( (!INFO.empty()) && (!INFO_to_keep.empty()) )
	{
		string key;
		for (unsigned int ui=0; ui<INFO.size();ui++)
		{
			key = INFO[ui].first;
			if ( keep_all_INFO or (INFO_to_keep.find(key) != INFO_to_keep.end() ) )
				out_vector.push_back( INFO[ui] );
			else
				N_INFO_removed++;
		}
	}

	return out_vector;
}

string entry::get_INFO_value(const string &key) const
{
	assert(parsed_INFO == true);

	for (unsigned int ui=0; ui<INFO.size(); ui++)
	{
		if (INFO[ui].first == key)
			return INFO[ui].second;
	}
	return "?";
}

vector<string> entry::get_INFO_values(const string &key) const
{
	vector<string> out;
	string tmp;

	tmp = get_INFO_value(key);
	if (tmp != "?")	header::tokenize(tmp, ',', out);

	return out;
}

string entry::get_FORMAT() const
{
	assert(parsed_FORMAT == true);

	string out;
	bool first = true;
	for (unsigned int ui=0; ui<FORMAT.size(); ui++)
	{
		if (first == false)
			out += ":";
		out += FORMAT[ui];
		first = false;
	}
	return out;
}

void entry::get_FORMAT_binary(vector<char> &out) const
{
	assert(parsed_FORMAT_binary == true);
	out = FORMAT_binary;
}

// Return the alleles of a genotype as a pair of strings.
void entry::get_indv_GENOTYPE_strings(unsigned int indv, pair<string, string> &out) const
{
	assert(parsed_GT[indv] == true);

	static string out_allele1, out_allele2;

	get_allele(GENOTYPE[indv].first, out_allele1);
	get_allele(GENOTYPE[indv].second, out_allele2);
	out = make_pair(out_allele1, out_allele2);
}

void entry::get_indv_GENOTYPE_ids(unsigned int indv, pair<int, int> &out) const
{
	assert(parsed_GT[indv] == true);
	out = GENOTYPE[indv];
}

char entry::get_indv_PHASE(unsigned int indv) const
{
	assert(parsed_GT[indv] == true);
	return PHASE[indv];
}

int entry::get_indv_DEPTH(unsigned int indv) const
{
	assert(parsed_DP[indv] == true);
	if (DEPTH.empty())
		return -1;
	return DEPTH[indv];
}

double entry::get_indv_GQUALITY(unsigned int indv) const
{
	assert(parsed_GQ[indv] == true);
	if (GQUALITY.empty())
		return -1;
	return GQUALITY[indv];
}

void entry::get_indv_GFILTER_vector(unsigned int indv, vector<string> &out) const
{
	assert(parsed_FT[indv] == true);
	if (!GFILTER.empty())
		out = GFILTER[indv];
	else
		out.resize(0);
}

void entry::get_indv_GFILTER(unsigned int indv, string &out) const
{
	assert(parsed_FT[indv] == true);

	if ((!GFILTER.empty()) && (GFILTER[indv].size()>0))
	{
		out="";
		for (unsigned int ui=0; ui<GFILTER[indv].size(); ui++)
		{
			if (ui!=0)
				out += ";";
			out += GFILTER[indv][ui];
		}
	}
	else
		out = ".";
}

int entry::get_indv_ploidy(unsigned int indv) const
{
	assert (parsed_GT[indv]==true);
	return ploidy[indv];
}

bool entry::FORMAT_id_exists(const string &FORMAT_id)
{
	assert(parsed_FORMAT == true);
	if (FORMAT_to_idx.find(FORMAT_id) != FORMAT_to_idx.end())
		return true;
	return false;
}

unsigned int entry::get_N_alleles() const
{
	assert(parsed_ALT == true);
	return (ALT.size()+1);
}

unsigned int entry::get_N_chr() const
{
	unsigned int out=0;

	for (unsigned int ui=0; ui<N_indv; ui++)
	{
		if (include_indv[ui] == true)
		{
			assert(parsed_GT[ui] == true);
			out += ploidy[ui];
		}
	}
	return out;
}

namespace
{
struct biallelic_count_result
{
 int reference, alternate, other;
};

// GCC 8 and later include OS vector-state support in CPU feature checks.
#if defined(__GNUC__) && !defined(__clang__) && __GNUC__ >= 8
#define NUVCFTOOLS_GCC_COUNT_KERNELS 1
#endif
#if defined(NUVCFTOOLS_GCC_COUNT_KERNELS) && (defined(__i386__) || defined(__x86_64__))
#define NUVCFTOOLS_X86_COUNT_KERNELS 1
#endif

// Typed member access lets the compiler handle std::pair layout correctly.
// All kernels use the same bounded integer reduction; no floating point or
// reinterpretation of genotype storage is involved.
#if defined(NUVCFTOOLS_GCC_COUNT_KERNELS)
__attribute__((always_inline))
#endif
inline biallelic_count_result count_biallelic_loop(const pair<int, int> *calls, unsigned int n)
{
 biallelic_count_result result = {0, 0, 0};
 for (unsigned int i=0; i<n; ++i)
 {
  result.reference += (calls[i].first == 0) + (calls[i].second == 0);
  result.alternate += (calls[i].first == 1) + (calls[i].second == 1);
  result.other |= calls[i].first > 1;
  result.other |= calls[i].second > 1;
 }
 return result;
}

#if defined(NUVCFTOOLS_GCC_COUNT_KERNELS)
__attribute__((optimize("no-tree-vectorize", "no-tree-slp-vectorize")))
#endif
biallelic_count_result count_biallelic_scalar(const pair<int, int> *calls, unsigned int n)
{
 return count_biallelic_loop(calls, n);
}

#if defined(NUVCFTOOLS_X86_COUNT_KERNELS)
// Optimization and ISA selection are local to these integer-only kernels.
// The rest of the binary keeps its portable compiler flags.
__attribute__((target("sse2"), optimize("O3")))
biallelic_count_result count_biallelic_sse2(const pair<int, int> *calls, unsigned int n)
{
 return count_biallelic_loop(calls, n);
}
__attribute__((target("avx2"), optimize("O3")))
biallelic_count_result count_biallelic_avx2(const pair<int, int> *calls, unsigned int n)
{
 return count_biallelic_loop(calls, n);
}
#endif

typedef biallelic_count_result (*biallelic_count_kernel)(const pair<int, int> *, unsigned int);

biallelic_count_kernel select_biallelic_count_kernel()
{
#if defined(NUVCFTOOLS_X86_COUNT_KERNELS)
 __builtin_cpu_init();
 if (__builtin_cpu_supports("avx2")) return count_biallelic_avx2;
 if (__builtin_cpu_supports("sse2")) return count_biallelic_sse2;
#endif
 return count_biallelic_scalar;
}
}

namespace
{
struct diploid_count_result
{
	int reference, alternate;
	unsigned int hom_reference, heterozygous, hom_alternate;
	int unsupported;
};

#if defined(NUVCFTOOLS_GCC_COUNT_KERNELS)
__attribute__((always_inline))
#endif
inline diploid_count_result count_diploid_loop(const pair<int, int> *calls, const int *ploidy, unsigned int n)
{
	diploid_count_result result = {0, 0, 0, 0, 0, 0};
	for (unsigned int i=0; i<n; ++i)
	{
		const int first = calls[i].first, second = calls[i].second;
		result.reference += (first == 0) + (second == 0);
		result.alternate += (first == 1) + (second == 1);
		result.hom_reference += (first == 0) & (second == 0);
		result.hom_alternate += (first == 1) & (second == 1);
		result.heterozygous += (first >= 0) & (second >= 0) & (first != second);
		result.unsupported |= (first > 1) | (second > 1) | (ploidy[i] != 2);
	}
	return result;
}

#if defined(NUVCFTOOLS_GCC_COUNT_KERNELS)
__attribute__((optimize("no-tree-vectorize", "no-tree-slp-vectorize")))
#endif
diploid_count_result count_diploid_scalar(const pair<int, int> *calls, const int *ploidy, unsigned int n)
{
	return count_diploid_loop(calls, ploidy, n);
}

#if defined(NUVCFTOOLS_X86_COUNT_KERNELS)
// Use the same runtime-checked, typed integer-kernel pattern as allele counts.
__attribute__((target("sse2"), optimize("O3")))
diploid_count_result count_diploid_sse2(const pair<int, int> *calls, const int *ploidy, unsigned int n)
{
	return count_diploid_loop(calls, ploidy, n);
}
__attribute__((target("avx2"), optimize("O3")))
diploid_count_result count_diploid_avx2(const pair<int, int> *calls, const int *ploidy, unsigned int n)
{
	return count_diploid_loop(calls, ploidy, n);
}
#endif

typedef diploid_count_result (*diploid_count_kernel)(const pair<int, int> *, const int *, unsigned int);

diploid_count_kernel select_diploid_count_kernel()
{
#if defined(NUVCFTOOLS_X86_COUNT_KERNELS)
	__builtin_cpu_init();
	if (__builtin_cpu_supports("avx2")) return count_diploid_avx2;
	if (__builtin_cpu_supports("sse2")) return count_diploid_sse2;
#endif
	return count_diploid_scalar;
}
}

// Return the frequency (counts) of each allele.
void entry::get_allele_counts(vector<int> &out, unsigned int &N_non_missing_chr_out) const
{
	get_allele_counts(out, N_non_missing_chr_out, include_indv, include_genotype);
}

// Return the frequency (counts) of each allele.
void entry::get_allele_counts(vector<int> &out, unsigned int &N_non_missing_chr_out, const vector<bool> &include_indv, const vector<bool> &include_genotype) const
{
	pair<int,int> genotype;
	out.assign(get_N_alleles(), 0);
	vector<int> &allele_counts = out; // Count directly into the caller-owned buffer.
	N_non_missing_chr_out = 0;

	// Unfiltered biallelic rows need only two integer totals. Keep external
	// masks, unparsed calls and unusual allele IDs on the original path.
	if (allele_counts.size() == 2 && N_indv <= static_cast<unsigned int>(numeric_limits<int>::max()/2) &&
		include_indv.size() == N_indv && include_genotype.size() == N_indv &&
		parsed_GT.size() == N_indv && GENOTYPE.size() == N_indv &&
		find(include_indv.begin(), include_indv.end(), false) == include_indv.end() &&
		find(include_genotype.begin(), include_genotype.end(), false) == include_genotype.end() &&
		find(parsed_GT.begin(), parsed_GT.end(), false) == parsed_GT.end())
	{
		// C++11 initializes this shared dispatch pointer once, safely across workers.
		static const biallelic_count_kernel count = select_biallelic_count_kernel();
		const biallelic_count_result totals = count(GENOTYPE.data(), N_indv);
		// Delay output updates until validation succeeds. The bound above also
		// keeps all local sums within int, matching the output counter type.
		if (!totals.other)
		{
			allele_counts[0] = totals.reference;
			allele_counts[1] = totals.alternate;
			N_non_missing_chr_out = totals.reference + totals.alternate;
			return;
		}
	}

	for (unsigned int ui=0; ui<N_indv; ui++)
	{
		//FILTERING BY INDIVIDUAL
		if ((include_indv[ui] == true) && (include_genotype[ui] == true))
		{
			assert(parsed_GT[ui] == true);
			get_indv_GENOTYPE_ids(ui, genotype);

			if (genotype.first > -1)
			{
				allele_counts[genotype.first]++;
				N_non_missing_chr_out++;
			}
			if (genotype.second > -1)
			{
				allele_counts[genotype.second]++;
				N_non_missing_chr_out++;
			}
		}
	}
}

// HWE needs diploidy, allele counts and complete-genotype counts together.
// Fuse their integer scans for fully parsed, unfiltered biallelic records.
// Unsupported states retain the original checks and diagnostic order.
bool entry::try_get_biallelic_diploid_counts(vector<int> &allele_counts, unsigned int &non_missing,
	unsigned int &hom_reference, unsigned int &heterozygous, unsigned int &hom_alternate) const
{
	if (!parsed_ALT || ALT.size() != 1 ||
		N_indv > static_cast<unsigned int>(numeric_limits<int>::max()/2) ||
		include_indv.size() != N_indv || include_genotype.size() != N_indv ||
		parsed_GT.size() != N_indv || GENOTYPE.size() != N_indv || ploidy.size() != N_indv ||
		find(include_indv.begin(), include_indv.end(), false) != include_indv.end() ||
		find(include_genotype.begin(), include_genotype.end(), false) != include_genotype.end() ||
		find(parsed_GT.begin(), parsed_GT.end(), false) != parsed_GT.end())
		return false;

	static const diploid_count_kernel count = select_diploid_count_kernel();
	const diploid_count_result totals = count(GENOTYPE.data(), ploidy.data(), N_indv);
	if (totals.unsupported) return false;

	// Partial missing calls contribute known alleles, but no complete genotype.
	// The sample bound keeps both allele totals and their sum within int.
	allele_counts.assign(2, 0);
	allele_counts[0] = totals.reference;
	allele_counts[1] = totals.alternate;
	non_missing = totals.reference + totals.alternate;
	hom_reference = totals.hom_reference;
	heterozygous = totals.heterozygous;
	hom_alternate = totals.hom_alternate;
	return true;
}

void entry::get_genotype_counts(const vector<bool> &include_indv, const vector<bool> &include_genotype, unsigned int &out_N_hom1, unsigned int &out_N_het, unsigned int &out_N_hom2) const
{
	out_N_hom1 = 0; out_N_hom2 = 0; out_N_het = 0;
	pair<int, int> genotype;
	if (ALT.size() > 1)
		LOG.error("Tried to return the genotype counts of a non-biallelic SNP", 99);

	for (unsigned int ui=0; ui<N_indv; ui++)
	{
		if ((include_indv[ui] == true) && (include_genotype[ui] == true))
		{
			assert(parsed_GT[ui] == true);
			get_indv_GENOTYPE_ids(ui, genotype);
			if ((genotype.first > -1) && (genotype.second > -1))
			{
				if (genotype.first != genotype.second)
					out_N_het++;
				else if (genotype.first == 0)
					out_N_hom1++;
				else if (genotype.first == 1)
					out_N_hom2++;
				else
					LOG.error("Unknown allele in genotype", 98);
			}
		}
	}
}

void entry::get_multiple_genotype_counts(const vector<bool> &include_indv, const vector<bool> &include_genotype, vector<unsigned int> &out_N_hom, vector<unsigned int> &out_N_het) const
{
	out_N_hom.assign(ALT.size()+1, 0);
	out_N_het.assign(ALT.size()+1, 0);
	pair<int, int> genotype;

	for (unsigned int ui=0; ui<N_indv; ui++)
	{
		if ((include_indv[ui] == true) && (include_genotype[ui] == true))
		{
			assert(parsed_GT[ui] == true);
			get_indv_GENOTYPE_ids(ui, genotype);

			if (genotype.first == genotype.second)
			{
				if ((genotype.first >= 0) && ((unsigned int)genotype.first < out_N_hom.size()))
					out_N_hom[genotype.first]++;
			}
			else if ((genotype.first != -1) && (genotype.second != -1))
			{
				// Each valid allele contributes even when the other allele is out of range.
				if ((genotype.first >= 0) && ((unsigned int)genotype.first < out_N_het.size()))
					out_N_het[genotype.first]++;
				if ((genotype.second >= 0) && ((unsigned int)genotype.second < out_N_het.size()))
					out_N_het[genotype.second]++;
			}
		}
	}
}

// Return the counts of homozygote1, heterozygotes, and homozygote2
void entry::get_genotype_counts(unsigned int &out_N_hom1, unsigned int &out_N_het, unsigned int &out_N_hom2) const
{
	get_genotype_counts(include_indv, include_genotype, out_N_hom1, out_N_het, out_N_hom2);
}

void entry::get_POS_binary(vector<char> &out) const
{
	out.resize(sizeof(uint32_t));
	uint32_t pos = POS - 1;
	memcpy(&out[0], &pos, sizeof(pos));
}

void entry::get_rlen(vector<char> &out) const
{
	out.resize(sizeof(int32_t));
	int32_t rlen;
	if (REF != "" and REF != "." and REF != " ")
		rlen = (int32_t)REF.length();
	else
		rlen = (int32_t)0;
	memcpy(&out[0], &rlen, sizeof(rlen));
}

void entry::get_QUAL_binary(vector<char> &out) const
{
	out.resize(sizeof(float));
	float qual = (float)QUAL;
	memcpy(&out[0], &qual, sizeof(qual));
}

void entry::get_n_allele_info(vector<char> &out) const
{
	out.resize(sizeof(uint32_t));
	uint32_t n_allele_info = (uint32_t)ALT.size() + 1;
	uint32_t n_info = (uint32_t)(INFO.size()-N_INFO_removed);

	n_allele_info = n_allele_info << 16;
	n_allele_info = n_allele_info | n_info;

	memcpy(&out[0], &n_allele_info, sizeof(n_allele_info));
}

void entry::get_n_fmt_sample(vector<char> &out) const
{
	out.resize(sizeof(uint32_t));
	uint32_t n_fmt_sample = (uint32_t)(FORMAT.size()-N_FORMAT_removed);
	uint32_t n_sample = (uint32_t)N_indv;

	n_fmt_sample = n_fmt_sample << 24;
	n_fmt_sample = n_fmt_sample | n_sample;

	memcpy(&out[0], &n_fmt_sample, sizeof(n_fmt_sample));
}

void entry::get_ID_binary(vector<char> &out)
{
	make_typed_string(out, ID, true );
}

void entry::get_ALLELES_binary(vector<char> &out)
{
	vector<char> tmp;
	out.resize(0);

	make_typed_string(tmp, REF, true );
	out.insert(out.end(), tmp.begin(), tmp.end());

	for (unsigned int ui=0; ui<ALT.size(); ui++)
	{
		tmp.resize(0);
		make_typed_string(tmp, ALT[ui], true );
		out.insert(out.end(), tmp.begin(), tmp.end());
	}
}
