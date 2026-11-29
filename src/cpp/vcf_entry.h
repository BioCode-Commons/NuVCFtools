/*
 * vcf_entry.h
 *
 *  Created on: Aug 19, 2009
 *      Author: Adam Auton
 *      ($Revision: 230 $)
 */

#ifndef VCF_ENTRY_H_
#define VCF_ENTRY_H_

#include "entry.h"
#include "tab_field_reader.h"
#include "output_log.h"
#include "header.h"

extern output_log LOG;

using namespace std;

class vcf_entry : public entry
{
public:
	vcf_entry(header &meta_data, vector<bool> &include_individual);
	~vcf_entry();

	void parse_basic_entry(bool parse_ALT=false, bool parse_FILTER=false, bool parse_INFO=false);
	void parse_full_entry(bool parse_FORMAT=true);
	void parse_genotype_entry(unsigned int indv, bool GT=false, bool GQ=false, bool DP=false, bool FT=false);
	void parse_genotype_entries(bool GT=false, bool GQ=false, bool DP=false, bool FT=false);
	void parse_kept_genotype_entries(bool GT=false, bool GQ=false, bool DP=false, bool FT=false);
	void parse_FORMAT();
	bool prepare_GT_only_BCF();
	bool try_get_raw_biallelic_diploid_counts(vector<int> &allele_counts, unsigned int &non_missing,
		unsigned int &hom_reference, unsigned int &heterozygous, unsigned int &hom_alternate) override;

	void reset(const vector<char> &data_line);
	void read_indv_generic_entry(unsigned int indv, const string &FORMAT_id, string &out);

	void set_ALT(const string &in);
	void set_FILTER(const string &FILTER_str);
	void set_FORMAT(const string &in);
	void set_INFO(const string &INFO_str);

	void add_FORMAT_entry(const string &in, unsigned int pos);

	void set_indv_GENOTYPE_and_PHASE(unsigned int indv, const string &in);
	void set_indv_GENOTYPE_and_PHASE(unsigned int indv, const pair<string, string> &genotype, char phase);
	void set_indv_GENOTYPE_and_PHASE(unsigned int indv, const pair<int, int> &genotype, char phase);
	void set_indv_GENOTYPE_alleles(unsigned int indv, const pair<string, string> &in);
	void set_indv_GENOTYPE_alleles(unsigned int indv, char a1, char a2);
	void set_indv_GENOTYPE_ids(unsigned int indv, const pair<int, int> &in);
	void set_indv_PHASE(unsigned int indv, char in);
	void set_indv_GQUALITY(unsigned int indv, double in);
	void set_indv_GFILTER(unsigned int indv, const string &in);

	void print(ostream &out, const set<string> &INFO_to_keep, bool keep_all_INFO=false);
	void print_bcf(BGZF* out, const set<string> &INFO_to_keep, bool keep_all_INFO=false);

	void filter_genotypes_by_depth(int min_depth, int max_depth);
	void filter_genotypes_by_quality(double min_genotype_quality);
	void filter_genotypes_by_filter_status(const set<string> &filter_flags_to_remove, bool remove_all = false);

private:
	void reset_span(const char *, size_t) override;
	depth_raw_probe get_depth_raw_probe() const override;
	static bool probe_depth_raw_record(const char *, size_t, unsigned int, depth_raw_values &);
	bool try_get_raw_depths(depth_raw_values &) override;
	bool adopt_raw_depths(const depth_raw_values &) override;
	hwe_raw_probe get_hwe_raw_probe() const override;
	static bool probe_hwe_raw_record(const char *, size_t, unsigned int, hwe_raw_counts &);
	bool adopt_hwe_raw_counts(const hwe_raw_counts &, bool inclusion_checked, bool gt_state_owned=false) override;
	bool try_get_raw_biallelic_diploid_counts_all_samples(vector<int> &allele_counts, unsigned int &non_missing,
		unsigned int &hom_reference, unsigned int &heterozygous, unsigned int &hom_alternate,
		bool gt_state_owned=false) override;
	bool count_raw_biallelic_diploid(vector<int> &allele_counts, unsigned int &non_missing,
		unsigned int &hom_reference, unsigned int &heterozygous, unsigned int &hom_alternate,
		bool inclusion_checked, bool gt_state_owned=false);
	void parse_genotype_batch(bool GT, bool GQ, bool DP, bool FT, bool kept_only);
	bool find_raw_diploid_GT(size_t &samples) const;
	void retain_raw_diploid_GT(size_t samples);
	bool decode_raw_diploid_GT();
	bool encode_raw_diploid_GT_FORMAT();
	bool encode_GT_only_FORMAT(bool infer_ploidy=false);
	tab_field_reader fields;
	bool FORMAT_schema_valid;
	// Mirrors true writes only for the CLI-owned HWE shortcut. Other callers
	// still inspect parsed_GT because subclasses may change that vector.
	bool GT_flags_written;
	string ALT_str, FILTER_str, INFO_str, FORMAT_str, QUAL_str;
	vector<string> GENOTYPE_str;
	string pending_GT_text;
	string pending_depth_text;
};

#endif /* VCF_ENTRY_H_ */
