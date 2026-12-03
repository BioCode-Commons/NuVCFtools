bin_PROGRAMS = vcftools nuvcf-subset-native
libexec_PROGRAMS = nuvcf-validator-native nuvcf-query-native

nuvcf_subset_native_SOURCES = nuvcf_subset_native.cpp
nuvcf_validator_native_SOURCES = nuvcf_validator_native.cpp
nuvcf_validator_native_CXXFLAGS = $(AM_CXXFLAGS) -pthread
nuvcf_validator_native_LDFLAGS = -pthread

# Compile native input in isolation: even a prefix containing compatibility
# zlib headers must not change the headers seen by the existing writers.
noinst_LIBRARIES = libvcf_input_ng.a
libvcf_input_ng_a_SOURCES = optional_zlib_ng.cpp optional_zlib_ng.h
libvcf_input_ng_a_CPPFLAGS = $(ZLIB_NG_CFLAGS) $(LIBDEFLATE_CFLAGS)

vcftools_CPPFLAGS = $(ZLIB_CFLAGS)
vcftools_LDADD = libvcf_input_ng.a $(ZLIB_NG_LIBS) $(LIBDEFLATE_LIBS) $(ZLIB_LIBS)
vcftools_CXXFLAGS = $(AM_CXXFLAGS) -pthread
vcftools_LDFLAGS = -pthread

vcftools_SOURCES = \
	bcf_entry.cpp \
	bcf_entry.h \
	bcf_entry_setters.cpp \
	bcf_file.cpp \
	bcf_file.h \
	bgzf.c \
	bgzf.h \
	bgzf_parallel.cpp \
	bgzf_parallel.h \
	bgzf_input.cpp \
	bgzf_input.h \
	bgzf_stats_scan.hpp \
	stats_file_stage.h \
	depth_file_fold.h quality_depth_fields.h sample_spans.h \
	missingness_file_fold.h \
	biallelic_gt_scan.h format_scan.h \
	depth_scan.h \
	depth_parallel.cpp \
	depth_parallel.h \
	dgeev.cpp \
	dgeev.h \
	entry.cpp \
	entry_filters.cpp \
	entry_getters.cpp \
	entry.h \
	entry_setters.cpp \
	gamma.cpp \
	gamma.h \
	header.cpp \
	header.h \
	hwe_parallel.cpp \
	hwe_parallel.h stats_record.h \
	khash.h \
	knetfile.c \
	knetfile.h \
	ld_bitsets.cpp \
	ld_bitsets.h \
	ld_chisq.h \
	relatedness_block.h \
	output_log.cpp \
	output_log.h \
	warning_cache.cpp \
	warning_cache.h \
	parameters.cpp \
	parameters.h \
	variant_file.cpp \
	variant_file_diff.cpp \
	variant_file_filters.cpp \
	variant_file_format_convert.cpp \
	variant_file.h \
	variant_file_output.cpp \
	variant_file_ld_parallel.cpp \
	tab_field_reader.h \
	vcf_entry.cpp \
	vcf_entry.h \
	vcf_entry_setters.cpp \
	vcf_file.cpp \
	vcf_file.h \
	vcftools.cpp \
	vcftools.h

dist_man_MANS = vcftools.1

check_PROGRAMS = ld-bitsets-test
TESTS = ld-bitsets-test
ld_bitsets_test_SOURCES = tests/ld_bitsets_test.cpp ld_bitsets.cpp ld_bitsets.h

EXTRA_DIST = tests/tab_field_reader_fuzz.cpp

check_PROGRAMS += relatedness-block-test
TESTS += relatedness-block-test
relatedness_block_test_SOURCES = tests/relatedness_block_test.cpp relatedness_block.h

nuvcf_query_native_SOURCES = nuvcf_query_native.cpp bgzf_projection_stage.h bgzf_stats_scan.hpp
nuvcf_query_native_CPPFLAGS = $(ZLIB_CFLAGS)
nuvcf_query_native_CXXFLAGS = $(AM_CXXFLAGS) -pthread
nuvcf_query_native_LDFLAGS = -pthread
nuvcf_query_native_LDADD = libvcf_input_ng.a $(ZLIB_NG_LIBS) $(LIBDEFLATE_LIBS) $(ZLIB_LIBS)
