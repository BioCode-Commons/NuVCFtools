#include "bgzf_stats_scan.hpp"
#include "stats_file_stage.h"
#include "depth_file_fold.h"
#include "missingness_file_fold.h"
#include "bgzf_parallel.h"
#include "bgzf_input.h"
#include "optional_zlib_ng.h"
#include <limits>
#include <algorithm>
#include <cerrno>
#include <unistd.h>
/*
 * vcf_file.cpp
 *
 *  Created on: Dec 11, 2012
 *      Author: amarcketta
 */

#include "vcf_file.h"


namespace
{
bool separate_output(const std::string &input, const std::string &output, bool output_stream)
{
    struct stat source, destination;
    if (stat(input.c_str(), &source) != 0 || !S_ISREG(source.st_mode)) return false;
    if (output_stream)
    {
        if (fstat(STDOUT_FILENO, &destination) != 0) return false;
    }
    else
    {
        if (stat(output.c_str(), &destination) != 0) return errno == ENOENT;
    }
    return source.st_dev != destination.st_dev || source.st_ino != destination.st_ino;
}
}

vcf_file::vcf_file(const parameters &p, bool diff)
{
	have_stats_snapshot = stats_consumed = false;
	parallel_input = NULL;
	native_input = NULL;
	if (!diff)
	{
		filename = p.vcf_filename;
		compressed = p.vcf_compressed;
		stream = p.stream_in;
	}
	else
	{
		filename = p.diff_file;
		compressed = p.diff_file_compressed;
		stream = false;
	}

	gzMAX_LINE_LEN = 0;
	N_entries = 0; N_kept_entries = 0;
	meta_data = header();

	if ((p.output_Tajima_D_bin_size > 0 || p.pi_window_size > 0 || p.output_HWE || p.output_het || p.output_freq || p.output_counts || p.output_site_missingness || p.output_site_pi || p.output_site_depth || p.output_site_mean_depth || p.output_indv_depth || p.output_indv_missingness) && compressed && !stream)
	{
		const int saved_errno = errno;
		have_stats_snapshot = stat(filename.c_str(), &stats_snapshot) == 0 && S_ISREG(stats_snapshot.st_mode);
		errno = saved_errno;
	}
	if (stream && compressed)
		open_gz();
	else if (stream)
	{
		char first = cin.peek();
		if (first == 0x1f)
			LOG.error("File starts with gzip magic string. Shouldn't you be using --gzvcf?\n");

		file_in = &std::cin;
	}
	else
		open();

	read_header();
	include_indv = vector<bool>(meta_data.N_indv,true);
}

vcf_file::~vcf_file()
{
	close();
}

void vcf_file::read_header()
{
	string line;
	unsigned int line_index = 0;
	line_index += meta_data.add_FILTER_descriptor("ID=PASS,Description=PASS", line_index);

	while (!eof())
	{
		read_line(line);
		if ((line.size() > 2) && (line[0] == '#'))
			if (line[1] == '#')
				meta_data.parse_meta(line, line_index);
			else
			{
				meta_data.parse_header(line);
				return;
			}
		else
			return;
	}
}

void vcf_file::print(const parameters &params)
{
	LOG.printLOG("Outputting VCF file...\n");

	string output_file = params.output_prefix + ".recode.vcf";
	streambuf * buf;
	ofstream temp_out;
	if (!params.stream_out)
	{
		temp_out.open(output_file.c_str(), ios::out);
		if (!temp_out.is_open()) LOG.error("Could not open VCF Output file: " + output_file, 3);
		buf = temp_out.rdbuf();
	}
	else
		buf = cout.rdbuf();

	ostream out(buf);
	for (unsigned int ui=0; ui<meta_data.lines.size(); ui++)
		out << meta_data.lines[ui] << endl;

	out << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
	if (meta_data.N_indv > 0)
		out << "\tFORMAT";
	for (unsigned int ui=0; ui<meta_data.N_indv; ui++)
		if (include_indv[ui])
			out << "\t" << meta_data.indv[ui];
	out << endl;

	vector<char> variant_line;
	entry * e = new vcf_entry(meta_data, include_indv);
	while(!eof())
	{
		get_entry(variant_line);
		e->reset(variant_line);
		N_entries += e->apply_filters(params);
		if(!e->passed_filters)
			continue;
		N_kept_entries++;
		e->parse_basic_entry(true, true, true);
		e->parse_full_entry(true);
		e->parse_genotype_entries(true,true,true,true);
		e->print(out, params.recode_INFO_to_keep, params.recode_all_INFO);
	}
	delete e;
}

void vcf_file::print_bcf(const parameters &params)
{
	LOG.printLOG("Outputting BCF file...\n");

	// Input and compression workers share the requested CPU budget.
	const int output_threads = params.bcf_threads -
		enable_parallel_input(params.bcf_threads, params.output_prefix + ".recode.bcf", params.stream_out);

	BGZF * out;
	if(!params.stream_out)
	{
		string output_file = params.output_prefix + ".recode.bcf";
		out = bgzf_open(output_file.c_str(), "w");
	}
	else
		out = bgzf_dopen(1, "w");

	if (output_threads > 1 && bgzf_set_threads(out, output_threads) != 0)
		LOG.error("Could not start requested BCF compression workers.", 12);

	string header_str;
	uint32_t len_text = 0;
	vector<char> header;

	char magic[5] = {'B','C','F','\2', '\2'};
	bgzf_write(out, magic, 5);

	if (meta_data.has_idx)
	{
		LOG.warning("VCF file contains IDX values in header. These are being removed for conversion to BCF.");
		meta_data.reprint();
		meta_data.reparse();
	}
	for (unsigned int ui=0; ui<meta_data.lines.size(); ui++)
	{
		for (unsigned int uj=0; uj<meta_data.lines[ui].length(); uj++)
			header.push_back( meta_data.lines[ui][uj] );
		header.push_back('\n');
	}

	if (meta_data.has_contigs == false)
	{
		vector<string> contig_vector;
		get_contigs(params.contigs_file, contig_vector);

		for(unsigned int ui=0; ui<contig_vector.size(); ui++)
		{
			meta_data.add_CONTIG_descriptor(contig_vector[ui].substr(10, contig_vector[ui].size()-8),int(ui));
			for(unsigned int uj=0; uj<contig_vector[ui].size(); uj++)
				header.push_back(contig_vector[ui][uj]);
			header.push_back('\n');
		}
	}

	header_str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
	if (meta_data.N_indv > 0)
		header_str += "\tFORMAT";

	for (unsigned int ui=0; ui<meta_data.N_indv; ui++)
		if (include_indv[ui])
		{
			header_str += "\t";
			header_str += meta_data.indv[ui];
		}
	header_str += "\n";

	for (unsigned int ui=0; ui<header_str.length(); ui++)
		header.push_back( header_str[ui] );

	header.push_back( '\0' );
	len_text = header.size();

	bgzf_write(out, (char *)&len_text, sizeof(len_text) );
	bgzf_write(out, (char *)&header[0], len_text );

	vector<char> variant_line;
	vcf_entry *e = new vcf_entry(meta_data, include_indv);
	while(!eof())
	{
		get_entry(variant_line);
		e->reset(variant_line);
		N_entries += e->apply_filters(params);
		if(!e->passed_filters)
			continue;
		N_kept_entries++;
		e->parse_basic_entry(true, true, true);
		// Canonical GT-only rows can provide their BCF bytes and ploidy
		// directly. Unsupported spellings retain the general parser, including
		// its diagnostics and any fields needed by the normal encoding path.
		if (!e->prepare_GT_only_BCF())
			e->parse_genotype_entries(true,true,true,true);
		e->print_bcf(out, params.recode_INFO_to_keep, params.recode_all_INFO);
	}
	delete e;
	bgzf_close(out);
}

void vcf_file::open()
{
	struct stat buf;

	int i = stat(filename.c_str(), &buf);
	if (i != 0)
	{
		perror("stat error");
		LOG.error("Can't determine file type of " + filename);
	}
	if (!S_ISREG(buf.st_mode))
		LOG.error("Does not appear to be a regular file: " + filename);

	if (filename.substr(filename.size()-4) == ".bcf")
		LOG.error("Filename ends in '.bcf'. Shouldn't you be using --bcf?\n");

	if (!compressed)
	{
		if (filename.substr(filename.size()-3) == ".gz")
			LOG.error("Filename ends in '.gz'. Shouldn't you be using --gzvcf or --gzdiff?\n");
		file_tmp.open(filename.c_str(), ios::in);
		if (!file_tmp.is_open())
			LOG.error("Could not open VCF file: " + filename);

		file_in = &file_tmp;
	}
	else
		open_gz();
}

void vcf_file::open_gz()
{
	gzMAX_LINE_LEN = 1024*1024;
	gz_readbuffer = new char[gzMAX_LINE_LEN];

	if (stream)
		gzfile_in = gzdopen(fileno(stdin), "r");
	else
		gzfile_in = gzopen(filename.c_str(), "rb");

	if (gzfile_in == NULL)
		LOG.error("Could not open GZVCF file: " + filename);
	#ifdef ZLIB_VERNUM
		string tmp(ZLIB_VERSION);
		LOG.printLOG("Using zlib version: " + tmp + "\n");
		#if (ZLIB_VERNUM >= 0x1240)
			gzbuffer(gzfile_in, gzMAX_LINE_LEN); // Included in zlib v1.2.4 and makes things MUCH faster
		#else
			LOG.printLOG("Versions of zlib >= 1.2.4 will be *much* faster when reading zipped VCF files.\n");
		#endif
	#endif
	// Only regular files get the optional reader. Keep the original gzip
	// handle for replay, and retain its behavior for stdin and setup failures.
	const int saved_errno = errno;
	if (!stream) native_input = native_gzip_open(filename.c_str(), gzMAX_LINE_LEN);
	errno = saved_errno;
}

void vcf_file::close()
{
	native_gzip_close(native_input);
	native_input = NULL;
	delete parallel_input;
	parallel_input = NULL;
	if (compressed)
	{
		gzclose(gzfile_in);
		delete [] gz_readbuffer;
	}
}

bool vcf_file::eof()
{
	if (stats_consumed) return true;
	bool out;
	if (!compressed)
		out = file_in->eof();
	else if (parallel_input)
		out = parallel_input->eof();
	else if (native_input)
		out = native_gzip_eof(native_input);
	else
		out = gzeof(gzfile_in);
	return out;
}

void vcf_file::get_entry(vector<char> &out)
{
	out.resize(0);
	read_line(out);
}

entry* vcf_file::get_entry_object()
{
	return new vcf_entry(meta_data, include_indv);
}

void vcf_file::read_line(string &out)
{
	char * tmp;
	out = "";
	if (!compressed)
	{
		getline(*file_in, out);
		out.erase( out.find_last_not_of(" \t\n\r") + 1);	// Trim whitespace at end of line
	}
	else
	{
		bool again = true;
		while (again == true)
		{
			tmp = read_gz_chunk();
			if (tmp == NULL)
				return;

			out.append(gz_readbuffer);
			if ((strlen(gz_readbuffer) != gzMAX_LINE_LEN-1) || (gz_readbuffer[gzMAX_LINE_LEN-2] == '\n'))
				again = false;
		}
		out.erase( out.find_last_not_of(" \t\n\r") + 1);	// Trim whitespace at end of line (required in gzipped case!)
	}
}

void vcf_file::read_line(vector<char> &out)
{
	if (parallel_input)
	{
		const z_off_t start = parallel_input->tell();
		const int saved_errno = errno;
		if (parallel_input->read_line(out, gzMAX_LINE_LEN))
		{
			errno = saved_errno;
			return;
		}
		// The direct row was not published. Replay all bytes through the same
		// original gzip stream for long rows, embedded NULs or input failures.
		delete parallel_input;
		parallel_input = NULL;
		errno = saved_errno;
		gzseek(gzfile_in, start, SEEK_SET);
	}

	if (compressed)
	{
		out.clear();
		for (;;)
		{
			if (read_gz_chunk() == NULL) return;
			// Match the string reader's C-string semantics, including embedded
			// NULs, without copying the assembled row through another string.
			const size_t length = strlen(gz_readbuffer);
			out.insert(out.end(), gz_readbuffer, gz_readbuffer+length);
			if (length != gzMAX_LINE_LEN-1 || gz_readbuffer[gzMAX_LINE_LEN-2] == '\n')
				break;
		}
		// A failed read above intentionally returns before trimming a partial
		// row, just as read_line(string&) does.
		while (!out.empty())
		{
			const char last = out.back();
			if (last != ' ' && last != '\t' && last != '\n' && last != '\r') break;
			out.pop_back();
		}
		return;
	}

	static string tmp;
	tmp="";
	out.resize(0);
	read_line(tmp);
	out.assign(tmp.begin(), tmp.end());
}

char *vcf_file::read_gz_chunk()
{
	if (parallel_input)
	{
		const z_off_t start = parallel_input->tell();
		const int saved_errno = errno;
		char *result = NULL;
		if (parallel_input->gets(gz_readbuffer, gzMAX_LINE_LEN, result))
		{
			errno = saved_errno;
			return result;
		}
		// Replay the entire unpublished read using the original gzip stream.
		// Do not reopen at the member where speculative reading stopped.
		delete parallel_input;
		parallel_input = NULL;
		errno = saved_errno;
		gzseek(gzfile_in, start, SEEK_SET);
	}
	if (native_input)
	{
		const std::int64_t start = native_gzip_tell(native_input);
		const int saved_errno = errno;
		char *result = native_gzip_gets(native_input, gz_readbuffer, gzMAX_LINE_LEN);
		if (native_gzip_error(native_input) == Z_OK ||
			start < 0 || start > std::numeric_limits<z_off_t>::max())
			return result;
		// Let system zlib handle a failing call, including its partial-read
		// and truncated-member behavior. No bytes from this call were published.
		native_gzip_close(native_input);
		native_input = NULL;
		errno = saved_errno;
		gzseek(gzfile_in, static_cast<z_off_t>(start), SEEK_SET);
	}
	return gzgets(gzfile_in, gz_readbuffer, gzMAX_LINE_LEN);
}

int vcf_file::enable_parallel_input(int thread_budget, const string &output_path, bool output_stream)
{
	if (!compressed || stream || thread_budget < 8 || parallel_input) return 0;
	const int saved_errno = errno;
	int error = Z_OK, reserved = 0;
	std::int64_t offset;
	bool at_end;
	if (native_input)
	{
		error = native_gzip_error(native_input);
		offset = native_gzip_tell(native_input);
		at_end = native_gzip_eof(native_input);
	}
	else
	{
		gzerror(gzfile_in, &error);
		offset = gztell(gzfile_in);
		at_end = gzeof(gzfile_in);
	}
	if (error == Z_OK && !at_end && offset >= 0 &&
		offset <= std::numeric_limits<z_off_t>::max() &&
		separate_output(filename, output_path, output_stream))
	{
		const int readers = std::min(7, thread_budget/2-1);
		parallel_input = parallel_bgzf_input::open_validated(filename, static_cast<z_off_t>(offset),
			readers, thread_budget-1);
		if (parallel_input)
		{
			native_gzip_close(native_input);
			native_input = NULL;
			reserved = readers;
		}
	}
	errno = saved_errno;
	return reserved;
}

bool vcf_file::stats_range_start(const parameters& params, const string& output, int64_t& start)
{
    if (!have_stats_snapshot || parallel_input || stats_consumed || N_entries || N_kept_entries ||
        params.stream_out || include_indv.empty() || include_indv.size() > hwe_parallel::batch_bytes ||
        !(unfiltered_stats_records(params) || quality_depth_filters_only(params))) return false;
    struct stat current, destination;
    // Special destinations retain their original stream semantics.
    if (stat(output.c_str(), &destination) == 0) {
        if (!S_ISREG(destination.st_mode)) return false;
    } else if (errno != ENOENT) return false;
    int error = Z_OK;
    start = native_input ? native_gzip_tell(native_input) : gztell(gzfile_in);
    if (native_input) error = native_gzip_error(native_input);
    else gzerror(gzfile_in, &error);
    return start > 0 && !eof() && error == Z_OK && separate_output(filename, output, false) &&
        stat(filename.c_str(), &current) == 0 && stats_bgzf::same_snapshot(stats_snapshot, current);
}

// Keep the original input cursor at the header until the complete speculative
// scan, ordered staging, and publication succeed. A failure closes any output;
// the ordinary path then reopens it with truncation and replays from that cursor.
bool vcf_file::output_stats_ranges(const parameters& params,
    const string& output, stats_output_kind kind, const counted_processor& formatter)
{
    const int requested_threads = kind == stats_output_kind::hardy ? params.hwe_threads : params.stats_threads;
    if (kind != stats_output_kind::frequency && kind != stats_output_kind::counts &&
        kind != stats_output_kind::site_missing && kind != stats_output_kind::site_pi &&
        kind != stats_output_kind::hardy) return false;
    if (kind == stats_output_kind::hardy && !formatter) return false;
    // A single reader can count directly from decoded BGZF records too. Keep
    // the same bounded transaction and publication rules as the range workers.
    if (requested_threads < 1 || requested_threads > 16) return false;
    stats_bgzf::detail::errno_guard saved_errno;
    try {
        int64_t start = 0;
        if (!stats_range_start(params, output, start)) return false;
        struct stat current;
        stats_file_stage::transaction stage(params, include_indv, kind, formatter);
        const unsigned threads = static_cast<unsigned>(requested_threads);
        if (!stage.open(threads, output)) return false;
        auto interior = [&](unsigned slot, const char* row, size_t size) {
            return stage.interior(slot, row, size);
        };
        auto boundary = [&](unsigned slot, const char* row, size_t size) {
            return stage.boundary(slot, row, size);
        };
        unsigned int rows = 0;
        const bool scanned = threads == 1
            ? stats_bgzf::scan_ordered(filename, static_cast<uint64_t>(start), interior, stats_snapshot)
            : stats_bgzf::scan(filename, static_cast<uint64_t>(start), threads,
                interior, boundary, &stats_snapshot);
        if (!scanned || !stage.seal(rows) || stat(filename.c_str(), &current) != 0 ||
            !stats_bgzf::same_snapshot(stats_snapshot, current)) return false;
        std::ofstream result(output.c_str(), std::ios::out);
        if (!result.is_open() || !stage.publish(result)) return false;
        result.close();
        if (!result) return false;
        if (!stage.close()) return false;
        N_entries = N_kept_entries = rows;
        stats_consumed = true;
        return true;
    } catch (const std::exception&) {
        // Allocation, temporary-file or worker setup failures replay normally.
        return false;
    }
}

// Private per-sample integer counters share the validated BGZF scanner.
// Results stay unpublished until every range and exactness check succeeds.
template <typename Slot, typename Process, typename Commit>
bool vcf_file::fold_individual_records(const parameters &params, const string &output,
    Process process, Commit commit)
{
    const unsigned int samples = meta_data.N_indv;
    const size_t counter_bytes = std::max(sizeof(uint64_t)+sizeof(unsigned int),
        2*sizeof(unsigned int)+sizeof(int));
    // At most 1 MiB of sample arrays per slot (16 MiB for all 16 slots).
    // Reader buffers and merged output arrays are bounded separately.
    if (params.stats_threads < 1 || params.stats_threads > 16 || !samples ||
        samples != include_indv.size() || samples > depth_parallel::batch_bytes/counter_bytes)
        return false;
    stats_bgzf::detail::errno_guard saved_errno;
    try
    {
        int64_t start = 0;
        if (!stats_range_start(params, output, start)) return false;
        const unsigned int threads = static_cast<unsigned int>(params.stats_threads);
        vector<Slot> parts;
        parts.reserve(threads);
        for (unsigned int i=0; i<threads; ++i) parts.emplace_back(samples);
        auto row = [&](unsigned int slot, const char *bytes, size_t size)
        {
            return process(parts[slot], bytes, size);
        };
        // Seam callbacks run after every worker joins, so slot zero is free.
        // These integer totals are commutative; no second reader is needed.
        auto boundary = [&](unsigned int, const char *bytes, size_t size)
        {
            return row(0, bytes, size);
        };
        const bool scanned = threads == 1
            ? stats_bgzf::scan_ordered(filename, static_cast<uint64_t>(start), row, stats_snapshot)
            : stats_bgzf::scan(filename, static_cast<uint64_t>(start), threads,
                row, boundary, &stats_snapshot);
        struct stat current;
        unsigned int sites = 0;
        if (!scanned || stat(filename.c_str(), &current) != 0 ||
            !stats_bgzf::same_snapshot(stats_snapshot, current) || !commit(parts, sites)) return false;
        N_entries = N_kept_entries = sites;
        stats_consumed = true;
        return true;
    }
    catch (const std::exception &) { return false; }
}

bool vcf_file::fold_individual_depth(const parameters &params, const string &output,
    bool filtered, vector<double> &sums, vector<int> &counts)
{
    // INT_MAX squared bounds each partial integer sum only on <=32-bit int.
    if (std::numeric_limits<int>::digits > 31) return false;
    typedef depth_file_fold::partial slot;
    return fold_individual_records<slot>(params, output,
        [&](slot &part, const char *bytes, size_t size) {
            return part.add_row(bytes, size, meta_data.N_indv, params, filtered);
        },
        [&](const vector<slot> &parts, unsigned int &sites) {
            return depth_file_fold::finish(parts, include_indv, sums, counts, sites);
        });
}

bool vcf_file::fold_individual_missingness(const parameters &params, const string &output,
    vector<unsigned int> &missing, vector<unsigned int> &called,
    vector<unsigned int> &rejected)
{
    typedef missingness_file_fold::partial slot;
    const bool all_samples_unfiltered = unfiltered_stats_records(params) &&
        std::find(include_indv.begin(), include_indv.end(), false) == include_indv.end();
    return fold_individual_records<slot>(params, output,
        [&](slot &part, const char *bytes, size_t size) {
            return part.add_row(bytes, size, params, include_indv, all_samples_unfiltered);
        },
        [&](const vector<slot> &parts, unsigned int &sites) {
            // Unsigned totals have the same addition semantics as the legacy loop.
            sites = 0;
            for (const slot &part : parts)
            {
                sites += part.sites;
                for (size_t sample=0; sample<called.size(); ++sample)
                    if (include_indv[sample])
                    {
                        missing[sample] += part.missing[sample];
                        // Unfiltered sparse rows give every selected sample one observation.
                        const unsigned observed = part.shared_sites+part.called[sample];
                        called[sample] += observed;
                        rejected[sample] += part.sites-observed;
                    }
            }
            return true;
        });
}
