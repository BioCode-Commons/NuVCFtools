#ifndef NUVCF_STATS_FILE_STAGE_H
#define NUVCF_STATS_FILE_STAGE_H

#include "stats_record.h"
#include <atomic>
#include <cstdio>
#include <memory>
#include <sys/resource.h>
#include <sys/statvfs.h>
#include <unistd.h>

inline void stats_output_header(std::ostream& out, stats_output_kind kind, bool suppress)
{
    if (kind == stats_output_kind::hardy) {
        out << hwe_output_header() << std::endl;
    } else if (kind == stats_output_kind::site_missing) {
        out << "CHR\tPOS\tN_DATA\tN_GENOTYPE_FILTERED\tN_MISS\tF_MISS" << std::endl;
    } else if (kind == stats_output_kind::site_pi) {
        out << "CHROM\tPOS\tPI" << std::endl;
    } else if (kind == stats_output_kind::site_depth || kind == stats_output_kind::site_mean_depth) {
        out << "CHROM\tPOS\t";
        if (kind == stats_output_kind::site_mean_depth) out << "MEAN_DEPTH\tVAR_DEPTH" << std::endl;
        else out << "SUM_DEPTH\tSUMSQ_DEPTH" << std::endl;
    } else {
        out << "CHROM\tPOS\tN_ALLELES\tN_CHR\t{";
        if (!suppress) out << "ALLELE:";
        out << (kind == stats_output_kind::counts ? "COUNT}\n" : "FREQ}\n");
    }
}

namespace stats_file_stage
{
// Only formatted results are staged on disk. Each slot retains at most one
// bounded output row and formatter state, independent of the number of sites.
struct part
{
    FILE* body;
    std::string prefix;
    unsigned int rows;
    hwe_record_result record;
    part() : body(NULL), rows(0), record() {}
    ~part() { if (body) fclose(body); }
private:
    part(const part&);
    part& operator=(const part&);
};

class transaction
{
    const parameters& params;
    const std::vector<bool>& included;
    const stats_output_kind kind;
    const hwe_parallel::processor formatter;
    const bool all_samples, filtered_depth;
    std::vector<std::unique_ptr<part> > parts;
    std::atomic<uint64_t> used;
    uint64_t limit;
    std::ostringstream model;

    bool format(unsigned slot, const char* row, size_t size)
    {
        part& p = *parts[slot];
        if (p.rows == std::numeric_limits<unsigned int>::max()) return false;
        if (formatter) formatter(row, size, p.record);
        else if (kind == stats_output_kind::site_depth || kind == stats_output_kind::site_mean_depth)
            p.record.output_valid = format_stats_depth_record(row, size, params, included,
                filtered_depth, kind == stats_output_kind::site_mean_depth,
                model.flags(), model.precision(), model.getloc(), p.record.output_text);
        else if (kind == stats_output_kind::site_missing)
            format_filtered_missingness_record(row, size, params, included, p.record,
                model.flags(), model.precision(), model.getloc(), all_samples);
        else
            format_filtered_count_record(row, size, params, included, p.record,
                kind, params.suppress_allele_output, model.flags(), model.precision(),
                model.getloc(), all_samples);
        if (!p.record.output_valid || p.record.output_text.size() > 8192) return false;
        const uint64_t bytes = p.record.output_text.size() + (kind == stats_output_kind::projection ? sizeof(uint32_t) : 0);
        if (used.fetch_add(bytes, std::memory_order_relaxed)+bytes > limit) return false;
        ++p.rows;
        return true;
    }


    // Every row is already validated and formatted. Copy each crossing row
    // before its range body; both streams are private until the scan succeeds.
    bool publish_text_blocks(std::ostream& out)
    {
        char buffer[65536];
        uint64_t copied = 0;
        for (const auto& p : parts) {
            out.write(p->prefix.data(), p->prefix.size());
            if (!out) return false;
            copied += p->prefix.size();
            if (!p->body) continue;
            size_t count;
            while ((count = fread(buffer, 1, sizeof(buffer), p->body)) != 0) {
                out.write(buffer, count);
                if (!out) return false;
                copied += count;
            }
            if (ferror(p->body)) return false;
        }
        out.flush();
        // A premature EOF can lack an error flag. Account for every staged
        // byte, including boundary rows, before committing the input cursor.
        return out && copied == used.load(std::memory_order_relaxed);
    }


public:
    transaction(const parameters& options, const std::vector<bool>& samples,
                stats_output_kind output_kind, const hwe_parallel::processor& format_row = hwe_parallel::processor())
        : params(options), included(samples), kind(output_kind), formatter(format_row),
          all_samples((unfiltered_stats_records(options) || quality_depth_filters_only(options)) &&
            std::find(samples.begin(), samples.end(), false) == samples.end()),
          filtered_depth(quality_depth_filters_only(options)), used(0), limit(0) {}

    bool open(unsigned threads, const std::string& output)
    {
        // Unlink immediately: rejected work and abnormal exits leave no named
        // result files. Use the output filesystem so free-space checks apply.
        for (unsigned i=0; i<=threads; ++i) {
            std::unique_ptr<part> p(new part);
            if (i < threads) {
                std::string pattern = output+".range.XXXXXX";
                std::vector<char> path(pattern.begin(), pattern.end());
                path.push_back('\0');
                int fd = mkstemp(path.data());
                if (fd < 0) return false;
                if (unlink(path.data()) != 0) { ::close(fd); return false; }
                p->body = fdopen(fd, "w+b");
                if (!p->body) { ::close(fd); return false; }
                if (!i) {
                    struct statvfs fs;
                    if (fstatvfs(fd, &fs) != 0) return false;
                    // Cap this optional attempt at 8 GiB and one eighth of
                    // available disk space; exhaustion replays the old path.
                    const uint64_t cap = uint64_t(8)*1024*1024*1024;
                    const uint64_t blocks = fs.f_bavail/8;
                    limit = fs.f_frsize && blocks > cap/fs.f_frsize
                        ? cap : blocks*fs.f_frsize;
                    // A private file must not trigger SIGXFSZ before the
                    // ordinary writer can leave its observable output prefix.
                    struct rlimit file_size;
                    if (getrlimit(RLIMIT_FSIZE, &file_size) != 0) return false;
                    if (file_size.rlim_cur != RLIM_INFINITY) {
                        size_t header_size = 0;
                        if (kind != stats_output_kind::projection) {
                            std::ostringstream header;
                            stats_output_header(header, kind, params.suppress_allele_output);
                            header_size = header.str().size();
                        }
                        if (file_size.rlim_cur <= header_size) return false;
                        limit = std::min<uint64_t>(limit, file_size.rlim_cur - header_size);
                    }
                    if (!limit) return false;
                }
            }
            parts.push_back(std::move(p));
        }
        return true;
    }

    bool interior(unsigned slot, const char* row, size_t size)
    {
        if (!format(slot, row, size)) return false;
        part& p = *parts[slot];
        if (kind == stats_output_kind::projection) {
            const uint32_t size_on_disk = static_cast<uint32_t>(p.record.output_text.size());
            if (fwrite(&size_on_disk, sizeof(size_on_disk), 1, p.body) != 1) return false;
        }
        return fwrite(p.record.output_text.data(), 1, p.record.output_text.size(),
            p.body) == p.record.output_text.size();
    }

    bool boundary(unsigned slot, const char* row, size_t size)
    {
        if (!format(slot, row, size)) return false;
        parts[slot]->prefix = parts[slot]->record.output_text;
        return true;
    }

    bool seal(unsigned int& rows)
    {
        uint64_t total = 0;
        char buffer[65536];
        for (const auto& p : parts) {
            total += p->rows;
            if (total > std::numeric_limits<unsigned int>::max()) return false;
            if (!p->body) continue;
            if (fflush(p->body) != 0 || fseeko(p->body, 0, SEEK_SET) != 0) return false;
            while (fread(buffer, 1, sizeof(buffer), p->body)) {}
            if (ferror(p->body) || fseeko(p->body, 0, SEEK_SET) != 0) return false;
        }
        rows = static_cast<unsigned int>(total);
        return true;
    }

    bool close()
    {
        bool valid = true;
        for (const auto& p : parts) if (p->body) {
            if (fclose(p->body) != 0) valid = false;
            p->body = NULL;
        }
        return valid;
    }

    // A range's crossing row precedes its interior. Replay only after every
    // worker has succeeded, so the owner accumulates sites in input order.
    bool consume_projections(const std::function<bool(const char*, size_t)>& consume)
    {
        char buffer[8192];
        for (const auto& p : parts) {
            unsigned int remaining = p->rows;
            if (!p->prefix.empty()) {
                if (!remaining || !consume(p->prefix.data(), p->prefix.size())) return false;
                --remaining;
            }
            if (!p->body && remaining) return false;
            while (remaining) {
                uint32_t size = 0;
                if (fread(&size, sizeof(size), 1, p->body) != 1 || !size || size > sizeof(buffer) ||
                    fread(buffer, 1, size, p->body) != size || !consume(buffer, size)) return false;
                --remaining;
            }
            if (p->body && (fgetc(p->body) != EOF || ferror(p->body))) return false;
        }
        return true;
    }

    bool publish(std::ostream& out)
    {
        // Window projections use consume_projections(); every other owner
        // publishes already formatted text after the complete scan succeeds.
        stats_output_header(out, kind, params.suppress_allele_output);
        return publish_text_blocks(out);
    }

};
}
#endif
