#ifndef NUVCF_BGZF_PROJECTION_STAGE_H
#define NUVCF_BGZF_PROJECTION_STAGE_H

#include <atomic>
#include <cstdio>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>
#include <sys/statvfs.h>
#include <sys/stat.h>

// Private, ordered byte streams. The renderer bounds each record separately.
namespace bgzf_projection {
enum { max_record_bytes = 8192 };
struct part {
    FILE* file;
    std::unique_ptr<char[]> buffer;
    std::uint64_t bytes, records;
    part() : file(NULL), bytes(0), records(0) {}
    ~part() { if (file) fclose(file); }
};
class stage {
    std::string directory;
    std::vector<std::unique_ptr<part> > parts;
    std::atomic<std::uint64_t> used;
    std::uint64_t limit;
public:
    stage() : used(0), limit(0) {}
    static std::string name(unsigned index) { return "part-"+std::to_string(index); }
    bool open(const std::string& dir, unsigned threads) {
        directory=dir;
        // Each crossing row precedes its range interior. The last slot holds
        // the final crossing row, matching stats_bgzf::scan callback order.
        for (unsigned i=0;i<2*threads+1;++i) {
            std::unique_ptr<part> p(new part);
            p->file=fopen((dir+"/"+name(i)).c_str(),"w+b");
            if (!p->file) return false;
            // Rich sample projections are typically one filesystem block per
            // VCF row. Batch those writes while keeping per-worker RAM fixed.
            const size_t buffer_size=256*1024;
            p->buffer.reset(new char[buffer_size]);
            if (setvbuf(p->file,p->buffer.get(),_IOFBF,buffer_size)!=0) return false;
            if (!i) {
                struct statvfs fs;
                if (fstatvfs(fileno(p->file),&fs)!=0) return false;
                const std::uint64_t cap=std::uint64_t(8)*1024*1024*1024;
                const std::uint64_t blocks=fs.f_bavail/8;
                limit=fs.f_frsize && blocks>cap/fs.f_frsize ? cap : blocks*fs.f_frsize;
                if (!limit) return false;
            }
            parts.push_back(std::move(p));
        }
        return true;
    }
    bool append(unsigned slot, bool crossing, const std::string& text) {
        const unsigned index=2*slot+(crossing?0:1);
        if (index>=parts.size() || text.size()>max_record_bytes) return false;
        part& p=*parts[index];
        const std::uint64_t bytes=text.size();
        if (used.fetch_add(bytes,std::memory_order_relaxed)+bytes>limit) return false;
        if (fwrite(text.data(),1,bytes,p.file)!=bytes) return false;
        p.bytes+=bytes; ++p.records;
        return true;
    }
    bool seal() {
        std::uint64_t total=0;
        for (const auto& p:parts) {
            struct stat info;
            if (fflush(p->file)!=0 || fstat(fileno(p->file),&info)!=0 ||
                info.st_size<0 || static_cast<std::uint64_t>(info.st_size)!=p->bytes)
                return false;
            if (fclose(p->file)!=0) { p->file=NULL; return false; }
            p->file=NULL; total+=p->bytes;
        }
        if (total!=used.load(std::memory_order_relaxed)) return false;
        FILE* manifest=fopen((directory+"/manifest").c_str(),"wb");
        if (!manifest) return false;
        bool valid=true;
        for (unsigned i=0;i<parts.size();++i)
            if (fprintf(manifest,"%u %llu %llu\n",i,
                static_cast<unsigned long long>(parts[i]->bytes),
                static_cast<unsigned long long>(parts[i]->records))<0) valid=false;
        if (fclose(manifest)!=0) valid=false;
        return valid;
    }
};
}
#endif
