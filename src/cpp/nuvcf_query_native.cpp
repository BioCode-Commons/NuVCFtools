#include "bgzf_stats_scan.hpp"
#include "bgzf_projection_stage.h"
#include <cstdio>
#include <fstream>
#if defined(__SSE2__)
#include <immintrin.h>
#endif
#include <cstdlib>
#include <sys/resource.h>

namespace {
struct prepared_input {
    std::uint64_t header_bytes;
    struct stat snapshot;
};
bool unlimited_files() {
    struct rlimit limit;
    return getrlimit(RLIMIT_FSIZE,&limit)==0 && limit.rlim_cur==RLIM_INFINITY;
}
bool prepare(const std::string& path,const std::string& dir) {
    stats_bgzf::detail::file_guard input(::open(path.c_str(),O_RDONLY));
    prepared_input state={};
    if (input.fd<0 || fstat(input.fd,&state.snapshot)!=0 ||
        !S_ISREG(state.snapshot.st_mode) || !unlimited_files()) return false;
    stats_bgzf::detail::buffered_input reader(input.fd,state.snapshot,0,state.snapshot.st_size);
    stats_bgzf::detail::decoder decoder;
    std::vector<unsigned char> compressed(stats_bgzf::detail::member_bytes),
        decoded(stats_bgzf::detail::member_bytes);
    std::string header,line;
    bool done=false;
    while (!done) {
        unsigned bytes=0; size_t size=0;
        if (!stats_bgzf::detail::read_member(reader,compressed.data(),bytes) ||
            !decoder.decode(compressed.data(),bytes,decoded.data(),size)) return false;
        for (size_t i=0;i<size;++i) {
            line+=static_cast<char>(decoded[i]); ++state.header_bytes;
            if (line.size()>stats_bgzf::detail::row_bytes ||
                state.header_bytes>16u*1024*1024) return false;
            if (decoded[i]!='\n') continue;
            if (line.empty() || line[0]!='#') return false;
            const bool columns=line.size()<2 || line[1]!='#';
            header+=line; line.clear();
            if (columns) { done=true;break; }
        }
    }
    if (!stats_bgzf::detail::unchanged_path(input.fd,path,state.snapshot)) return false;
    FILE* out=fopen((dir+"/header").c_str(),"wb");
    if (!out) return false;
    bool valid=fwrite(header.data(),1,header.size(),out)==header.size();
    if (fclose(out)!=0) valid=false;
    if (!valid) return false;
    out=fopen((dir+"/state").c_str(),"wb");
    if (!out) return false;
    valid=fwrite(&state,sizeof(state),1,out)==1;
    if (fclose(out)!=0) valid=false;
    return valid;
}
struct token {
    int column;
    std::string literal;
    token() : column(-1) {}
};
int hex(char c) {
    if (c>='0'&&c<='9')return c-'0';
    if (c>='a'&&c<='f')return c-'a'+10;
    return -1;
}
bool layout(int argc,char** argv,std::vector<token>& tokens) {
    if (argc>128) return false;
    size_t literal_bytes=0;
    for (int i=0;i<argc;++i) {
        token part;const std::string value(argv[i]);
        if (value.size()==2 && value[0]=='C' && value[1]>='0'&&value[1]<='7')
            part.column=value[1]-'0';
        else {
            if (value.empty() || value[0]!='L' || value.size()%2!=1) return false;
            for (size_t j=1;j<value.size();j+=2) {
                int a=hex(value[j]),b=hex(value[j+1]);
                if (a<0||b<0) return false;
                part.literal+=static_cast<char>(16*a+b);
            }
            literal_bytes+=part.literal.size();
            if (literal_bytes>bgzf_projection::max_record_bytes) return false;
        }
        tokens.push_back(std::move(part));
    }
    return true;
}
bool uppercase(std::string& value,bool symbolic) {
    for (size_t i=0;i<value.size();++i) {
        unsigned char c=value[i];
        if (c>=128) return false; // Perl's non-ASCII case rules retain its parser.
        if (symbolic && c=='<') {
            size_t end=value.find('>',i+1);
            if (end==std::string::npos) return false;
            i=end;continue;
        }
        if (c>='a'&&c<='z')value[i]=static_cast<char>(c-'a'+'A');
    }
    return true;
}
// FORMAT changes between records. Locate only the requested raw fields and
// leave numeric spelling, missing values, and genotype separators untouched.
struct sample_plan {
    std::vector<unsigned> columns;
    std::vector<token> repeat;
    std::string suffix;
    bool enabled = false;
    bool raw_depth_quality = false;
};
bool query_layout(int count, char** args, const std::string& dir,
                  std::vector<token>& site, sample_plan& samples) {
    int first=0;
    while (first<count && std::string(args[first])!="REPEAT") ++first;
    if (!layout(first,args,site)) return false;
    if (first==count) return true;
    samples.enabled=true;
    int i=first+1;
    for (;i<count && std::string(args[i])!="END";++i) {
        const std::string name(args[i]);
        token part;
        if (name=="GTR") part.column=0;
        else if (name=="DP") part.column=1;
        else if (name=="GQ") part.column=2;
        else {
            if (name.empty() || name[0]!='L' || !layout(1,args+i,samples.repeat)) return false;
            continue;
        }
        samples.repeat.push_back(part);
    }
    if (i==count) return false;
    const std::vector<token>& repeat=samples.repeat;
    samples.raw_depth_quality=repeat.size()==6 &&
        repeat[0].literal=="\t" && repeat[1].column==0 &&
        repeat[2].literal==":" && repeat[3].column==1 &&
        repeat[4].literal==":" && repeat[5].column==2;
    std::vector<token> tail;
    if (!layout(count-i-1,args+i+1,tail)) return false;
    for (const token& part:tail) {
        if (part.column>=0) return false;
        samples.suffix+=part.literal;
    }
    std::ifstream file(dir+"/samples");
    unsigned index;
    while (file>>index) {
        if (index<9 || (!samples.columns.empty() && index<=samples.columns.back()))
            return false;
        samples.columns.push_back(index);
    }
    return file.eof();
}

const char* skip_samples(const char* p,const char* end,unsigned count) {
#if defined(__SSE2__) && (defined(__GNUC__) || defined(__clang__))
    const __m128i tab=_mm_set1_epi8('\t');
    while (count && end-p>=16) {
        const __m128i word=_mm_loadu_si128(reinterpret_cast<const __m128i*>(p));
        unsigned mask=_mm_movemask_epi8(_mm_cmpeq_epi8(word,tab));
        const unsigned found=__builtin_popcount(mask);
        if (found>=count) {
            while (--count) mask &= mask-1;
            return p+__builtin_ctz(mask)+1;
        }
        count-=found;
        p+=16;
    }
#endif
    while (count--) {
        const char* tab=static_cast<const char*>(memchr(p,'\t',end-p));
        if (!tab) return NULL;
        p=tab+1;
    }
    return p;
}
// Skip sparse sample columns in 64-byte groups on supporting CPUs.
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
__attribute__((target("avx2,popcnt")))
const char* skip_samples_avx2(const char* p,const char* end,unsigned count) {
    const __m256i tab=_mm256_set1_epi8('\t');
    while (count && end-p>=32) {
        const __m256i bytes=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(p));
        unsigned tabs=_mm256_movemask_epi8(_mm256_cmpeq_epi8(bytes,tab));
        const unsigned found=__builtin_popcount(tabs);
        if (found>=count) {
            while (--count) tabs&=tabs-1;
            return p+__builtin_ctz(tabs)+1;
        }
        count-=found;
        p+=32;
    }
    return skip_samples(p,end,count);
}
__attribute__((target("avx512bw,avx512f,bmi2,popcnt")))
const char* skip_samples_wide(const char* p,const char* end,unsigned count) {
    while (count && end-p>=64) {
        const __m512i word=_mm512_loadu_si512(p);
        const uint64_t tabs=_mm512_cmpeq_epi8_mask(word,_mm512_set1_epi8('\t'));
        const unsigned found=__builtin_popcountll(tabs);
        if (found>=count) {
            const uint64_t selected=_pdep_u64(uint64_t(1)<<(count-1),tabs);
            return p+__builtin_ctzll(selected)+1;
        }
        count-=found;
        p+=64;
    }
    return skip_samples(p,end,count);
}
#endif
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
// GTR:DP:GQ can copy DP and GQ together when they are adjacent in FORMAT.
// For ordinary short samples, one byte mask names all required separators.
__attribute__((target("avx512bw,avx512f,bmi2,popcnt")))
void append_raw_triples(const sample_plan& plan,const char* p,const char* end,
                        int dp_index,std::string& out, size_t& emitted,const char*& next) {
    // Build short fields directly. Reserving and appending each separator
    // through std::string would repeat the same capacity checks per sample.
    char bytes[bgzf_projection::max_record_bytes];
    char* dest=bytes;
    const char* limit=bytes+sizeof(bytes)-out.size();
    // Number tabs once in monotonically increasing 64-byte chunks, even when
    // successive selected columns occupy the same chunk.
    const char* block=p;
    unsigned first_column=9;
    uint64_t block_tabs=0;
    unsigned tab_count=0;
    bool loaded=false;
    for (unsigned target:plan.columns) {
        if (target!=9) {
            while (end-block>=64) {
                if (!loaded) {
                    const __m512i bytes=_mm512_loadu_si512(block);
                    block_tabs=_mm512_cmpeq_epi8_mask(bytes,_mm512_set1_epi8('\t'));
                    tab_count=__builtin_popcountll(block_tabs);
                    loaded=true;
                }
                if (target-first_column<=tab_count) break;
                first_column+=tab_count;
                block+=64;
                loaded=false;
            }
            if (!loaded) break;
            const unsigned rank=target-first_column-1;
            p=block+__builtin_ctzll(_pdep_u64(uint64_t(1)<<rank,block_tabs))+1;
        }
        if (end-p<64) break;
        const __m512i word=_mm512_loadu_si512(p);
        const uint64_t tabs=_mm512_cmpeq_epi8_mask(word,_mm512_set1_epi8('\t'));
        if (!tabs) break;
        const unsigned width=__builtin_ctzll(tabs);
        const uint64_t before_tab=(uint64_t(1)<<width)-1;
        const uint64_t colons=_mm512_cmpeq_epi8_mask(word,_mm512_set1_epi8(':')) & before_tab;
        if (__builtin_popcountll(colons)<dp_index+1) break;
        const unsigned gt_size=__builtin_ctzll(colons);
        const unsigned dp_start=1+__builtin_ctzll(_pdep_u64(uint64_t(1)<<(dp_index-1),colons));
        const uint64_t after_gq=_pdep_u64(uint64_t(1)<<(dp_index+1),colons);
        const unsigned gq_end=after_gq?__builtin_ctzll(after_gq):width;
        const size_t tail_size=gq_end-dp_start;
        if (limit-dest<static_cast<ptrdiff_t>(2+gt_size+tail_size)) break;
        // Short diploid GT and adjacent depth:quality fit in two fixed-size
        // copies. The remaining bytes of the second copy are overwritten by
        // subsequent samples; only bytes before dest are published.
        if (gt_size==3 && tail_size<=8 && dp_start<=56 && limit-dest>=13) {
            *dest++='\t';
            std::memcpy(dest,p,4); // GT plus its original colon.
            dest+=4;
            std::memcpy(dest,p+dp_start,8);
            dest+=tail_size;
        } else {
            *dest++='\t';
            std::memcpy(dest,p,gt_size);
            dest+=gt_size;
            *dest++=':';
            std::memcpy(dest,p+dp_start,tail_size);
            dest+=tail_size;
        }
        p+=width+1;
        next=p;
        ++emitted;
    }
    out.append(bytes,dest-bytes);
}
#endif
typedef const char* (*skip_function)(const char*,const char*,unsigned);
skip_function choose_skip() {
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    if (__builtin_cpu_supports("avx512bw") && __builtin_cpu_supports("avx512f") &&
        __builtin_cpu_supports("popcnt") && __builtin_cpu_supports("bmi2"))
        return skip_samples_wide;
    if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("popcnt"))
        return skip_samples_avx2;
#endif
    return skip_samples;
}
bool append_samples(const char* format,const char* end,const sample_plan& plan,std::string& out) {
    const char* tab=static_cast<const char*>(memchr(format,'\t',end-format));
    if (!tab) return false;
    const char* tags[]={"GT","DP","GQ"};
    // The first occurrence matches Vcf::get_tag_index on duplicate tags.
    int indices[3]={-1,-1,-1}, last=-1;
    int index=0;
    for (const char* p=format;p<=tab;++index) {
        const char* next=static_cast<const char*>(memchr(p,':',tab-p));
        if (!next) next=tab;
        for (int i=0;i<3;++i)
            if (indices[i]<0 && next-p==2 && !memcmp(p,tags[i],2)) {
                indices[i]=index;
                last=index;
            }
        if (next==tab) break;
        p=next+1;
    }
    const char* cursor=tab+1;
    static const skip_function skip=choose_skip();
    unsigned column=9;
    size_t emitted=0;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    if (plan.raw_depth_quality && skip==skip_samples_wide && indices[0]==0 &&
        indices[1]>0 && indices[1]<62 && indices[2]==indices[1]+1) {
        append_raw_triples(plan,cursor,end,indices[1],out,emitted,cursor);
        if (out.size()>bgzf_projection::max_record_bytes) return false;
        if (emitted) column=plan.columns[emitted-1]+1;
    }
#endif
    for (;emitted<plan.columns.size();++emitted) {
        const unsigned target=plan.columns[emitted];
        if (!cursor) return false;
        cursor=skip(cursor,end,target-column);
        if (!cursor) return false;
        const char* stop=static_cast<const char*>(memchr(cursor,'\t',end-cursor));
        if (!stop) stop=end;
        const char* value[3]={".",".","."};
        size_t length[3]={1,1,1};
        for (int field=0;field<=last;++field) {
            const char* delimiter=static_cast<const char*>(memchr(cursor,':',stop-cursor));
            if (!delimiter) delimiter=stop;
            for (int i=0;i<3;++i)
                if (indices[i]==field) { value[i]=cursor;length[i]=delimiter-cursor; }
            if (delimiter==stop) break;
            cursor=delimiter+1;
        }
        for (const token& part:plan.repeat) {
            if (part.column<0) out+=part.literal;
            else out.append(value[part.column],length[part.column]);
        }
        if (out.size()>bgzf_projection::max_record_bytes) return false;
        cursor=stop==end?NULL:stop+1;
        column=target+1;
    }
    out+=plan.suffix;
    return out.size()<=bgzf_projection::max_record_bytes;
}

bool render(const char* row,size_t size,const std::vector<token>& plan,
            bool fold_case,const sample_plan& samples,std::string& result) {
    if (!size || row[0]=='#' || row[size-1]=='\t') return false;
    const char* end=row+size;const char* cursor=row;
    std::string columns[8];
    for (unsigned column=0;column<8;++column) {
        const char* tab=static_cast<const char*>(memchr(cursor,'\t',end-cursor));
        if (!tab && column<7) return false;
        const char* stop=tab?tab:end;
        if (memchr(cursor,'\0',stop-cursor)) return false;
        columns[column].assign(cursor,stop);
        cursor=tab?tab+1:end;
    }
    if (fold_case && (!uppercase(columns[3],false)||!uppercase(columns[4],true)))
        return false;
    result.clear();
    for (const token& part:plan) {
        const std::string& text=part.column<0?part.literal:columns[part.column];
        if (text.size()>bgzf_projection::max_record_bytes-result.size()) return false;
        result+=text;
    }
    return !samples.enabled || append_samples(cursor,end,samples,result);
}
bool project(const std::string& path,const std::string& dir,unsigned threads,
             bool fold_case,const std::vector<token>& plan,const sample_plan& samples) {
    if (!unlimited_files() || !threads || threads>16) return false;
    prepared_input state={};
    FILE* saved=fopen((dir+"/state").c_str(),"rb");
    if (!saved) return false;
    bool valid=fread(&state,sizeof(state),1,saved)==1 && fgetc(saved)==EOF && !ferror(saved);
    if (fclose(saved)!=0) valid=false;
    if (!valid) return false;
    bgzf_projection::stage stage;
    if (!stage.open(dir,threads)) return false;
    std::vector<std::string> result(threads+1);
    auto interior=[&](unsigned slot,const char* row,size_t size) {
        return render(row,size,plan,fold_case,samples,result[slot]) &&
            stage.append(slot,false,result[slot]);
    };
    auto boundary=[&](unsigned slot,const char* row,size_t size) {
        return render(row,size,plan,fold_case,samples,result[slot]) &&
            stage.append(slot,true,result[slot]);
    };
    valid=threads==1?stats_bgzf::scan_ordered(path,state.header_bytes,interior,state.snapshot):
        stats_bgzf::scan(path,state.header_bytes,threads,interior,boundary,&state.snapshot);
    return valid && stage.seal();
}
}
int main(int argc,char** argv) {
    try {
        if (argc==2 && std::string(argv[1])=="unlimited-files")
            return unlimited_files()?0:1;
        if (argc==4 && std::string(argv[1])=="prepare")
            return prepare(argv[2],argv[3])?0:1;
        if (argc>=6 && std::string(argv[1])=="project-raw") {
            const std::string workers(argv[4]),fold(argv[5]);
            if (workers.empty() || workers.size()>2 || workers.find_first_not_of("0123456789")!=std::string::npos ||
                (fold!="0"&&fold!="1"))return 1;
            std::vector<token> plan;
            sample_plan samples;
            if (!query_layout(argc-6,argv+6,argv[3],plan,samples)) return 1;
            return project(argv[2],argv[3],static_cast<unsigned>(atoi(argv[4])),fold=="1",plan,samples)?0:1;
        }
    } catch (...) {}
    return 1;
}
