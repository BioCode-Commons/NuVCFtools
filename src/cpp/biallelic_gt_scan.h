#ifndef NUVCF_BIALLELIC_GT_SCAN_H
#define NUVCF_BIALLELIC_GT_SCAN_H

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <initializer_list>
#include <vector>

// Older compilers and other architectures use the portable scanner below.
#if (defined(__x86_64__) || defined(__i386__)) && \
    ((defined(__clang__) && __clang_major__ >= 8) || (!defined(__clang__) && defined(__GNUC__) && __GNUC__ >= 8))
#include <immintrin.h>
#define NUVCF_X86_GT_TABS 1
#endif

namespace biallelic_gt_scan
{
const unsigned char missing_dosage = 255;

struct counts
{
    int called = 0, alternate = 0;
    unsigned phased_missing = 0;
};

// HWE uses only complete diploid calls for the three genotype counts.
struct genotype_counts
{
    unsigned hom_reference = 0, heterozygous = 0, hom_alternate = 0;
};

typedef bool (*missing_kernel)(const char*, const char*, size_t, counts&, std::vector<int>&);
typedef bool (*genotype_kernel)(const char*, const char*, size_t, counts&, genotype_counts&);

// A sample may have an arbitrary FORMAT tail. Only the initial diploid GT
// contributes to these unfiltered statistics.
inline bool add_sample(const char* field, const char* limit, counts& out,
                       unsigned char* dosage = NULL)
{
    if (limit-field < 3 || (limit-field > 3 && field[3] != ':')) return false;
    const char a=field[0], phase=field[1], b=field[2];
    if ((a!='0' && a!='1' && a!='.') || (b!='0' && b!='1' && b!='.') ||
        (phase!='/' && phase!='|')) return false;
    if (dosage)
        *dosage = (a=='.' || b=='.') ? missing_dosage : static_cast<unsigned char>((a=='1') + (b=='1'));
    out.called += (a!='.') + (b!='.');
    out.alternate += (a=='1') + (b=='1');
    out.phased_missing += phase=='|' && b=='.';
    return true;
}

inline bool finish(const char* field, const char* search, const char* end,
                   size_t remaining, counts& out, unsigned char* dosages = NULL)
{
    while (remaining > 1) {
        const char* tab=static_cast<const char*>(std::memchr(search,'\t',end-search));
        if (!tab || !add_sample(field,tab,out,dosages)) return false;
        if (dosages) ++dosages;
        field=search=tab+1;
        --remaining;
    }
    return remaining==1 && !std::memchr(search,'\t',end-search) && add_sample(field,end,out,dosages);
}

typedef bool (*dosage_kernel)(const char*, const char*, size_t, counts&, unsigned char*);
inline bool scalar_dosages(const char* field, const char* end, size_t samples, counts& out,
                           unsigned char* dosages)
{
    return finish(field, field, end, samples, out, dosages);
}

typedef bool (*kernel)(const char*, const char*, size_t, counts&);
inline bool scalar(const char* field, const char* end, size_t samples, counts& out)
{
    return finish(field,field,end,samples,out);
}

#ifdef NUVCF_X86_GT_TABS
// Each block is read once. A set bit identifies the end of one sample,
// including a sample whose genotype or FORMAT tail crosses a block boundary.
template<unsigned Width, typename TabMask>
__attribute__((always_inline)) inline bool scan_blocks(const char* field, const char* end,
    size_t remaining, counts& out, TabMask tab_mask)
{
    const char* block=field;
    while (static_cast<size_t>(end-block) >= Width) {
        uint64_t tabs=tab_mask(block);
        while (tabs) {
            const char* tab=block+__builtin_ctzll(tabs);
            if (remaining <= 1 || !add_sample(field,tab,out)) return false;
            field=tab+1;
            --remaining;
            tabs &= tabs-1;
        }
        block+=Width;
    }
    return finish(field,block,end,remaining,out);
}

__attribute__((target("sse2"))) inline uint32_t mask16(const char* p)
{
    const __m128i v=_mm_loadu_si128(reinterpret_cast<const __m128i*>(p));
    return _mm_movemask_epi8(_mm_cmpeq_epi8(v,_mm_set1_epi8('\t')));
}
__attribute__((target("sse2"))) inline bool sse2(const char* f,const char* e,size_t n,counts& out)
{
    return scan_blocks<16>(f,e,n,out,mask16);
}
// Masks are indexed by byte position. Only bytes belonging to the three
// genotype characters and their terminator need validation. Arbitrary FORMAT
// suffixes contribute only their tab delimiters.
struct byte_classes
{
    uint64_t tabs, colons, zeros, ones, dots, slashes, pipes, digits;
};

__attribute__((target("avx2,popcnt"))) inline byte_classes classify32(const char* data)
{
    const __m256i v = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(data));
    return {
        static_cast<uint32_t>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(v, _mm256_set1_epi8('\t')))),
        static_cast<uint32_t>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(v, _mm256_set1_epi8(':')))),
        static_cast<uint32_t>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(v, _mm256_set1_epi8('0')))),
        static_cast<uint32_t>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(v, _mm256_set1_epi8('1')))),
        static_cast<uint32_t>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(v, _mm256_set1_epi8('.')))),
        static_cast<uint32_t>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(v, _mm256_set1_epi8('/')))),
        static_cast<uint32_t>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(v, _mm256_set1_epi8('|')))),
        static_cast<uint32_t>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(
            _mm256_subs_epu8(_mm256_sub_epi8(v, _mm256_set1_epi8('0')), _mm256_set1_epi8(9)),
            _mm256_setzero_si256())))
    };
}

__attribute__((target("avx512f,avx512bw,popcnt"))) inline byte_classes classify64(const char* data)
{
    const __m512i v = _mm512_loadu_si512(data);
    return {
        _mm512_cmpeq_epi8_mask(v, _mm512_set1_epi8('\t')),
        _mm512_cmpeq_epi8_mask(v, _mm512_set1_epi8(':')),
        _mm512_cmpeq_epi8_mask(v, _mm512_set1_epi8('0')),
        _mm512_cmpeq_epi8_mask(v, _mm512_set1_epi8('1')),
        _mm512_cmpeq_epi8_mask(v, _mm512_set1_epi8('.')),
        _mm512_cmpeq_epi8_mask(v, _mm512_set1_epi8('/')),
        _mm512_cmpeq_epi8_mask(v, _mm512_set1_epi8('|')),
        _mm512_cmple_epu8_mask(_mm512_sub_epi8(v,_mm512_set1_epi8('0')),_mm512_set1_epi8(9))
    };
}

// Most samples at a variant have dosage zero. The caller's output array is
// initialized to zero once. A block need only write alternate or missing calls.
struct dosage_block_writer
{
    unsigned char* next;
    size_t remaining;
    uint64_t previous_ones, previous_dots;

    template<unsigned Width>
    bool store(const byte_classes& bytes, uint64_t last)
    {
        // Align both alleles at the second allele. The first may reside in
        // the preceding block, separated by the slash or pipe.
        const uint64_t first_one = (bytes.ones << 2) | previous_ones;
        const uint64_t first_dot = (bytes.dots << 2) | previous_dots;
        previous_ones = bytes.ones >> (Width-2);
        previous_dots = bytes.dots >> (Width-2);
        const size_t completed = static_cast<size_t>(__builtin_popcountll(last));
        if (completed > remaining) return false;
        const uint64_t missing = first_dot | bytes.dots;
        uint64_t changed = last & (first_one | bytes.ones | missing);
        while (changed) {
            const uint64_t bit = changed & -changed;
            // Earlier completed genotypes precede this sample in the VCF.
            const size_t sample = static_cast<size_t>(__builtin_popcountll(last & (bit-1)));
            next[sample] = (missing & bit) ? missing_dosage :
                static_cast<unsigned char>(((first_one & bit) != 0) + ((bytes.ones & bit) != 0));
            changed &= changed-1;
        }
        next += completed;
        remaining -= completed;
        return true;
    }
};

template<unsigned Width, typename Classify>
__attribute__((always_inline)) inline bool count_genotype_masks(const char* data,
    const char* end, size_t samples, counts& out, Classify classify, unsigned char* dosages = NULL, genotype_counts* genotypes = NULL,
    std::vector<int>* first_missing_ids = NULL)
{
    // The last field must contain at least a complete GT, even without a colon.
    if (!samples || end-data < 3 || std::memchr(end-3, '\t', 3)) return false;
    dosage_block_writer writer = {dosages, samples, 0, 0};
    if (dosages) std::memset(dosages, 0, samples);
    if (first_missing_ids) first_missing_ids->clear();
    uint64_t previous_tabs = 8; // Virtual tab immediately before the first sample.
    uint64_t previous_pipe = 0, previous_zero = 0, previous_one = 0;
    size_t delimiters = 0;
    unsigned int missing = 0, alternate = 0, phased_missing = 0;
    while (data < end) {
        const size_t available = static_cast<size_t>(end-data);
        const size_t size = available < Width ? available : Width;
        uint64_t live = ~uint64_t(0);
        byte_classes bytes;
        if (size == Width) {
            bytes = classify(data);
            if (Width < 64) live >>= 64-Width;
        } else {
            char tail[Width] = {};
            std::memcpy(tail, data, size);
            bytes = classify(tail);
            live >>= 64-size;
        }
        // Each tab starts an allele, phase, allele and optional terminator
        // at offsets 1..4. Carry the last four tabs through block boundaries.
        const uint64_t first = (bytes.tabs << 1) | (previous_tabs >> 3);
        const uint64_t phase = (bytes.tabs << 2) | (previous_tabs >> 2);
        const uint64_t last = (bytes.tabs << 3) | (previous_tabs >> 1);
        const uint64_t terminator = (bytes.tabs << 4) | previous_tabs;
        const uint64_t alleles = (first | last) & live;
        // Most sample prefixes in a population VCF are 0/0. Only examine
        // alternate alleles, missing copies and phasing in blocks that need them.
        // Missingness accepts any single-digit allele and needs no alternate count.
        const uint64_t known_called = first_missing_ids ? bytes.digits : bytes.zeros;
        const uint64_t nonzero_alleles = alleles & ~known_called;
        const uint64_t other_phases = phase & live & ~bytes.slashes;
        if (terminator & live & ~(bytes.tabs | bytes.colons)) return false;
        if (first_missing_ids) {
            uint64_t events = first & live & bytes.dots;
            // A tab ending the previous block starts a sample at byte zero.
            // Otherwise its first new sample is one beyond the current field.
            const size_t base = delimiters + 1 - ((previous_tabs >> 3) & 1);
            while (events) {
                const uint64_t event = events & -events;
                first_missing_ids->push_back(static_cast<int>(base + __builtin_popcountll(first & (event-1))));
                events &= events-1;
            }
        }
        delimiters += __builtin_popcountll(bytes.tabs);
        if (nonzero_alleles || other_phases) {
            if ((nonzero_alleles & ~(bytes.ones | bytes.dots)) ||
                (other_phases & ~bytes.pipes)) return false;
            alternate += __builtin_popcountll(nonzero_alleles & bytes.ones);
            missing += __builtin_popcountll(nonzero_alleles & bytes.dots);
            const uint64_t after_pipe = (bytes.pipes << 1) | previous_pipe;
            phased_missing += __builtin_popcountll(last & bytes.dots & after_pipe);
        }
        if (genotypes) {
            // Align the first allele with the second, even across a vector boundary.
            const uint64_t a0 = (bytes.zeros << 2) | previous_zero;
            const uint64_t a1 = (bytes.ones << 2) | previous_one;
            const uint64_t b0 = last & live & bytes.zeros;
            const uint64_t b1 = last & live & bytes.ones;
            genotypes->hom_reference += __builtin_popcountll(a0 & b0);
            genotypes->hom_alternate += __builtin_popcountll(a1 & b1);
            genotypes->heterozygous += __builtin_popcountll((a0 & b1) | (a1 & b0));
            previous_zero = bytes.zeros >> (Width-2);
            previous_one = bytes.ones >> (Width-2);
        }
        if (dosages && !writer.store<Width>(bytes, last & live)) return false;
        previous_tabs = bytes.tabs >> (Width-4);
        previous_pipe = data[size-1] == '|';
        data += size;
    }
    if (delimiters != samples-1 || (dosages && writer.remaining)) return false;
    out.called += static_cast<int>(2*samples - missing);
    out.alternate += static_cast<int>(alternate);
    out.phased_missing += phased_missing;
    return true;
}

__attribute__((target("avx2,popcnt"))) inline bool avx2(const char* f,const char* e,size_t n,counts& out)
{
    return count_genotype_masks<32>(f,e,n,out,classify32);
}
__attribute__((target("avx512f,avx512bw,popcnt"))) inline bool avx512(const char* f,const char* e,size_t n,counts& out)
{
    return count_genotype_masks<64>(f,e,n,out,classify64);
}

__attribute__((target("avx2,popcnt"))) inline bool avx2_dosages(const char* f, const char* e,
    size_t n, counts& out, unsigned char* dosages)
{
    return count_genotype_masks<32>(f, e, n, out, classify32, dosages);
}
__attribute__((target("avx512f,avx512bw,popcnt"))) inline bool avx512_dosages(const char* f,
    const char* e, size_t n, counts& out, unsigned char* dosages)
{
    return count_genotype_masks<64>(f, e, n, out, classify64, dosages);
}
// Rich population VCFs contain many reference calls. Validate a whole
// block's ordinary "0/0:" prefixes and count the remaining genotypes only.
struct common_reference_mask { uint64_t tabs, common; };

__attribute__((target("avx512f,avx512bw"))) inline common_reference_mask common64(const char* data)
{
    const __m512i a = _mm512_loadu_si512(data);
    const __m512i b = _mm512_loadu_si512(data+1);
    const __m512i c = _mm512_loadu_si512(data+2);
    const __m512i e = _mm512_loadu_si512(data+3);
    const __m512i f = _mm512_loadu_si512(data+4);
    const uint64_t tabs = _mm512_cmpeq_epi8_mask(a, _mm512_set1_epi8('\t'));
    const __m512i mismatch = _mm512_or_si512(
        _mm512_or_si512(_mm512_xor_si512(b, _mm512_set1_epi8('0')), _mm512_xor_si512(c, _mm512_set1_epi8('/'))),
        _mm512_or_si512(_mm512_xor_si512(e, _mm512_set1_epi8('0')), _mm512_xor_si512(f, _mm512_set1_epi8(':'))));
    return {tabs, _mm512_cmpeq_epi8_mask(mismatch, _mm512_setzero_si512())};
}

__attribute__((target("avx2"))) inline common_reference_mask common32(const char* data)
{
    const __m256i a = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(data));
    const __m256i b = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(data+1));
    const __m256i c = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(data+2));
    const __m256i e = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(data+3));
    const __m256i f = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(data+4));
    const __m256i mismatch = _mm256_or_si256(
        _mm256_or_si256(_mm256_xor_si256(b, _mm256_set1_epi8('0')), _mm256_xor_si256(c, _mm256_set1_epi8('/'))),
        _mm256_or_si256(_mm256_xor_si256(e, _mm256_set1_epi8('0')), _mm256_xor_si256(f, _mm256_set1_epi8(':'))));
    return {static_cast<uint32_t>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(a, _mm256_set1_epi8('\t')))),
            static_cast<uint32_t>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(mismatch, _mm256_setzero_si256())))};
}

inline bool histogram_sample(const char* sample, const char* end, unsigned n_bins, int* bins,
    unsigned& missing, unsigned& phased_missing)
{
    if (end-sample < 3 || (sample[1]!='/' && sample[1]!='|') ||
        (end-sample > 3 && sample[3]!=':' && sample[3]!='\t')) return false;
    for (unsigned i : {0u, 2u}) {
        if (sample[i]=='.') { ++missing; continue; }
        const unsigned allele = static_cast<unsigned char>(sample[i])-'0';
        if (allele >= n_bins) return false;
        if (allele) ++bins[allele];
    }
    phased_missing += sample[1]=='|' && sample[2]=='.';
    return true;
}

template<unsigned Width, typename Classify>
__attribute__((always_inline)) inline bool allele_histogram(const char* data, const char* end,
    size_t samples, counts& out, int* bins, unsigned n_bins, Classify classify)
{
    unsigned missing=0, phased_missing=0;
    if (!histogram_sample(data, end, n_bins, bins, missing, phased_missing)) return false;
    size_t seen=1;
    // Four bytes of lookahead keep the GT prefix in bounds even if the tab
    // is in the last lane. The scalar tail also accepts a GT ending at EOF.
    while (end-data >= Width+4) {
        const common_reference_mask m = classify(data);
        seen += __builtin_popcountll(m.tabs);
        for (uint64_t unusual=m.tabs & ~m.common; unusual; unusual &= unusual-1) {
            if (!histogram_sample(data+__builtin_ctzll(unusual)+1, end, n_bins,
                                  bins, missing, phased_missing)) return false;
        }
        data+=Width;
    }
    for (; data<end; ++data) {
        if (*data!='\t') continue;
        ++seen;
        if (!histogram_sample(data+1, end, n_bins, bins, missing, phased_missing)) return false;
    }
    if (seen != samples) return false;
    out.called = 2*samples-missing;
    out.phased_missing = phased_missing;
    return true;
}

__attribute__((target("avx2,popcnt"))) inline bool avx2_alleles(const char* f, const char* e,
    size_t n, counts& out, int* bins, unsigned n_bins)
{
    return allele_histogram<32>(f, e, n, out, bins, n_bins, common32);
}

__attribute__((target("avx512f,avx512bw,popcnt"))) inline bool avx512_alleles(const char* f,
    const char* e, size_t n, counts& out, int* bins, unsigned n_bins)
{
    return allele_histogram<64>(f, e, n, out, bins, n_bins, common64);
}

__attribute__((target("avx2,popcnt"))) inline bool avx2_genotypes(const char* f, const char* e,
    size_t n, counts& out, genotype_counts& genotypes)
{
    return count_genotype_masks<32>(f, e, n, out, classify32, NULL, &genotypes);
}
__attribute__((target("avx512f,avx512bw,popcnt"))) inline bool avx512_genotypes(const char* f,
    const char* e, size_t n, counts& out, genotype_counts& genotypes)
{
    return count_genotype_masks<64>(f, e, n, out, classify64, NULL, &genotypes);
}
__attribute__((target("avx2,popcnt"))) inline bool avx2_missing(const char* f, const char* e,
    size_t n, counts& out, std::vector<int>& missing)
{ return count_genotype_masks<32>(f,e,n,out,classify32,NULL,NULL,&missing); }
__attribute__((target("avx512f,avx512bw,popcnt"))) inline bool avx512_missing(const char* f, const char* e,
    size_t n, counts& out, std::vector<int>& missing)
{ return count_genotype_masks<64>(f,e,n,out,classify64,NULL,NULL,&missing); }
#endif

inline missing_kernel select_missing()
{
#ifdef NUVCF_X86_GT_TABS
    __builtin_cpu_init();
    if (__builtin_cpu_supports("popcnt") && __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw")) return avx512_missing;
    if (__builtin_cpu_supports("popcnt") && __builtin_cpu_supports("avx2")) return avx2_missing;
#endif
    return NULL;
}

typedef bool (*allele_kernel)(const char*, const char*, size_t, counts&, int*, unsigned);
inline allele_kernel select_alleles()
{
#ifdef NUVCF_X86_GT_TABS
    __builtin_cpu_init();
    if (__builtin_cpu_supports("popcnt") && __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw"))
        return avx512_alleles;
    if (__builtin_cpu_supports("popcnt") && __builtin_cpu_supports("avx2")) return avx2_alleles;
#endif
    return NULL;
}

inline genotype_kernel select_genotypes()
{
#ifdef NUVCF_X86_GT_TABS
    __builtin_cpu_init();
    if (__builtin_cpu_supports("popcnt") && __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw")) return avx512_genotypes;
    if (__builtin_cpu_supports("popcnt") && __builtin_cpu_supports("avx2")) return avx2_genotypes;
#endif
    return NULL;
}

inline dosage_kernel select_dosages()
{
#ifdef NUVCF_X86_GT_TABS
    __builtin_cpu_init();
    if (__builtin_cpu_supports("popcnt") && __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw"))
        return avx512_dosages;
    if (__builtin_cpu_supports("popcnt") && __builtin_cpu_supports("avx2"))
        return avx2_dosages;
#endif
    return scalar_dosages;
}

inline kernel select()
{
#ifdef NUVCF_X86_GT_TABS
    __builtin_cpu_init();
    if (__builtin_cpu_supports("popcnt") && __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw")) return avx512;
    if (__builtin_cpu_supports("popcnt") && __builtin_cpu_supports("avx2")) return avx2;
    if (__builtin_cpu_supports("sse2")) return sse2;
#endif
    return scalar;
}
}
#endif
