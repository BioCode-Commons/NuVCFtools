#ifndef NUVCF_SAMPLE_SPANS_H
#define NUVCF_SAMPLE_SPANS_H
#include "biallelic_gt_scan.h"

// Visit each sample exactly once. Tab offsets within one vector are available
// independently of the previous sample's FORMAT fields.
namespace sample_spans
{
#ifdef NUVCF_X86_GT_TABS
template<unsigned Width, typename Mask, typename Visit>
__attribute__((always_inline)) inline bool blocks(const char* begin, const char* end,
    Visit& visit, Mask mask)
{
    const char* p = begin;
    while (end-p >= Width) {
        uint64_t tabs = mask(p);
        while (tabs) {
            const char* stop = p+__builtin_ctzll(tabs);
            if (!visit(begin,stop)) return false;
            begin = stop+1;
            tabs &= tabs-1;
        }
        p += Width;
    }
    for (; p<end; ++p) {
        if (*p != '\t') continue;
        if (!visit(begin,p)) return false;
        begin = p+1;
    }
    return visit(begin,end);
}
__attribute__((target("avx2"))) inline uint32_t tabs32(const char* p)
{
    const __m256i v = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p));
    return static_cast<uint32_t>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(v, _mm256_set1_epi8('\t'))));
}
__attribute__((target("avx512bw,avx512f"))) inline uint64_t tabs64(const char* p)
{
    const __m512i v = _mm512_loadu_si512(p);
    return _mm512_cmpeq_epi8_mask(v, _mm512_set1_epi8('\t'));
}
template<typename Visit>
__attribute__((target("avx2"))) inline bool avx2(const char* begin, const char* end,
    Visit& visit)
{ return blocks<32>(begin,end,visit,tabs32); }
template<typename Visit>
__attribute__((target("avx512bw,avx512f"))) inline bool avx512(const char* begin, const char* end,
    Visit& visit)
{ return blocks<64>(begin,end,visit,tabs64); }
#endif
template<typename Visit>
using kernel = bool (*)(const char*, const char*, Visit&);
template<typename Visit>
inline kernel<Visit> select()
{
#ifdef NUVCF_X86_GT_TABS
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx512bw") && __builtin_cpu_supports("avx512f")) return avx512<Visit>;
    if (__builtin_cpu_supports("avx2")) return avx2<Visit>;
#endif
    return NULL;
}
}
#endif
