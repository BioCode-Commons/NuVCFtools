<div align="center">

# NuVCFtools

**NuVCFtools is the BioCode Commons edition of VCFtools, a C++ and Perl toolkit for filtering and analyzing genetic variants.**

<a id="contents"></a>

<p align="center">
  <a href="#quick-start">Quick start</a> &nbsp;·&nbsp;
  <a href="#usage-and-parameters">Usage</a> &nbsp;·&nbsp;
  <a href="#implementation-status-and-roadmap">Implementation Status and Roadmap</a> &nbsp;·&nbsp;
  <a href="#benchmarks">Benchmarks</a>
  <br>
  <a href="#ai-use-and-review">AI use and review</a> &nbsp;·&nbsp;
  <a href="#questions-and-contributions">Questions and contributions</a> &nbsp;·&nbsp;
  <a href="#acknowledgments-and-references">References</a>
</p>

</div>

---

<a id="quick-start"></a>

## Quick start <sup><sub>[↑ Contents](#contents)</sub></sup>

### 1. Build

Building from Git requires C and C++ compilers with C++11 and POSIX thread support, Make, Autoconf, Automake, pkg-config, Perl and the zlib development files.

```sh
git clone https://github.com/BioCode-Commons/NuVCFtools.git
cd NuVCFtools
./autogen.sh
./configure
make
```

### Optional input decompression backend

The default build uses system zlib. For faster regular-file VCF.gz input, an optional native zlib-ng build can be selected at configure time:

```sh
./configure --with-zlib-ng \
    ZLIB_NG_CFLAGS="-I/path/to/zlib-ng/include" \
    ZLIB_NG_LIBS="/path/to/zlib-ng/lib/libz-ng.a"
make
```

Use the native zlib-ng API, with gzip file support enabled; the zlib-compatible API is not supported by this option. The input bridge has been tested with zlib-ng 2.3.3. System zlib remains required and continues to encode compressed output, preserving its existing bytes. Do not replace the system zlib link globally to enable this backend.

The configure output identifies the optional input library. The existing runtime zlib diagnostic still identifies the system library used for output and fallback. The optional reader handles regular files; stdin retains the original reader. Unsupported or failed accelerated reads replay through system zlib. BGZF parallel reading still performs complete validation before publishing accelerated input.

### 2. Calculate allele frequencies

Run the compiled executable on the [included example VCF](examples/valid-4.1.vcf).

```sh
./src/cpp/vcftools --vcf examples/valid-4.1.vcf --freq --out example
```

The command writes per-site allele frequencies to `example.frq`.

<a id="usage-and-parameters"></a>

## Usage and parameters <sup><sub>[↑ Contents](#contents)</sub></sup>

| Task | Options | Output |
| --- | --- | --- |
| Calculate allele frequencies at each site | `--freq --stats-threads N` | `.frq` |
| Report missing genotypes by sample | `--missing-indv --stats-threads N` | `.imiss` |
| Write variants from one chromosome | `--chr CHROM --recode` | `.recode.vcf` |
| Calculate Hardy–Weinberg statistics | `--hardy --hwe-threads N` | `.hwe` |
| Encode and compress BCF | `--recode-bcf --bcf-threads N` | `.recode.bcf` |

Select the input with `--vcf FILE`, `--gzvcf FILE` or `--bcf FILE`. Use `--out PREFIX` to name the output files. See the [VCFtools manual](https://vcftools.github.io/man_latest.html) for the full option list.

### Parallel resource controls

`--stats-threads N`, `--hwe-threads N` and `--bcf-threads N` default to 1 and accept 1–256. They set the total native thread budget, including the main thread. Input and computation/compression workers share that budget.

```sh
./src/cpp/vcftools --gzvcf input.vcf.gz --freq --stats-threads 16 --out result
./src/cpp/vcftools --gzvcf input.vcf.gz --hardy --hwe-threads 16 --out result
./src/cpp/vcftools --gzvcf input.vcf.gz --recode-bcf --recode-INFO-all --bcf-threads 16 --out result
```

For unchanged regular VCF files compressed as BGZF and budgets of at least eight threads, these paths can decode input blocks in parallel. A complete validation pass precedes accelerated reading; its cost is part of processing the file. After validation, any extra task storage is released before the smaller input pool starts. Ordinary gzip, streams and unsupported or damaged BGZF inputs retain serial reading. The optional input backend described above can accelerate regular gzip files; failed reads retain system-zlib replay. A `.gz` suffix alone does not identify BGZF.

The statistics option covers `--freq`, `--freq2`, `--counts`, `--counts2`, `--missing-indv`, `--missing-site`, `--site-pi`, `--depth`, `--site-depth`, `--site-mean-depth`, and site/window Fst. Eligible records use bounded worker queues for raw integer counts or DP extraction. Population counts respect sample selection. Workers can also prepare complete statistics records after proving that every site filter is inactive and the row needs no diagnostic. Per-record arithmetic retains the existing operations. Cross-record floating-point reductions keep their original order except for the proven exact integer depth batches described below; unsupported records retain the general parser.

For eligible unfiltered VCF records, `--site-depth` and `--site-mean-depth` accumulate depth totals directly during decoding, avoiding a per-record DP array. For `--depth`, workers can accumulate bounded batches of nonnegative integer depths. A batch merges only after proving that every included sample's cumulative sum remains exactly representable in `double` and its count fits the original integer type. Otherwise, its records replay in their original order. Unsupported records retain the ordered parser fallback. Per-site queues can reuse bounded row buffers; individual-depth batch reductions retain their producer buffer.

For `--missing-site` with only `--minGQ`, `--minDP`, and/or `--maxDP` genotype filters, eligible VCF records can combine filtering and missingness counting in the same worker pass. Other active site filters and unsupported record shapes retain the original ordered parser.

Eligible VCF DP/GQ prefix scans use SSE2 when the compiler enables it. Common DP field positions use delimiter masks to locate the value directly; other layouts and targets retain the bounded generic scanner.

Common 8-bit haploid/diploid BCF genotypes also use a shared batch decoder for statistics. This improves serial decoding; BCF statistics do not gain record-processing workers from this shortcut.

`--FILTER-summary` and `--TsTv-by-qual` also accept `--stats-threads`. These two paths parallelize validated BGZF input only; metadata parsing, aggregation and output remain sequential. A budget of 16 permits up to seven input workers after the validation pass. Their category and quality accumulators still grow with the number of distinct values.

HWE workers validate and count eligible GT-only rows and compute independent statistics. The main thread retains filtering, parser state, diagnostics and ordered output. Unsupported records use the original calculation path. BCF compression also preserves block and output order.

Most Perl commands that support `--workers N` use up to N child processes plus an ordered parent. `vcf-subset` can additionally start a synchronous native helper inside each worker. `vcf-validator` instead uses N threads inside its native helper, alongside the Perl front end and any decompressor. These controls differ from the native executable's total-thread options. For example, on Linux, limit the entire process group to 16 CPUs with:

```sh
mkdir -p /path/to/disk-backed/tmp
TMPDIR=/path/to/disk-backed/tmp taskset -c 0-15 \
    vcf-query --workers 16 -f '%CHROM\t%POS[\t%GT]\n' < input.vcf > result.tsv
```

Use an existing disk-backed `TMPDIR` for worker spools and diagnostic-cache spill files. Tools without a worker option remain serial even when their CPU affinity allows more CPUs. More workers do not guarantee faster execution.

### Compatible native backends

Building and installing the project also builds native helpers for `vcf-subset` and `vcf-validator`. The existing command names, arguments, header handling and uncommon-record paths remain available through their Perl entrypoints.

- `vcf-subset` processes supported biallelic GT-only records in bounded native batches. Complex FORMAT fields, multiallelic records and unsupported selections use the original record path. Its existing `--workers N` option controls ordered worker processes.
- `vcf-validator --workers N` accepts 1–16 (default 1). The native helper validates supported genotypes and, when its schema agrees with the Perl header parser, proves that supported complete records need no site diagnostic. Perl retains header, ordering and duplicate checks. Every unsupported record retains its original bytes for full validation.

Helpers are discovered in the installation or build tree; a missing helper retains the Perl implementation. For troubleshooting, `NUVCF_SUBSET_NATIVE=0` disables the subset backend and `NUVCFTOOLS_DISABLE_NATIVE=1` disables the validator backend. A damaged validator helper stream is an error, not successful validation.

<a id="implementation-status-and-roadmap"></a>

## Implementation Status and Roadmap <sup><sub>[↑ Contents](#contents)</sub></sup>

NuVCFtools starts from [upstream commit `1f87a83`](https://github.com/vcftools/vcftools/commit/1f87a83402ffd17ea2723a456b7edf5d80b4a22c). The initial import includes the [C++ executable source](src/cpp), the [Perl tools](src/perl) and the [upstream examples](examples). The executable is named `vcftools`.

This branch adds ordered worker processes to 19 Perl commands. It also changes genotype decoding, statistics reduction and multi-file selection; see the [implementation inventory](benchmarks/parallel-perl-tools.md). Worker support differs by command, and some paths remain serial. More workers do not improve every task.

### Current optimization coverage

These changes extend the earlier worker, interval, multi-file, LD, relatedness and window-statistics implementations already present in this branch.

| Area | Implementation |
| --- | --- |
| Shared native VCF parsing and allele counts | Avoid repeated field parsing and unnecessary FORMAT allocations; validate canonical GT fields with runtime-selected SSE2/AVX2 kernels where supported, with a scalar fallback. |
| Frequency, missingness, diversity and Fst | Count eligible raw GT fields directly and precompute integer results in an ordered worker queue. Complete-call missingness avoids repeated sample-array updates; Fst keeps floating-point reductions in their original order. |
| Depth statistics | Scan only the needed FORMAT prefix and skip unused sample fields without allocating strings. Prepare eligible per-site results in a bounded worker queue; preserve integer operations, floating-point order and serial fallbacks. |
| Compressed VCF input | Optionally use native zlib-ng for reading while system zlib retains compressed output. Validate BGZF members individually and dispatch them in fixed-size batches to reduce queue overhead. |
| HWE | Count eligible raw genotypes directly, store only reachable parity states, and use a bounded ordered worker queue. An exact-type ownership check avoids repeated parser-state scans without trusting externally modified or derived entries. |
| BCF output | Encode eligible GT fields directly, reuse metadata lookups within each record, compress blocks in parallel, and share the thread budget with the optional BGZF reader. |
| Haplotype counts | Flush the final interval while its entry object is still alive. |
| Ts/Tv by quality | Initialize the suffix-count boundary before the reverse sum and final threshold row. This fixes an upstream out-of-bounds read. |
| Native diagnostics | Keep a small in-memory duplicate-warning cache and spill larger histories to disk, preserving message order. |
| `vcf-subset` | Process supported records with a native backend and ordered worker processes; bound both request and response buffers and retain Perl fallback for other records. |
| `vcf-validator` | Validate supported records in a native thread pool; retain Perl header, stream-order and unsupported-record checks. |
| `fill-fs` and reference access | Prefetch guarded reference intervals and cache bounded mask queries; retain the original path for unsupported handles, changing sources and unsafe requests. |
| `fill-an-ac` | Count eligible genotype fields directly while retaining the general parser for other records. |
| `vcf-to-tab` | Keep eligible sample columns packed and render bounded genotype groups without constructing a scalar for every field. |
| `vcf-query` | Keep eligible all-sample GT fields as one string and use byte substitutions for single-base alleles; retain general templates, sample selections and parsing fallbacks. |

The Ts/Tv quality report intentionally corrects undefined upstream tail counts: the count beyond the highest quality threshold is zero. These corrected fields can differ from the invalid values produced by the upstream out-of-bounds read.

Fast paths preserve record order and the existing arithmetic and formatting rules. Native SIMD dispatch is optional; other instruction sets use the portable implementation. No ARM performance result is implied by x86 measurements.

The new queues and caches have explicit bounds that do not grow with the number of records. Header size, sample width, oversized records, legacy fallback buffers and Perl diagnostic grouping still affect whole-program memory. These component bounds are not a universal 50 GB RSS guarantee. Performance also depends on the selected command, filters, input encoding and cohort size.

<a id="benchmarks"></a>

## Benchmarks <sup><sub>[↑ Contents](#contents)</sub></sup>

The [single-core table](benchmarks/single-core-all-tools-20261127.md) covers all 25 installed entrypoints, with wall time, process-tree RSS, upstream ratios and full output checks. It separates new single-core changes from earlier retained optimizations and lists unchanged or slower cases. The [follow-up](benchmarks/single-core-followup-20261127.md) targets single-core overhead and stats serialization memory. The [source audit](benchmarks/single-core-audit-20261127.md) records what was reviewed for each command. Earlier [16-worker memory results](benchmarks/parallel-memory-20261127.md) and [Perl parallel measurements](benchmarks/parallel-perl-tools.md) remain separate. These branch results have not been published to the BioCode Commons website.

<a id="ai-use-and-review"></a>

## AI use and review <sup><sub>[↑ Contents](#contents)</sub></sup>

Codex drafted this README and implemented the branch changes. The linked reports describe the tests and measured output comparisons; they do not establish equivalence for every input or option.

<a id="questions-and-contributions"></a>

## Questions and contributions <sup><sub>[↑ Contents](#contents)</sub></sup>

Use [NuVCFtools issues](https://github.com/BioCode-Commons/NuVCFtools/issues) for bug reports and feature requests. For a bug report, include the commit, command, and a small example that reproduces the result.

<a id="acknowledgments-and-references"></a>

## Acknowledgments and references <sup><sub>[↑ Contents](#contents)</sub></sup>

Adam Auton and Anthony Marcketta developed the upstream executable. Petr Danecek developed the Perl module. VCFtools is distributed under the [GNU Lesser General Public License v3](LICENSE).

Danecek P et al. *The variant call format and VCFtools*. Bioinformatics 27(15), 2156–2158 (2011). [Paper](https://doi.org/10.1093/bioinformatics/btr330) · [VCFtools project](https://vcftools.github.io/)
