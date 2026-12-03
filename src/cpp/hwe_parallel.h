#ifndef HWE_PARALLEL_H_
#define HWE_PARALLEL_H_

#include <condition_variable>
#include <cstddef>
#include <functional>
#include <mutex>
#include <thread>
#include <string>
#include <vector>

struct hwe_raw_counts
{
 size_t row_size, samples_offset;
 unsigned int samples;
 int reference, alternate;
 unsigned int hom_reference, heterozygous, hom_alternate;
};

// Filtered counts are sufficient statistics, not a raw-GT adoption certificate.
struct hwe_filtered_counts
{
 int reference, alternate;
 unsigned int hom_reference, heterozygous, hom_alternate;
};

struct hwe_numeric_result
{
 double expected_reference, expected_heterozygous, expected_alternate;
 double chisq, p_hwe, p_low, p_high;
};

struct hwe_record_result
{
 size_t offset, size;
 bool counts_valid, statistics_valid, filtered_counts_valid;
 bool output_valid, last_in_batch;
 // The HWE fast path checks the site fields before formatting a row.
 bool nonbiallelic_valid, metadata_valid;
 size_t chrom_length;
 int position;
 std::string output_text;
 hwe_raw_counts counts;
 hwe_filtered_counts filtered_counts;
 hwe_numeric_result statistics;
 // Optional population hom-ref/heterozygous/hom-alt counts for Fst.
 // The statistics owner limits population count before enabling workers.
 std::vector<unsigned int> population_counts;
};

// One producer owns input and ordered commit. Workers inspect only immutable
// batch bytes and publish their own result records; they never mutate an entry
// object or emit a diagnostic.
class hwe_parallel
{
public:
 static const size_t batch_bytes = 1024 * 1024;
 static const size_t batch_records = 512;
 typedef std::function<void(const char *, size_t, hwe_record_result &)> processor;
 typedef std::function<void(const char *, size_t, const hwe_record_result &)> committer;

 hwe_parallel(unsigned int workers, unsigned int slots, const processor &process, const committer &commit);
 ~hwe_parallel();
 bool append(const std::vector<char> &row);
 void flush();

private:
 enum state { free_slot, queued_slot, working_slot, ready_slot };
 struct batch
 {
  std::vector<char> bytes;
  std::vector<hwe_record_result> rows;
  size_t row_count;
  state status;
  batch();
 };
 std::vector<batch> batches;
 std::vector<std::thread> workers;
 processor process;
 committer commit;
 std::mutex mutex;
 std::condition_variable available, completed;
 size_t next_submit, next_worker, next_commit, in_flight, queued;
 bool stopping;

 void submit_current();
 void commit_first();
 void work();
 void stop();
 hwe_parallel(const hwe_parallel &) = delete;
 hwe_parallel &operator=(const hwe_parallel &) = delete;
};
#endif
