#ifndef DEPTH_PARALLEL_H_
#define DEPTH_PARALLEL_H_

#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <cmath>
#include <limits>
#include <functional>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

struct depth_raw_values
{
 size_t samples_offset;
 std::vector<int> values;
};

struct depth_record_result
{
 size_t offset, size;
 bool values_valid;
 bool output_valid, last_in_batch;
 std::string output_text;
 depth_raw_values depths;
};


struct depth_batch_totals
{
 std::vector<std::uint64_t> sums;
 std::vector<unsigned int> counts;
 bool valid;
 depth_batch_totals() : valid(false) {}
};

// Nonnegative integer additions are exact in binary double up to 2^53.
// Check in integer arithmetic: comparing a rounded floating sum is not enough.
inline bool depth_batch_merge_is_exact(double sum, int count,
 std::uint64_t added_sum, unsigned int added_count)
{
 const std::uint64_t limit = std::uint64_t(1) << 53;
 if (std::numeric_limits<double>::radix != 2 ||
     std::numeric_limits<double>::digits != 53 ||
     !(sum >= 0.0 && sum <= static_cast<double>(limit)) ||
     std::floor(sum) != sum || count < 0)
  return false;
 return added_sum <= limit-static_cast<std::uint64_t>(sum) &&
     added_count <= static_cast<unsigned int>(std::numeric_limits<int>::max()-count);
}

// One producer owns input and ordered commit. Workers parse immutable
// batch bytes and publish their own result records; they never mutate entries or log.
class depth_parallel
{
public:
 static const size_t batch_bytes = 1024 * 1024;
 static const size_t batch_records = 512;
 typedef std::function<void(const char *, size_t, depth_record_result &)> processor;
 typedef std::function<void(const char *, size_t, const depth_record_result &)> committer;
 typedef std::function<bool(const char *, size_t, size_t, const depth_batch_totals &)> batch_committer;

 depth_parallel(unsigned int workers, unsigned int slots, unsigned int samples, const processor &process, const committer &commit,
  const batch_committer &commit_batch = batch_committer());
 ~depth_parallel();
 bool append(std::vector<char> &row);
 void flush();

private:
 enum state { free_slot, queued_slot, working_slot, ready_slot };
 struct batch
 {
  std::vector<char> bytes;
  std::vector<depth_record_result> rows;
  depth_batch_totals totals;
  size_t row_count;
  state status;
  batch();
 };
 std::vector<batch> batches;
 std::vector<std::thread> workers;
 processor process;
 committer commit;
 batch_committer commit_batch;
 unsigned int sample_count;
 std::mutex mutex;
 std::condition_variable available, completed;
 size_t max_records;
 size_t next_submit, next_worker, next_commit, in_flight, queued;
 bool stopping;

 void submit_current();
 void commit_first();
 void work();
 void stop();
 depth_parallel(const depth_parallel &) = delete;
 depth_parallel &operator=(const depth_parallel &) = delete;
};
#endif
