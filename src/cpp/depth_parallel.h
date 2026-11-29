#ifndef DEPTH_PARALLEL_H_
#define DEPTH_PARALLEL_H_

#include <condition_variable>
#include <cstddef>
#include <functional>
#include <mutex>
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
 depth_raw_values depths;
};

// One producer owns input and ordered commit. Workers parse immutable
// batch bytes and publish their own result records; they never mutate entries or log.
class depth_parallel
{
public:
 static const size_t batch_bytes = 1024 * 1024;
 static const size_t batch_records = 512;
 typedef std::function<void(const char *, size_t, depth_record_result &)> processor;
 typedef std::function<void(const char *, size_t, const depth_record_result &)> committer;

 depth_parallel(unsigned int workers, unsigned int slots, unsigned int samples, const processor &process, const committer &commit);
 ~depth_parallel();
 bool append(const std::vector<char> &row);
 void flush();

private:
 enum state { free_slot, queued_slot, working_slot, ready_slot };
 struct batch
 {
  std::vector<char> bytes;
  std::vector<depth_record_result> rows;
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
