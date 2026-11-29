#include "depth_parallel.h"
#include <stdexcept>
#include <algorithm>

depth_parallel::batch::batch() : rows(batch_records), row_count(0), status(free_slot)
{
 // Slots never inherit a producer vector's potentially oversized capacity.
 bytes.reserve(batch_bytes);
}

depth_parallel::depth_parallel(unsigned int count, unsigned int slots, unsigned int samples,
 const processor &process_fn, const committer &commit_fn)
 : batches(slots), process(process_fn), commit(commit_fn), next_submit(0),
 next_worker(0), next_commit(0), in_flight(0), queued(0), stopping(false)
{
 if (!count || !slots || !samples || samples > batch_bytes) throw std::invalid_argument("Empty depth worker pool");
 // At least one byte per sample is required by the probe. Bounding the
 // number of rows by that minimum also bounds each slot's depth vectors
 // to 4 MiB, independently of total input length.
 max_records = batch_bytes/static_cast<size_t>(samples);
 if (max_records > batch_records) max_records = batch_records;
 try
 {
  workers.reserve(count);
  for (unsigned int i=0; i<count; ++i) workers.push_back(std::thread(&depth_parallel::work, this));
 }
 catch (...)
 {
  stop();
  throw;
 }
}

depth_parallel::~depth_parallel() { stop(); }

void depth_parallel::stop()
{
 {
  std::lock_guard<std::mutex> lock(mutex);
  stopping = true;
 }
 available.notify_all();
 for (size_t i=0; i<workers.size(); ++i)
  if (workers[i].joinable()) workers[i].join();
}

bool depth_parallel::append(const std::vector<char> &row)
{
 if (row.empty() || row.size() > batch_bytes) return false;
 if (in_flight == batches.size()) commit_first();
 batch *current = &batches[next_submit];
 if (current->row_count == max_records || row.size() > batch_bytes-current->bytes.size())
 {
  submit_current();
  if (in_flight == batches.size()) commit_first();
  current = &batches[next_submit];
 }
 depth_record_result &record = current->rows[current->row_count++];
 record.offset = current->bytes.size();
 record.size = row.size();
 record.values_valid = false;
 current->bytes.insert(current->bytes.end(), row.begin(), row.end());
 return true;
}

void depth_parallel::submit_current()
{
 batch &current = batches[next_submit];
 if (!current.row_count) return;
 {
  std::lock_guard<std::mutex> lock(mutex);
  current.status = queued_slot;
  ++queued;
  ++in_flight;
  next_submit = (next_submit+1) % batches.size();
 }
 available.notify_one();
}

void depth_parallel::commit_first()
{
 batch &current = batches[next_commit];
 {
  std::unique_lock<std::mutex> lock(mutex);
  completed.wait(lock, [&current] { return current.status == ready_slot; });
 }
 for (size_t i=0; i<current.row_count; ++i)
 {
  const depth_record_result &record = current.rows[i];
  commit(current.bytes.data()+record.offset, record.size, record);
 }
 {
  std::lock_guard<std::mutex> lock(mutex);
  current.bytes.clear();
  current.row_count = 0;
  current.status = free_slot;
  --in_flight;
  next_commit = (next_commit+1) % batches.size();
 }
}

void depth_parallel::flush()
{
 // A full ring has no producer-owned partial slot.
 if (in_flight < batches.size()) submit_current();
 while (in_flight) commit_first();
}

void depth_parallel::work()
{
 for (;;)
 {
  size_t index;
  {
   std::unique_lock<std::mutex> lock(mutex);
   available.wait(lock, [this] { return stopping || queued; });
   if (stopping) return;
   index = next_worker;
   next_worker = (next_worker+1) % batches.size();
   --queued;
   batches[index].status = working_slot;
  }
  batch &current = batches[index];
  for (size_t i=0; i<current.row_count; ++i)
  {
   depth_record_result &record = current.rows[i];
   try { process(current.bytes.data()+record.offset, record.size, record); }
   catch (...)
   {
    // Retry through the original serial path at ordered commit. No worker
    // may print a diagnostic or terminate ahead of an earlier record.
    record.values_valid = false;
   }
  }
  {
   std::lock_guard<std::mutex> lock(mutex);
   current.status = ready_slot;
  }
  completed.notify_one();
 }
}
