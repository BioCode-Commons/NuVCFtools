#include "bgzf_input.h"
#include "optional_zlib_ng.h"

#include <algorithm>
#include <cerrno>
#include <condition_variable>
#include <cstdio>
#include <cstring>
#include <limits>
#include <memory>
#include <mutex>
#include <sys/stat.h>
#include <thread>
#include <vector>

struct parallel_bgzf_input::state
{
    enum { block_bytes = 65536, io_bytes = 1048576, slot_count = 16, members_per_task = 8 };
    enum task_status { free_task, ready_task, working_task, done_task };
    struct member
    {
        unsigned char compressed[block_bytes], decoded[block_bytes];
        unsigned int compressed_size, decoded_size;
        member() : compressed_size(0), decoded_size(0) {}
    };
    // A fixed number of members shares one queue operation. Each member is
    // still independently inflated and checked; no whole-file index is kept.
    struct task
    {
        member members[members_per_task];
        size_t count;
        bool valid;
        task_status status;
        task() : count(0), valid(false), status(free_task) {}
    };

    FILE *file;
    struct stat original;
    std::vector<task> tasks;
    std::vector<char> file_buffer, staging;
    std::vector<std::thread> workers;
    std::mutex mutex;
    std::condition_variable work_available, work_finished;
    size_t head, tail, next_work, queued, ready, front_offset, front_member;
    bool stopping, input_finished, failed, past_end, head_acquired;
    z_off_t position;

    explicit state(size_t slots)
        : file(NULL), tasks(slots), file_buffer(io_bytes), staging(io_bytes),
          head(0), tail(0), next_work(0), queued(0), ready(0), front_offset(0), front_member(0),
          stopping(false), input_finished(false), failed(false), past_end(false), head_acquired(false), position(0) {}

    ~state()
    {
        {
            std::lock_guard<std::mutex> lock(mutex);
            stopping = true;
        }
        work_available.notify_all();
        for (size_t i=0; i<workers.size(); ++i)
            if (workers[i].joinable()) workers[i].join();
        if (file) fclose(file);
    }

    bool unchanged() const
    {
        struct stat current;
        if (fstat(fileno(file), &current) != 0 ||
            current.st_dev != original.st_dev || current.st_ino != original.st_ino ||
            current.st_size != original.st_size ||
            current.st_mtime != original.st_mtime || current.st_ctime != original.st_ctime)
            return false;
#if defined(__linux__)
        if (current.st_mtim.tv_nsec != original.st_mtim.tv_nsec ||
            current.st_ctim.tv_nsec != original.st_ctim.tv_nsec) return false;
#elif defined(__APPLE__)
        if (current.st_mtimespec.tv_nsec != original.st_mtimespec.tv_nsec ||
            current.st_ctimespec.tv_nsec != original.st_ctimespec.tv_nsec) return false;
#endif
        return true;
    }

    void work()
    {
        z_stream stream;
        memset(&stream, 0, sizeof(stream));
        native_gzip_decoder *native = native_gzip_decoder_open();
        bool initialized = !native && inflateInit2(&stream, 31) == Z_OK;
        for (;;)
        {
            std::unique_lock<std::mutex> lock(mutex);
            work_available.wait(lock, [this] { return stopping || ready != 0; });
            if (stopping)
            {
                if (initialized) inflateEnd(&stream);
                native_gzip_decoder_close(native);
                return;
            }
            task &job = tasks[next_work];
            next_work = (next_work + 1) % tasks.size();
            --ready;
            job.status = working_task;
            lock.unlock();

            bool valid = true;
            for (size_t i=0; i<job.count; ++i)
            {
                member &part = job.members[i];
                bool member_valid = false;
                unsigned int size = 0;
                // Reset for each complete gzip member, preserving its header,
                // CRC, ISIZE and exact compressed-byte consumption checks.
                if (native)
                {
                    size_t decoded_size = 0;
                    member_valid = native_gzip_decode(native, part.compressed, part.compressed_size,
                                                     part.decoded, block_bytes, decoded_size);
                    if (member_valid) size = static_cast<unsigned int>(decoded_size);
                }
                if (!member_valid)
                {
                    // Optional-backend failures retain system zlib fallback.
                    if (!initialized) initialized = inflateInit2(&stream, 31) == Z_OK;
                    if (initialized && inflateReset(&stream) == Z_OK)
                    {
                        stream.next_in = part.compressed;
                        stream.avail_in = part.compressed_size;
                        stream.next_out = part.decoded;
                        stream.avail_out = block_bytes;
                        const int result = inflate(&stream, Z_FINISH);
                        member_valid = result == Z_STREAM_END &&
                                       stream.total_in == part.compressed_size &&
                                       stream.total_out <= block_bytes;
                        size = static_cast<unsigned int>(stream.total_out);
                    }
                }
                part.decoded_size = size;
                if (!member_valid) { valid = false; break; }
            }
            lock.lock();
            job.valid = valid;
            job.status = done_task;
            work_finished.notify_one();
        }
    }

    bool fill()
    {
        if (failed) return false;
        if (!unchanged()) { failed = true; return false; }
        while (queued < tasks.size() && !input_finished)
        {
            task &job = tasks[tail];
            job.count = 0;
            while (job.count < members_per_task)
            {
                member &part = job.members[job.count];
                const size_t count = fread(part.compressed, 1, 18, file);
                if (count == 0 && feof(file) && !ferror(file))
                {
                    input_finished = true;
                    break;
                }
                const unsigned char *h = part.compressed;
                // Other valid gzip headers retain the original gzgets path.
                if (count != 18 || h[0] != 31 || h[1] != 139 || h[2] != 8 || h[3] != 4 ||
                    h[10] != 6 || h[11] != 0 || h[12] != 'B' || h[13] != 'C' ||
                    h[14] != 2 || h[15] != 0)
                {
                    failed = true;
                    return false;
                }
                const unsigned int size = 1u + h[16] + (static_cast<unsigned int>(h[17]) << 8);
                if (size < 26 || size > block_bytes ||
                    fread(part.compressed + 18, 1, size - 18, file) != size - 18)
                {
                    failed = true;
                    return false;
                }
                part.compressed_size = size;
                ++job.count;
            }
            if (job.count == 0) break;
            {
                std::lock_guard<std::mutex> lock(mutex);
                job.valid = false;
                job.status = ready_task;
                tail = (tail + 1) % tasks.size();
                ++queued;
                ++ready;
            }
            work_available.notify_one();
        }
        return true;
    }

    member &current_member() { return tasks[head].members[front_member]; }

    void release()
    {
        front_offset = 0;
        // Reuse the acquired task while the consumer walks its ordered
        // members; workers cannot touch it again until the last is released.
        if (++front_member < tasks[head].count) return;
        std::lock_guard<std::mutex> lock(mutex);
        tasks[head].status = free_task;
        head = (head + 1) % tasks.size();
        --queued;
        front_member = 0;
        head_acquired = false;
    }

    // Returns a nonempty decoded task, EOF, or unavailability. Empty members
    // are ordinary concatenation members, even the nominal BGZF EOF marker.
    int front()
    {
        for (;;)
        {
            if (!fill()) return -1;
            if (queued == 0) return 0;
            task &job = tasks[head];
            if (!head_acquired)
            {
                std::unique_lock<std::mutex> lock(mutex);
                work_finished.wait(lock, [&job] { return job.status == done_task; });
                if (!job.valid) { failed = true; return -1; }
                // The consumer owns this completed task until its last member
                // is released.
                // Row fragments need no further lock; fill() still checks
                // the file before every access, including cached tasks.
                head_acquired = true;
            }
            if (front_offset < current_member().decoded_size) return 1;
            release();
        }
    }

    bool start(const std::string &path, z_off_t offset, int count, int validation_workers)
    {
        file = fopen(path.c_str(), "rb");
        if (!file || fstat(fileno(file), &original) != 0 || !S_ISREG(original.st_mode) ||
            original.st_size < 26 || setvbuf(file, &file_buffer[0], _IOFBF, file_buffer.size()) != 0)
            return false;
        const unsigned char byte = 0;
        crc32(0, &byte, 1); // Initialize old zlib CRC tables before worker use.
        workers.reserve(std::max(count, validation_workers));
        for (int i=0; i<validation_workers; ++i) workers.emplace_back(&state::work, this);

        // Validate every member before publishing any accelerated input. This
        // preserves legacy error behavior for damaged or unsupported files,
        // at the cost of one extra parallel pass over an unchanged input.
        z_off_t total = 0;
        int result;
        while ((result = front()) == 1)
        {
            const unsigned int size = current_member().decoded_size;
            if (total > std::numeric_limits<z_off_t>::max() - size) return false;
            total += size;
            release();
        }
        if (result < 0 || offset > total || !unchanged() || fseeko(file, 0, SEEK_SET) != 0)
            return false;
        // Output/count workers do not exist during validation. Use the full
        // CPU budget for that pass, then retire its pool before starting the
        // smaller input pool which shares the budget with the output tool.
        if (validation_workers != count)
        {
            {
                std::lock_guard<std::mutex> lock(mutex);
                stopping = true;
            }
            work_available.notify_all();
            for (size_t i=0; i<workers.size(); ++i) workers[i].join();
            workers.clear();
            // Validation has drained every task and all validator threads are
            // joined. Release their larger ring before starting the live pool;
            // resize alone would retain its allocation.
            const size_t live_slots = std::max<size_t>(slot_count, 2*count);
            if (live_slots < tasks.size())
            {
                std::vector<task> live_tasks(live_slots);
                tasks.swap(live_tasks);
            }
        }
        {
            std::lock_guard<std::mutex> lock(mutex);
            stopping = false;
            head = tail = next_work = queued = ready = front_offset = front_member = 0;
            input_finished = failed = false;
            head_acquired = false;
        }
        if (validation_workers != count)
            for (int i=0; i<count; ++i) workers.emplace_back(&state::work, this);
        // Resume precisely after the bytes already consumed by the original
        // header reader; do not count strlen(), since input may contain NULs.
        while (position < offset)
        {
            if (front() != 1) return false;
            const size_t available = current_member().decoded_size - front_offset;
            const size_t used = static_cast<size_t>(std::min<z_off_t>(available, offset-position));
            front_offset += used;
            position += used;
        }
        return true;
    }

    bool read_line(std::vector<char> &destination, size_t limit)
    {
        destination.clear();
        if (limit <= 1 || limit > io_bytes) return false;
        bool reached_end = false;
        for (;;)
        {
            const int status = front();
            if (status < 0) return false;
            if (status == 0) { reached_end = true; break; }
            const member &job = current_member();
            const unsigned char *begin = job.decoded + front_offset;
            size_t used = std::min<size_t>(job.decoded_size-front_offset,
                                          limit-1-destination.size());
            const unsigned char *newline = static_cast<const unsigned char *>(memchr(begin, '\n', used));
            if (newline) used = newline-begin+1;
            // gzgets uses C-string length when the legacy row reader appends
            // a chunk. Embedded NULs and multi-chunk rows retain that path.
            if (memchr(begin, '\0', used)) return false;
            destination.insert(destination.end(), begin, begin+used);
            front_offset += used;
            position += used;
            if (newline) break;
            if (destination.size() == limit-1) return false;
        }
        past_end = reached_end;
        while (!destination.empty())
        {
            const char last = destination.back();
            if (last != ' ' && last != '\t' && last != '\n' && last != '\r') break;
            destination.pop_back();
        }
        return true;
    }

    bool gets(char *destination, int length, char *&result)
    {
        if (length <= 1) { result = NULL; return true; }
        if (length > io_bytes || !destination) return false;
        size_t produced = 0;
        bool reached_end = false;
        while (produced < static_cast<size_t>(length-1))
        {
            const int status = front();
            if (status < 0) return false;
            if (status == 0) { reached_end = true; break; }
            const member &job = current_member();
            const unsigned char *begin = job.decoded + front_offset;
            size_t used = std::min<size_t>(job.decoded_size-front_offset, length-1-produced);
            const unsigned char *newline = static_cast<const unsigned char*>(memchr(begin, '\n', used));
            if (newline) used = newline-begin+1;
            memcpy(&staging[produced], begin, used);
            produced += used;
            front_offset += used;
            position += used;
            if (newline) break;
        }
        // Commit only a handled call. EOF is set by asking past the end, not
        // by speculative reads or by exactly consuming a final newline.
        past_end = reached_end;
        result = NULL;
        if (produced != 0)
        {
            staging[produced] = '\0';
            memcpy(destination, &staging[0], produced+1);
            result = destination;
        }
        return true;
    }
};

parallel_bgzf_input *parallel_bgzf_input::open_validated(const std::string &path,
                                                        z_off_t offset, int workers, int validation_workers)
{
    if (!validation_workers) validation_workers = workers;
    if (offset < 0 || workers < 1 || workers > 7 ||
        validation_workers < 1 || validation_workers > 255) return NULL;
    const int saved_errno = errno;
    parallel_bgzf_input *result = NULL;
    try
    {
        const size_t slots = std::max<size_t>(state::slot_count, 2*validation_workers);
        std::unique_ptr<state> value(new state(slots));
        if (value->start(path, offset, workers, validation_workers))
        {
            result = new parallel_bgzf_input(value.get());
            value.release();
        }
    }
    catch (...) {} // Optional acceleration must not add setup diagnostics.
    errno = saved_errno;
    return result;
}

parallel_bgzf_input::~parallel_bgzf_input() { delete input; }
bool parallel_bgzf_input::gets(char *destination, int length, char *&result)
{
    return input->gets(destination, length, result);
}
bool parallel_bgzf_input::read_line(std::vector<char> &destination, size_t limit)
{
    return input->read_line(destination, limit);
}
bool parallel_bgzf_input::eof() const { return input->past_end; }
z_off_t parallel_bgzf_input::tell() const { return input->position; }
