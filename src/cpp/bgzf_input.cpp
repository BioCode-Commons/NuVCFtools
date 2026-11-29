#include "bgzf_input.h"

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
    enum { block_bytes = 65536, io_bytes = 1048576, slot_count = 16 };
    enum block_status { free_block, ready_block, working_block, done_block };
    struct block
    {
        unsigned char compressed[block_bytes], decoded[block_bytes];
        unsigned int compressed_size, decoded_size;
        bool valid;
        block_status status;
        block() : compressed_size(0), decoded_size(0), valid(false), status(free_block) {}
    };

    FILE *file;
    struct stat original;
    std::vector<block> blocks;
    std::vector<char> file_buffer, staging;
    std::vector<std::thread> workers;
    std::mutex mutex;
    std::condition_variable work_available, work_finished;
    size_t head, tail, next_work, queued, ready, front_offset;
    bool stopping, input_finished, failed, past_end;
    z_off_t position;

    explicit state(size_t slots)
        : file(NULL), blocks(slots), file_buffer(io_bytes), staging(io_bytes),
          head(0), tail(0), next_work(0), queued(0), ready(0), front_offset(0),
          stopping(false), input_finished(false), failed(false), past_end(false), position(0) {}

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
        const bool initialized = inflateInit2(&stream, 31) == Z_OK;
        for (;;)
        {
            std::unique_lock<std::mutex> lock(mutex);
            work_available.wait(lock, [this] { return stopping || ready != 0; });
            if (stopping)
            {
                if (initialized) inflateEnd(&stream);
                return;
            }
            block &job = blocks[next_work];
            next_work = (next_work + 1) % blocks.size();
            --ready;
            job.status = working_block;
            lock.unlock();

            bool valid = false;
            unsigned int size = 0;
            // Full gzip inflation verifies the member header, CRC and ISIZE.
            // Raw deflate alone would silently accept damaged BGZF members.
            // Reset preserves the gzip/CRC checks and reuses this worker's
            // decompression state instead of allocating it for every member.
            if (initialized && inflateReset(&stream) == Z_OK)
            {
                stream.next_in = job.compressed;
                stream.avail_in = job.compressed_size;
                stream.next_out = job.decoded;
                stream.avail_out = block_bytes;
                const int result = inflate(&stream, Z_FINISH);
                valid = result == Z_STREAM_END && stream.total_in == job.compressed_size &&
                        stream.total_out <= block_bytes;
                size = static_cast<unsigned int>(stream.total_out);
            }
            lock.lock();
            job.valid = valid;
            job.decoded_size = size;
            job.status = done_block;
            work_finished.notify_one();
        }
    }

    bool fill()
    {
        if (failed) return false;
        if (!unchanged()) { failed = true; return false; }
        while (queued < blocks.size() && !input_finished)
        {
            block &job = blocks[tail];
            const size_t count = fread(job.compressed, 1, 18, file);
            if (count == 0 && feof(file) && !ferror(file))
            {
                input_finished = true;
                break;
            }
            const unsigned char *h = job.compressed;
            // Deliberately narrow format. Other valid gzip headers use gzgets.
            if (count != 18 || h[0] != 31 || h[1] != 139 || h[2] != 8 || h[3] != 4 ||
                h[10] != 6 || h[11] != 0 || h[12] != 'B' || h[13] != 'C' ||
                h[14] != 2 || h[15] != 0)
            {
                failed = true;
                return false;
            }
            const unsigned int size = 1u + h[16] + (static_cast<unsigned int>(h[17]) << 8);
            if (size < 26 || size > block_bytes ||
                fread(job.compressed + 18, 1, size - 18, file) != size - 18)
            {
                failed = true;
                return false;
            }
            {
                std::lock_guard<std::mutex> lock(mutex);
                job.compressed_size = size;
                job.valid = false;
                job.status = ready_block;
                tail = (tail + 1) % blocks.size();
                ++queued;
                ++ready;
            }
            work_available.notify_one();
        }
        return true;
    }

    void release()
    {
        std::lock_guard<std::mutex> lock(mutex);
        blocks[head].status = free_block;
        head = (head + 1) % blocks.size();
        --queued;
        front_offset = 0;
    }

    // Returns a nonempty decoded block, EOF, or unavailability. Empty members
    // are ordinary concatenation members, even the nominal BGZF EOF marker.
    int front()
    {
        for (;;)
        {
            if (!fill()) return -1;
            if (queued == 0) return 0;
            block &job = blocks[head];
            {
                std::unique_lock<std::mutex> lock(mutex);
                work_finished.wait(lock, [&job] { return job.status == done_block; });
                if (!job.valid) { failed = true; return -1; }
            }
            if (front_offset < job.decoded_size) return 1;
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
            const unsigned int size = blocks[head].decoded_size;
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
        }
        {
            std::lock_guard<std::mutex> lock(mutex);
            stopping = false;
            head = tail = next_work = queued = ready = front_offset = 0;
            input_finished = failed = false;
        }
        if (validation_workers != count)
            for (int i=0; i<count; ++i) workers.emplace_back(&state::work, this);
        // Resume precisely after the bytes already consumed by the original
        // header reader; do not count strlen(), since input may contain NULs.
        while (position < offset)
        {
            if (front() != 1) return false;
            const size_t available = blocks[head].decoded_size - front_offset;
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
            const block &job = blocks[head];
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
            const block &job = blocks[head];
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
