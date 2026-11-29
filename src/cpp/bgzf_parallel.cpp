#include "bgzf_parallel.h"

#include <algorithm>
#include <condition_variable>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <thread>
#include <vector>

namespace
{
class parallel_writer
{
    enum block_state { free_block, ready_block, working_block, done_block };
    struct block
    {
        unsigned char input[BGZF_MAX_BLOCK_SIZE];
        unsigned char output[BGZF_MAX_BLOCK_SIZE];
        int input_size, output_size, error;
        block_state state;
        block() : input_size(0), output_size(0), error(0), state(free_block) {}
    };

    BGZF *file;
    const int compression_level;
    std::vector<block> blocks;
    std::vector<std::thread> workers;
    std::mutex mutex;
    std::condition_variable work_available, block_finished;
    size_t head, tail, next_work, queued, ready;
    bool stopping, failed;

    void work()
    {
        for (;;)
        {
            std::unique_lock<std::mutex> lock(mutex);
            work_available.wait(lock, [this] { return stopping || ready != 0; });
            if (stopping) return;
            block &job = blocks[next_work];
            next_work = (next_work + 1) % blocks.size();
            --ready;
            job.state = working_block;
            lock.unlock();

            int size = BGZF_MAX_BLOCK_SIZE;
            const int error = bgzf_compress_block(job.output, &size, job.input,
                                                  job.input_size, compression_level);
            lock.lock();
            job.output_size = size;
            job.error = error;
            job.state = done_block;
            block_finished.notify_one();
        }
    }

    int write_first()
    {
        std::unique_lock<std::mutex> lock(mutex);
        if (failed) return -1;
        if (queued == 0) return 0;
        block &job = blocks[head];
        block_finished.wait(lock, [&job] { return job.state == done_block; });
        lock.unlock();

        // Only the caller writes, in submission order, including short writes.
        if (job.error)
            file->errcode |= BGZF_ERR_ZLIB;
        else if (fwrite(job.output, 1, job.output_size, (FILE*)file->fp) != (size_t)job.output_size)
            file->errcode |= BGZF_ERR_IO;
        else
            file->block_address += job.output_size;

        lock.lock();
        if (job.error || (file->errcode & BGZF_ERR_IO))
        {
            failed = true;
            return -1;
        }
        job.state = free_block;
        head = (head + 1) % blocks.size();
        --queued;
        return 0;
    }

public:
    parallel_writer(BGZF *fp, int threads)
        : file(fp), compression_level(fp->compress_level), blocks(threads),
          head(0), tail(0), next_work(0), queued(0), ready(0), stopping(false), failed(false)
    {
        // Warm up CRC tables before workers also support older zlib builds.
        const unsigned char byte = 0;
        crc32(0, &byte, 1);
        workers.reserve(threads - 1);
        try
        {
            for (int i=1; i<threads; ++i)
                workers.emplace_back(&parallel_writer::work, this);
        }
        catch (...)
        {
            stop(); // Join any workers created before a thread-creation failure.
            throw;
        }
    }

    ~parallel_writer() { stop(); }

    void stop()
    {
        {
            std::lock_guard<std::mutex> lock(mutex);
            stopping = true;
        }
        work_available.notify_all();
        for (size_t i=0; i<workers.size(); ++i)
            if (workers[i].joinable()) workers[i].join();
    }

    int enqueue()
    {
        if (file->block_offset == 0) return 0;
        // Backpressure bounds all queued input/output storage to N block pairs.
        if (queued == blocks.size() && write_first() != 0) return -1;
        std::lock_guard<std::mutex> lock(mutex);
        if (failed) return -1;
        block &job = blocks[tail];
        job.input_size = file->block_offset;
        memcpy(job.input, file->uncompressed_block, job.input_size);
        job.error = 0;
        job.state = ready_block;
        tail = (tail + 1) % blocks.size();
        ++queued;
        ++ready;
        file->block_offset = 0;
        work_available.notify_one();
        return 0;
    }

    int drain()
    {
        while (queued != 0)
            if (write_first() != 0) return -1;
        return failed ? -1 : 0;
    }

    BGZF *owner() const { return file; }
};

struct writer_registry
{
    std::mutex mutex;
    std::vector<parallel_writer*> writers;
};

writer_registry &registry()
{
    static writer_registry value;
    return value;
}

void finish_at_exit()
{
    writer_registry &active = registry();
    std::lock_guard<std::mutex> lock(active.mutex);
    for (size_t i=0; i<active.writers.size(); ++i)
    {
        parallel_writer *writer = active.writers[i];
        // exit() skips local destructors. Preserve the serial error prefix:
        // drain submitted blocks only, not the partial block and not EOF.
        writer->drain();
        writer->owner()->parallel_writer = NULL;
        delete writer;
    }
    active.writers.clear();
}

bool register_writer(parallel_writer *writer)
{
    writer_registry &active = registry();
    // Register after registry() completes construction, so this callback runs
    // before its static destructor. Workers never call exit() or logging code.
    static const bool registered = std::atexit(finish_at_exit) == 0;
    if (!registered) return false;
    std::lock_guard<std::mutex> lock(active.mutex);
    active.writers.push_back(writer);
    return true;
}
}

extern "C" int bgzf_set_threads(BGZF *fp, int threads)
{
    if (!fp || !fp->is_write || threads < 1 || threads > BGZF_PARALLEL_MAX_THREADS || fp->parallel_writer)
        return -1;
    if (threads == 1) return 0;
#ifdef BGZF_MT
    if (fp->mt) return -1;
#endif
    parallel_writer *writer = NULL;
    try
    {
        writer = new parallel_writer(fp, threads);
        if (!register_writer(writer)) { delete writer; return -1; }
        fp->parallel_writer = writer;
        return 0;
    }
    catch (...)
    {
        delete writer;
        return -1;
    }
}

extern "C" int bgzf_parallel_queue(BGZF *fp)
{
    return static_cast<parallel_writer*>(fp->parallel_writer)->enqueue();
}

extern "C" int bgzf_parallel_flush(BGZF *fp)
{
    parallel_writer *writer = static_cast<parallel_writer*>(fp->parallel_writer);
    if (writer->enqueue() != 0) return -1;
    return writer->drain();
}

extern "C" void bgzf_parallel_destroy(BGZF *fp)
{
    parallel_writer *writer = static_cast<parallel_writer*>(fp->parallel_writer);
    if (!writer) return;
    writer_registry &active = registry();
    {
        std::lock_guard<std::mutex> lock(active.mutex);
        active.writers.erase(std::find(active.writers.begin(), active.writers.end(), writer));
    }
    fp->parallel_writer = NULL;
    delete writer;
}
