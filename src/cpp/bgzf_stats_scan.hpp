#ifndef NUVCF_BGZF_STATS_SCAN_HPP
#define NUVCF_BGZF_STATS_SCAN_HPP

#include "optional_zlib_ng.h"
#include <zlib.h>
#include <algorithm>
#include <atomic>
#include <cerrno>
#include <cstdint>
#include <cstring>
#include <fcntl.h>
#include <functional>
#include <limits>
#include <string>
#include <sys/stat.h>
#include <thread>
#include <unistd.h>
#include <vector>

// Speculative input with separate callbacks for range interiors and seams.
// All callback results must remain private until scan() succeeds.
namespace stats_bgzf
{
inline bool same_snapshot(const struct stat& a, const struct stat& b)
{
    if (a.st_dev != b.st_dev || a.st_ino != b.st_ino ||
        a.st_size != b.st_size || a.st_mtime != b.st_mtime ||
        a.st_ctime != b.st_ctime || a.st_mode != b.st_mode)
        return false;
#if defined(__linux__)
    return a.st_mtim.tv_nsec == b.st_mtim.tv_nsec &&
           a.st_ctim.tv_nsec == b.st_ctim.tv_nsec;
#elif defined(__APPLE__)
    return a.st_mtimespec.tv_nsec == b.st_mtimespec.tv_nsec &&
           a.st_ctimespec.tv_nsec == b.st_ctimespec.tv_nsec;
#else
    return true;
#endif
}

namespace detail
{
enum { member_bytes = 65536, buffer_bytes = 1048576, row_bytes = 1048576-2,
       max_threads = 256 };

struct errno_guard
{
    int saved;
    errno_guard() : saved(errno) {}
    ~errno_guard() { errno = saved; }
};

struct file_guard
{
    int fd;
    explicit file_guard(int descriptor) : fd(descriptor) {}
    ~file_guard() { if (fd >= 0) close(fd); }
};

inline bool unchanged(int fd, const struct stat& initial)
{
    struct stat current;
    return fstat(fd, &current) == 0 && same_snapshot(initial, current);
}

inline bool unchanged_path(int fd, const std::string& path, const struct stat& initial)
{
    struct stat current;
    return unchanged(fd, initial) && stat(path.c_str(), &current) == 0 &&
           same_snapshot(initial, current);
}

inline bool pread_exact(int fd, void* bytes, size_t size, off_t offset)
{
    unsigned char* destination = static_cast<unsigned char*>(bytes);
    while (size) {
        const ssize_t n = pread(fd, destination, size, offset);
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) return false;
        destination += n;
        size -= static_cast<size_t>(n);
        offset += n;
    }
    return true;
}

// Each private cursor has a fixed-size read buffer. No seek/read operation
// changes the caller's file position, and every refill checks the snapshot.
class buffered_input
{
    int fd;
    const struct stat& initial;
    off_t cursor, limit;
    std::vector<unsigned char> bytes;
    size_t used, available;
public:
    buffered_input(int descriptor, const struct stat& snapshot, off_t begin, off_t end)
        : fd(descriptor), initial(snapshot), cursor(begin), limit(end),
          bytes(buffer_bytes), used(0), available(0) {}

    off_t position() const { return cursor; }

    bool take(unsigned char* destination, size_t count)
    {
        if (cursor > limit || static_cast<std::uint64_t>(limit-cursor) < count)
            return false;
        while (count) {
            if (used == available) {
                if (!unchanged(fd, initial)) return false;
                const size_t wanted = static_cast<size_t>(
                    std::min<off_t>(limit-cursor, buffer_bytes));
                if (!wanted || !pread_exact(fd, bytes.data(), wanted, cursor))
                    return false;
                used = 0;
                available = wanted;
            }
            const size_t n = std::min(count, available-used);
            std::memcpy(destination, bytes.data()+used, n);
            used += n;
            cursor += static_cast<off_t>(n);
            destination += n;
            count -= n;
        }
        return true;
    }
};

inline unsigned member_size(const unsigned char* h)
{
    // Match the existing accelerated reader's conservative BGZF admission.
    // Other legal gzip headers retain the original parser.
    if (h[0] != 31 || h[1] != 139 || h[2] != 8 || h[3] != 4 ||
        h[10] != 6 || h[11] != 0 || h[12] != 'B' || h[13] != 'C' ||
        h[14] != 2 || h[15] != 0)
        return 0;
    const unsigned size = 1u+h[16]+(static_cast<unsigned>(h[17]) << 8);
    return size >= 26 && size <= member_bytes ? size : 0;
}

inline bool read_member(buffered_input& input, unsigned char* bytes, unsigned& size)
{
    if (!input.take(bytes, 18)) return false;
    size = member_size(bytes);
    return size && input.take(bytes+18, size-18);
}

inline std::uint32_t little_u32(const unsigned char* p)
{
    return static_cast<std::uint32_t>(p[0]) |
           (static_cast<std::uint32_t>(p[1]) << 8) |
           (static_cast<std::uint32_t>(p[2]) << 16) |
           (static_cast<std::uint32_t>(p[3]) << 24);
}

class decoder
{
    native_gzip_decoder* native;
    z_stream stream;
    bool initialized;
public:
    decoder() : native(native_gzip_decoder_open()), stream(), initialized(false) {}
    ~decoder()
    {
        if (initialized) inflateEnd(&stream);
        native_gzip_decoder_close(native);
    }

    bool decode(const unsigned char* compressed, unsigned size,
                unsigned char* decoded, size_t& decoded_size)
    {
        decoded_size = 0;
        bool valid = native && native_gzip_decode(native, compressed, size,
                                                  decoded, member_bytes, decoded_size);
        if (!valid) {
            if (!initialized) initialized = inflateInit2(&stream, 31) == Z_OK;
            if (!initialized || inflateReset(&stream) != Z_OK) return false;
            stream.next_in = const_cast<unsigned char*>(compressed);
            stream.avail_in = size;
            stream.next_out = decoded;
            stream.avail_out = member_bytes;
            const int result = inflate(&stream, Z_FINISH);
            valid = result == Z_STREAM_END && stream.total_in == size &&
                    stream.total_out <= member_bytes;
            decoded_size = stream.total_out;
        }
        // Both gzip decoders check the member CRC and ISIZE. Keep the explicit
        // length comparison as well, including empty members in the middle.
        return valid && decoded_size <= member_bytes &&
               decoded_size == little_u32(compressed+size-4);
    }

private:
    decoder(const decoder&);
    decoder& operator=(const decoder&);
};

// Only the already-consumed header prefix is mapped serially. Its members
// still receive complete CRC/ISIZE validation; a partial final member is
// decoded again by the first data worker.
inline bool locate_header_end(int fd, const struct stat& initial,
                              std::uint64_t header_bytes, off_t& begin,
                              size_t& skip)
{
    begin = 0;
    skip = 0;
    if (!header_bytes) return true;
    buffered_input input(fd, initial, 0, initial.st_size);
    decoder inflate;
    std::vector<unsigned char> compressed(member_bytes), decoded(member_bytes);
    while (header_bytes) {
        const off_t member_begin = input.position();
        unsigned size = 0;
        size_t produced = 0;
        if (!read_member(input, compressed.data(), size) ||
            !inflate.decode(compressed.data(), size, decoded.data(), produced))
            return false;
        if (header_bytes <= produced) {
            // Header offsets must end at an actual line boundary.
            if (decoded[static_cast<size_t>(header_bytes)-1] != '\n') return false;
            if (header_bytes == produced) begin = input.position();
            else {
                begin = member_begin;
                skip = static_cast<size_t>(header_bytes);
            }
            return true;
        }
        header_bytes -= produced;
    }
    return false;
}

// Cut discovery reads at most two member widths near each desired offset.
// A header-like sequence inside compressed payload is harmless: the worker
// on its left must later finish an exact, fully decoded member chain there.
// A false candidate therefore declines speculation instead of skipping data.
inline bool discover_cut(int fd, off_t desired, off_t end, off_t& cut)
{
    const size_t length = static_cast<size_t>(
        std::min<off_t>(end-desired, 2*member_bytes+18));
    std::vector<unsigned char> bytes(length);
    if (length && !pread_exact(fd, bytes.data(), length, desired)) return false;
    for (size_t i=0; i+18<=length; ++i) {
        const unsigned size = member_size(bytes.data()+i);
        if (size && end-(desired+static_cast<off_t>(i)) >= size) {
            cut = desired+static_cast<off_t>(i);
            return true;
        }
    }
    cut = end;
    return true;
}

struct range
{
    off_t begin, end;
    size_t skip;
    bool has_newline;
    std::string prefix, suffix;
    range(off_t first, off_t last, size_t skipped)
        : begin(first), end(last), skip(skipped), has_newline(false) {}
};

inline bool append_fragment(std::string& text, const char* bytes, size_t size)
{
    if (size > row_bytes || text.size() > row_bytes-size) return false;
    text.append(bytes, size);
    return true;
}

typedef std::function<bool(unsigned, const char*, size_t)> row_function;

inline bool publish(unsigned slot, const char* bytes, size_t size,
                    const row_function& row, const std::atomic<bool>& failed)
{
    if (failed.load(std::memory_order_relaxed) || !size || size > row_bytes)
        return false;
    const char last = bytes[size-1];
    // The legacy reader trims these bytes. Declining avoids changing empty
    // final fields or CRLF semantics in a speculative direct parser.
    if (last == ' ' || last == '\t' || last == '\r') return false;
    return row(slot, bytes, size);
}

// Keep an unfinished row contiguous with the next decoded member. Callbacks
// consume complete rows synchronously, so only range boundaries need ownership.
inline bool scan_contiguous_rows(unsigned slot, int fd, const struct stat& initial,
                                 range& part, const row_function& row,
                                 const std::atomic<bool>& failed)
{
    buffered_input input(fd, initial, part.begin, part.end);
    decoder inflate;
    std::vector<unsigned char> compressed(member_bytes), decoded(4 * member_bytes);
    size_t row_begin = 0, used = 0, skip = part.skip;
    while (input.position() < part.end) {
        if (failed.load(std::memory_order_relaxed)) return false;
        if (decoded.size() - used < member_bytes) {
            const size_t pending = used - row_begin;
            if (row_begin && pending)
                std::memmove(decoded.data(), decoded.data() + row_begin, pending);
            row_begin = 0;
            used = pending;
            if (decoded.size() - used < member_bytes)
                decoded.resize(used + member_bytes);
        }

        unsigned compressed_size = 0;
        size_t produced = 0;
        if (!read_member(input, compressed.data(), compressed_size) ||
            !inflate.decode(compressed.data(), compressed_size, decoded.data() + used, produced) ||
            skip > produced) return false;

        const char* bytes = reinterpret_cast<const char*>(decoded.data());
        const char* cursor = bytes + used + skip;
        if (skip) row_begin = used + skip;
        skip = 0;
        used += produced;
        const char* end = bytes + used;
        if (std::memchr(cursor, '\0', end - cursor)) return false;
        while (cursor < end) {
            const char* newline = static_cast<const char*>(std::memchr(cursor, '\n', end - cursor));
            if (!newline) break;
            const size_t length = static_cast<size_t>(newline - (bytes + row_begin));
            if (length > row_bytes) return false;
            if (!part.has_newline) {
                part.prefix.assign(bytes + row_begin, length);
                part.has_newline = true;
            } else if (!publish(slot, bytes + row_begin, length, row, failed)) {
                return false;
            }
            cursor = newline + 1;
            row_begin = static_cast<size_t>(cursor - bytes);
        }
        if (used - row_begin > row_bytes) return false;
    }
    if (input.position() != part.end || skip) return false;
    std::string& tail = part.has_newline ? part.suffix : part.prefix;
    tail.assign(reinterpret_cast<const char*>(decoded.data() + row_begin), used - row_begin);
    return true;
}

inline void scan_range(unsigned slot, int fd, const struct stat& initial,
                       range& part, const row_function& row,
                       std::atomic<bool>& failed)
{
    try {
        if (scan_contiguous_rows(slot, fd, initial, part, row, failed)) return;
    } catch (...) {
        // Allocation and callback failures decline the speculative scan.
    }
    failed.store(true, std::memory_order_relaxed);
}



inline bool scan_impl(const std::string& path, std::uint64_t header_bytes,
                      unsigned threads, const row_function& row, const row_function& boundary,
                      const struct stat* opening_snapshot, bool ordered = false)
{
    if (!threads || threads > max_threads || !row || !boundary) return false;
    int flags = O_RDONLY;
#ifdef O_NONBLOCK
    // A path can become a FIFO after the caller records its regular-file
    // snapshot. Open without blocking; fstat below still rejects it.
    flags |= O_NONBLOCK;
#endif
#ifdef O_CLOEXEC
    flags |= O_CLOEXEC;
#endif
    file_guard file(open(path.c_str(), flags));
    struct stat initial;
    if (file.fd < 0 || fstat(file.fd, &initial) != 0 ||
        !S_ISREG(initial.st_mode) || initial.st_size < 26 ||
        (opening_snapshot && !same_snapshot(*opening_snapshot, initial)) ||
        !unchanged_path(file.fd, path, initial))
        return false;

    // Old zlib builds may initialize CRC tables on first use.
    const unsigned char byte = 0;
    crc32(0, &byte, 1);
    off_t begin = 0;
    size_t skip = 0;
    if (!locate_header_end(file.fd, initial, header_bytes, begin, skip) ||
        !unchanged_path(file.fd, path, initial))
        return false;
    if (begin == initial.st_size) return true;

    if (ordered) {
        // The header cursor is a row boundary. With a single reader there is
        // no crossing row to defer or merge. Deliver the EOF tail last.
        range whole(begin, initial.st_size, skip);
        whole.has_newline = true;
        std::atomic<bool> failed(false);
        scan_range(0, file.fd, initial, whole, row, failed);
        if (failed.load(std::memory_order_relaxed)) return false;
        if (!whole.suffix.empty() && !publish(0, whole.suffix.data(), whole.suffix.size(), row, failed))
            return false;
        return unchanged_path(file.fd, path, initial);
    }

    std::vector<range> ranges;
    ranges.reserve(threads);
    const off_t distance = initial.st_size-begin;
    off_t previous = begin;
    for (unsigned i=1; i<threads; ++i) {
        const off_t desired = begin+(distance/threads)*i+
            ((distance%threads)*i)/threads;
        off_t cut = initial.st_size;
        if (!discover_cut(file.fd, desired, initial.st_size, cut)) return false;
        if (cut == initial.st_size) break;
        if (cut > previous) {
            ranges.emplace_back(previous, cut, ranges.empty() ? skip : 0);
            previous = cut;
        }
    }
    ranges.emplace_back(previous, initial.st_size, ranges.empty() ? skip : 0);
    if (!unchanged_path(file.fd, path, initial)) return false;

    std::atomic<bool> failed(false);
    std::vector<std::thread> workers;
    workers.reserve(ranges.size()-1);
    try {
        for (unsigned i=1; i<ranges.size(); ++i)
            workers.emplace_back([&, i] {
                scan_range(i, file.fd, initial, ranges[i], row, failed);
            });
    } catch (...) {
        failed.store(true, std::memory_order_relaxed);
    }
    if (!failed.load(std::memory_order_relaxed))
        scan_range(0, file.fd, initial, ranges[0], row, failed);
    for (size_t i=0; i<workers.size(); ++i) workers[i].join();
    if (failed.load(std::memory_order_relaxed) ||
        !unchanged_path(file.fd, path, initial))
        return false;

    // Interior callbacks preserve order within each range. A joined prefix
    // belongs before that range's interior; the EOF tail uses slot threads.
    // Boundary callbacks run only after every worker has joined.
    std::string pending;
    for (size_t i=0; i<ranges.size(); ++i) {
        range& part = ranges[i];
        if (!append_fragment(pending, part.prefix.data(), part.prefix.size()))
            return false;
        if (part.has_newline) {
            if (!publish(static_cast<unsigned>(i), pending.data(), pending.size(), boundary, failed)) return false;
            pending.clear();
            pending.swap(part.suffix);
        }
    }
    if (!pending.empty() && !publish(threads, pending.data(), pending.size(), boundary, failed))
        return false;
    return unchanged_path(file.fd, path, initial);
}
} // namespace detail

// Interior slots are below threads and are never used concurrently. After
// joining workers, boundary(slot) supplies the row preceding that interior.
// Slots without a complete prefix have no boundary callback or interior rows.
// Boundary(threads) is the optional final unterminated row. Publish in this
// order: boundary(0), interior(0), ..., boundary(threads). Row pointers last
// only through their callback; the caller's input cursor and errno are intact.
inline bool scan(const std::string& path, std::uint64_t header_bytes,
                 unsigned threads,
                 const std::function<bool(unsigned, const char*, size_t)>& row,
                 const std::function<bool(unsigned, const char*, size_t)>& boundary,
                 const struct stat* opening_snapshot = NULL)
{
    detail::errno_guard saved_errno;
    try { return detail::scan_impl(path, header_bytes, threads, row, boundary, opening_snapshot); }
    catch (...) { return false; }
}
// A one-core consumer processes validated rows immediately. Its private state
// must be discardable on any later BGZF, row or snapshot failure.
inline bool scan_ordered(const std::string& path, std::uint64_t header_bytes,
                         const detail::row_function& row, const struct stat& snapshot)
{
    detail::errno_guard saved_errno;
    try { return detail::scan_impl(path, header_bytes, 1, row, row, &snapshot, true); }
    catch (...) { return false; }
}
} // namespace stats_bgzf
#endif
