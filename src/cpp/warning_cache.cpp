#include "warning_cache.h"

#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <limits>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

#if defined(__linux__)
#include <sys/vfs.h>
#elif defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__)
#include <sys/param.h>
#include <sys/mount.h>
#endif

namespace {
typedef std::uint64_t word;
const word slot_bytes = 2 * sizeof(word);

word file_limit()
{
    return static_cast<word>(std::numeric_limits<off_t>::max());
}

word checked_end(word offset, word length)
{
    if (offset > file_limit() || length > file_limit() - offset)
        throw warning_cache_failure("warning history exceeds the temporary-file offset limit");
    return offset + length;
}

void read_exact(int fd, void *destination, std::size_t length, word offset)
{
    checked_end(offset, length);
    char *next = static_cast<char *>(destination);
    while (length != 0) {
        const std::size_t chunk = std::min<std::size_t>(length, 65536);
        const ssize_t n = pread(fd, next, chunk, static_cast<off_t>(offset));
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) throw warning_cache_failure("cannot read temporary warning history", n < 0 ? errno : 0);
        next += n;
        offset += n;
        length -= n;
    }
}

void write_exact(int fd, const void *source, std::size_t length, word offset)
{
    checked_end(offset, length);
    const char *next = static_cast<const char *>(source);
    while (length != 0) {
        const std::size_t chunk = std::min<std::size_t>(length, 65536);
        const ssize_t n = pwrite(fd, next, chunk, static_cast<off_t>(offset));
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) throw warning_cache_failure("cannot write temporary warning history", n < 0 ? errno : 0);
        next += n;
        offset += n;
        length -= n;
    }
}

void check_filesystem(int fd)
{
    struct stat status;
    if (fstat(fd, &status) != 0)
        throw warning_cache_failure("cannot inspect temporary warning file", errno);
    if (!S_ISREG(status.st_mode))
        throw warning_cache_failure("warning history requires a regular temporary file");
#if defined(__linux__)
    struct statfs filesystem;
    if (fstatfs(fd, &filesystem) != 0)
        throw warning_cache_failure("cannot inspect temporary warning filesystem", errno);
    if (static_cast<unsigned long>(filesystem.f_type) == 0x01021994UL ||
        static_cast<unsigned long>(filesystem.f_type) == 0x858458f6UL)
        throw warning_cache_failure("warning history cannot use tmpfs or ramfs; select disk storage with --temp");
#elif defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__)
    struct statfs filesystem;
    if (fstatfs(fd, &filesystem) != 0)
        throw warning_cache_failure("cannot inspect temporary warning filesystem", errno);
    if (std::strcmp(filesystem.f_fstypename, "tmpfs") == 0 ||
        std::strcmp(filesystem.f_fstypename, "ramfs") == 0 ||
        std::strcmp(filesystem.f_fstypename, "mfs") == 0)
        throw warning_cache_failure("warning history cannot use a RAM filesystem; select disk storage with --temp");
#else
    throw warning_cache_failure("disk warning history is not supported on this platform");
#endif
    // This rejects known RAM filesystems; it cannot identify every underlying
    // RAM-backed device or remote filesystem. The chosen storage must be disk.
}

class temporary_file
{
public:
    explicit temporary_file(const std::string &directory) : fd_(-1)
    {
        std::string pattern = directory;
        if (pattern.empty()) pattern = ".";
        if (pattern.back() != '/') pattern += '/';
        pattern += "vcftools-warnings-XXXXXX";
        std::vector<char> name(pattern.begin(), pattern.end());
        name.push_back('\0');
        fd_ = mkstemp(name.data());
        if (fd_ < 0) throw warning_cache_failure("cannot create temporary warning history; select disk storage with --temp", errno);
        if (unlink(name.data()) != 0) {
            const int saved_error = errno;
            close(fd_);
            fd_ = -1;
            throw warning_cache_failure("cannot unlink temporary warning history", saved_error);
        }
        try {
            if (fcntl(fd_, F_SETFD, FD_CLOEXEC) < 0)
                throw warning_cache_failure("cannot protect temporary warning file descriptor", errno);
            check_filesystem(fd_);
        } catch (...) {
            close(fd_);
            fd_ = -1;
            throw;
        }
    }
    ~temporary_file() { if (fd_ >= 0) close(fd_); }
    int fd() const { return fd_; }
    void size(word bytes)
    {
        checked_end(0, bytes);
        int result;
        do { result = ftruncate(fd_, static_cast<off_t>(bytes)); } while (result != 0 && errno == EINTR);
        if (result != 0) throw warning_cache_failure("cannot resize temporary warning index", errno);
    }
private:
    int fd_;
    temporary_file(const temporary_file &) = delete;
    temporary_file &operator=(const temporary_file &) = delete;
};

word hash_message(const std::string &message)
{
    word hash = UINT64_C(14695981039346656037);
    for (unsigned char byte : message) {
        hash ^= byte;
        hash *= UINT64_C(1099511628211);
    }
    return hash;
}

word index_size(word capacity)
{
    if (capacity > file_limit() / slot_bytes)
        throw warning_cache_failure("warning index exceeds the temporary-file offset limit");
    return capacity * slot_bytes;
}
} // namespace

class warning_cache::disk_set
{
public:
    disk_set(const std::string &preferred, const std::string &fallback)
        : capacity_(1024), count_(0), data_end_(1)
    {
        try {
            data_.reset(new temporary_file(preferred));
            directory_ = preferred;
        } catch (const warning_cache_failure &) {
            if (fallback == preferred) throw;
            data_.reset(new temporary_file(fallback));
            directory_ = fallback;
        }
        index_.reset(new temporary_file(directory_));
        // Offset zero denotes an empty index slot, independently of the hash.
        const char reserved = 0;
        write_exact(data_->fd(), &reserved, 1, 0);
        index_->size(index_size(capacity_));
    }

    bool contains(const std::string &message) const
    {
        word position;
        return locate(message, hash_message(message), position);
    }

    void remember(const std::string &message)
    {
        const word hash = hash_message(message);
        word position;
        if (locate(message, hash, position)) return;
        if (count_ >= capacity_ / 2) {
            grow();
            locate(message, hash, position);
        }
        const word length = message.size();
        const word body = checked_end(data_end_, sizeof(word));
        const word end = checked_end(body, length);
        write_exact(data_->fd(), &length, sizeof(length), data_end_);
        write_exact(data_->fd(), message.data(), message.size(), body);
        const word slot[2] = {hash, data_end_};
        write_exact(index_->fd(), slot, sizeof(slot), position * slot_bytes);
        data_end_ = end;
        ++count_;
    }

private:
    std::string directory_;
    std::unique_ptr<temporary_file> data_, index_;
    word capacity_, count_, data_end_;

    bool equals(word offset, const std::string &message) const
    {
        if (offset == 0 || offset >= data_end_ || data_end_ - offset < sizeof(word))
            throw warning_cache_failure("invalid temporary warning record offset");
        word length;
        read_exact(data_->fd(), &length, sizeof(length), offset);
        offset += sizeof(word);
        if (length > data_end_ - offset)
            throw warning_cache_failure("invalid temporary warning record length");
        if (length != message.size()) return false;
        char buffer[4096];
        std::size_t compared = 0;
        while (compared != message.size()) {
            const std::size_t chunk = std::min<std::size_t>(sizeof(buffer), message.size() - compared);
            read_exact(data_->fd(), buffer, chunk, offset + compared);
            if (std::memcmp(buffer, message.data() + compared, chunk) != 0) return false;
            compared += chunk;
        }
        return true;
    }

    bool locate(const std::string &message, word hash, word &position) const
    {
        position = hash & (capacity_ - 1);
        for (word visited = 0; visited != capacity_; ++visited) {
            word slot[2];
            read_exact(index_->fd(), slot, sizeof(slot), position * slot_bytes);
            if (slot[1] == 0) return false;
            if (slot[0] == hash && equals(slot[1], message)) return true;
            position = (position + 1) & (capacity_ - 1);
        }
        throw warning_cache_failure("temporary warning index has no empty slot");
    }

    void grow()
    {
        if (capacity_ > file_limit() / slot_bytes / 2)
            throw warning_cache_failure("warning index exceeds the temporary-file offset limit");
        const word next_capacity = capacity_ * 2;
        std::unique_ptr<temporary_file> next(new temporary_file(directory_));
        next->size(index_size(next_capacity));
        word buffer[8192]; // 64 KiB, independent of the number of warnings.
        const word slots_per_buffer = sizeof(buffer) / slot_bytes;
        for (word first = 0; first != capacity_;) {
            const word slots = std::min(slots_per_buffer, capacity_ - first);
            read_exact(index_->fd(), buffer, slots * slot_bytes, first * slot_bytes);
            for (word i = 0; i != slots; ++i) {
                const word *slot = buffer + 2 * i;
                if (slot[1] == 0) continue;
                word position = slot[0] & (next_capacity - 1);
                word existing[2];
                do {
                    read_exact(next->fd(), existing, sizeof(existing), position * slot_bytes);
                    if (existing[1] == 0) break;
                    position = (position + 1) & (next_capacity - 1);
                } while (true);
                write_exact(next->fd(), slot, slot_bytes, position * slot_bytes);
            }
            first += slots;
        }
        // Publish only a complete replacement; failures leave the old index live.
        index_.swap(next);
        capacity_ = next_capacity;
    }
};

warning_cache::warning_cache(std::size_t key_limit, std::size_t byte_limit)
    : key_limit_(key_limit), byte_limit_(byte_limit), stored_bytes_(0),
      temporary_directory_("/tmp"), output_directory_(".") {}

warning_cache::~warning_cache() {}

void warning_cache::configure(const std::string &temporary_directory,
                              const std::string &output_prefix)
{
    temporary_directory_ = temporary_directory;
    const std::size_t slash = output_prefix.find_last_of('/');
    output_directory_ = slash == std::string::npos ? "." :
                        slash == 0 ? "/" : output_prefix.substr(0, slash);
}

bool warning_cache::contains(const std::string &message) const
{
    return disk_ ? disk_->contains(message) : small_.find(message) != small_.end();
}

void warning_cache::remember(const std::string &message)
{
    if (disk_) {
        disk_->remember(message);
        return;
    }
    if (small_.find(message) != small_.end()) return;
    if (small_.size() < key_limit_ && message.size() <= byte_limit_ - stored_bytes_) {
        small_.insert(message);
        stored_bytes_ += message.size();
        return;
    }
    std::unique_ptr<disk_set> next(new disk_set(temporary_directory_, output_directory_));
    for (const std::string &previous : small_) next->remember(previous);
    next->remember(message);
    // No warnings are re-emitted during migration. Only a complete set replaces
    // the small cache, and a storage failure never enables unbounded RAM growth.
    disk_.swap(next);
    small_.clear();
    stored_bytes_ = 0;
}
