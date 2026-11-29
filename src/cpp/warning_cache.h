#ifndef VCFTOOLS_WARNING_CACHE_H
#define VCFTOOLS_WARNING_CACHE_H

#include <cstddef>
#include <exception>
#include <memory>
#include <set>
#include <string>

// A small in-memory set with an exact disk-backed set for longer histories.
// Limits bound retained history, not the caller's current message or path strings.
// A storage failure is terminal: destroy the cache without further lookup or
// insertion. A failed partial index write is not rolled back.
class warning_cache_failure : public std::exception
{
public:
    warning_cache_failure(const char *reason, int system_error = 0) noexcept
        : reason_(reason), system_error_(system_error) {}
    const char *what() const noexcept override { return reason_; }
    int system_error() const noexcept { return system_error_; }
private:
    const char *reason_;
    int system_error_;
};

class warning_cache
{
public:
    explicit warning_cache(std::size_t key_limit = 4096,
                           std::size_t byte_limit = 1024 * 1024);
    ~warning_cache();
    void configure(const std::string &temporary_directory,
                   const std::string &output_prefix);
    bool contains(const std::string &message) const;
    void remember(const std::string &message);
private:
    class disk_set;
    std::unique_ptr<disk_set> disk_;
    std::set<std::string> small_;
    std::size_t key_limit_, byte_limit_, stored_bytes_;
    std::string temporary_directory_, output_directory_;
    warning_cache(const warning_cache &) = delete;
    warning_cache &operator=(const warning_cache &) = delete;
};

#endif
