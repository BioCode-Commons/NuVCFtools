#ifndef NUVCFTOOLS_BGZF_INPUT_H
#define NUVCFTOOLS_BGZF_INPUT_H

#include <string>
#include <vector>
#include <zlib.h>

// Optional reader for unchanged, regular, canonical BGZF files. Unsupported or
// damaged files are declined by a complete validation pass before activation.
class parallel_bgzf_input
{
public:
    static parallel_bgzf_input *open_validated(const std::string &path,
                                               z_off_t offset, int workers, int validation_workers = 0);
    ~parallel_bgzf_input();

    // false means unavailable: the caller must replay this entire call through
    // its original gzFile. On false the destination is untouched.
    // true with result==NULL means ordinary end of input.
    bool gets(char *destination, int length, char *&result);
    // Complete short, NUL-free lines can be copied directly into the caller's
    // row. On false, clear the partial row and replay from the saved position.
    bool read_line(std::vector<char> &destination, size_t limit);
    bool eof() const;
    z_off_t tell() const;

private:
    struct state;
    state *input;
    explicit parallel_bgzf_input(state *value) : input(value) {}
    parallel_bgzf_input(const parallel_bgzf_input &);
    parallel_bgzf_input &operator=(const parallel_bgzf_input &);
};

#endif
