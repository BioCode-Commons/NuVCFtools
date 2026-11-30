#ifndef OPTIONAL_ZLIB_NG_H
#define OPTIONAL_ZLIB_NG_H

#include <cstddef>
#include <cstdint>

// Keep native zlib-ng handles and headers in a separate translation unit.
// Its stream ABI differs from system zlib, which still owns every writer.
struct native_gzip_reader;
native_gzip_reader *native_gzip_open(const char *path, unsigned int buffer_size);
void native_gzip_close(native_gzip_reader *reader);
char *native_gzip_gets(native_gzip_reader *reader, char *buffer, int length);
std::int64_t native_gzip_tell(native_gzip_reader *reader);
bool native_gzip_eof(native_gzip_reader *reader);
int native_gzip_error(native_gzip_reader *reader);

struct native_gzip_decoder;
native_gzip_decoder *native_gzip_decoder_open();
void native_gzip_decoder_close(native_gzip_decoder *decoder);
bool native_gzip_decode(native_gzip_decoder *decoder,
                        const unsigned char *input, std::size_t input_size,
                        unsigned char *output, std::size_t capacity,
                        std::size_t &output_size);
const char *native_gzip_version();

#endif
