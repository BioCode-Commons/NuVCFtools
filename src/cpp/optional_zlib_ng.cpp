#ifdef HAVE_CONFIG_H
#include "config.h"
#endif
#include "optional_zlib_ng.h"
#include <limits>
#include <new>

#if defined(HAVE_ZLIB_NG) && HAVE_ZLIB_NG
// Native gzip declarations require this consumer feature macro.
#ifndef WITH_GZFILEOP
#define WITH_GZFILEOP
#endif
#include <zlib-ng.h>

struct native_gzip_reader
{
    gzFile file;
};

native_gzip_reader *native_gzip_open(const char *path, unsigned int buffer_size)
{
    native_gzip_reader *reader = new (std::nothrow) native_gzip_reader;
    if (!reader) return NULL;
    reader->file = zng_gzopen(path, "rb");
    if (!reader->file || zng_gzbuffer(reader->file, buffer_size) != 0)
    {
        if (reader->file) zng_gzclose(reader->file);
        delete reader;
        return NULL;
    }
    return reader;
}

void native_gzip_close(native_gzip_reader *reader)
{
    if (!reader) return;
    zng_gzclose(reader->file);
    delete reader;
}

char *native_gzip_gets(native_gzip_reader *reader, char *buffer, int length)
{
    return zng_gzgets(reader->file, buffer, length);
}

std::int64_t native_gzip_tell(native_gzip_reader *reader)
{
    return zng_gztell(reader->file);
}

bool native_gzip_eof(native_gzip_reader *reader)
{
    return zng_gzeof(reader->file) != 0;
}

int native_gzip_error(native_gzip_reader *reader)
{
    int32_t error = Z_OK;
    zng_gzerror(reader->file, &error);
    return error;
}

const char *native_gzip_version() { return zlibng_version(); }

#else

// The default build has no zlib-ng dependency and takes the original paths.
native_gzip_reader *native_gzip_open(const char *, unsigned int) { return NULL; }
void native_gzip_close(native_gzip_reader *) {}
char *native_gzip_gets(native_gzip_reader *, char *, int) { return NULL; }
std::int64_t native_gzip_tell(native_gzip_reader *) { return -1; }
bool native_gzip_eof(native_gzip_reader *) { return false; }
int native_gzip_error(native_gzip_reader *) { return 0; }
const char *native_gzip_version() { return NULL; }

#endif

#if defined(HAVE_LIBDEFLATE) && HAVE_LIBDEFLATE
#include <libdeflate.h>

struct native_gzip_decoder
{
    libdeflate_decompressor *handle;
};

native_gzip_decoder *native_gzip_decoder_open()
{
    native_gzip_decoder *decoder = new (std::nothrow) native_gzip_decoder;
    if (!decoder) return NULL;
    decoder->handle = libdeflate_alloc_decompressor();
    if (!decoder->handle) {
        delete decoder;
        return NULL;
    }
    return decoder;
}

void native_gzip_decoder_close(native_gzip_decoder *decoder)
{
    if (!decoder) return;
    libdeflate_free_decompressor(decoder->handle);
    delete decoder;
}

bool native_gzip_decode(native_gzip_decoder *decoder,
                        const unsigned char *input, std::size_t input_size,
                        unsigned char *output, std::size_t capacity,
                        std::size_t &output_size)
{
    output_size = 0;
    std::size_t consumed = 0;
    const libdeflate_result result = libdeflate_gzip_decompress_ex(decoder->handle,
        input, input_size, output, capacity, &consumed, &output_size);
    // A successful BGZF read covers exactly one CRC-checked gzip member.
    return result == LIBDEFLATE_SUCCESS && consumed == input_size && output_size <= capacity;
}

#elif defined(HAVE_ZLIB_NG) && HAVE_ZLIB_NG
struct native_gzip_decoder
{
    zng_stream stream;
    native_gzip_decoder() : stream() {}
};

native_gzip_decoder *native_gzip_decoder_open()
{
    native_gzip_decoder *decoder = new (std::nothrow) native_gzip_decoder;
    if (!decoder) return NULL;
    if (zng_inflateInit2(&decoder->stream, 31) != Z_OK)
    {
        delete decoder;
        return NULL;
    }
    return decoder;
}

void native_gzip_decoder_close(native_gzip_decoder *decoder)
{
    if (!decoder) return;
    zng_inflateEnd(&decoder->stream);
    delete decoder;
}

bool native_gzip_decode(native_gzip_decoder *decoder,
                        const unsigned char *input, std::size_t input_size,
                        unsigned char *output, std::size_t capacity,
                        std::size_t &output_size)
{
    output_size = 0;
    if (input_size > std::numeric_limits<uint32_t>::max() ||
        capacity > std::numeric_limits<uint32_t>::max() ||
        zng_inflateReset(&decoder->stream) != Z_OK)
        return false;
    zng_stream &stream = decoder->stream;
    stream.next_in = input;
    stream.avail_in = static_cast<uint32_t>(input_size);
    stream.next_out = output;
    stream.avail_out = static_cast<uint32_t>(capacity);
    const int result = zng_inflate(&stream, Z_FINISH);
    output_size = stream.total_out;
    // A BGZF block is one complete gzip member, including CRC and ISIZE.
    return result == Z_STREAM_END && stream.total_in == input_size &&
           stream.total_out <= capacity;
}

#else
native_gzip_decoder *native_gzip_decoder_open() { return NULL; }
void native_gzip_decoder_close(native_gzip_decoder *) {}
bool native_gzip_decode(native_gzip_decoder *, const unsigned char *, std::size_t,
                        unsigned char *, std::size_t, std::size_t &output_size)
{
    output_size = 0;
    return false;
}
#endif
