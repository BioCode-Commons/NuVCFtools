#                                               -*- Autoconf -*-
# Process this file with autoconf to produce a configure script.

AC_PREREQ([2.63])
AC_INIT([vcftools],
        [m4_esyscmd([build-aux/git-version-gen .tarball-version])],
        [https://github.com/vcftools/vcftools/issues])
AC_CONFIG_SRCDIR([src/cpp/vcftools.cpp])
AC_CONFIG_HEADERS([config.h])

# Automake invocation.
AM_INIT_AUTOMAKE([foreign])

# Checks for programs.
AC_PROG_CXX
AC_PROG_CC
AC_PROG_CPP
AM_PROG_AR
AC_PROG_RANLIB

# The ordered LD workers require C++11 threads. Fail during configure if the
# compiler/runtime cannot provide them, rather than silently ignoring the option.
AC_LANG_PUSH([C++])
ld_saved_CXXFLAGS="$CXXFLAGS"
CXXFLAGS="$CXXFLAGS -pthread"
AC_LINK_IFELSE([AC_LANG_PROGRAM([[#include <thread>]],
    [[std::thread worker([] {}); worker.join();]])], [],
    [AC_MSG_ERROR([A C++11-capable compiler with POSIX threads is required; set CXXFLAGS=-std=c++11 if needed])])
CXXFLAGS="$ld_saved_CXXFLAGS"
AC_LANG_POP([C++])

# Checks for perl.
AC_PATH_PROGS([PERL], [perl] [perl5], [false])
AS_IF([test "x$PERL" = "xfalse"],[
  AC_MSG_ERROR([Perl not found; check your \$PATH.])
])

pmdir_relative_path=`\
$PERL -MConfig \
      -wle '($_ = $Config{installsitelib})
            =~ s!^\Q$Config{siteprefix}/!!; \
            print'`

AC_ARG_WITH(
    [pmdir],
    AS_HELP_STRING(
      [--with-pmdir=DIR],
      [install Perl modules in DIR]),
    [PMDIR=${withval}],
    [PMDIR="$pmdir_relative_path"])

AC_SUBST([PMDIR])

# Checks for libraries.
PKG_CHECK_MODULES([ZLIB], [zlib])

# Optional native zlib-ng is confined to the input bridge. Keep system zlib
# linked independently so compressed output retains its original bytes.
AC_ARG_WITH([zlib-ng],
    AS_HELP_STRING([--with-zlib-ng], [enable native zlib-ng input (set ZLIB_NG_CFLAGS and ZLIB_NG_LIBS)]),
    [], [with_zlib_ng=no])
AC_ARG_VAR([ZLIB_NG_CFLAGS], [native zlib-ng header flags, for example -I/prefix/include])
AC_ARG_VAR([ZLIB_NG_LIBS], [native zlib-ng link flags, for example /prefix/lib/libz-ng.a])
AS_IF([test "x$with_zlib_ng" != "xno"], [
    AS_IF([test "x$with_zlib_ng" != "xyes"],
        [AC_MSG_ERROR([Use --with-zlib-ng with ZLIB_NG_CFLAGS and ZLIB_NG_LIBS, not a prefix argument])])
    AS_IF([test -z "$ZLIB_NG_LIBS"], [ZLIB_NG_LIBS="-lz-ng"])
    ng_saved_CPPFLAGS="$CPPFLAGS"
    ng_saved_LIBS="$LIBS"
    CPPFLAGS="$CPPFLAGS $ZLIB_NG_CFLAGS"
    LIBS="$ZLIB_NG_LIBS $LIBS"
    AC_MSG_CHECKING([for native zlib-ng input APIs])
    AC_LINK_IFELSE([AC_LANG_PROGRAM([[#define WITH_GZFILEOP
#include <zlib-ng.h>]], [[
        zng_stream stream = {0};
        if (zng_inflateInit2(&stream, 31) == Z_OK) {
            zng_inflateReset(&stream);
            zng_inflate(&stream, Z_FINISH);
            zng_inflateEnd(&stream);
        }
        gzFile file = zng_gzopen("", "rb");
        if (file) {
            char buffer[2];
            int32_t error;
            zng_gzbuffer(file, 1024);
            zng_gzgets(file, buffer, 2);
            zng_gztell(file);
            zng_gzeof(file);
            zng_gzerror(file, &error);
            zng_gzclose(file);
        }
        return zlibng_version() == 0;
    ]])], [AC_MSG_RESULT([yes])],
        [AC_MSG_FAILURE([Native zlib-ng with gzip file APIs is required for --with-zlib-ng])])
    AC_RUN_IFELSE([AC_LANG_PROGRAM([[#include <stdio.h>
#include <zlib-ng.h>]], [[
        FILE *version = fopen("conftest.ng-version", "w");
        if (!version) return 1;
        fputs(zlibng_version(), version);
        return fclose(version) != 0;
    ]])], [ng_version=`cat conftest.ng-version`],
        [ng_version="unknown (version probe did not run)"],
        [ng_version="cross-compiled (query zlibng_version at runtime)"])
    rm -f conftest.ng-version
    CPPFLAGS="$ng_saved_CPPFLAGS"
    LIBS="$ng_saved_LIBS"
    AC_DEFINE([HAVE_ZLIB_NG], [1], [Use native zlib-ng for optional input acceleration])
    AC_MSG_NOTICE([Input backend: native zlib-ng $ng_version; system zlib retains all output])
], [
    ZLIB_NG_CFLAGS=""
    ZLIB_NG_LIBS=""
    AC_MSG_NOTICE([Input backend: system zlib])
])
AC_SUBST([ZLIB_NG_CFLAGS])
AC_SUBST([ZLIB_NG_LIBS])

# Select the whole-member decoder independently of the streaming gzip reader.
AC_ARG_WITH([libdeflate],
    AS_HELP_STRING([--with-libdeflate@<:@=auto|yes|no@:>@], [use libdeflate to read complete BGZF members (default: auto)]),
    [], [with_libdeflate=auto])
AC_ARG_VAR([LIBDEFLATE_CFLAGS], [header flags for libdeflate])
AC_ARG_VAR([LIBDEFLATE_LIBS], [link flags for libdeflate])
AS_CASE([$with_libdeflate], [auto|yes|no], [], [AC_MSG_ERROR([Expected auto, yes or no for --with-libdeflate])])
have_libdeflate=no
AS_IF([test "x$with_libdeflate" != xno], [
    AS_IF([test -n "$PKG_CONFIG" && "$PKG_CONFIG" --exists libdeflate], [
        AS_IF([test -z "$LIBDEFLATE_CFLAGS"], [LIBDEFLATE_CFLAGS=`"$PKG_CONFIG" --cflags libdeflate`])
        AS_IF([test -z "$LIBDEFLATE_LIBS"], [LIBDEFLATE_LIBS=`"$PKG_CONFIG" --libs libdeflate`])
    ])
    AS_IF([test -z "$LIBDEFLATE_LIBS"], [LIBDEFLATE_LIBS="-ldeflate"])
    saved_deflate_CPPFLAGS="$CPPFLAGS"
    saved_deflate_LIBS="$LIBS"
    CPPFLAGS="$CPPFLAGS $LIBDEFLATE_CFLAGS"
    LIBS="$LIBDEFLATE_LIBS $LIBS"
    AC_MSG_CHECKING([for libdeflate with exact gzip member consumption])
    AC_LINK_IFELSE([AC_LANG_PROGRAM([[#include <libdeflate.h>]], [[
        struct libdeflate_decompressor *d = libdeflate_alloc_decompressor();
        unsigned char in@<:@32@:>@, out@<:@32@:>@;
        size_t used, produced;
        if (!d) return 1;
        (void)libdeflate_gzip_decompress_ex(d, in, sizeof(in), out, sizeof(out), &used, &produced);
        libdeflate_free_decompressor(d);
        return 0;
    ]])], [have_libdeflate=yes])
    AC_MSG_RESULT([$have_libdeflate])
    CPPFLAGS="$saved_deflate_CPPFLAGS"
    LIBS="$saved_deflate_LIBS"
])
AS_IF([test "x$have_libdeflate" = xyes], [
    AC_DEFINE([HAVE_LIBDEFLATE], [1], [Use libdeflate to read complete BGZF members])
], [
    AS_IF([test "x$with_libdeflate" = xyes], [AC_MSG_ERROR([Cannot link libdeflate_gzip_decompress_ex with the supplied flags])])
    LIBDEFLATE_CFLAGS=""
    LIBDEFLATE_LIBS=""
])
AC_SUBST([LIBDEFLATE_CFLAGS])
AC_SUBST([LIBDEFLATE_LIBS])

# Checks for header files.
AC_CHECK_HEADERS([arpa/inet.h fcntl.h limits.h netdb.h stdint.h stdlib.h string.h sys/socket.h unistd.h])

# Checks for typedefs, structures, and compiler characteristics.
AC_HEADER_STDBOOL
AC_C_INLINE
AC_TYPE_INT16_T
AC_TYPE_INT32_T
AC_TYPE_INT64_T
AC_TYPE_INT8_T
AC_TYPE_OFF_T
AC_TYPE_SIZE_T
AC_TYPE_SSIZE_T
AC_TYPE_UINT16_T
AC_TYPE_UINT32_T
AC_TYPE_UINT8_T

# Checks for operating system services or capabilities.
AC_SYS_LARGEFILE

# Checks for library functions.
AC_FUNC_ERROR_AT_LINE
AC_CHECK_FUNCS([gethostbyaddr gethostbyname malloc memset pow realloc select socket sqrt strchr strdup strerror strstr strtol])

# Optional features.
AC_ARG_ENABLE([pca],
              AS_HELP_STRING([--enable-pca], [enable PCA feature]),
              [pca=${enableval}],
              [pca=no])

AS_IF([test "x$pca" = "xyes"],[
  AC_CHECK_LIB([lapack], [dgeev_])
])

# Generate output.
AC_CONFIG_FILES([Makefile
                 src/Makefile
                 src/cpp/Makefile
                 src/perl/Makefile])
AC_OUTPUT
