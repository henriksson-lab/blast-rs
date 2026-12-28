/* /private/tmp/claude-502/s/729854013464/scratchpad/corebuild/c++/ReleaseMT/inc/ncbiconf_unix.h.  Generated from config.h.in by configure.  */
/* src/build-system/config.h.in.  Generated from src/build-system/configure.ac by autoheader.  */

/* Define if building universal (internal helper macro) */
/* #undef AC_APPLE_UNIVERSAL_BUILD */

/* Define to 1 to use 64-bit bitset indices. */
/* #undef BM64ADDR */

/* Define to 1 if necessary to get FIONBIO (e.g., on Solaris) */
/* #undef BSD_COMP */

/* Define to one of `_getb67', `GETB67', `getb67' for Cray-2 and Cray-YMP
   systems. This function is required for `alloca.c' support on those systems.
   */
/* #undef CRAY_STACKSEG_END */

/* Define to 1 if using `alloca.c'. */
/* #undef C_ALLOCA */

/* Define to 1 if you have the <Accelerate/Accelerate.h> header file. */
#define HAVE_ACCELERATE_ACCELERATE_H 1

/* Define to 1 if you have the `accept4' function. */
/* #undef HAVE_ACCEPT4 */

/* Define to 1 if you have the `alarm' function. */
#define HAVE_ALARM 1

/* Define to 1 if you have `alloca', as a function or macro. */
#define HAVE_ALLOCA 1

/* Define to 1 if you have <alloca.h> and it should be used (not on Ultrix).
   */
#define HAVE_ALLOCA_H 1

/* Define to 1 if you have the <arpa/inet.h> header file. */
#define HAVE_ARPA_INET_H 1

/* Define to 1 if you have the `asprintf' function. */
#define HAVE_ASPRINTF 1

/* Define to 1 if you have the `atoll' function. */
#define HAVE_ATOLL 1

/* Define to 1 if you have the <atomic.h> header file. */
/* #undef HAVE_ATOMIC_H */

/* Define to 1 if your compiler supports
   __attribute__((visibility("default"))) */
/* #undef HAVE_ATTRIBUTE_VISIBILITY_DEFAULT */

/* Define to 1 if you have the <backward.hpp> header file. */
/* #undef HAVE_BACKWARD_HPP */

/* Define to 1 if you have the `basename' function. */
#define HAVE_BASENAME 1

/* Define to 1 if you have the `bcopy' function. */
#define HAVE_BCOPY 1

/* Define to 1 if NCBI C++ API for BerkeleyDB is available. */
/* #undef HAVE_BDB */

/* Define to 1 if NCBI C++ API for BerkeleyDB based data cache is available.
   */
/* #undef HAVE_BDB_CACHE */

/* Define to 1 if Berkeley DB libraries are available. */
/* #undef HAVE_BERKELEY_DB */

/* Define to 1 if the Berkeley `db_cxx' library is available. */
/* #undef HAVE_BERKELEY_DB_CXX */

/* Define to 1 if the `Boost.Chrono' library is available. */
/* #undef HAVE_BOOST_CHRONO */

/* Define to 1 if the `Boost.Filesystem' library is available. */
/* #undef HAVE_BOOST_FILESYSTEM */

/* Define to 1 if the `Boost.Iostreams' library is available. */
/* #undef HAVE_BOOST_IOSTREAMS */

/* Define to 1 if the `Boost.Program-Options' library is available. */
/* #undef HAVE_BOOST_PROGRAM_OPTIONS */

/* Define to 1 if the `Boost.Regex' library is available. */
/* #undef HAVE_BOOST_REGEX */

/* Define to 1 if the `Boost.Serialization' library is available. */
/* #undef HAVE_BOOST_SERIALIZATION */

/* Define to 1 if the `Boost.Spirit' headers are available. */
/* #undef HAVE_BOOST_SPIRIT */

/* Define to 1 if the `Boost.System' library is available. */
/* #undef HAVE_BOOST_SYSTEM */

/* Define to 1 if the `Boost.Test' libraries are available. */
/* #undef HAVE_BOOST_TEST */

/* Define to 1 if the `Boost.Thread' library is available. */
/* #undef HAVE_BOOST_THREAD */

/* Define to 1 if the C++ compiler supports __builtin_bswap32. */
#define HAVE_BUILTIN_BSWAP 1

/* Define to 1 if the C++ compiler supports __builtin_expect. */
#define HAVE_BUILTIN_EXPECT 1

/* Define to 1 if you have the <clapack.h> header file. */
/* #undef HAVE_CLAPACK_H */

/* Define to 1 if you have the `clock_gettime' function. */
/* #undef HAVE_CLOCK_GETTIME */

/* Define to 1 if you have the <common/ncbi_build_ver.h> header file. */
#define HAVE_COMMON_NCBI_BUILD_VER_H 1

/* Define to 1 if you have the <com_err.h> header file. */
#define HAVE_COM_ERR_H 1

/* Define to 1 if the preprocessor supports GNU-style variadic macros. */
#define HAVE_CPP_GNU_VARARGS 1

/* Define to 1 if the preprocessor supports C99-style variadic macros. */
#define HAVE_CPP_STD_VARARGS 1

/* Define to 1 if you have the <cpuid.h> header file. */
/* #undef HAVE_CPUID_H */

/* Define to 1 if `abi::__cxa_demangle' is available from <cxxabi.h>. */
#define HAVE_CXA_DEMANGLE 1

/* Define to 1 if you have the <cxxabi.h> header file. */
#define HAVE_CXXABI_H 1

/* Define to 1 if you have the `daemon' function. */
#define HAVE_DAEMON 1

/* Define to 1 if you have the `dbopen' function. */
#define HAVE_DBOPEN 1

/* Define to 1 if you have the declaration of `CLOCK_MONOTONIC', and to 0 if
   you don't. */
#define HAVE_DECL_CLOCK_MONOTONIC 1

/* Define to 1 if you have the declaration of `CLOCK_REALTIME', and to 0 if
   you don't. */
#define HAVE_DECL_CLOCK_REALTIME 1

/* Define to 1 if you have the declaration of `CLOCK_SGI_CYCLE', and to 0 if
   you don't. */
#define HAVE_DECL_CLOCK_SGI_CYCLE 0

/* Define to 1 if you have the <dirent.h> header file. */
#define HAVE_DIRENT_H 1

/* Define to 1 if you have the <dlfcn.h> header file. */
#define HAVE_DLFCN_H 1

/* Define to 1 if you don't have `vprintf' but do have `_doprnt.' */
/* #undef HAVE_DOPRNT */

/* Define to 1 if you have the `erf' function. */
#define HAVE_ERF 1

/* Define to 1 if you have the <errno.h> header file. */
#define HAVE_ERRNO_H 1

/* Define to 1 if you have the `error_message' function. */
#define HAVE_ERROR_MESSAGE 1

/* Define to 1 if you have the `euidaccess' function. */
/* #undef HAVE_EUIDACCESS */

/* Define to 1 if you have the `eventfd' function. */
/* #undef HAVE_EVENTFD */

/* Define to 1 if you have the `execvpe' function. */
/* #undef HAVE_EXECVPE */

/* Define to 1 if you have the `FCGX_Accept_r' function. */
/* #undef HAVE_FCGX_ACCEPT_R */

/* Define to 1 if you have the <fcntl.h> header file. */
#define HAVE_FCNTL_H 1

/* Define to 1 if you have the `freehostent' function. */
#define HAVE_FREEHOSTENT 1

/* Define to 1 if FreeType is available. */
/* #undef HAVE_FREETYPE */

/* Define to 1 if you have the `fseeko' function. */
#define HAVE_FSEEKO 1

/* Define to 1 if you have the `fstat' function. */
#define HAVE_FSTAT 1

/* Define to 1 if you have the <fstream> header file. */
#define HAVE_FSTREAM 1

/* Define to 1 if you have the <fstream.h> header file. */
/* #undef HAVE_FSTREAM_H */

/* Define to 1 if your localtime_r returns a int. */
/* #undef HAVE_FUNC_LOCALTIME_R_INT */

/* Define to 1 if your localtime_r returns a struct tm*. */
#define HAVE_FUNC_LOCALTIME_R_TM 1

/* Define to 1 if you have the `getaddrinfo' function. */
#define HAVE_GETADDRINFO 1

/* Define to 1 if you have the `getgrouplist' function. */
#define HAVE_GETGROUPLIST 1

/* Define to 1 if you have the `gethostent_r' function. */
/* #undef HAVE_GETHOSTENT_R */

/* Define to 1 if you have the `gethrtime' function. */
/* #undef HAVE_GETHRTIME */

/* Define to 1 if you have the `getipnodebyaddr' function. */
#define HAVE_GETIPNODEBYADDR 1

/* Define to 1 if you have the `getipnodebyname' function. */
#define HAVE_GETIPNODEBYNAME 1

/* Define to 1 if you have the `getloadavg' function. */
#define HAVE_GETLOADAVG 1

/* Define to 1 if you have the `getlogin_r' function */
#define HAVE_GETLOGIN_R 1

/* Define to 1 if you have the `getnameinfo' function. */
#define HAVE_GETNAMEINFO 1

/* Define to 1 if you have the `getopt' function. */
#define HAVE_GETOPT 1

/* Define to 1 if you have the <getopt.h> header file. */
#define HAVE_GETOPT_H 1

/* Define to 1 if you have the `getpagesize' function. */
#define HAVE_GETPAGESIZE 1

/* Define to 1 if you have the `getpass' function. */
#define HAVE_GETPASS 1

/* Define to 1 if you have the `getpassphrase' function. */
/* #undef HAVE_GETPASSPHRASE */

/* Define to 1 if you have the `getpwuid' function. */
#define HAVE_GETPWUID 1

/* Define to 1 if you have the `getrusage' function. */
#define HAVE_GETRUSAGE 1

/* Define to 1 if you have the `gettimeofday' function. */
#define HAVE_GETTIMEOFDAY 1

/* Define to 1 if you have the `getuid' function. */
#define HAVE_GETUID 1

/* Define to 1 if you have the <gnutls/abstract.h> header file. */
/* #undef HAVE_GNUTLS_ABSTRACT_H */

/* Define to 1 if you have the `gnutls_certificate_set_verify_function'
   function. */
/* #undef HAVE_GNUTLS_CERTIFICATE_SET_VERIFY_FUNCTION */

/* Define to 1 if you have the `gnutls_record_disable_padding' function. */
/* #undef HAVE_GNUTLS_RECORD_DISABLE_PADDING */

/* Define to 1 if you have the `gnutls_rnd' function. */
/* #undef HAVE_GNUTLS_RND */

/* Define to 1 if you have the <gsl/gsl> header file. */
/* #undef HAVE_GSL_GSL */

/* Define to 1 if ICU libraries are available. */
/* #undef HAVE_ICU */

/* Define to 1 if you have the <ieeefp.h> header file. */
/* #undef HAVE_IEEEFP_H */

/* Define to 1 if you have the `inet_ntoa_r' function. */
/* #undef HAVE_INET_NTOA_R */

/* Define to 1 if you have the `inet_ntop' function. */
#define HAVE_INET_NTOP 1

/* Define to 1 if the system has the type `intptr_t'. */
#define HAVE_INTPTR_T 1

/* Define to 1 if you have the <inttypes.h> header file. */
#define HAVE_INTTYPES_H 1

/* Define to 1 if you have the <iostream> header file. */
#define HAVE_IOSTREAM 1

/* Define to 1 if you have the <iostream.h> header file. */
/* #undef HAVE_IOSTREAM_H */

/* Define to 1 if you have `ios(_base)::register_callback'. */
#define HAVE_IOS_REGISTER_CALLBACK 1

/* Define to 1 if you have the <langinfo.h> header file. */
#define HAVE_LANGINFO_H 1

/* Define to 1 if you have the <lapacke.h> header file. */
/* #undef HAVE_LAPACKE_H */

/* Define to 1 if you have the <lapacke/lapacke.h> header file. */
/* #undef HAVE_LAPACKE_LAPACKE_H */

/* Define to 1 if you have the `lchown' function. */
#define HAVE_LCHOWN 1

/* Define to 1 if libparquet is available. */
/* #undef HAVE_LIBAPACHE_ARROW */

/* Define to 1 if libavrocpp is available. */
/* #undef HAVE_LIBAVRO */

/* Define to 1 if libaws-cpp-sdk-s3 is available. */
/* #undef HAVE_LIBAWS_SDK */

/* Define to 1 if libbackward is available. */
/* #undef HAVE_LIBBACKWARD_CPP */

/* Define to 1 if libbz2 is available. */
#define HAVE_LIBBZ2 1

/* Define to 1 if libcassandra is available. */
/* #undef HAVE_LIBCASSANDRA */

/* Define to 1 if historically non-public CONNECT extensions are available. */
#define HAVE_LIBCONNEXT 1

/* Define to 1 if libcppkafka is available. */
/* #undef HAVE_LIBCPPKAFKA */

/* Define to 1 if libcrc32c is available. */
/* #undef HAVE_LIBCRC32C */

/* Define to 1 if CRYPT is available, either in its own library or as part of
   the standard libraries. */
#define HAVE_LIBCRYPT 1

/* Define to 1 if libcurl is available. */
#define HAVE_LIBCURL 1

/* Define to 1 if DEMANGLE is available, either in its own library or as part
   of the standard libraries. */
/* #undef HAVE_LIBDEMANGLE */

/* Define to 1 if DL is available, either in its own library or as part of the
   standard libraries. */
#define HAVE_LIBDL 1

/* Define to 1 if libdrmaa2 is available. */
/* #undef HAVE_LIBDRMAA2 */

/* Define to 1 if libdw is available. */
/* #undef HAVE_LIBDW */

/* Define to 1 if libexpat is available. */
#define HAVE_LIBEXPAT 1

/* Define to 1 if libexslt is available. */
#define HAVE_LIBEXSLT 1

/* Define to 1 if FastCGI libraries are available. */
/* #undef HAVE_LIBFASTCGI */

/* Define to 1 if libfastcgipp is available. */
/* #undef HAVE_LIBFASTCGIPP */

/* Define to 1 if FreeTDS libraries are available. */
/* #undef HAVE_LIBFTDS */

/* Define to 1 if libftgl is available. */
/* #undef HAVE_LIBFTGL */

/* Define to 1 if libgcrypt is available. */
/* #undef HAVE_LIBGCRYPT */

/* Define to 1 if you have the <libgen.h> header file. */
#define HAVE_LIBGEN_H 1

/* Define to 1 if libgif is available. */
/* #undef HAVE_LIBGIF */

/* Define to 1 if libgl2ps is available. */
/* #undef HAVE_LIBGL2PS */

/* Define to 1 if GLEW is available, either in its own library or as part of
   the standard libraries. */
/* #undef HAVE_LIBGLEW */

/* Define to 1 if you have libglut. */
/* #undef HAVE_LIBGLUT */

/* Define to 1 if libgmock is available. */
/* #undef HAVE_LIBGMOCK */

/* Define to 1 if libgmp is available. */
/* #undef HAVE_LIBGMP */

/* Define to 1 if libgnutls is available. */
/* #undef HAVE_LIBGNUTLS */

/* Define to 1 if libgoogle_cloud_cpp_storage is available. */
/* #undef HAVE_LIBGOOGLE_CLOUD */

/* Define to 1 if libgrpc++ is available. */
/* #undef HAVE_LIBGRPC */

/* Define to 1 if libgsoapssl++ is available. */
/* #undef HAVE_LIBGSOAP */

/* Define to 1 if libh2o is available. */
/* #undef HAVE_LIBH2O */

/* Define to 1 if libhdf5_cpp is available. */
/* #undef HAVE_LIBHDF5 */

/* Define to 1 if libhiredis is available. */
/* #undef HAVE_LIBHIREDIS */

/* Define to 1 if ICONV is available, either in its own library or as part of
   the standard libraries. */
#define HAVE_LIBICONV 1

/* Define to 1 if libjaegertracing is available. */
/* #undef HAVE_LIBJAEGER */

/* Define to 1 if libjpeg is available. */
/* #undef HAVE_LIBJPEG */

/* Define to 1 if libgssapi_krb5 is available. */
#define HAVE_LIBKRB5 1

/* Define to 1 if KSTAT is available, either in its own library or as part of
   the standard libraries. */
/* #undef HAVE_LIBKSTAT */

/* Define to 1 if liblapack is available. */
#define HAVE_LIBLAPACK 1

/* Define to 1 if libleveldb is available. */
/* #undef HAVE_LIBLEVELDB */

/* Define to 1 if liblmdb is available. */
/* #undef HAVE_LIBLMDB */

/* Define to 1 if liblzo2 is available. */
/* #undef HAVE_LIBLZO */

/* Define to 1 if libmagic is available. */
/* #undef HAVE_LIBMAGIC */

/* Define to 1 if libmbedtls is available. */
/* #undef HAVE_LIBMBEDTLS */

/* Define to 1 if libmimetic is available. */
/* #undef HAVE_LIBMIMETIC */

/* Define to 1 if libmongoclient is available. */
/* #undef HAVE_LIBMONGODB */

/* Define to 1 if libmongocxx is available. */
/* #undef HAVE_LIBMONGODB3 */

/* Define to 1 if libmuparser is available. */
/* #undef HAVE_LIBMUPARSER */

/* Define to 1 if libncbicrypt is available. */
/* #undef HAVE_LIBNCBICRYPT */

/* Define to 1 if libhogweed is available. */
/* #undef HAVE_LIBNETTLE */

/* Define to 1 if libnghttp2 is available. */
/* #undef HAVE_LIBNGHTTP2 */

/* Define to 1 if libncbi-ngs-c++ is available. */
/* #undef HAVE_LIBNGS */

/* Define to 1 if liboechem is available. */
/* #undef HAVE_LIBOECHEM */

/* Define to 1 if libssl is available. */
/* #undef HAVE_LIBOPENSSL */

/* Define to 1 if libopentelemetry_exporter_otlp_grpc is available. */
/* #undef HAVE_LIBOPENTELEMETRY */

/* Define to 1 if libopentracing is available. */
/* #undef HAVE_LIBOPENTRACING */

/* Define to 1 if you have libOSMesa. */
/* #undef HAVE_LIBOSMESA */

/* Define to 1 if libpcre is available. */
/* #undef HAVE_LIBPCRE */

/* Define to 1 if libpcre2 is available. */
#define HAVE_LIBPCRE2 1

/* Define to 1 if libpng is available. */
/* #undef HAVE_LIBPNG */

/* Define to 1 if libprotobuf$PROTOBUF_SFX is available. */
/* #undef HAVE_LIBPROTOBUF */

/* Define to 1 if librdkafka is available. */
/* #undef HAVE_LIBRDKAFKA */

/* Define to 1 if librocksdb is available. */
/* #undef HAVE_LIBROCKSDB */

/* Define to 1 if RPCSVC is available, either in its own library or as part of
   the standard libraries. */
/* #undef HAVE_LIBRPCSVC */

/* Define to 1 if RT is available, either in its own library or as part of the
   standard libraries. */
/* #undef HAVE_LIBRT */

/* Define to 1 if libsablot is available. */
/* #undef HAVE_LIBSABLOT */

/* Define to 1 if libsasl2 is available. */
#define HAVE_LIBSASL2 1

/* Define to 1 if libdrmaa is available. */
/* #undef HAVE_LIBSGE */

/* Define to 1 if the SP SGML library is available. */
/* #undef HAVE_LIBSP */

/* Define to 1 if libsqlite3 is available. */
#define HAVE_LIBSQLITE3 1

/* Define to 1 if libssh is available. */
/* #undef HAVE_LIBSSH */

/* Define to 1 if libssh2 is available. */
/* #undef HAVE_LIBSSH2 */

/* Define to 1 if the NCBI SSS DB library is available. */
/* #undef HAVE_LIBSSSDB */

/* Define to 1 if the NCBI SSS UTILS library is available. */
/* #undef HAVE_LIBSSSUTILS */

/* Define to 1 if SYBASE libraries are available. */
/* #undef HAVE_LIBSYBASE */

/* Define to 1 if SYBASE DBLib is available. */
/* #undef HAVE_LIBSYBDB */

/* Define to 1 if libthrift$THRIFT_SFX is available. */
/* #undef HAVE_LIBTHRIFT */

/* Define to 1 if libtiff is available. */
/* #undef HAVE_LIBTIFF */

/* Define to 1 if libungif is available. */
/* #undef HAVE_LIBUNGIF */

/* Define to 1 if libunwind is available. */
/* #undef HAVE_LIBUNWIND */

/* Define to 1 if liburing is available. */
/* #undef HAVE_LIBURING */

/* Define to 1 if libuv is available. */
/* #undef HAVE_LIBUV */

/* Define to 1 if libxlsxwriter is available. */
/* #undef HAVE_LIBXLSXWRITER */

/* Define to 1 if libxml2 is available. */
#define HAVE_LIBXML 1

/* Define to 1 if libXpm is available. */
/* #undef HAVE_LIBXPM */

/* Define to 1 if libxslt is available. */
#define HAVE_LIBXSLT 1

/* Define to 1 if libyaml-cpp is available. */
/* #undef HAVE_LIBYAML_CPP */

/* Define to 1 if libz is available. */
#define HAVE_LIBZ 1

/* Define to 1 if Cloudflare zlib is available (embedded). */
#define HAVE_LIBZCF 1

/* Define to 1 if libzstd is available. */
/* #undef HAVE_LIBZSTD */

/* Define to 1 if you have the <limits> header file. */
#define HAVE_LIMITS 1

/* Define to 1 if you have the <limits.h> header file. */
#define HAVE_LIMITS_H 1

/* Define to 1 if you have the <locale.h> header file. */
#define HAVE_LOCALE_H 1

/* Define to 1 if you have the `localtime_r' function. */
#define HAVE_LOCALTIME_R 1

/* Define to 1 if you have the `lutimes' function. */
#define HAVE_LUTIMES 1

/* Define to 1 if you have the `mallinfo' function. */
/* #undef HAVE_MALLINFO */

/* Define to 1 if you have the `mallinfo2' function. */
/* #undef HAVE_MALLINFO2 */

/* Define to 1 if you have the <malloc.h> header file. */
/* #undef HAVE_MALLOC_H */

/* Define to 1 if you have the `malloc_options' function. */
/* #undef HAVE_MALLOC_OPTIONS */

/* Define to 1 if you have the `memfd_create' function. */
/* #undef HAVE_MEMFD_CREATE */

/* Define to 1 if you have the `memmove' function. */
#define HAVE_MEMMOVE 1

/* Define to 1 if you have the <memory.h> header file. */
#define HAVE_MEMORY_H 1

/* Define to 1 if you have the `memrchr' function. */
/* #undef HAVE_MEMRCHR */

/* Define to 1 if you have the `mkostemp' function. */
#define HAVE_MKOSTEMP 1

/* Define to 1 if MySQL is available. */
/* #undef HAVE_MYSQL */

/* Define to 1 if you have the `nanosleep' function. */
#define HAVE_NANOSLEEP 1

/* Define to 1 if the NCBI C toolkit is available. */
/* #undef HAVE_NCBI_C */

/* Define to 1 if an overall revision ID is available. */
/* #undef HAVE_NCBI_REVISION */

/* Define to 1 to catch incomplete rebuilds. */
/* #undef HAVE_NCBI_SKEW_GUARD */

/* Define to 1 if you have NCBI's SRA/VDB SDK/Toolkit. */
/* #undef HAVE_NCBI_VDB */

/* Define to 1 if you have the <netdb.h> header file. */
#define HAVE_NETDB_H 1

/* Define to 1 if you have the <netinet/in.h> header file. */
#define HAVE_NETINET_IN_H 1

/* Define to 1 if you have the <netinet/tcp.h> header file. */
#define HAVE_NETINET_TCP_H 1

/* Define to 1 if you have the <net/inet/in.h> header file. */
/* #undef HAVE_NET_INET_IN_H */

/* Define to 1 if you have the `nl_langinfo' function. */
#define HAVE_NL_LANGINFO 1

/* Define to 1 if ODBC libraries are available. */
/* #undef HAVE_ODBC */

/* Define to 1 if you have the <odbcss.h> header file. */
/* #undef HAVE_ODBCSS_H */

/* Define to 1 if you have OpenGL (-lGL). */
/* #undef HAVE_OPENGL */

/* Define to 1 if the ORBacus CORBA package is available. */
/* #undef HAVE_ORBACUS */

/* Define to 1 if you have the <paths.h> header file. */
#define HAVE_PATHS_H 1

/* Define to 1 if you have the `pipe2' function. */
#define HAVE_PIPE2 1

/* Define to 1 if you have the `poll' function. */
#define HAVE_POLL 1

/* Define to 1 if you have the <poll.h> header file. */
#define HAVE_POLL_H 1

/* Define to 1 to let the GenBank data loader use PubSeq Gateway. */
/* #undef HAVE_PSG_LOADER */

/* Define to 1 if you have the `pthread_atfork' function. */
#define HAVE_PTHREAD_ATFORK 1

/* Define to 1 if you have the `pthread_condattr_setclock' function. */
/* #undef HAVE_PTHREAD_CONDATTR_SETCLOCK */

/* Define to 1 if you have the `pthread_cond_timedwait_relative_np' function.
   */
#define HAVE_PTHREAD_COND_TIMEDWAIT_RELATIVE_NP 1

/* Define to 1 if pthread mutexes are available. */
#define HAVE_PTHREAD_MUTEX 1

/* Define to 1 if you have the `pthread_setconcurrency' function. */
#define HAVE_PTHREAD_SETCONCURRENCY 1

/* Define to 1 if the PUBSEQ service is available. */
/* #undef HAVE_PUBSEQ_OS */

/* Define to 1 if you have the `putenv' function. */
#define HAVE_PUTENV 1

/* Define to 1 if Python libraries are available. */
/* #undef HAVE_PYTHON */

/* Define to 1 if Python 2.5 libraries are available. */
/* #undef HAVE_PYTHON25 */

/* Define to 1 if Python 2.6 libraries are available. */
/* #undef HAVE_PYTHON26 */

/* Define to 1 if Python 2.7 libraries are available. */
/* #undef HAVE_PYTHON27 */

/* Define to 1 if Python 3 libraries are available. */
/* #undef HAVE_PYTHON3 */

/* Define to 1 if you have the `readpassphrase' function. */
#define HAVE_READPASSPHRASE 1

/* Define to 1 if you have the `readv' function. */
#define HAVE_READV 1

/* Define to 1 if you have the `realpath' function. */
#define HAVE_REALPATH 1

/* Define to 1 if your C compiler supports some variant of the C99 `restrict'
   keyword. */
#define HAVE_RESTRICT_C 1

/* Define to 1 if your C++ compiler supports some variant of the C99
   `restrict' keyword. */
#define HAVE_RESTRICT_CXX 1

/* Define to 1 if you have the <roken.h> header file. */
/* #undef HAVE_ROKEN_H */

/* Define to 1 if you have the `sched_yield' function. */
#define HAVE_SCHED_YIELD 1

/* Define to 1 if you have the `secure_getenv' function. */
/* #undef HAVE_SECURE_GETENV */

/* Define to 1 if you have the `select' function. */
#define HAVE_SELECT 1

/* Define to 1 if you have the <select.h> header file. */
/* #undef HAVE_SELECT_H */

/* Define to 1 if you have `union semun'. */
#define HAVE_SEMUN 1

/* Define to 1 if you have the `setenv' function. */
#define HAVE_SETENV 1

/* Define to 1 if you have the `setitimer' function. */
#define HAVE_SETITIMER 1

/* Define to 1 if you have the `setrlimit' function. */
#define HAVE_SETRLIMIT 1

/* Define to 1 if you have the <signal.h> header file. */
#define HAVE_SIGNAL_H 1

/* Define to 1 if `sin_len' is a member of `struct sockaddr_in'. */
#define HAVE_SIN_LEN 1

/* Define to 1 if you have the `snprintf' function. */
#define HAVE_SNPRINTF 1

/* Define to 1 if you have the `socketpair' function. */
#define HAVE_SOCKETPAIR 1

/* Define to 1 if the system has the type `socklen_t'. */
#define HAVE_SOCKLEN_T 1

/* Define to 1 if you have the `SQLGetPrivateProfileString' function. */
/* #undef HAVE_SQLGETPRIVATEPROFILESTRING */

/* Define to 1 if you have the <sqlite3async.h> header file. */
/* #undef HAVE_SQLITE3ASYNC_H */

/* Define to 1 if you have the `sqlite3_unlock_notify' function. */
/* #undef HAVE_SQLITE3_UNLOCK_NOTIFY */

/* Define to 1 if the system has the type `SQLLEN'. */
#define HAVE_SQLLEN 1

/* Define to 1 if the system has the type `SQLROWOFFSET'. */
/* #undef HAVE_SQLROWOFFSET */

/* Define to 1 if the system has the type `SQLROWSETSIZE'. */
/* #undef HAVE_SQLROWSETSIZE */

/* Define to 1 if the system has the type `SQLSETPOSIROW'. */
#define HAVE_SQLSETPOSIROW 1

/* Define to 1 if you have the `statfs' function. */
#define HAVE_STATFS 1

/* Define to 1 if you have the `statvfs' function. */
#define HAVE_STATVFS 1

/* Define to 1 if you have the <stdbool.h> header file. */
#define HAVE_STDBOOL_H 1

/* Define to 1 if you have the <stddef.h> header file. */
#define HAVE_STDDEF_H 1

/* Define to 1 if you have the <stdint.h> header file. */
#define HAVE_STDINT_H 1

/* Define to 1 if you have the <stdio.h> header file. */
#define HAVE_STDIO_H 1

/* Define to 1 if you have the <stdlib.h> header file. */
#define HAVE_STDLIB_H 1

/* Define to 1 if you have the `strcasecmp' function. */
#define HAVE_STRCASECMP 1

/* Define to 1 if strcasecmp treats letters as lowercase. */
#define HAVE_STRCASECMP_LC 1

/* Define to 1 if you have the `strdup' function. */
#define HAVE_STRDUP 1

/* Define to 1 if you have the `strerror' function. */
#define HAVE_STRERROR 1

/* Define to 1 if you have the <strings.h> header file. */
#define HAVE_STRINGS_H 1

/* Define to 1 if you have the <string.h> header file. */
#define HAVE_STRING_H 1

/* Define to 1 if you have the `strlcat' function. */
#define HAVE_STRLCAT 1

/* Define to 1 if you have the `strlcpy' function. */
#define HAVE_STRLCPY 1

/* Define to 1 if you have the `strndup' function. */
#define HAVE_STRNDUP 1

/* Define to 1 if you have the `strnlen' function. */
#define HAVE_STRNLEN 1

/* Define to 1 if you have the `strsep' function. */
#define HAVE_STRSEP 1

/* Define to 1 if you have the <strstream> header file. */
#define HAVE_STRSTREAM 1

/* Define to 1 if you have the <strstream.h> header file. */
/* #undef HAVE_STRSTREAM_H */

/* Define to 1 if you have the <strstrea.h> header file. */
/* #undef HAVE_STRSTREA_H */

/* Define to 1 if you have the `strtok_r' function. */
#define HAVE_STRTOK_R 1

/* Define to 1 if `tm_zone' is a member of `struct tm'. */
#define HAVE_STRUCT_TM_TM_ZONE 1

/* Define to 1 if `__tm_zone' is a member of `struct tm'. */
/* #undef HAVE_STRUCT_TM___TM_ZONE */

/* Define to 1 if SYBASE has reentrant libraries. */
/* #undef HAVE_SYBASE_REENTRANT */

/* Define to 1 if Linux-like 1-arg sysinfo exists. */
/* #undef HAVE_SYSINFO_1 */

/* Define to 1 if you have the `sysmp' function. */
/* #undef HAVE_SYSMP */

/* Define to 1 if you have SysV semaphores. */
#define HAVE_SYSV_SEMAPHORES 1

/* Define to 1 if you have the <sys/epoll.h> header file. */
/* #undef HAVE_SYS_EPOLL_H */

/* Define to 1 if you have the <sys/eventfd.h> header file. */
/* #undef HAVE_SYS_EVENTFD_H */

/* Define to 1 if you have the <sys/file.h> header file. */
#define HAVE_SYS_FILE_H 1

/* Define to 1 if you have the <sys/ioctl.h> header file. */
#define HAVE_SYS_IOCTL_H 1

/* Define to 1 if you have the <sys/mount.h> header file. */
#define HAVE_SYS_MOUNT_H 1

/* Define to 1 if you have the <sys/param.h> header file. */
#define HAVE_SYS_PARAM_H 1

/* Define to 1 if you have the <sys/resource.h> header file. */
#define HAVE_SYS_RESOURCE_H 1

/* Define to 1 if you have the <sys/select.h> header file. */
#define HAVE_SYS_SELECT_H 1

/* Define to 1 if you have the <sys/socket.h> header file. */
#define HAVE_SYS_SOCKET_H 1

/* Define to 1 if you have the <sys/sockio.h> header file. */
#define HAVE_SYS_SOCKIO_H 1

/* Define to 1 if you have the <sys/statvfs.h> header file. */
#define HAVE_SYS_STATVFS_H 1

/* Define to 1 if you have the <sys/stat.h> header file. */
#define HAVE_SYS_STAT_H 1

/* Define to 1 if you have the <sys/sysinfo.h> header file. */
/* #undef HAVE_SYS_SYSINFO_H */

/* Define to 1 if you have the <sys/sysmacros.h> header file. */
/* #undef HAVE_SYS_SYSMACROS_H */

/* Define to 1 if you have the <sys/time.h> header file. */
#define HAVE_SYS_TIME_H 1

/* Define to 1 if you have the <sys/types.h> header file. */
#define HAVE_SYS_TYPES_H 1

/* Define to 1 if you have the <sys/vfs.h> header file. */
/* #undef HAVE_SYS_VFS_H */

/* Define to 1 if you have the <sys/wait.h> header file. */
#define HAVE_SYS_WAIT_H 1

/* Define to 1 if you have the `timegm' function. */
#define HAVE_TIMEGM 1

/* Define to 1 if the system has the type `uintptr_t'. */
#define HAVE_UINTPTR_T 1

/* Define to 1 if your system permits reading integers from unaligned
   addresses. */
#define HAVE_UNALIGNED_READS 1

/* Define to 1 if you have the <unistd.h> header file. */
#define HAVE_UNISTD_H 1

/* Define to 1 if you have the `usleep' function. */
#define HAVE_USLEEP 1

/* Define to 1 if you have the `utimes' function. */
#define HAVE_UTIMES 1

/* Define to 1 if you have the <valgrind/memcheck.h> header file. */
/* #undef HAVE_VALGRIND_MEMCHECK_H */

/* Define to 1 if you have the `vasprintf' function. */
#define HAVE_VASPRINTF 1

/* Define to 1 if your C compiler supports SIMD vector calculations. */
#define HAVE_VECTOR_MATH 1

/* Define to 1 if you have the `vprintf' function. */
#define HAVE_VPRINTF 1

/* Define to 1 if you have the `vsnprintf' function. */
#define HAVE_VSNPRINTF 1

/* Define to 1 if you have the <wchar.h> header file. */
#define HAVE_WCHAR_H 1

/* Define to 1 if you have the <windows.h> header file. */
/* #undef HAVE_WINDOWS_H */

/* Define to 1 if you have the <winternl.h> header file. */
/* #undef HAVE_WINTERNL_H */

/* Define to 1 if you have the `writev' function. */
#define HAVE_WRITEV 1

/* Define to 1 if the system has the type `wstring'. */
#define HAVE_WSTRING 1

/* Define to 1 if wxWidgets is available. */
/* #undef HAVE_WXWIDGETS */

/* Define to 1 if you have the <x86intrin.h> header file. */
/* #undef HAVE_X86INTRIN_H */

/* Define to 1 if Xalan-C++ is available. */
/* #undef HAVE_XALAN */

/* Define to 1 if Xerces-C++ is available. */
/* #undef HAVE_XERCES */

/* Define to 1 if Zorba is available. */
/* #undef HAVE_ZORBA */

/* Define to 1 if you have the `__builtin_mul_overflow' function. */
/* #undef HAVE___BUILTIN_MUL_OVERFLOW */

/* Define to 1 if the system has the type `__CLPK_integer'. */
#define HAVE___CLPK_INTEGER 1

/* Full GNU-style system type */
#define HOST "arm-apple-darwin27.3.0"

/* CPU type only */
#define HOST_CPU "arm"

/* System OS only */
#define HOST_OS "darwin27.3.0"

/* System vendor only */
#define HOST_VENDOR "apple"

/* Define as const if the declaration of iconv() needs const. */
#define ICONV_CONST 

/* Define to 0xffffffff if your operating system doesn't. */
/* #undef INADDR_NONE */

/* Define to 1 when building binaries for public release. */
/* #undef NCBI_BIN_RELEASE */

/* Compiler name */
#define NCBI_COMPILER "APPLE_CLANG"

/* Compiler name */
#define NCBI_COMPILER_APPLE_CLANG 1

/* Compiler name */
/* #undef NCBI_COMPILER_COMPAQ */

/* Compiler name */
/* #undef NCBI_COMPILER_CRAY */

/* Compiler name */
/* #undef NCBI_COMPILER_GCC */

/* Compiler name */
/* #undef NCBI_COMPILER_ICC */

/* Compiler name */
/* #undef NCBI_COMPILER_KCC */

/* Compiler name */
/* #undef NCBI_COMPILER_LLVM_CLANG */

/* Compiler name */
/* #undef NCBI_COMPILER_MIPSPRO */

/* Compiler name */
/* #undef NCBI_COMPILER_MSVC */

/* Compiler name */
/* #undef NCBI_COMPILER_UNKNOWN */

/* Compiler version as three- or four-digit integer */
#define NCBI_COMPILER_VERSION 2100

/* Compiler name */
/* #undef NCBI_COMPILER_VISUALAGE */

/* Compiler name */
/* #undef NCBI_COMPILER_WORKSHOP */

/* This is the NCBI C++ Toolkit. */
#define NCBI_CXX_TOOLKIT 1

/* Define to 1 if building dynamic libraries by default. */
/* #undef NCBI_DLL_BUILD */

/* Define to 1 if building dynamic libraries at all (albeit not necessarily by
   default). */
#define NCBI_DLL_SUPPORT 1

/* Define to the expected Boost version, to help catch skew. */
#define NCBI_EXPECTED_BOOST_VERSION BOOST_VERSION

/* Define to whatever syntax your compiler supports for marking functions as
   to be inlined even if they might not otherwise be. */
#define NCBI_FORCEINLINE inline __attribute__((always_inline))

/* Rename DBLIB symbols in FTDS to avoid name clash with Sybase DBLIB. */
/* #undef NCBI_FTDS_RENAME_SYBDB */

/* If you have the `gethostbyaddr_r' function, define to the number of
   arguments it takes (normally 7 or 8). */
/* #undef NCBI_HAVE_GETHOSTBYADDR_R */

/* If you have the `gethostbyname_r' function, define to the number of
   arguments it takes (normally 5 or 6). */
/* #undef NCBI_HAVE_GETHOSTBYNAME_R */

/* If you have the `getpwuid_r' function, define to the number of arguments it
   takes (normally 4 or 5). */
#define NCBI_HAVE_GETPWUID_R 5

/* If you have the `getservbyname_r' function, define to the number of
   arguments it takes (normally 5 or 6). */
/* #undef NCBI_HAVE_GETSERVBYNAME_R */

/* If you have the `readdir_r' function, define to the number of arguments it
   takes (normally 2 or 3). */
#define NCBI_HAVE_READDIR_R 3

/* Define to 1 if stdio supports locking. */
#define NCBI_HAVE_STDIO_LOCKED 1

/* Define to 1 to use a simple 32-bit type for GI numbers. */
/* #undef NCBI_INT4_GI */

/* Define to 1 to use a simple 64-bit type for GI numbers. */
#define NCBI_INT8_GI 1

/* Define to 1 if building Java Native Interface bindings. */
/* #undef NCBI_JNI */

/* Define to 1 to enable "ChaosMonkey" failure testing. */
/* #undef NCBI_MONKEY */

/* Operating system name */
#define NCBI_OS "UNIX"

/* Define to 1 on AIX. */
/* #undef NCBI_OS_AIX */

/* Define to 1 on *BSD. */
/* #undef NCBI_OS_BSD */

/* Define to 1 on Cygwin. */
/* #undef NCBI_OS_CYGWIN */

/* Define to 1 on Mac OS X. */
#define NCBI_OS_DARWIN 1

/* Define to 1 on IRIX. */
/* #undef NCBI_OS_IRIX */

/* Define to 1 on Linux. */
/* #undef NCBI_OS_LINUX */

/* Define to 1 on Windows. */
/* #undef NCBI_OS_MSWIN */

/* Define to 1 on Tru64 Unix. */
/* #undef NCBI_OS_OSF1 */

/* Define to 1 on Solaris. */
/* #undef NCBI_OS_SOLARIS */

/* Define to 1 on Unix. */
#define NCBI_OS_UNIX 1

/* Define to the architecture size. */
#define NCBI_PLATFORM_BITS 64

/* Define to 1 if the plugin manager should load DLLs by default. */
/* #undef NCBI_PLUGIN_AUTO_LOAD */

/* Define to whatever syntax, if any, your C compiler supports for marking
   pointers as restricted in the C99 sense. */
#define NCBI_RESTRICT_C __restrict__

/* Define to whatever syntax, if any, your C++ compiler supports for marking
   pointers as restricted in the C99 sense. */
#define NCBI_RESTRICT_CXX __restrict__

/* Build signature: compiler-name '_' compiler-version '-' configuration '--'
   platform-name '-' hostname */
#define NCBI_SIGNATURE "Clang_2100-ReleaseMT64--arm-apple-darwin27.3.0-MacBook_Pro_som_tillhor_Johan"

/* Define to 1 if SQLColAttribute's last argument is an SQLLEN * */
#define NCBI_SQLCOLATTRIBUTE_SQLLEN 1

/* Define to 1 if SQLParamOptions takes SQLULEN */
#define NCBI_SQLPARAMOPTIONS_SQLLEN 1

/* Define to 1 to use a strict 64-bit type for GI numbers. */
/* #undef NCBI_STRICT_GI */

/* Define to 1 to use a strict 64-bit type for Entrez IDs. */
/* #undef NCBI_STRICT_TAX_ID */

/* Define to 1 to use a strict 64-bit type for Entrez IDs. */
/* #undef NCBI_TEST_STRICT_ENTREZ_ID */

/* Define to whatever syntax your compiler supports for declaring thread-local
   variables, or leave undefined if it doesn't. */
#define NCBI_TLS_VAR __thread

/* Define to 1 if building plugins as bundles, as Mac OS X traditionally
   required. */
/* #undef NCBI_USE_BUNDLES */

/* Define to 1 if prototypes can use exception specifications. */
#define NCBI_USE_THROW_SPEC 1

/* Define to 1 if the BSD-style netdb interface is reentrant. */
/* #undef NETDB_REENTRANT */

/* Define as the return type of signal handlers (`int' or `void'). */
#define RETSIGTYPE void

/* Define to 1 if the `select' function updates its timeout when interrupted
   by a signal. */
/* #undef SELECT_UPDATES_TIMEOUT */

/* The size of `char', as computed by sizeof. */
#define SIZEOF_CHAR 1

/* The size of `double', as computed by sizeof. */
#define SIZEOF_DOUBLE 8

/* The size of `float', as computed by sizeof. */
#define SIZEOF_FLOAT 4

/* The size of `int', as computed by sizeof. */
#define SIZEOF_INT 4

/* The size of `long', as computed by sizeof. */
#define SIZEOF_LONG 8

/* The size of `long double', as computed by sizeof. */
#define SIZEOF_LONG_DOUBLE 8

/* The size of `long long', as computed by sizeof. */
#define SIZEOF_LONG_LONG 8

/* The size of `short', as computed by sizeof. */
#define SIZEOF_SHORT 2

/* The size of `size_t', as computed by sizeof. */
#define SIZEOF_SIZE_T 8

/* The size of `SQLWCHAR', as computed by sizeof. */
/* #undef SIZEOF_SQLWCHAR */

/* The size of `void*', as computed by sizeof. */
#define SIZEOF_VOIDP 8

/* The size of `wchar_t', as computed by sizeof. */
#define SIZEOF_WCHAR_T 4

/* The size of `__int64', as computed by sizeof. */
#define SIZEOF___INT64 0

/* If using the C implementation of alloca, define if you know the
   direction of stack growth for your system; otherwise it will be
   automatically deduced at runtime.
	STACK_DIRECTION > 0 => grows toward higher addresses
	STACK_DIRECTION < 0 => grows toward lower addresses
	STACK_DIRECTION = 0 => direction of growth unknown */
/* #undef STACK_DIRECTION */

/* Define to 1 if the stack grows down. */
/* #undef STACK_GROWS_DOWN */

/* Define to 1 if the stack grows up. */
#define STACK_GROWS_UP 1

/* Define to 1 if you have the ANSI C header files. */
#define STDC_HEADERS 1

/* Define to 1 if you can safely include both <sys/time.h> and <time.h>. */
#define TIME_WITH_SYS_TIME 1

/* Define to allow backward-cpp to also handle signals. */
/* #undef USE_LIBBACKWARD_SIG_HANDLING */

/* Define to 1 if using a local copy of bzlib. */
/* #undef USE_LOCAL_BZLIB */

/* Define to 1 if using a local copy of LMDB. */
#define USE_LOCAL_LMDB 1

/* Define to 1 if using a local copy of PCRE. */
#define USE_LOCAL_PCRE 1

/* Enable extensions on AIX 3, Interix.  */
#ifndef _ALL_SOURCE
# define _ALL_SOURCE 1
#endif
/* Enable GNU extensions on systems that have them.  */
#ifndef _GNU_SOURCE
# define _GNU_SOURCE 1
#endif
/* Enable threading extensions on Solaris.  */
#ifndef _POSIX_PTHREAD_SEMANTICS
# define _POSIX_PTHREAD_SEMANTICS 1
#endif
/* Enable extensions on HP NonStop.  */
#ifndef _TANDEM_SOURCE
# define _TANDEM_SOURCE 1
#endif
/* Enable general extensions on Solaris.  */
#ifndef __EXTENSIONS__
# define __EXTENSIONS__ 1
#endif


/* Define WORDS_BIGENDIAN to 1 if your processor stores words with the most
   significant byte first (like Motorola and SPARC, unlike Intel). */
#if defined AC_APPLE_UNIVERSAL_BUILD
# if defined __BIG_ENDIAN__
#  define WORDS_BIGENDIAN 1
# endif
#else
# ifndef WORDS_BIGENDIAN
/* #  undef WORDS_BIGENDIAN */
# endif
#endif

/* Define to 1 if the X Window System is missing or not being used. */
#define X_DISPLAY_MISSING 1

/* Define to 1 if on MINIX. */
/* #undef _MINIX */

/* Define to 2 if the system does not provide POSIX.1 features except with
   this defined. */
/* #undef _POSIX_1_SOURCE */

/* Define to 1 if you need to in order for `stat' and other things to work. */
/* #undef _POSIX_SOURCE */

/* Define to 1 if type `char' is unsigned and you are not using gcc.  */
#ifndef __CHAR_UNSIGNED__
/* # undef __CHAR_UNSIGNED__ */
#endif

/* Define to empty if `const' does not conform to ANSI C. */
/* #undef const */

/* Define to `unsigned int' if <sys/types.h> does not define. */
/* #undef size_t */
