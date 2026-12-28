/* Reports facts about the original C declarations to a Rust callback. */
#ifndef BLAST_ORACLE_H
#define BLAST_ORACLE_H
#include <stddef.h>
#include <string.h>

/* what, item, field, a, b, data, len */
typedef void (*oracle_sink)(void* ctx, char what, const char* item, const char* field,
                            size_t a, size_t b, const void* data, size_t len);

/* Scalar kind; arrays, pointers and aggregates are "other". */
#define KIND1(p, T, k) T*: k, const T*: k
#define KIND(p) _Generic((p), \
    KIND1(p, char, 'c'), KIND1(p, signed char, 'b'), KIND1(p, unsigned char, 'B'), \
    KIND1(p, short, 'h'), KIND1(p, unsigned short, 'H'), KIND1(p, int, 'i'), KIND1(p, unsigned int, 'I'), \
    KIND1(p, long, 'q'), KIND1(p, unsigned long, 'Q'), KIND1(p, long long, 'q'), KIND1(p, unsigned long long, 'Q'), \
    KIND1(p, float, 'f'), KIND1(p, double, 'd'), default: 'o')

#define R(name, size, zero, align) sink(ctx, 'R', name, "", (size), (align), 0, 0)
#define F(name, field, obj, f) do { char k_ = KIND(&(obj).f); \
    sink(ctx, 'F', name, field, (size_t)((char*)&(obj).f - (char*)&(obj)), sizeof((obj).f), &k_, 1); } while (0)
/* Raw bytes after setting only this field to all ones, and to 1. */
#define BITFN(id, T, f) static void bits_##id(unsigned char* o) { T t; \
    memset(&t, 0, sizeof t); t.f = -1; memcpy(o, &t, sizeof t); \
    memset(&t, 0, sizeof t); t.f = 1; memcpy(o + sizeof t, &t, sizeof t); \
    memset(&t, 0xff, sizeof t); { long long v = (long long)t.f; memcpy(o + 2 * sizeof t, &v, 8); } } \
    enum { bitsz_##id = 2 * sizeof(T) + 8 };
#define B(name, field, id) do { unsigned char o_[bitsz_##id]; bits_##id(o_); \
    sink(ctx, 'B', name, field, 0, 0, o_, sizeof o_); } while (0)
#define K(name, v) do { __typeof__((v) + 0) v_ = (v); double d_ = (double)v_; long long l_ = (long long)v_; \
    char k_ = _Generic(v_, double: 'd', float: 'd', default: 'i'); \
    if (k_ == 'd') sink(ctx, 'K', name, "f", 0, 0, &d_, 8); else sink(ctx, 'K', name, "i", 0, 0, &l_, 8); } while (0)
#define S(name, v) sink(ctx, 'S', name, "", 0, 0, (v), strlen(v))
#define T(name, v) sink(ctx, 'T', name, "", 0, 0, (v), sizeof(v))
#define P(name, v, n) sink(ctx, 'T', name, "", 0, 0, (v), (n))
#endif
