// Writes random bit vectors, as intervals and as bm::serializer writes them, for tests/bitset.rs.
// usage: gen <cases> <seed> <file>
#include <ncbi_pch.hpp>
#include <util/bitset/ncbi_bitset.hpp>
#include <util/bitset/bmserial.h>
#include <cstdio>
#include <random>
#include <algorithm>

static std::mt19937 rng;
static unsigned R(unsigned n) { return rng() % n; }

static void put(FILE* f, unsigned x) { fwrite(&x, 4, 1, f); }

// a block's worth of bits of some structure, from `base`
static void fill(bm::bvector<>& bv, unsigned base)
{
    unsigned to = 65535;
    switch (R(14)) {
    case 0: bv.set(base + R(65536)); break;
    case 1: for (unsigned i = R(8) + 1; i; --i) bv.set(base + R(65536)); break;
    case 2: for (unsigned i = R(300) + 1; i; --i) bv.set(base + R(65536)); break;
    case 3: for (unsigned i = R(6000) + 1; i; --i) bv.set(base + R(65536)); break;
    case 4: for (unsigned i = R(60000) + 1; i; --i) bv.set(base + R(65536)); break;
    case 5: { // runs
        unsigned len = 1u << R(12), gap = 1u << R(12);
        for (unsigned p = R(gap + 1); p <= to; ) {
            unsigned e = std::min(to, p + R(len));
            bv.set_range(base + p, base + e);
            p = e + 2 + R(gap);
        } break; }
    case 6: { // regular steps with exceptions
        unsigned step = 2 + R(200);
        for (unsigned p = R(step); p <= to; p += step) if (R(20)) bv.set(base + p);
        break; }
    case 7: { // inverted
        bv.set_range(base, base + to);
        for (unsigned i = R(R(2) ? 20 : 3000) + 1; i; --i) bv.set(base + R(65536), false);
        break; }
    case 8: { unsigned a = R(65536), b = R(65536); bv.set_range(base + std::min(a, b), base + std::max(a, b)); break; }
    case 9: bv.set_range(base, base + to); break;
    case 10: { // dense in few words
        unsigned a = R(60000), n = R(5000);
        for (unsigned i = 0; i < n; ++i) if (R(2)) bv.set(base + a + i);
        break; }
    case 11: { // single bits and short runs
        for (unsigned p = R(50); p <= to; p += 2 + R(400)) { unsigned e = R(3) ? p : std::min(to, p + R(6)); bv.set_range(base + p, base + e); p = e; }
        break; }
    case 12: { // some waves only
        for (unsigned w = 0; w < 64; ++w) if (!R(6)) for (unsigned i = 0; i < 1024; ++i) if (R(2)) bv.set(base + w * 1024 + i);
        break; }
    case 13: { // small deltas in windows
        unsigned p = R(100);
        while (p <= to) { unsigned d = R(2) ? 3 : 60; for (unsigned i = 0; i < 64 && p <= to; ++i, p += d + R(8)) bv.set(base + p); }
        break; }
    }
}

int main(int argc, char** argv)
{
    unsigned n = atoi(argv[1]);
    FILE* f = fopen(argv[3], "wb");
    for (unsigned c = 0; c < n; ++c) {
        rng.seed(atoi(argv[2]) * 1000003u + c);
        unsigned size = R(4) ? 65536u * (1 + R(4)) + R(65536) : R(2) ? 1 + R(3000) : 0;
        bm::bvector<> bv;
        if (size) {
            for (unsigned b = 0; b * 65536 < size; ++b) if (R(4)) fill(bv, b * 65536);
            bv.resize(size);
        } else { // large and mostly empty
            size = bm::id_max;
            unsigned kind = R(4);
            for (unsigned i = 1 + R(kind == 0 ? 3000 : 6); i; --i) {
                unsigned p = R(kind == 1 ? 65000 : 1024) * 65536u;
                if (kind == 0) bv.set(p + R(65536)); else if (kind == 1) fill(bv, p);
                else bv.set_range(p, p + 65536u * (1 + R(kind == 2 ? 3 : 700)) - 1);
            }
            if (!R(4)) bv.set_range(65536u * 65000, bm::id_max - 1);
        }
        if (R(3)) bv.optimize();
        put(f, size);
        std::vector<unsigned> r;
        for (bm::bvector<>::enumerator en = bv.first(); en.valid(); ) {
            unsigned a = *en, b = a;
            // the end of the run
            unsigned pos;
            bm::bvector<>::size_type lo = a, hi = size == bm::id_max ? bm::id_max - 1 : size - 1;
            while (lo < hi) { // binary search with the count
                unsigned mid = lo + (hi - lo + 1) / 2;
                if (bv.count_range(a, mid) == mid - a + 1) lo = mid; else hi = mid - 1;
            }
            b = lo; (void)pos;
            r.push_back(a); r.push_back(b);
            if (b >= bm::id_max - 1) break;
            en.go_to(b + 1);
        }
        put(f, r.size() / 2);
        fwrite(r.data(), 4, r.size(), f);

        bm::serializer<bm::bvector<> > s;
        s.set_compression_level(R(3) ? 6 : R(6));
        s.gap_length_serialization(R(2));
        s.byte_order_serialization(R(2));
        if (!R(3)) s.set_bookmarks(true, 1 + R(8));
        if (!R(3)) s.set_sparse_cutoff(R(256));
        bm::serializer<bm::bvector<> >::buffer buf;
        s.serialize(bv, buf);
        put(f, buf.size());
        fwrite(buf.data(), 1, buf.size(), f);
    }
    fclose(f);
}
