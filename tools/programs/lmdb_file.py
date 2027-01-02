"""What an LMDB file stores, for comparisons: the C library leaves old memory in the unused parts of pages, `rlmdb` writes zeros."""
import struct

BRANCH, OVERFLOW, LEAF2 = 1, 4, 32               # of pages
BIGDATA, SUBDATA, DUPDATA = 1, 2, 4               # of entries


def is_lmdb(data):
    return len(data) > 64 and data[16:20] == b'\xde\xc0\xef\xbe'


def stored(data):
    """The file with zeros where it stores nothing. A page that doesn't have the form of one is left as it is."""
    size = struct.unpack_from('<I', data, 40)[0]
    out = []
    at = 0
    while at < len(data):
        page = data[at:at + size]
        pages = 1
        if at >= 2 * size and len(page) == size:
            flags, lower, upper = struct.unpack_from('<HHH', page, 10)
            if flags & OVERFLOW:                     # one value, whose end is not known here
                pages = max(1, lower | upper << 16)
                page = data[at:at + pages * size]
            else:
                try:
                    page = clean(page, flags, lower, upper)
                except struct.error:
                    pass
        out.append(page)
        at += pages * size
    return b''.join(out)


def clean(page, flags, lower, upper):
    new = bytearray(len(page))
    count = (lower - 16) // 2
    if flags & LEAF2:                                # keys of one size, without pointers
        end = 16 + count * struct.unpack_from('<H', page, 8)[0]
        new[:end] = page[:end]
        return bytes(new)
    new[:lower] = page[:lower]
    for i in range(count):
        node, = struct.unpack_from('<H', page, 16 + 2 * i)
        low, high, kind, key = struct.unpack_from('<HHHH', page, node)
        end = node + 8 + key
        if not flags & BRANCH:
            end += 8 if kind & BIGDATA else low | high << 16
        new[node:end] = page[node:end]
        if not flags & BRANCH and kind & DUPDATA and not kind & SUBDATA:    # the values of one key, in a small page of their own
            inner = page[node + 8 + key:end]
            new[node + 8 + key:end] = clean(inner, *struct.unpack_from('<HHH', inner, 10))
    return bytes(new)
