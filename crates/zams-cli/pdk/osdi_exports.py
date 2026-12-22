# SPDX-License-Identifier: Apache-2.0
"""Inspect release binaries without loading code or requiring host binutils."""
import struct

BATCH = b"ZAMS_OSDI_EVAL_BATCH_V1\0"
MX_HOT = b"ZAMS_OSDI_MX_HOT_V1\0"


def elf_has_exports(data):
    # Linux x86-64 and AArch64 both use little-endian ELF64.
    if data[:6] != b"\x7fELF\x02\x01" or struct.unpack_from("<H", data, 16)[0] != 3:
        return set()
    table, = struct.unpack_from("<Q", data, 40)
    stride, count = struct.unpack_from("<HH", data, 58)
    if stride != 64 or table + count * stride > len(data):
        return set()

    def section(i):
        if i >= count:
            raise ValueError("bad section index")
        return struct.unpack_from("<I16xQQI12xQ", data, table + i * stride + 4)

    found = set()
    for i in range(count):
        kind, start, size, link, step = section(i)
        if kind != 11:  # SHT_DYNSYM, never the private symbol table
            continue
        strings, base, length, _, _ = section(link)
        if (strings != 3 or base + length > len(data) or step != 24
                or size % step or start + size > len(data)):
            return set()
        for offset in range(start, start + size, step):
            name, info, other, index, _, sym_size = struct.unpack_from("<IBBHQQ", data, offset)
            if other & 3 not in (0, 3) or not (0 < index < count):
                continue
            # Defined global/weak function for BATCH; defined global/weak data object (>=4 B) for MX_HOT.
            if (info in (0x12, 0x22) and name + len(BATCH) <= length
                    and data[base + name:base + name + len(BATCH)] == BATCH):
                found.add(BATCH)
            elif (info in (0x11, 0x21) and sym_size >= 4 and name + len(MX_HOT) <= length
                    and data[base + name:base + name + len(MX_HOT)] == MX_HOT):
                found.add(MX_HOT)
    return found


def pe_has_exports(data):
    pe, = struct.unpack_from("<I", data, 60)
    if data[pe:pe + 4] != b"PE\0\0":
        return set()
    count, size = struct.unpack_from("<H12xH", data, pe + 6)
    optional = pe + 24
    if size < 120 or struct.unpack_from("<H", data, optional)[0] != 0x20b:
        return set()
    # PE32+ data directory zero holds the export table. Its pointers are
    # relative virtual addresses (RVAs), not file offsets.
    directories, exports, length = struct.unpack_from("<III", data, optional + 108)
    if not directories or not exports or length < 40:
        return set()
    sections = [struct.unpack_from("<III12xI", data, optional + size + 40 * i + 12)
                for i in range(count)]

    def offset(rva, n, mask=0):
        for base, span, start, flags in sections:
            if mask and not (flags & mask):
                continue
            if base <= rva and rva + n <= base + span and start + rva - base + n <= len(data):
                return start + rva - base
        raise ValueError("unmapped export RVA")

    funcs, names, addresses, pointers, ordinals = struct.unpack_from(
        "<5I", data, offset(exports, 40) + 20)
    table = offset(pointers, names * 4)
    found = set()
    for i in range(names):
        name, = struct.unpack_from("<I", data, table + 4 * i)
        start = offset(name, 1)
        if data[start:start + len(BATCH)] == BATCH:
            sym, need, mask = BATCH, 1, 0x20000000  # IMAGE_SCN_MEM_EXECUTE
        elif data[start:start + len(MX_HOT)] == MX_HOT:
            sym, need, mask = MX_HOT, 4, 0x40000000  # IMAGE_SCN_MEM_READ (.rdata/.data)
        else:
            continue
        index, = struct.unpack_from("<H", data, offset(ordinals + 2 * i, 2))
        if index >= funcs:
            continue
        target, = struct.unpack_from("<I", data, offset(addresses + 4 * index, 4))
        if not target or exports <= target < exports + length:  # null or forwarded
            continue
        offset(target, need, mask=mask)
        found.add(sym)
    return found


def require_batch(data):
    found = set()
    try:
        check = pe_has_exports if data[:2] == b"MZ" else elf_has_exports
        found = check(data)
    except (struct.error, ValueError, OverflowError):
        pass
    for required in (BATCH, MX_HOT):
        if required not in found:
            raise ValueError(f"bsim4_ecl.osdi: missing export {required[:-1].decode()}")
