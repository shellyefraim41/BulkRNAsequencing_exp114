"""List entries of a partial (still-downloading) zip by walking local file headers."""
import struct, sys, gzip, zlib
f = open(sys.argv[1], "rb"); total = 0
while True:
    h = f.read(30)
    if len(h) < 30 or h[:4] != b"PK\x03\x04": break
    _, ver, flag, meth, _, _, crc, csize, usize, nlen, xlen = struct.unpack("<4sHHHHHIIIHH", h)
    name = f.read(nlen).decode(errors="replace"); extra = f.read(xlen)
    if csize == 0xFFFFFFFF and len(extra) >= 20:  # zip64
        usize, csize = struct.unpack_from("<QQ", extra, 4)
    start = f.tell()
    print(f"{name}\tmethod={meth}\tsize={csize}")
    if total == 0 and name.endswith(".gz"):
        d = zlib.decompressobj(31).decompress(f.read(1 << 16))
        print("  first lines:", d.decode(errors="replace").splitlines()[:8])
    total += 1
    if flag & 0x8 and csize == 0: print("  (streamed entry, size unknown)"); break
    f.seek(start + csize)
print("entries seen:", total)
