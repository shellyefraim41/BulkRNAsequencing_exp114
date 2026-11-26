"""Read-only BAM inspector (samtools-free). Streams BAM members straight out of a zip.

Usage: python -I bam_inspect.py ZIP MEMBER [--full] [--nreads N]
Prints one JSON object: header info, first read, read-length/layout stats from the
first N reads, and (with --full) flagstat-style counts over the whole file.
"""
import gzip, json, struct, sys, zipfile, collections, time

def read_exact(f, n):
    b = f.read(n)
    if len(b) != n:
        raise EOFError
    return b

def parse_header(f):
    if read_exact(f, 4) != b"BAM\1":
        raise ValueError("not a BAM")
    l_text, = struct.unpack("<i", read_exact(f, 4))
    text = read_exact(f, l_text).decode("ascii", "replace").rstrip("\0")
    n_ref, = struct.unpack("<i", read_exact(f, 4))
    refs = []
    for _ in range(n_ref):
        l_name, = struct.unpack("<i", read_exact(f, 4))
        name = read_exact(f, l_name)[:-1].decode()
        l_ref, = struct.unpack("<i", read_exact(f, 4))
        refs.append((name, l_ref))
    return text, refs

def records(f):
    """Yield raw record bytes (without block_size prefix)."""
    buf = b""
    pos = 0
    while True:
        if len(buf) - pos < 4:
            chunk = f.read(1 << 22)
            if not chunk:
                return
            buf = buf[pos:] + chunk
            pos = 0
            continue
        bs, = struct.unpack_from("<i", buf, pos)
        if len(buf) - pos - 4 < bs:
            chunk = f.read(max(1 << 22, bs))
            if not chunk:
                return
            buf = buf[pos:] + chunk
            pos = 0
            continue
        yield buf, pos + 4, bs
        pos += 4 + bs

def decode_basic(buf, o):
    refid, p, l_rn, mapq, bin_, n_cig, flag, l_seq = struct.unpack_from("<iiBBHHHi", buf, o)
    name = buf[o + 32:o + 32 + l_rn - 1].decode()
    return dict(name=name, flag=flag, refid=refid, pos=p + 1, mapq=mapq, l_seq=l_seq, n_cigar=n_cig)

def main():
    zpath, member = sys.argv[1], sys.argv[2]
    full = "--full" in sys.argv
    nreads = int(sys.argv[sys.argv.index("--nreads") + 1]) if "--nreads" in sys.argv else 200000
    t0 = time.time()
    out = {"member": member}
    with zipfile.ZipFile(zpath) as z:
        zi = z.getinfo(member)
        out["size"] = zi.file_size
        with z.open(member) as raw, gzip.GzipFile(fileobj=raw) as f:
            text, refs = parse_header(f)
            out["header_text"] = text
            out["n_refs"] = len(refs)
            out["refs_head"] = refs[:30]
            out["ref_names_all"] = [r[0] for r in refs]
            out["ref_lens"] = dict(refs)
            lens = collections.Counter()
            flags_seen = collections.Counter()
            first = None
            fs = collections.Counter()
            n = 0
            for buf, o, bs in records(f):
                if n < nreads:
                    r = decode_basic(buf, o)
                    if first is None:
                        first = r
                    if not (r["flag"] & 0x900):
                        lens[r["l_seq"]] += 1
                    flags_seen[r["flag"]] += 1
                elif not full:
                    break
                flag, = struct.unpack_from("<H", buf, o + 14)
                fs["total"] += 1
                if flag & 0x100: fs["secondary"] += 1
                elif flag & 0x800: fs["supplementary"] += 1
                else:
                    fs["primary"] += 1
                    if not flag & 0x4: fs["primary_mapped"] += 1
                    if flag & 0x400: fs["primary_duplicates"] += 1
                    if flag & 0x1:
                        fs["paired"] += 1
                        if flag & 0x40: fs["read1"] += 1
                        if flag & 0x80: fs["read2"] += 1
                        if flag & 0x2 and not flag & 0x4: fs["properly_paired"] += 1
                        if not flag & 0x4 and flag & 0x8: fs["singletons"] += 1
                if flag & 0x400: fs["duplicates"] += 1
                if not flag & 0x4: fs["mapped"] += 1
                n += 1
            out["first_read"] = first
            out["read_len_hist"] = dict(lens.most_common(10))
            out["flags_top"] = dict(flags_seen.most_common(12))
            out["counts"] = dict(fs)
            out["counted_full"] = full
    out["seconds"] = round(time.time() - t0, 1)
    print(json.dumps(out))

if __name__ == "__main__":
    main()
