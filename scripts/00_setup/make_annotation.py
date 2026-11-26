"""Build reference/Homo_sapiens.GRCh38.114_ERCC92.gtf = Ensembl 114 GTF + one-exon ERCC genes.

ERCC names/lengths are taken from a facility BAM header, so they match the STAR index exactly.
Also checks that every chromosome in the BAM header is named the same way in the GTF.
Usage: python -I make_annotation.py PROJECT_DIR
"""
import gzip, os, struct, sys

proj = sys.argv[1]
ref = os.path.join(proj, "reference")
bam = os.path.join(proj, "00_raw_data", "bam_from_facility", "H78XMW_bam", "H78XMW_1_hPSC_R1_dedup-mapped-reads.bam")

with gzip.open(bam, "rb") as f:
    assert f.read(4) == b"BAM\1"
    l_text, = struct.unpack("<i", f.read(4)); f.read(l_text)
    n_ref, = struct.unpack("<i", f.read(4))
    refs = []
    for _ in range(n_ref):
        l_name, = struct.unpack("<i", f.read(4))
        name = f.read(l_name)[:-1].decode()
        refs.append((name, struct.unpack("<i", f.read(4))[0]))

ercc = [(n, l) for n, l in refs if n.startswith("ERCC-")]
gtf_in = os.path.join(ref, "Homo_sapiens.GRCh38.114.gtf.gz")
out = os.path.join(ref, "Homo_sapiens.GRCh38.114_ERCC92.gtf")
gtf_chroms = set()
with gzip.open(gtf_in, "rt") as fi, open(out, "w", newline="\n") as fo:
    for line in fi:
        fo.write(line)
        if not line.startswith("#"):
            gtf_chroms.add(line.split("\t", 1)[0])
    for n, l in ercc:
        attr = f'gene_id "{n}"; gene_name "{n}"; gene_biotype "ERCC_spike_in";'
        fo.write(f"{n}\tERCC\tgene\t1\t{l}\t.\t+\t.\t{attr}\n")
        fo.write(f'{n}\tERCC\texon\t1\t{l}\t.\t+\t.\t{attr} transcript_id "{n}";\n')

bam_chroms = {n for n, _ in refs if not n.startswith("ERCC-")}
print(f"BAM refs: {len(refs)} ({len(ercc)} ERCC); GTF chroms: {len(gtf_chroms)}")
print("main chromosomes missing from GTF:", sorted(c for c in bam_chroms - gtf_chroms if len(c) <= 2) or "none")
print("scaffolds in BAM without annotation:", len(bam_chroms - gtf_chroms))
print("GTF chroms not in BAM:", sorted(gtf_chroms - bam_chroms) or "none")
print("wrote", out)
