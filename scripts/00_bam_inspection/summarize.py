"""Combine per-BAM JSONs into a per-sample TSV + consistency report."""
import csv, glob, json, os, re, sys, zipfile, collections

resdir, zpath, out_tsv = sys.argv[1], sys.argv[2], sys.argv[3]
names = zipfile.ZipFile(zpath).namelist()
D = {}
for p in glob.glob(os.path.join(resdir, "*.json")):
    d = json.load(open(p))
    D[os.path.basename(d["member"])] = d

def build(refs):
    L = refs.get("1") or refs.get("chr1")
    tag = {248956422: "GRCh38", 249250621: "GRCh37/hg19"}.get(L, f"unknown(chr1={L})")
    style = "Ensembl (1,2,..,MT)" if "1" in refs else "UCSC (chr1..chrM)"
    n_ercc = sum(k.startswith("ERCC") for k in refs)
    return f"{tag}; {style}; {n_ercc} ERCC"

rows, ref_sets, star_cls, pg_sigs, hd = [], collections.Counter(), collections.Counter(), collections.Counter(), collections.Counter()
lanes = collections.Counter()
for bam in sorted((os.path.basename(n) for n in names if n.endswith("_dedup-mapped-reads.bam")),
                  key=lambda s: int(s.split("_")[1])):
    m = re.match(r"(H78XMW)_(\d+)_(.+)_R(\d)_dedup-mapped-reads.bam", bam)
    proj, sid, group, rep = m.groups()
    um = bam.replace("_dedup-mapped-reads.bam", "_unmapped-reads.bam")
    d, u = D.get(bam), D.get(um)
    if d is None or u is None:
        rows.append({"sample": f"{sid}_{group}_R{rep}", "note": "MISSING RESULT"}); continue
    hdr = d["header_text"].splitlines()
    pgs = [l for l in hdr if l.startswith("@PG")]
    star = next(l for l in pgs if "ID:STAR" in l)
    cl = re.search(r"CL:(.*)", star).group(1)
    star_cls[re.sub(rf"H78XMW_{sid}_", "H78XMW_<N>_", re.sub(r"\s+", " ", cl))] += 1
    pg_sigs[" | ".join(re.sub(r"\tCL:.*", "", l) for l in pgs)] += 1
    hd[next(l for l in hdr if l.startswith("@HD"))] += 1
    ref_sets[tuple(sorted(d["ref_lens"].items()))] += 1
    c, cu = d["counts"], u["counts"]
    prim_mapped, unm = c.get("primary_mapped", 0), cu.get("primary", 0)
    rl = {int(k): v for k, v in d["read_len_hist"].items()}
    rlu = {int(k): v for k, v in u["read_len_hist"].items()}
    fr = d["first_read"]["name"]; fu = u["first_read"]["name"]
    lanes[":".join(fr.split(":")[:4])] += 1
    paired = c.get("paired", 0)
    rows.append({
        "sample_id": sid, "group": group.replace("_+_", "+"), "rep": rep,
        "build": build(d["ref_lens"]),
        "aligner": re.search(r"PN:(\S+)", star).group(1) + " " + re.search(r"VN:(\S+)", star).group(1),
        "sort_order": re.search(r"SO:(\S+)", next(l for l in hdr if l.startswith("@HD"))).group(1),
        "index": ("CSI" if bam + ".csi" in {os.path.basename(n) for n in names} else "none")
                 + (" + BAI" if bam + ".bai" in {os.path.basename(n) for n in names} else ", no .bai"),
        "layout": "paired" if paired else "single-end",
        "mapped_bam_records": c["total"], "primary_mapped": prim_mapped,
        "secondary": c.get("secondary", 0), "supplementary": c.get("supplementary", 0),
        "dup_flagged": c.get("duplicates", 0),
        "unmapped_reads": unm,
        "pct_mapped(primary_mapped/(primary_mapped+unmapped))": round(100 * prim_mapped / (prim_mapped + unm), 2),
        "read_len_mode": max(rl, key=rl.get), "pct_reads_at_mode": round(100 * rl[max(rl, key=rl.get)] / sum(rl.values()), 1),
        "unmapped_len_mode": max(rlu, key=rlu.get),
        "first_read_mapped_bam": fr, "first_read_unmapped_bam": fu,
    })

with open(out_tsv, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)

print("samples:", len(rows))
print("distinct reference sets:", len(ref_sets), list(ref_sets.values()))
print("distinct @HD:", dict(hd))
print("distinct @PG chains:"); [print(" ", n, k) for k, n in pg_sigs.items()]
print("distinct STAR command lines (sample id masked):"); [print(" ", n, k) for k, n in star_cls.items()]
print("instrument:run:flowcell:lane of first read:", dict(lanes))
print("groups:", collections.Counter(r["group"] for r in rows))
for col in ["primary_mapped", "unmapped_reads", "pct_mapped(primary_mapped/(primary_mapped+unmapped))", "secondary", "dup_flagged"]:
    v = [r[col] for r in rows]; print(f"{col}: min {min(v):,} max {max(v):,}")
print("read_len_mode values:", collections.Counter(r["read_len_mode"] for r in rows))
print("layouts:", collections.Counter(r["layout"] for r in rows))
