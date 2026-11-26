"""Run bam_inspect.py --full on every BAM in the zip in parallel; write one JSON per BAM."""
import concurrent.futures as cf, os, subprocess, sys, zipfile

zpath, outdir = sys.argv[1], sys.argv[2]
here = os.path.dirname(os.path.abspath(__file__))
os.makedirs(outdir, exist_ok=True)
members = [n for n in zipfile.ZipFile(zpath).namelist() if n.endswith(".bam")]

def run(m):
    out = os.path.join(outdir, os.path.basename(m) + ".json")
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return m, "cached"
    r = subprocess.run([sys.executable, "-I", os.path.join(here, "bam_inspect.py"), zpath, m, "--full"],
                       capture_output=True, text=True)
    if r.returncode:
        return m, "ERROR " + r.stderr[-300:]
    with open(out, "w") as f:
        f.write(r.stdout)
    return m, "ok"

with cf.ThreadPoolExecutor(48) as ex:
    for i, (m, st) in enumerate(ex.map(run, sorted(members, key=lambda n: -zipfile.ZipFile(zpath).getinfo(n).file_size)), 1):
        print(f"{i}/{len(members)} {st} {m}", flush=True)
