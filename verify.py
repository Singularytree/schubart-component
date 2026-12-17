"""Offline cross-platform integrity checks. The ODE replay lives in research/."""
import argparse, hashlib, json, pathlib, re, subprocess, sys
root = pathlib.Path(__file__).resolve().parent

def require(test, message):
    if not test:
        raise SystemExit("FAILED " + message)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hashes",action="store_true",help="skip the rational momentum check")
    args = parser.parse_args()
    seen = set()
    for line in (root/"SHA256SUMS").read_text(encoding="ascii").splitlines():
        h, name = line.split("  ",1)
        require(re.fullmatch(r"[a-zA-Z0-9._/-]+",name) and not name.startswith("/") and ".." not in name and name not in seen, "manifest path")
        seen.add(name)
        require(hashlib.sha256((root/name).read_bytes()).hexdigest()==h,name)
    require({"research/atlas.json","research/return.json","research/Lean/Lean.log","Schubart_Component.tex","Schubart_Component.pdf","research/momenta.py"} <= seen, "missing project files")
    print("PASS SHA-256 for",len(seen),"listed files",flush=True)
    inner,outer = json.loads((root/"research/atlas.json").read_bytes())
    for group,n,end in [(inner,41,1400),(outer,9,540)]:
        require(len(group)==n and group[0][0]==0 and group[-1][1]==end and all(r[0]<r[1] for r in group) and all(a[1]==b[0] for a,b in zip(group,group[1:])),"atlas coverage")
    for run in ("replay.log","second.log"):
        txt=(root/"research"/run).read_text(encoding='utf-8')
        require("PASS 41 inner and 9 outer panels, bridge, two folds and tail" in txt and
                "REJECT mesh" in txt and "REJECT newton" in txt and txt.count("fold second derivative")==2,"archived " +run)
    formal=(root/"research/Lean/Lean.log").read_text(encoding="utf-8")
    require(formal.count("'Schubart.")==10 and formal.count("Rejected mutant")==2,"Lean record")
    print("PASS atlas structure and recorded run summaries",flush=True)
    if not args.hashes:
        subprocess.run([sys.executable,"-I","-B","-X","utf8","momenta.py"],cwd=root/"research",check=True)
        print("PASS rational bounds conditional on certified boxes")
    print("Quick checks only. See VERIFY.md for the full interval and Lean runs.")
if __name__=="__main__":
    main()
