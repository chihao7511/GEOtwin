#!/usr/bin/env python3
"""GEOtwin: find samples that sit in GEO under more than one accession.

  geotwin.py build   --project P --db geotwin.sqlite      build the index from fingerprint tables
  geotwin.py check   --db DB GSE1 GSE2 ... [--out PREFIX] pairwise overlap among the series you plan to use
  geotwin.py partners --db DB GSE1 [GSE2 ...]             every other series that contains arrays of this one
  geotwin.py scan    --db DB DIR                          fingerprint local CEL/CEL.gz files and look them up
"""
import argparse, sqlite3, json, sys, os, re, zlib, struct, hashlib, itertools, glob, time
import numpy as np
NC = 400
def parse_cel_head(b):
    """first 400 cell means of an Affymetrix CEL (text v3, binary v4, Command Console)."""
    if b[:5] == b"[CEL]":
        i = b.find(b"[INTENSITY]"); h = b[:i].decode("latin1"); v = []
        for x in b[i:].decode("latin1").splitlines()[1:]:
            p = x.split()
            if len(p) >= 4 and p[0].isdigit(): v.append(float(p[2]))
            if len(v) == NC: break
        return "v3", int(re.search(r"Cols=(\d+)", h).group(1)), int(re.search(r"Rows=(\d+)", h).group(1)), np.array(v)
    if struct.unpack("<i", b[:4])[0] == 64:
        c, r, n, hl = struct.unpack("<4i", b[8:24]); o = 24 + hl
        for _ in range(2): l = struct.unpack("<i", b[o:o + 4])[0]; o += 4 + l
        o += 16; a = np.frombuffer(b[o:o + 10 * NC], dtype=np.dtype([("m", "<f4"), ("s", "<f4"), ("n", "<i2")])); return "v4", c, r, a["m"].astype(float)
    if b[0] == 59:
        g = struct.unpack(">I", b[6:10])[0]; hd = b[:g]
        def par(name):
            k = name.encode("utf-16-be"); i = hd.find(k); return struct.unpack(">I", hd[i + len(k) + 4:i + len(k) + 8])[0] if i >= 0 else 0
        ds = struct.unpack(">I", b[g + 4:g + 8])[0]; da = struct.unpack(">I", b[ds:ds + 4])[0]
        return "calvin", par("affymetrix-cel-cols"), par("affymetrix-cel-rows"), np.frombuffer(b[da:da + 4 * NC], dtype=">f4").astype(float)
    raise ValueError("not a CEL file")
def fingerprint(path):
    raw = open(path, "rb").read(4 << 20)
    if raw[:2] == b"\x1f\x8b": raw = zlib.decompressobj(31).decompress(raw)
    k, c, r, v = parse_cel_head(raw); v = np.round(v, 1)
    if len(v) < NC or len(np.unique(v)) < 50: return None
    return hashlib.blake2b(np.array([c, r], float).tobytes() + v.tobytes(), digest_size=8).hexdigest()
def build(a):
    P = a.project; db = sqlite3.connect(a.db); c = db.cursor()
    c.executescript("DROP TABLE IF EXISTS fp; DROP TABLE IF EXISTS sg; DROP TABLE IF EXISTS meta; CREATE TABLE fp(gsm TEXT PRIMARY KEY, h TEXT, kind TEXT); CREATE TABLE sg(gse TEXT, gsm TEXT); CREATE TABLE meta(gse TEXT PRIMARY KEY, pdat TEXT, gpl TEXT, n INT, title TEXT);")
    n = 0
    for fn in ("a1_fp.jsonl", "b4_fp.jsonl"):
        f = f"{P}/data/{fn}"
        if not os.path.exists(f): continue
        for l in open(f):
            x = json.loads(l)
            if "h" in x and x["nu"] >= 50: c.execute("INSERT OR REPLACE INTO fp VALUES(?,?,?)", (x["gsm"], "A" + x["h"], "affy")); n += 1
    seen = set()
    for fn in ("a1_filelist.jsonl", "b4_filelist.jsonl"):
        f = f"{P}/data/{fn}"
        if not os.path.exists(f): continue
        for l in open(f):
            x = json.loads(l)
            for g in {q[0] for q in x.get("cel", [])}:
                if (x["gse"], g) not in seen: seen.add((x["gse"], g)); c.execute("INSERT INTO sg VALUES(?,?)", (x["gse"], g))
    r = 0
    if a.rna and os.path.exists(a.rna):
        for l in open(a.rna):
            g, h, ss = l.rstrip("\n").split("\t")[:3]; c.execute("INSERT OR IGNORE INTO fp VALUES(?,?,?)", (g, "R" + h, "rnaseq")); r += 1
            for s in ss.split(","):
                if s and (s, g) not in seen: seen.add((s, g)); c.execute("INSERT INTO sg VALUES(?,?)", (s, g))
    for fn in ("gse_info.jsonl", "b4_series_all.jsonl"):
        f = f"{P}/data/{fn}"
        if not os.path.exists(f): continue
        for l in open(f):
            x = json.loads(l); c.execute("INSERT OR REPLACE INTO meta VALUES(?,?,?,?,?)", (x["gse"], x.get("pdat"), str(x.get("gpl")), x.get("n"), x.get("title")))
    c.executescript("CREATE INDEX i_h ON fp(h); CREATE INDEX i_sg1 ON sg(gse); CREATE INDEX i_sg2 ON sg(gsm);"); db.commit(); print("arrays", n, "rna-seq", r, "series-sample links", len(seen))
def samples(c, gse): return {g: h for g, h in c.execute("SELECT sg.gsm, fp.h FROM sg LEFT JOIN fp ON fp.gsm=sg.gsm WHERE sg.gse=?", (gse,))}
def pdat(c, gse):
    r = c.execute("SELECT pdat FROM meta WHERE gse=?", (gse,)).fetchone(); return (r[0] if r and r[0] else "9999")
def check(a):
    c = sqlite3.connect(a.db).cursor(); S = {g: samples(c, g) for g in dict.fromkeys(a.gse)}; rows = []; smp = []; drop = {}
    for g, s in S.items():
        if not s: print(f"# {g}: not in the index (no CEL files or RNA-seq counts on record)", file=sys.stderr)
        elif sum(h is None for h in s.values()) > .2 * len(s): print(f"# {g}: only {sum(h is not None for h in s.values())}/{len(s)} samples have a fingerprint; overlap may be underestimated", file=sys.stderr)
    for x, y in itertools.combinations(S, 2):
        sx, sy = S[x], S[y]
        if not sx or not sy: continue
        same = set(sx) & set(sy); hx = {}
        for g, h in sx.items():
            if h and g not in same: hx.setdefault(h, []).append(g)
        tw = [(hx[h][0], g) for g, h in sy.items() if h in hx and g not in same]; nd = len(same) + len(tw)
        rows.append((x, y, len(sx), len(sy), len(same), len(tw), round(nd / min(len(sx), len(sy)), 3)))
        early, late = (x, y) if pdat(c, x) <= pdat(c, y) else (y, x)
        for gx, gy in tw: smp.append((x, y, gx, gy)); drop[(late, gy if late == y else gx)] = (early, gx if late == y else gy)
    hdr = "series_1\tseries_2\tn_1\tn_2\tshared_same_GSM\tidentical_data_different_GSM\toverlap_of_smaller"; out = [hdr] + ["\t".join(map(str, r)) for r in sorted(rows, key=lambda r: -r[6])]
    print("\n".join(out)); bad = [r for r in rows if r[4] + r[5] > 0]; print(f"# {len(bad)} of {len(rows)} series pairs share samples; {len(smp)} sample pairs carry identical data under different GSM numbers", file=sys.stderr)
    if a.out:
        open(a.out + ".pairs.tsv", "w").write("\n".join(out) + "\n"); open(a.out + ".samples.tsv", "w").write("series_1\tseries_2\tgsm_1\tgsm_2\n" + "".join("\t".join(r) + "\n" for r in smp))
        open(a.out + ".drop.tsv", "w").write("series\tgsm_to_drop\tkept_in_series\tkept_gsm\n" + "".join(f"{k[0]}\t{k[1]}\t{v[0]}\t{v[1]}\n" for k, v in sorted(drop.items())))
    return rows
def partners(a):
    c = sqlite3.connect(a.db).cursor(); print("series\tpartner\tn_series\tn_partner\tidentical_data_different_GSM\tshare_of_series\tpartner_date\tpartner_title")
    for g in a.gse:
        s = samples(c, g); cnt = {}
        for gsm, h in s.items():
            if not h: continue
            for (o,) in c.execute("SELECT DISTINCT sg.gse FROM fp JOIN sg ON sg.gsm=fp.gsm WHERE fp.h=? AND fp.gsm<>? AND sg.gse<>?", (h, gsm, g)): cnt.setdefault(o, set()).add(gsm)
        for o, v in sorted(cnt.items(), key=lambda t: -len(t[1])):
            so = samples(c, o)
            if set(s) <= set(so) or set(so) <= set(s): continue
            m = c.execute("SELECT pdat,title FROM meta WHERE gse=?", (o,)).fetchone() or ("", ""); print(f"{g}\t{o}\t{len(s)}\t{len(so)}\t{len(v)}\t{len(v) / len(s):.3f}\t{m[0]}\t{(m[1] or '')[:80]}")
def scan(a):
    c = sqlite3.connect(a.db).cursor(); F = sorted(f for f in glob.glob(os.path.join(a.dir, "**", "*"), recursive=True) if re.search(r"\.cel(\.gz)?$", f, re.I)); t0 = time.time(); print("file\tfingerprint\tmatching_GSM\tseries")
    for f in F:
        try: h = fingerprint(f)
        except Exception as e: print(f"{os.path.basename(f)}\tunreadable\t\t"); continue
        if h is None: print(f"{os.path.basename(f)}\tuninformative\t\t"); continue
        m = [g for (g,) in c.execute("SELECT gsm FROM fp WHERE h=?", ("A" + h,))]; s = sorted({x for g in m for (x,) in c.execute("SELECT gse FROM sg WHERE gsm=?", (g,))}); print(f"{os.path.basename(f)}\t{h}\t{','.join(m)}\t{','.join(s)}")
    print(f"# {len(F)} files in {time.time() - t0:.1f} s", file=sys.stderr)
if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); sp = p.add_subparsers(dest="cmd", required=True)
    q = sp.add_parser("build"); q.add_argument("--project", required=True); q.add_argument("--db", required=True); q.add_argument("--rna"); q.set_defaults(f=build)
    q = sp.add_parser("check"); q.add_argument("--db", required=True); q.add_argument("gse", nargs="+"); q.add_argument("--out"); q.set_defaults(f=check)
    q = sp.add_parser("partners"); q.add_argument("--db", required=True); q.add_argument("gse", nargs="+"); q.set_defaults(f=partners)
    q = sp.add_parser("scan"); q.add_argument("--db", required=True); q.add_argument("dir"); q.set_defaults(f=scan)
    a = p.parse_args(); a.f(a)
