#!/usr/bin/env python
"""gu31: filelists -> CEL list -> partial download -> fingerprint of first 400 cell means. resumable. usage: P NCONN [LIMIT]"""
import sys, os, re, json, time, zlib, struct, hashlib, threading, collections, numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
NC = 400
class Short(Exception): pass
def need(b, n):
    if len(b) < n: raise Short()
DT = re.compile(r"(\d{2}/\d{2}/\d{2,4}\s+\d{2}:\d{2}:\d{2}|\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2})")
def scan(s):
    m = DT.search(s); return re.sub(r"\s+", " ", m.group(1)) if m else None
def parse(b):
    need(b, 64)
    if b[:5] == b"[CEL]":
        i = b.find(b"[INTENSITY]")
        if i < 0: raise Short()
        h = b[:i].decode("latin1"); L = b[i:].decode("latin1").splitlines()[:-1]; v = []
        for x in L[1:]:
            p = x.split()
            if len(p) >= 4 and p[0].isdigit(): v.append(float(p[2]))
            if len(v) == NC: break
        if len(v) < NC: raise Short()
        c = int(re.search(r"Cols=(\d+)", h).group(1)); r = int(re.search(r"Rows=(\d+)", h).group(1)); m = re.search(r"DatHeader=(.*)", h); return "v3", c, r, np.array(v), scan(m.group(1) if m else h)
    if struct.unpack("<i", b[:4])[0] == 64:
        c, r, n, hl = struct.unpack("<4i", b[8:24]); o = 24; need(b, o + hl + 4); h = b[o:o + hl].decode("latin1"); o += hl
        for _ in range(2): need(b, o + 4); l = struct.unpack("<i", b[o:o + 4])[0]; o += 4 + l
        o += 16; need(b, o + 10 * NC); a = np.frombuffer(b[o:o + 10 * NC], dtype=np.dtype([("m", "<f4"), ("s", "<f4"), ("n", "<i2")])); m = re.search(r"DatHeader=(.*)", h); return "v4", c, r, a["m"].astype(float), scan(m.group(1) if m else h)
    if b[0] == 59:
        g = struct.unpack(">I", b[6:10])[0] if False else struct.unpack(">I", b[6:10])[0]
        need(b, g + 8); hd = b[:g]; txt = hd.replace(b"\x00", b"").decode("latin1")
        def par(name):
            k = name.encode("utf-16-be"); i = hd.find(k); return struct.unpack(">I", hd[i + len(k) + 4:i + len(k) + 8])[0] if i >= 0 else 0
        c, r = par("affymetrix-cel-cols"), par("affymetrix-cel-rows"); o = g + 4; ds = struct.unpack(">I", b[o:o + 4])[0]; need(b, ds + 8); da = struct.unpack(">I", b[ds:ds + 4])[0]; need(b, da + 4 * NC)
        return "calvin", c, r, np.frombuffer(b[da:da + 4 * NC], dtype=">f4").astype(float), scan(txt)
    raise ValueError("unknown format")
T = threading.local(); HOLD = [0.0]
def sess():
    if not hasattr(T, "s"): T.s = requests.Session(); T.s.headers["User-Agent"] = "research-client/1.0"
    return T.s
def get(u, rng=None):
    last = None
    for k in range(12):
        w = HOLD[0] - time.time()
        if w > 0: time.sleep(w)
        try:
            r = sess().get(u, headers={"Range": f"bytes=0-{rng - 1}", "Accept-Encoding": "identity"} if rng else {}, timeout=20, stream=bool(rng))
            if r.status_code == 404: r.close(); return None
            if r.status_code in (200, 206):
                if not rng: return r.content
                b = r.raw.read(rng); (r.close() if r.status_code == 200 else None); return b
            last = r.status_code
            if last in (429, 503): HOLD[0] = max(HOLD[0], time.time() + 5 * (k + 1))
        except Exception as e: last = type(e).__name__
        time.sleep(min(1 + k, 5))
    raise RuntimeError(f"get failed {last}")
def fp(t):
    gsm, name = t; u = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/{requests.utils.quote(name)}"
    try:
        for rng in (16384, 65536, 262144, 1048576):
            b = get(u, rng)
            if b is None: return {"gsm": gsm, "f": name, "err": "404"}
            raw = zlib.decompressobj(31).decompress(b) if b[:2] == b"\x1f\x8b" else b
            try: k, c, r, v, dt = parse(raw)
            except Short: continue
            v = np.round(v, 1); return {"gsm": gsm, "f": name, "fmt": k, "c": c, "r": r, "h": hashlib.blake2b(np.array([c, r], float).tobytes() + v.tobytes(), digest_size=8).hexdigest(), "nu": int(len(np.unique(v))), "scan": dt}
        return {"gsm": gsm, "f": name, "err": "short"}
    except Exception as e: return {"gsm": gsm, "f": name, "err": repr(e)[:120]}
def flist(a):
    try: b = get(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{a[:-3]}nnn/{a}/suppl/filelist.txt")
    except Exception as e: return {"gse": a, "err": repr(e)[:80]}
    if b is None: return {"gse": a, "err": "404"}
    F = [x.split("\t") for x in b.decode("latin1").splitlines() if x.startswith("File\t")]; return {"gse": a, "cel": [[re.match(r"GSM\d+", x[1], re.I).group(0).upper(), x[1], int(x[3])] for x in F if re.match(r"GSM\d+.*\.cel\.gz$", x[1], re.I)]}
def run(fn, todo, out, n, tag):
    t0 = time.time(); k = 0
    with open(out, "a") as fo, ThreadPoolExecutor(n) as ex:
        for x in ex.map(fn, todo):
            fo.write(json.dumps(x) + "\n"); k += 1
            if k % 500 == 0: fo.flush(); print(tag, k, len(todo), round(k / (time.time() - t0), 1), "/s", flush=True)
    print(tag, "DONE", k, round(time.time() - t0), flush=True)
if __name__ == "__main__":
    P, n = sys.argv[1], int(sys.argv[2]); lim = int(sys.argv[3]) if len(sys.argv) > 3 else None
    ser = [l.strip() for l in open(f"{P}/data/b4_series.txt")]; o1 = f"{P}/data/b4_filelist.jsonl"; d = {}
    if os.path.exists(o1):
        for l in open(o1): x = json.loads(l); d[x["gse"]] = x
    run(flist, [a for a in ser if a not in d or d[a].get("err", "404") not in ("404",) and "cel" not in d[a]], o1, n, "filelist")
    for l in open(o1): x = json.loads(l); d[x["gse"]] = x
    cel = {}
    for x in d.values():
        for g, f, z in x.get("cel", []): cel.setdefault(g, f)
    o2 = f"{P}/data/b4_fp.jsonl"; done = set()
    if os.path.exists(o2):
        for l in open(o2):
            x = json.loads(l)
            if "h" in x or x.get("err") == "404": done.add(x["gsm"])
    todo = sorted((g, f) for g, f in cel.items() if g not in done); print("CEL GSMs", len(cel), "todo", len(todo), flush=True)
    if lim: todo = [todo[i] for i in np.random.default_rng(1).choice(len(todo), lim, replace=False)]
    run(fp, todo, o2 if not lim else o2 + ".test", n, "cel")
