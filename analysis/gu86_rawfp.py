#!/usr/bin/env python
"""gu86: per-sample raw-file fingerprints for non-CEL array series (text raw files and Illumina IDAT). resumable. usage: P NCONN"""
import sys, re, json, time, zlib, struct, hashlib, threading, requests
from concurrent.futures import ThreadPoolExecutor
P, W = sys.argv[1], int(sys.argv[2]); OUT = f"{P}/data/b10_fp.jsonl"; T = threading.local(); HOLD = [0.0]
TXT = {"txt", "gpr", "pair", "rcc", "csv", "mev", "calls", "tsv", "ftr", "xls"}; NUM = re.compile(r"(?<![\w.])-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?(?![\w.])")
def H(b): return hashlib.blake2b(b, digest_size=8).hexdigest()
def sess():
    if not hasattr(T, "s"): T.s = requests.Session(); T.s.headers["User-Agent"] = "research-client/1.0"
    return T.s
def get(u, rng):
    last = None
    for k in range(10):
        w = HOLD[0] - time.time()
        if w > 0: time.sleep(w)
        try:
            r = sess().get(u, headers={"Range": f"bytes=0-{rng - 1}", "Accept-Encoding": "identity"}, timeout=30, stream=True)
            if r.status_code == 404: r.close(); return None
            if r.status_code in (200, 206): b = r.raw.read(rng); r.close(); return b
            last = r.status_code
            if last in (429, 503): HOLD[0] = max(HOLD[0], time.time() + 5 * (k + 1))
        except Exception as e: last = type(e).__name__
        time.sleep(min(1 + k, 5))
    raise RuntimeError(f"get failed {last}")
def unz(b):
    if b[:2] != b"\x1f\x8b": return b, True
    d = zlib.decompressobj(31)
    try: o = d.decompress(b)
    except Exception: return b"", False
    return o, d.eof
def text_fp(raw, eof):
    L = raw.split(b"\n")
    if not eof: L = L[:-1]
    if len(L) >= 232: D = L[32:232]
    elif eof and len(L) >= 55: D = L[5:]
    elif eof: return "few"
    else: return None
    t = b"\n".join(x.rstrip(b"\r") for x in D); nu = len(set(NUM.findall(t.decode("latin1")))); meta = {}
    for i, x in enumerate(L[:12]):
        if x.startswith(b"FEPARAMS") and i + 1 < len(L):
            k = x.decode("latin1").split("\t"); v = L[i + 1].decode("latin1").split("\t")
            for q in ("FeatureExtractor_Barcode", "Scan_Date", "Scan_date"):
                if q in k and k.index(q) < len(v): meta[q.lower()] = v[k.index(q)]
            break
    return {"h": H(t), "nu": nu, "nl": len(D), **meta}
def idat_fp(raw):
    if raw[:4] != b"IDAT": return "notidat"
    if len(raw) < 16: return None
    nf = struct.unpack("<i", raw[12:16])[0]
    if nf <= 0 or nf > 200:
        if len(raw) < 33792: return None
        v = raw[1024:33792]; return {"h": H(v), "nu": len(set(v[i:i + 2] for i in range(0, len(v), 2))), "nl": -1}
    if len(raw) < 16 + 10 * nf: return None
    F = {}
    for i in range(nf):
        c, o = struct.unpack("<Hq", raw[16 + 10 * i:26 + 10 * i]); F[c] = o
    if 1000 not in F or 104 not in F: return "nofield"
    if len(raw) < F[1000] + 4: return None
    n = struct.unpack("<i", raw[F[1000]:F[1000] + 4])[0]; k = min(n, 400)
    if len(raw) < F[104] + 2 * k: return None
    v = raw[F[104]:F[104] + 2 * k]; return {"h": H(struct.pack("<i", n) + v), "nu": len(set(struct.unpack(f"<{k}H", v))), "nl": n}
def one(t):
    gsm, name, kind = t; u = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/{requests.utils.quote(name)}"
    try:
        for rng in ((32768, 131072, 524288) if kind == "txt" else (262144, 1048576, 4194304)):
            b = get(u, rng)
            if b is None: return {"gsm": gsm, "f": name, "err": "404"}
            raw, eof = unz(b); eof = eof or (len(b) < rng and b[:2] != b"\x1f\x8b")
            r = text_fp(raw, eof) if kind == "txt" else idat_fp(raw)
            if isinstance(r, str): return {"gsm": gsm, "f": name, "err": r}
            if r: return {"gsm": gsm, "f": name, "k": kind, **r}
            if len(b) < rng: break
        return {"gsm": gsm, "f": name, "err": "short"}
    except Exception as e: return {"gsm": gsm, "f": name, "err": repr(e)[:100]}
todo = []; seen = set()
try:
    for l in open(OUT):
        x = json.loads(l)
        if "h" in x or x.get("err") in ("404", "few", "notidat", "encrypted_or_v1", "nofield"): seen.add((x["gsm"], x["f"]))
except FileNotFoundError: pass
for l in open(f"{P}/data/b10_filelist.jsonl"):
    x = json.loads(l); per = {}
    for gsm, f, sz in x.get("files", []):
        m = re.search(r"\.([A-Za-z0-9]+)(\.gz)?$", f); e = m.group(1).lower() if m else ""
        k = "txt" if e in TXT else ("idat" if e == "idat" else None)
        if k: per.setdefault(gsm, []).append((f, k))
    for gsm, L in per.items():
        for f, k in sorted(L)[:2]:
            if (gsm, f) not in seen: seen.add((gsm, f)); todo.append((gsm, f, k))
if len(sys.argv) > 3: n = int(sys.argv[3]); todo = todo[::max(1, len(todo) // n)][:n]; OUT = sys.argv[4]
print("todo", len(todo), flush=True); t0 = time.time()
with open(OUT, "a") as fo, ThreadPoolExecutor(W) as ex:
    for i, x in enumerate(ex.map(one, todo)):
        fo.write(json.dumps(x) + "\n")
        if i % 2000 == 0: fo.flush(); print(i, len(todo), round(i / (time.time() - t0 + 1e-9), 1), "/s", flush=True)
print("RAWFP_DONE", flush=True)
