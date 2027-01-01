"""Self-contained tests: python tests/test_geotwin.py (or pytest). Needs NumPy only; no index and no network."""
import argparse, contextlib, gzip, io, os, sqlite3, sys, tempfile
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import geotwin

def write_cel_v3(path, values, cols=20, rows=25, gz=False):
    lines = ["[CEL]", "Version=3", "", "[HEADER]", f"Cols={cols}", f"Rows={rows}", "", "[INTENSITY]", f"NumberCells={cols * rows}", "CellHeader=X\tY\tMEAN\tSTDV\tNPIXELS"]
    lines += [f"{i % cols}\t{i // cols}\t{v:.1f}\t1.0\t9" for i, v in enumerate(values)]
    data = ("\n".join(lines) + "\n").encode()
    with (gzip.open if gz else open)(path, "wb") as f: f.write(data)

def test_fingerprint():
    rng = np.random.default_rng(1); v = rng.uniform(50, 5000, 500).round(1)
    with tempfile.TemporaryDirectory() as d:
        a, b, c, e, u = (os.path.join(d, x) for x in ("a.CEL", "b.CEL.gz", "c.CEL", "e.CEL", "u.CEL"))
        write_cel_v3(a, v); write_cel_v3(b, v, gz=True)
        w = v.copy(); w[7] += 0.1; write_cel_v3(c, w)
        write_cel_v3(e, v, cols=25, rows=20); write_cel_v3(u, np.full(500, 100.0))
        fa = geotwin.fingerprint(a)
        assert fa is not None and len(fa) == 16
        assert fa == geotwin.fingerprint(b), "compression must not change the fingerprint"
        assert fa != geotwin.fingerprint(c), "one changed cell among the first 400 must change it"
        assert fa != geotwin.fingerprint(e), "array dimensions are part of the fingerprint"
        assert geotwin.fingerprint(u) is None, "fewer than 50 distinct values is uninformative"

def test_check():
    with tempfile.TemporaryDirectory() as d:
        db = os.path.join(d, "t.sqlite"); con = sqlite3.connect(db); c = con.cursor()
        c.executescript("CREATE TABLE fp(gsm TEXT PRIMARY KEY, h TEXT, kind TEXT); CREATE TABLE sg(gse TEXT, gsm TEXT); CREATE TABLE meta(gse TEXT PRIMARY KEY, pdat TEXT, gpl TEXT, n INT, title TEXT);")
        # GSE1 (2010): GSM1-4. GSE2 (2015): GSM5-8, of which GSM5 and GSM6 are the files of GSM1 and GSM2 again.
        # GSE3 (2016): GSM1 and GSM9, i.e. one sample shared with GSE1 under the same accession.
        for gsm, h in [("GSM1", "Aaa"), ("GSM2", "Abb"), ("GSM3", "Acc"), ("GSM4", "Add"), ("GSM5", "Aaa"), ("GSM6", "Abb"), ("GSM7", "Aee"), ("GSM8", "Aff"), ("GSM9", "Agg")]:
            c.execute("INSERT INTO fp VALUES(?,?,?)", (gsm, h, "affy"))
        for gse, ss in [("GSE1", "1234"), ("GSE2", "5678"), ("GSE3", "19")]:
            for s in ss: c.execute("INSERT INTO sg VALUES(?,?)", (gse, "GSM" + s))
        for gse, y in [("GSE1", "2010/01/01"), ("GSE2", "2015/01/01"), ("GSE3", "2016/01/01")]: c.execute("INSERT INTO meta VALUES(?,?,?,?,?)", (gse, y, "570", 4, "t"))
        con.commit(); con.close()
        out = os.path.join(d, "o")
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            rows = geotwin.check(argparse.Namespace(db=db, gse=["GSE1", "GSE2", "GSE3"], out=out))
        r = {(x[0], x[1]): x for x in rows}
        assert r[("GSE1", "GSE2")][4:] == (0, 2, 0.5)      # two arrays under different accessions
        assert r[("GSE1", "GSE3")][4:] == (1, 0, 0.5)      # one sample under the same accession
        assert r[("GSE2", "GSE3")][4:] == (0, 1, 0.5)      # GSM5 in GSE2 is the file of GSM1 in GSE3
        drop = [l.split("\t") for l in open(out + ".drop.tsv").read().splitlines()[1:]]
        assert ["GSE2", "GSM5", "GSE1", "GSM1"] in drop and ["GSE2", "GSM6", "GSE1", "GSM2"] in drop, "the copy in the later series is dropped"

if __name__ == "__main__":
    test_fingerprint(); test_check(); print("ok")
