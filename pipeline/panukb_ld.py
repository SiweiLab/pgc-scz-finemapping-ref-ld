#!/usr/bin/env python3
"""Read Pan-UKB (and gnomAD v2.1.1) LD (Hail BlockMatrix on public S3) for one locus, without Hail.

Pan-UKB LD (GRCh37): s3://pan-ukb-us-east-1/ld_release/UKBB.{pop}.ldadj.{bm,variant.ht}
 - variant.ht: rows (locus, alleles, rsid, AF, idx) in LZ4-blocked, LEB128-encoded part files. idx = matrix row/col.
 - bm: 4096 x 4096 blocks, one file per block, block (i, j) with i <= j only (upper triangle, radius 10 Mb).
       Block number b = i + j * nBlockRows; partFiles[maybeFiltered.index(b)] is its file.
       File = Hail LZ4 blocks; decoded stream = int32 nRows, int32 nCols, 1 byte, then row-major float64.
       Diagonal blocks hold the upper triangle only (lower triangle zeroed by sparsify_triangle).
gnomAD v2.1.1 (flavor="gnomad", s3://gnomad-public-us-east-1/release/2.1.1/ld/gnomad.genomes.r2.1.1.{pop}.common.adj.ld.*):
       same block scheme, but the blocks are column-major (header flag 0), and the index rows are
       (locus, alleles, pop_freq{AC, AF, AN, homozygote_count}, idx) in an older Hail encoding.
"""
import argparse
import gzip
import json
import os
import struct
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import lz4.block
import numpy as np

BASE = "https://pan-ukb-us-east-1.s3.amazonaws.com/ld_release"
GNOMAD = "https://gnomad-public-us-east-1.s3.amazonaws.com/release/2.1.1/ld"
BS = 4096


def get(url, rng=None, retries=3):
    cmd = ["curl", "-sf", "--max-time", "600", url]
    if rng:
        cmd[1:1] = ["-r", f"{rng[0]}-{rng[1]}"]
    for k in range(retries):
        r = subprocess.run(cmd, capture_output=True)
        if r.returncode == 0:
            return r.stdout
    raise IOError(f"download failed ({r.returncode}): {url} {rng}")


def unblock(buf, max_bytes=None):
    """Hail blocking+LZ4 buffer: repeated [int32 clen][int32 dlen][lz4]; clen counts the dlen field.
    A truncated trailing chunk (range-limited download) is ignored."""
    out, p, n = [], 0, 0
    while p + 8 <= len(buf):
        clen, dlen = struct.unpack_from("<ii", buf, p)
        if p + 4 + clen > len(buf):
            break
        out.append(lz4.block.decompress(buf[p + 8:p + 4 + clen], uncompressed_size=dlen))
        p += 4 + clen
        n += dlen
        if max_bytes and n >= max_bytes:
            break
    return b"".join(out)


class _R:
    def __init__(self, b):
        self.b, self.p = b, 0

    def byte(self):
        v = self.b[self.p]
        self.p += 1
        return v

    def leb(self):
        v = s = 0
        while True:
            c = self.byte()
            v |= (c & 0x7F) << s
            if not c & 0x80:
                return v
            s += 7

    def binary(self):
        n = self.leb()
        v = self.b[self.p:self.p + n]
        self.p += n
        return v.decode()


def _index_rows(raw):
    r = _R(raw)
    while r.byte() == 1:                      # IndexError on a truncated stream; 0 is the terminator
        r.byte()                              # missingness bits (locus, alleles, rsid)
        contig, pos = r.binary(), r.leb()
        n = r.leb()
        if n:
            r.byte()                          # element missingness bits
        alleles = [r.binary() for _ in range(n)]
        rsid = r.binary()
        af = struct.unpack_from("<d", r.b, r.p)[0]
        r.p += 8
        yield contig, pos, alleles, rsid, af, r.leb()


def _index_rows_gnomad(raw):
    """gnomAD index rows: 01, miss byte, contig, pos, [n, elem-miss byte, alleles], pop_freq (miss byte, AC, AF, AN, hom), idx."""
    r = _R(raw)
    while r.byte() == 1:                      # IndexError on a truncated stream; 0 is the terminator
        r.byte()
        contig, pos = r.binary(), r.leb()
        n = r.leb()
        if n:
            r.byte()
        alleles = [r.binary() for _ in range(n)]
        r.byte()                              # pop_freq missingness bits
        r.leb()                               # AC
        af = struct.unpack_from("<d", r.b, r.p)[0]
        r.p += 8
        an = r.leb()
        r.leb()                               # homozygote_count
        yield contig, pos, alleles, "", af, r.leb(), an


class PanUKB:
    def __init__(self, pop, cache, flavor="panukb"):
        assert flavor in ("panukb", "gnomad"), flavor
        self.pop, self.cache, self.flavor = pop, cache, flavor
        os.makedirs(cache, exist_ok=True)
        if flavor == "panukb":
            self.vht = f"{BASE}/UKBB.{pop}.ldadj.variant.ht"
            self.bm = f"{BASE}/UKBB.{pop}.ldadj.bm"
        else:
            stem = f"{GNOMAD}/gnomad.genomes.r2.1.1.{pop.lower()}.common.adj.ld"
            self.vht, self.bm = f"{stem}.variant_indices.ht", f"{stem}.bm"
        self.tag = pop if flavor == "panukb" else f"gnomad.{pop}"
        rm = self._cached("rows_meta.json", lambda: gzip.decompress(get(f"{self.vht}/rows/metadata.json.gz")))
        rm = json.loads(rm)
        self.parts = rm["_partFiles"] if flavor == "panukb" else rm["partFiles"]
        self.bounds = rm["_jRangeBounds"] if flavor == "panukb" else rm["jRangeBounds"]
        bm = json.loads(self._cached("bm_meta.json", lambda: get(f"{self.bm}/metadata.json")))
        self.nrows, self.nbr = bm["nRows"], -(-bm["nRows"] // BS)
        self.block_file = {b: f for b, f in zip(bm["maybeFiltered"], bm["partFiles"])}

    def _cached(self, name, fn):
        p = os.path.join(self.cache, f"{self.tag}.{name}")
        if not os.path.exists(p):
            tmp = f"{p}.{os.getpid()}.tmp"
            with open(tmp, "wb") as f:
                f.write(fn())
            os.replace(tmp, p)                # atomic: a concurrent reader never sees a half-written file
        with open(p, "rb") as f:
            return f.read()

    def variants(self, chrom, start, end):
        """Index rows with start <= pos <= end on chrom: list of (pos, alleles, rsid, af, idx, an); an is None for Pan-UKB."""
        chrom = str(chrom)
        sel = [i for i, b in enumerate(self.bounds)
               if b["start"]["locus"]["contig"] == chrom == b["end"]["locus"]["contig"]
               and b["start"]["locus"]["position"] <= end and b["end"]["locus"]["position"] >= start]
        out = []
        for i in sel:
            raw = unblock(self._cached(f"vidx_{i}", lambda i=i: get(f"{self.vht}/rows/parts/{self.parts[i]}")))
            if self.flavor == "panukb":
                rows = ((c, p, a, r, f, ix, None) for c, p, a, r, f, ix in _index_rows(raw))
            else:
                rows = _index_rows_gnomad(raw)
            out += [(p, a, r, f, ix, an) for c, p, a, r, f, ix, an in rows if c == chrom and start <= p <= end]
        return out

    def _block_rows(self, bi, bj, rows, cols):
        """float64 sub-block for (row idx in block bi, col idx in block bj); downloads only the needed prefix
        (rows for row-major blocks, columns for column-major ones)."""
        b = bi + bj * self.nbr
        f = self.block_file.get(b)
        if f is None:
            return np.zeros((len(rows), len(cols)))
        row_major = self.flavor == "panukb"
        lead = (max(rows) if row_major else max(cols)) + 1
        need = 9 + lead * BS * 8
        raw = get(f"{self.bm}/parts/{f}", rng=(0, int(need * 1.01) + (1 << 20)))
        dec = unblock(raw, max_bytes=need)
        nr, nc = struct.unpack_from("<ii", dec, 0)
        assert nr == BS and nc == BS and dec[8] == (1 if row_major else 0) and len(dec) >= need, (nr, nc, dec[8], len(dec), need)
        m = np.frombuffer(dec, dtype="<f8", count=lead * BS, offset=9).reshape(lead, BS)
        return m[np.ix_(rows, cols)] if row_major else m[np.ix_(cols, rows)].T

    def matrix(self, idx, workers=4):
        """Symmetric n x n LD for matrix indices idx (sorted ascending), diagonal included."""
        idx = np.asarray(idx)
        n = len(idx)
        blk = idx // BS
        ub = sorted(set(blk))
        tasks = [(a, b) for a in ub for b in ub if a <= b]

        def run(t):
            a, b = t
            ra, cb = np.where(blk == a)[0], np.where(blk == b)[0]
            return t, ra, cb, self._block_rows(a, b, idx[ra] - a * BS, idx[cb] - b * BS)
        R = np.zeros((n, n))
        with ThreadPoolExecutor(workers) as ex:
            for (a, b), ra, cb, sub in ex.map(run, tasks):
                R[np.ix_(ra, cb)] = sub
        R = np.triu(R)
        return R + R.T - np.diag(np.diag(R))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pop", default="EAS")
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--start", type=int, required=True)
    ap.add_argument("--end", type=int, required=True)
    ap.add_argument("--cache", default="./cache")
    a = ap.parse_args()
    P = PanUKB(a.pop, a.cache)
    v = P.variants(a.chrom, a.start, a.end)
    print(f"{len(v)} variants in index", file=sys.stderr)
    idx = np.array([x[4] for x in v])
    assert np.all(np.diff(idx) > 0)
    R = P.matrix(idx)
    print(R.shape, "diag", np.unique(np.round(np.diag(R), 4)), "min/max", R.min(), R.max())


if __name__ == "__main__":
    main()
