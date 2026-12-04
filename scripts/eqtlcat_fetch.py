# -*- coding: utf-8 -*-
"""eQTL Catalogue remote tabix region fetch via pure Python (BGZF + TBI).

Usage (module): from eqtlcat_fetch import tbi_for, region_query
Region queries are chromosome:start-end level only (no user data leaves the machine).
"""
import io
import os
import re
import gzip
import struct
import subprocess
import urllib.request

BASE = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats"
META_TSV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "ref", "eqtlcat_dataset_metadata_r7.tsv")
CACHE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "coloc_tmp", "eqtlcat_tbi")
os.makedirs(CACHE_DIR, exist_ok=True)

_QTS_MAP = None


def qtd_to_qts(qtd):
    global _QTS_MAP
    if _QTS_MAP is None:
        _QTS_MAP = {}
        with open(META_TSV, "r", encoding="utf-8-sig") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            si = header.index("study_id")
            di = header.index("dataset_id")
            for line in fh:
                f = line.rstrip("\n").split("\t")
                _QTS_MAP[f[di]] = f[si]
    return _QTS_MAP[qtd]


def _url(qtd):
    return f"{BASE}/{qtd_to_qts(qtd)}/{qtd}/{qtd}.all.tsv.gz"


def _curl_range(url, beg, end, retries=3):
    """Fetch byte range [beg, end] inclusive via curl."""
    for attempt in range(retries):
        r = subprocess.run(
            ["curl.exe", "-s", "-m", "600", "-r", f"{beg}-{end}", url],
            capture_output=True, timeout=660,
        )
        if r.returncode == 0 and r.stdout:
            return r.stdout
        import time
        time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"curl range failed: {url} [{beg}-{end}]")


def _file_size(url):
    r = subprocess.run(
        ["curl.exe", "-sI", "-m", "60", url], capture_output=True, timeout=120, text=True
    )
    m = re.search(r"[Cc]ontent-[Ll]ength:\s*(\d+)", r.stdout)
    return int(m.group(1)) if m else None


def _tbi_path(qtd):
    return os.path.join(CACHE_DIR, f"{qtd}.all.tsv.gz.tbi")


def _download_tbi(qtd):
    dst = _tbi_path(qtd)
    if os.path.exists(dst) and os.path.getsize(dst) > 0:
        return dst
    url_tbi = _url(qtd) + ".tbi"
    for attempt in range(3):
        r = subprocess.run(
            ["curl.exe", "-sL", "-m", "300", url_tbi, "-o", dst],
            capture_output=True, timeout=360,
        )
        if os.path.exists(dst) and os.path.getsize(dst) > 0:
            return dst
        import time
        time.sleep(3)
    raise RuntimeError(f"tbi download failed: {url_tbi}")


def parse_tbi(qtd):
    """Parse a .tbi into (names, bins_per_ref, linear_per_ref, col_seq, col_beg, col_end)."""
    dst = _download_tbi(qtd)
    with open(dst, "rb") as fh:
        raw = fh.read()
    data = gzip.decompress(raw)
    off = 0
    magic = data[off:off + 4]; off += 4
    assert magic == b"TBI\x01", f"bad tbi magic: {magic!r}"
    n_ref, fmt, col_seq, col_beg, col_end, meta, skip, l_nm = struct.unpack_from("<8i", data, off)
    off += 32
    names = data[off:off + l_nm].decode().split("\x00")
    off += l_nm
    refs = {}
    for ri in range(n_ref):
        n_bin = struct.unpack_from("<i", data, off)[0]; off += 4
        bins = []
        for _ in range(n_bin):
            b = struct.unpack_from("<I", data, off)[0]; off += 4
            n_chunk = struct.unpack_from("<i", data, off)[0]; off += 4
            chunks = []
            for _ in range(n_chunk):
                cb, ce = struct.unpack_from("<QQ", data, off); off += 16
                chunks.append((cb, ce))
            bins.append((b, chunks))
        n_intv = struct.unpack_from("<i", data, off)[0]; off += 4
        linear = list(struct.unpack_from(f"<{n_intv}Q", data, off)) if n_intv > 0 else []
        off += 8 * n_intv
        refs[names[ri]] = (bins, linear)
    return names, refs, col_seq, col_beg, col_end


def _reg2bins(beg, end):
    beg -= 1
    if beg < 1: beg = 1
    if end > 2**29 - 1: end = 2**29 - 1
    end -= 1
    bins = [0]
    for sh, lo in [(26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)]:
        for k in range(lo + (beg >> sh), lo + (end >> sh) + 1):
            bins.append(k)
    return bins


def _decompress_bgzf(raw):
    """Decompress concatenated BGZF blocks from possibly-truncated stream."""
    out = []
    pos = 0
    n = len(raw)
    while pos < n:
        m = raw.find(b"\x1f\x8b\x08\x04", pos)
        if m < 0:
            break
        pos = m
        try:
            xlen = struct.unpack_from("<H", raw, pos + 10)[0]
            bsize = struct.unpack_from("<H", raw, pos + 12 + xlen - 2)[0] + 1
            d = zlib_decompressobj()
            chunk = raw[pos + 12 + xlen: pos + bsize - 8]
            out.append(d.decompress(chunk))
            pos += bsize
        except Exception:
            pos += 1
            continue
    return b"".join(out)


def zlib_decompressobj():
    import zlib
    return zlib.decompressobj(-15)


def region_query(qtd, chrom, start, end, gene_filter=None):
    """Fetch region [start, end] (1-based inclusive) for chromosome `chrom`.
    Returns (header_fields, list_of_line_lists)."""
    names, refs, col_seq, col_beg, col_end = parse_tbi(qtd)
    if chrom not in refs:
        # try without chr prefix
        alt = chrom.replace("chr", "")
        if alt in refs:
            chrom = alt
        else:
            raise KeyError(f"chrom {chrom} not in tbi refs {names}")
    bins, linear = refs[chrom]
    url = _url(qtd)
    b = start; e = end
    want_bins = set(_reg2bins(b, e))
    chunks = []
    for binid, chs in bins:
        if binid in want_bins:
            chunks.extend(chs)
    if not chunks:
        return [], []
    # linear index min offset: values are virtual offsets (coffset << 16 | uoffset)
    min_off = 0
    if linear:
        idx = min((b - 1) >> 14, len(linear) - 1)
        min_off = linear[max(idx, 0)]
    min_coff = min_off >> 16
    # chunks are virtual offsets too; convert to compressed byte offsets
    chunks = [(cb >> 16, ce >> 16) for cb, ce in chunks if (ce >> 16) > min_coff]
    if not chunks:
        return [], []
    chunks.sort()
    merged = [list(chunks[0])]
    for cb, ce in chunks[1:]:
        if cb - merged[-1][1] < 65536:
            merged[-1][1] = max(merged[-1][1], ce)
        else:
            merged.append([cb, ce])
    total_size = _file_size(url)
    parts = []
    for cb, ce in merged:
        if total_size and cb >= total_size:
            continue
        if total_size:
            ce = min(ce, total_size - 1)
        raw = _curl_range(url, cb, ce)
        parts.append(_decompress_bgzf(raw))
    blob = b"".join(parts)
    lines = blob.split(b"\n")
    header = None
    rows = []
    trait_idx = None
    cs, cb_, ce_ = col_seq, col_beg, col_end
    for ln in lines:
        if not ln or ln.startswith(b"##"):
            continue
        f = ln.decode().split("\t")
        if header is None:
            if f[0] in ("molecular_trait_id", "gene_id"):
                header = f
                if gene_filter is not None:
                    for cand in ("molecular_trait_id", "gene_id"):
                        if cand in header:
                            trait_idx = header.index(cand)
                continue
        try:
            pos = int(f[cb_ - 1])
            pos_end = int(f[ce_ - 1]) if ce_ > 0 else pos
        except (ValueError, IndexError):
            continue
        if pos_end < start or pos > end:
            continue
        if trait_idx is not None and not f[trait_idx].startswith(gene_filter):
            continue
        rows.append(f)
    return header, rows


if __name__ == "__main__":
    import sys
    qtd, chrom, start, end = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    gene = sys.argv[5] if len(sys.argv) > 5 else None
    hdr, rows = region_query(qtd, chrom, start, end)
    print("HEADER:", hdr)
    if gene:
        # find trait column
        if hdr:
            ti = hdr.index("molecular_trait_id") if "molecular_trait_id" in hdr else hdr.index("gene_id")
            rows = [r for r in rows if r[ti].startswith(gene)]
    print("ROWS:", len(rows))
    for r in rows[:3]:
        print("\t".join(r))
