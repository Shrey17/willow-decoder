"""Read Google's Willow surface-code recordings (Zenodo record 13273331, file google_105Q_surface_code_d3_d5_d7.zip).

Two ways to hold the data, both under data/ at the top of this repository (override with the WILLOW_DATA environment variable):
  1. data/members/<path inside the zip>   single files fetched with common/fetch_willow.py (byte-range download; small samples)
  2. data/google_105Q_surface_code_d3_d5_d7.zip   the whole 5.7 GB zip, read in place without unpacking
A member is taken from data/members/ if it is there, otherwise from the whole zip.
"""
import os, struct, zlib, functools
import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.environ.get("WILLOW_DATA", os.path.join(REPO, "data"))
ZIP = os.path.join(DATA, "google_105Q_surface_code_d3_d5_d7.zip")
MEMBERS = os.path.join(DATA, "members")
PRE = "google_105Q_surface_code_d3_d5_d7/"
RL = "correlated_matching_decoder_with_rl_optimized_prior"
RUNS = [10, 13, 30, 50, 70, 90, 110, 130, 150, 170, 190, 210, 230, 250]


def central_directory(read_at, total):
    """Parse a (possibly Zip64) central directory. read_at(offset, n) -> bytes. Returns {name: (method, csize, usize, header_offset)}."""
    tail = read_at(total - 65536, 65536)
    i = tail.rfind(b"PK\x05\x06"); assert i >= 0, "no end-of-central-directory record"
    cd_size, cd_off = struct.unpack("<II", tail[i + 12:i + 20])
    j = tail.rfind(b"PK\x06\x07")
    if j >= 0:  # Zip64 locator -> Zip64 end record
        z64 = struct.unpack("<Q", tail[j + 8:j + 16])[0]
        rec = read_at(z64, 56); assert rec[:4] == b"PK\x06\x06"
        cd_size, cd_off = struct.unpack("<QQ", rec[40:56])
    cd = read_at(cd_off, cd_size); out = {}; p = 0
    while p < len(cd) and cd[p:p + 4] == b"PK\x01\x02":
        meth, = struct.unpack("<H", cd[p + 10:p + 12])
        cs, us = struct.unpack("<II", cd[p + 20:p + 28])
        nl, el, cl = struct.unpack("<HHH", cd[p + 28:p + 34])
        off, = struct.unpack("<I", cd[p + 42:p + 46])
        name = cd[p + 46:p + 46 + nl].decode()
        ex = cd[p + 46 + nl:p + 46 + nl + el]; q = 0
        while q + 4 <= len(ex):  # Zip64 extra field holds the 64-bit sizes / offset that are 0xFFFFFFFF above
            hid, hl = struct.unpack("<HH", ex[q:q + 4]); body = ex[q + 4:q + 4 + hl]
            if hid == 1:
                vals = list(struct.unpack("<" + "Q" * (hl // 8), body[:hl // 8 * 8])); k = 0
                if us == 0xFFFFFFFF: us = vals[k]; k += 1
                if cs == 0xFFFFFFFF: cs = vals[k]; k += 1
                if off == 0xFFFFFFFF: off = vals[k]; k += 1
            q += 4 + hl
        out[name] = (meth, cs, us, off); p += 46 + nl + el + cl
    return out


def _zip_read_at(off, n):
    with open(ZIP, "rb") as f:
        f.seek(max(0, off)); return f.read(n)


@functools.lru_cache(maxsize=1)
def _cd():
    return central_directory(_zip_read_at, os.path.getsize(ZIP))


def member_bytes(read_at, entry):
    """Raw (decompressed) bytes of one member, given read_at and its central-directory entry."""
    meth, cs, us, off = entry
    h = read_at(off, 30); assert h[:4] == b"PK\x03\x04"
    nl, el = struct.unpack("<HH", h[26:30]); raw = read_at(off + 30 + nl + el, cs)
    return raw if meth == 0 else zlib.decompress(raw, -15)


def read(name):
    name = name if name.startswith(PRE) else PRE + name
    local = os.path.join(MEMBERS, name)
    if os.path.exists(local):
        with open(local, "rb") as f: return f.read()
    if os.path.exists(ZIP):
        return member_bytes(_zip_read_at, _cd()[name])
    raise FileNotFoundError(f"{name}: not in {MEMBERS} and no {ZIP}. Run common/fetch_willow.py first (see README).")


def path(patch, basis, r): return f"{patch}/{basis}/r{r:02d}/"


def bits(name, nbits):
    raw = np.frombuffer(read(name), dtype=np.uint8)
    return raw.reshape(-1, (nbits + 7) // 8)


def dets(patch, basis, r):
    d = int(patch[1]); nd = (d * d - 1) * r
    return np.unpackbits(bits(path(patch, basis, r) + "detection_events.b8", nd), axis=1, bitorder="little")[:, :nd]


def dets_packed(patch, basis, r):
    d = int(patch[1]); return bits(path(patch, basis, r) + "detection_events.b8", (d * d - 1) * r)


def obs(patch, basis, r): return np.frombuffer(read(path(patch, basis, r) + "obs_flips_actual.b8"), dtype=np.uint8) & 1


def pred(patch, basis, r, dec): return np.frombuffer(read(path(patch, basis, r) + f"decoding_results/{dec}/obs_flips_predicted.b8"), dtype=np.uint8) & 1


def dem(patch, basis, r, dec=RL):
    import stim
    return stim.DetectorErrorModel(read(path(patch, basis, r) + f"decoding_results/{dec}/error_model.dem").decode())
