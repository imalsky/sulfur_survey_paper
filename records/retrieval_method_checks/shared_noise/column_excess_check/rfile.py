"""Range-request file object for h5py, with a block cache; counts bytes."""
import io, urllib.request, urllib.parse
class RF(io.RawIOBase):
    def __init__(s, url, block=1 << 16):
        s.u = url; s.pos = 0; s.b = block; s.c = {}; s.tot = 0
        r = urllib.request.urlopen(urllib.request.Request(url, headers={"Range": "bytes=0-0"}), timeout=60)
        s.final = r.geturl(); s.size = int(r.headers["Content-Range"].split("/")[1])
    def readable(s): return True
    def seekable(s): return True
    def seek(s, o, w=0): s.pos = o if w == 0 else s.pos + o if w == 1 else s.size + o; return s.pos
    def tell(s): return s.pos
    def get(s, a, b):
        for k in range(4):
            try:
                r = urllib.request.urlopen(urllib.request.Request(s.final, headers={"Range": f"bytes={a}-{b-1}"}), timeout=120).read(); s.tot += len(r); return r
            except Exception as e:
                print("retry", e, flush=True)
                rr = urllib.request.urlopen(urllib.request.Request(s.u, headers={"Range": "bytes=0-0"}), timeout=60); s.final = rr.geturl()
        raise IOError("range read failed")
    def readinto(s, buf):
        n = min(len(buf), s.size - s.pos)
        if n > 4 * s.b: d = s.get(s.pos, s.pos + n)
        else:
            d = b""
            for k in range(s.pos // s.b, (s.pos + n - 1) // s.b + 1):
                if k not in s.c: s.c[k] = s.get(k * s.b, min((k + 1) * s.b, s.size))
                d += s.c[k]
            o = s.pos - s.pos // s.b * s.b; d = d[o:o + n]
        buf[:n] = d; s.pos += n; return n
def url(sp, iso, name): return "https://keeper.mpdl.mpg.de/d/ccf25082fda448c8a0d0/files/?p=" + f"/opacities/lines/line_by_line/{sp}/{iso}/{name}" + "&dl=1"
