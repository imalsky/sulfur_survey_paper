import sys
try: import pymupdf as f
except Exception:
    try: import fitz as f
    except Exception: f=None
if f: t="\n".join(p.get_text() for p in f.open(sys.argv[1]))
else:
    import pypdf; t="\n".join(p.extract_text() for p in pypdf.PdfReader(sys.argv[1]).pages)
open(sys.argv[2],"w").write(t); print(len(t))
