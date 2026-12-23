"""Keep WASP-96b's rate files: hard-link each segment file as it appears (the run deletes its own name after reading it)."""
import os, sys, time
A = os.path.dirname(os.path.abspath(__file__)); t = time.time()
want = [(a, k) for a in ("one", "two") for k in range(3)]
while want and time.time() - t < 3000:
    for a, k in list(want):
        d = f"{A}/WASP-96b/keep_{a}"; os.makedirs(d, exist_ok=True)
        try:
            os.link(f"{A}/WASP-96b/{a}/seg{k}.fits", f"{d}/seg{k}.fits"); want.remove((a, k)); print("kept", a, k, flush=True)
        except FileNotFoundError:
            pass
    time.sleep(0.02)
print("CATCH_DONE", want, flush=True)
