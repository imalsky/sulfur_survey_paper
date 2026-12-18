"""The download check keeps a file whose size differs from MAST's only when its FITS checksums verify."""
import numpy as np
import query_mast
from astropy.io import fits


def test_checksums_accept_an_intact_file_and_refuse_a_changed_or_unsummed_one(tmp_path):
    good = tmp_path / "good_uncal.fits"
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(np.arange(4096, dtype=np.uint16))]).writeto(good, checksum=True)
    assert query_mast.checksums_verify(str(good))
    bad = tmp_path / "bad_uncal.fits"
    raw = bytearray(good.read_bytes())
    raw[-100] ^= 0xFF  # one flipped byte in the data block
    bad.write_bytes(bytes(raw))
    assert not query_mast.checksums_verify(str(bad))
    plain = tmp_path / "plain_uncal.fits"
    fits.HDUList([fits.PrimaryHDU(np.zeros(10))]).writeto(plain)
    assert not query_mast.checksums_verify(str(plain))
