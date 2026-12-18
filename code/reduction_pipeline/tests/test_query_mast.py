"""The download check keeps a file whose size differs from MAST's only when the file is structurally whole."""
import contextlib

import numpy as np
import query_mast
from astropy.io import fits


def _uncal_like(path):
    """Write a small file with the layout of a JWST uncal file (no checksums, ASDF extension last)."""
    asdf = fits.BinTableHDU.from_columns([fits.Column(name="ASDF_METADATA", format="10B", array=np.zeros((1, 10)))],
                                         name="ASDF")
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(np.arange(4096, dtype=np.uint16), name="SCI"), asdf]).writeto(path)


def test_a_whole_uncal_file_is_accepted_and_a_cut_or_padded_one_refused(tmp_path):
    good = tmp_path / "good_uncal.fits"
    _uncal_like(good)
    assert query_mast.fits_complete(str(good))  # uncal files carry no CHECKSUM: the old check refused every one
    raw = good.read_bytes()
    short = tmp_path / "short_uncal.fits"
    short.write_bytes(raw[:-query_mast.FITS_BLOCK_BYTES])
    padded = tmp_path / "padded_uncal.fits"
    padded.write_bytes(raw + bytes(query_mast.FITS_BLOCK_BYTES))
    noasdf = tmp_path / "noasdf_uncal.fits"
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(np.arange(4096, dtype=np.uint16))]).writeto(noasdf)
    for bad in (short, padded, noasdf):
        with contextlib.suppress(OSError):  # a file cut inside an HDU fails to open, which also refuses it
            assert not query_mast.fits_complete(str(bad))
