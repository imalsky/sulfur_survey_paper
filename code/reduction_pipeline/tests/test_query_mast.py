"""The download check keeps a file whose size differs from MAST's only when the file is structurally whole."""

import contextlib

import numpy as np
import pytest
import query_mast
from astropy.io import fits


def _uncal_like(path):
    """Write a small file with the layout of a JWST uncal file (no checksums, ASDF extension last)."""
    asdf = fits.BinTableHDU.from_columns(
        [fits.Column(name="ASDF_METADATA", format="10B", array=np.zeros((1, 10)))], name="ASDF"
    )
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(np.arange(4096, dtype=np.uint16), name="SCI"), asdf]).writeto(path)


def test_a_whole_uncal_file_is_accepted_and_a_cut_or_padded_one_refused(tmp_path):
    good = tmp_path / "good_uncal.fits"
    _uncal_like(good)
    assert query_mast.fits_complete(str(good))  # uncal files carry no CHECKSUM, so the structure decides
    raw = good.read_bytes()
    short = tmp_path / "short_uncal.fits"
    short.write_bytes(raw[: -query_mast.FITS_BLOCK_BYTES])
    padded = tmp_path / "padded_uncal.fits"
    padded.write_bytes(raw + bytes(query_mast.FITS_BLOCK_BYTES))
    noasdf = tmp_path / "noasdf_uncal.fits"
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(np.arange(4096, dtype=np.uint16))]).writeto(noasdf)
    for bad in (short, padded, noasdf):
        with contextlib.suppress(OSError):  # a file cut inside an HDU fails to open, which also refuses it
            assert not query_mast.fits_complete(str(bad))


def test_the_segments_asked_for_are_kept_by_their_number():
    names = [f"jw03231001001_04102_00001-seg{k:03d}_nrs1_uncal.fits" for k in (1, 4, 14)]
    assert [n for n in names if query_mast.in_segments(n, [4])] == names[1:2]
    assert all(query_mast.in_segments(n, []) for n in names)


def test_an_action_other_than_list_or_download_is_refused(monkeypatch):
    monkeypatch.setattr(query_mast.sys, "argv", ["query_mast.py", "1366", "3", "out", "donwload", "nrs1"])
    with pytest.raises(SystemExit, match="donwload"):
        query_mast.main()


def test_files_that_lack_a_segment_of_an_exposure_are_refused(tmp_path):
    def uncal(exposure, segment, total=2):
        path = tmp_path / f"jw01366003001_{exposure}_00001-seg{segment:03d}_nrs1_uncal.fits"
        fits.PrimaryHDU(header=fits.Header({"EXSEGTOT": total})).writeto(path, overwrite=True)
        return path

    query_mast.check_whole_exposures([uncal("04102", 1), uncal("04102", 2)])
    query_mast.check_whole_exposures([uncal(e, 1, 1) for e in ("04102", "05102", "06102")])  # one segment each
    for wrong in ([uncal("04102", 1)], [uncal("04102", 1), uncal("04102", 2), uncal("04103", 1)]):
        with pytest.raises(SystemExit, match="nrs1"):
            query_mast.check_whole_exposures(wrong)
