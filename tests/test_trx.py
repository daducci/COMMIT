import json
import os
import sys
import tempfile
import zipfile

import nibabel as nib
import numpy as np

from commit import trk2dictionary


def test_trx_matches_tck():
    local_path = os.path.join(os.path.dirname(os.path.realpath(__file__)), "demo_data")
    tck_path = os.path.join(local_path, "demo01_fibers.tck")
    peaks_path = os.path.join(local_path, "peaks.nii.gz")
    mask_path = os.path.join(local_path, "WM.nii.gz")

    mask_img = nib.load(mask_path)
    seq = nib.streamlines.load(tck_path).streamlines
    positions = np.ascontiguousarray(seq._data, dtype="<f4")
    offsets = np.zeros(len(seq._lengths) + 1, dtype="<u4")
    offsets[1:] = np.cumsum(seq._lengths, dtype=np.uint64)

    header = {
        "VOXEL_TO_RASMM": np.asarray(mask_img.affine, dtype=np.float32).tolist(),
        "DIMENSIONS": [int(d) for d in mask_img.shape[:3]],
        "NB_VERTICES": int(positions.shape[0]),
        "NB_STREAMLINES": int(len(seq._lengths)),
    }

    with tempfile.TemporaryDirectory() as tmpdir:
        trx_path = os.path.join(tmpdir, "demo01_fibers.trx")
        with zipfile.ZipFile(trx_path, "w", compression=zipfile.ZIP_STORED) as zf:
            zf.writestr("header.json", json.dumps(header))
            zf.writestr("positions.3.float32", positions.tobytes())
            zf.writestr("offsets.uint32", offsets.tobytes())

        out_tck = os.path.join(tmpdir, "out_tck")
        out_trx = os.path.join(tmpdir, "out_trx")
        common = dict(
            filename_peaks=peaks_path,
            filename_mask=mask_path,
            fiber_shift=0.5,
            peaks_use_affine=True,
            n_threads=2,
            verbose=1,
        )
        trk2dictionary.run(filename_tractogram=tck_path, path_out=out_tck, TCK_ref_image=mask_path, **common)
        trk2dictionary.run(filename_tractogram=trx_path, path_out=out_trx, **common)

        dict_files = sorted(f for f in os.listdir(out_tck) if f.endswith(".dict"))
        assert dict_files == sorted(f for f in os.listdir(out_trx) if f.endswith(".dict"))
        for fname in dict_files:
            with open(os.path.join(out_tck, fname), "rb") as fa, open(os.path.join(out_trx, fname), "rb") as fb:
                assert fa.read() == fb.read(), f"{fname} differs between .tck and .trx"

        for nii_name in ("dictionary_tdi.nii.gz", "dictionary_mask.nii.gz"):
            a, b = nib.load(os.path.join(out_tck, nii_name)), nib.load(os.path.join(out_trx, nii_name))
            assert np.array_equal(a.affine, b.affine), f"{nii_name} affine differs"
            assert np.array_equal(np.asanyarray(a.dataobj), np.asanyarray(b.dataobj)), f"{nii_name} data differs"


if __name__ == "__main__":
    test_trx_matches_tck()
    print("TRX test passed!")
    sys.exit(0)
