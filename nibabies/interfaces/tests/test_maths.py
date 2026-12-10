import nibabel as nb
import numpy as np
import pytest

from ..maths import NormalizeROI

ANAT = np.array([[[49, 73], [23, 73]], [[77, 80], [33, 3]]], dtype='uint8')
# Probabilistic ROI: voxels brighter than 50 are likely members, the rest are not
ROI = np.where(ANAT > 50, 0.9, 0.1).astype('float32')


@pytest.mark.parametrize(
    ('threshold', 'expected'),
    [
        # ROI = {73, 73, 77, 80}, median 75: only the 73s are raised
        (0.2, [[[49, 75], [23, 75]], [[77, 80], [33, 3]]]),
        # ROI = all voxels, median 61: everything below 61 is raised
        (0.05, [[[61, 73], [61, 73]], [[77, 80], [61, 61]]]),
    ],
)
def test_normalize_roi(tmp_path, monkeypatch, threshold, expected):
    indir = tmp_path / 'inputs'
    indir.mkdir()
    in_file = indir / 'anat.nii.gz'
    mask_file = indir / 'roi.nii.gz'
    nb.Nifti1Image(ANAT, np.eye(4)).to_filename(in_file)
    nb.Nifti1Image(ROI, np.eye(4)).to_filename(mask_file)

    workdir = tmp_path / 'work'
    workdir.mkdir()
    monkeypatch.chdir(workdir)

    res = NormalizeROI(in_file=in_file, mask_file=mask_file, threshold=threshold).run()

    out_file = res.outputs.out_file
    assert out_file == str(workdir / 'anat_normed.nii.gz')
    assert sorted(p.name for p in indir.iterdir()) == ['anat.nii.gz', 'roi.nii.gz']

    out_img = nb.load(out_file)
    assert out_img.get_data_dtype() == ANAT.dtype
    assert np.array_equal(np.asanyarray(out_img.dataobj), np.array(expected, dtype='uint8'))
