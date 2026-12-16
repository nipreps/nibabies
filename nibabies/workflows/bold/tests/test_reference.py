from pathlib import Path
import os

import pytest
import numpy as np

from ..reference import _select_low_motion_frames


@pytest.fixture(scope='session')
def mcflirt_motion_files(tmp_path_factory) -> list[os.PathLike]:
    # Create a relative motion timeseries of length 15
    data_dir = tmp_path_factory.mktemp('data')
    test_abs = data_dir / 'test_abs_motion.txt'
    test_abs.touch()
    test_rel = data_dir / 'test_rel_motion.txt'
    test_ts = ([0.9] * 5) + ([0.1] * 5) + ([0.9] * 5)
    test_rel.write_text('\n'.join([f'{timepoint:.1f}' for timepoint in test_ts]) + '\n')
    return [test_abs, test_rel]


@pytest.mark.parametrize(
    'frame_count',
    'ref_frame_start',
    'dummy_scans',
    [
        (5, 0, 0),
        (5, 16, 0),
        (5, 0, 16),
        (5, 16, None),
        (5, 0, None),
        pytest.param(0, 0, 0, marks=pytest.mark.xfail),
    ],
)
def test_select_low_motion_frames(mcflirt_motion_files):
    t_mask = _select_low_motion_frames(
        mcflirt_motion_files, frame_count, ref_frame_start, dummy_scans
    )
    assert all(t_mask[5:11])
