# emacs: -*- mode: python; py-indent-offset: 4; indent-tabs-mode: nil -*-
# vi: set ft=python sts=4 ts=4 sw=4 et:
#
# Copyright The NiPreps Developers <nipreps@gmail.com>
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
# We support and encourage derived works from this project, please read
# about our expectations at
#
#     https://www.nipreps.org/community/licensing/
#
"""Test parser."""

from argparse import ArgumentError
from contextlib import nullcontext

import pytest
from packaging.version import Version

from nibabies import config, data
from nibabies.cli import version as _version
from nibabies.cli.parser import _build_parser, parse_args
from nibabies.tests.test_config import _reset_config

MIN_ARGS = ['data/', 'out/', 'participant']


@pytest.mark.parametrize(
    ('args', 'code'),
    [
        ([], 2),
        (MIN_ARGS, 2),  # bids_dir does not exist
        (MIN_ARGS + ['--fs-license-file'], 2),
        (MIN_ARGS + ['--fs-license-file', 'fslicense.txt'], 2),
    ],
)
def test_parser_errors(args, code):
    """Check behavior of the parser."""
    with pytest.raises(SystemExit) as error:
        _build_parser().parse_args(args)

    assert error.value.code == code


@pytest.mark.parametrize('args', [MIN_ARGS, MIN_ARGS + ['--fs-license-file']])
def test_parser_valid(tmp_path, args):
    """Check valid arguments."""
    datapath = tmp_path / 'data'
    datapath.mkdir(exist_ok=True)
    args[0] = str(datapath)

    if '--fs-license-file' in args:
        _fs_file = tmp_path / 'license.txt'
        _fs_file.write_text('')
        args.insert(args.index('--fs-license-file') + 1, str(_fs_file.absolute()))

    opts = _build_parser().parse_args(args)

    assert opts.bids_dir == datapath


@pytest.mark.parametrize(
    ('argval', 'gb'),
    [
        ('1G', 1),
        ('1GB', 1),
        ('1000', 1),  # Default units are MB
        ('32000', 32),  # Default units are MB
        ('4000', 4),  # Default units are MB
        ('1000M', 1),
        ('1000MB', 1),
        ('1T', 1000),
        ('1TB', 1000),
        (f'{1e6:.0f}K', 1),
        (f'{1e6:.0f}KB', 1),
        (f'{1e9:.0f}B', 1),
    ],
)
def test_memory_arg(tmp_path, argval, gb):
    """Check the correct parsing of the memory argument."""
    datapath = tmp_path / 'data'
    datapath.mkdir(exist_ok=True)
    _fs_file = tmp_path / 'license.txt'
    _fs_file.write_text('')

    args = [str(datapath)] + MIN_ARGS[1:] + ['--fs-license-file', str(_fs_file), '--mem', argval]
    opts = _build_parser().parse_args(args)

    assert opts.memory_gb == gb


@pytest.mark.parametrize(('current', 'latest'), [('1.0.0', '1.3.2'), ('1.3.2', '1.3.2')])
def test_get_parser_update(monkeypatch, capsys, current, latest):
    """Make sure the out-of-date banner is shown."""
    expectation = Version(current) < Version(latest)

    def _mock_check_latest(*args, **kwargs):
        return Version(latest)

    monkeypatch.setattr(config.environment, 'version', current)
    monkeypatch.setattr(_version, 'check_latest', _mock_check_latest)

    _build_parser()
    captured = capsys.readouterr().err

    msg = f"""\
You are using NiBabies-{current}, and a newer version of NiBabies is available: {latest}.
Please check out our documentation about how and when to upgrade:
https://fmriprep.readthedocs.io/en/latest/faq.html#upgrading"""

    assert (msg in captured) is expectation


@pytest.mark.parametrize('flagged', [(True, None), (True, 'random reason'), (False, None)])
def test_get_parser_blacklist(monkeypatch, capsys, flagged):
    """Make sure the blacklisting banner is shown."""

    def _mock_is_bl(*args, **kwargs):
        return flagged

    monkeypatch.setattr(_version, 'is_flagged', _mock_is_bl)

    _build_parser()
    captured = capsys.readouterr().err

    assert ('FLAGGED' in captured) is flagged[0]
    if flagged[0]:
        assert (flagged[1] or 'reason: unknown') in captured


def test_parse_args(tmp_path, minimal_bids):
    """Basic smoke test showing that our parse_args() function
    implements the BIDS App protocol"""
    out_dir = tmp_path / 'out'
    work_dir = tmp_path / 'work'

    parse_args(
        args=[
            str(minimal_bids),
            str(out_dir),
            'participant',  # BIDS App
            '-w',
            str(work_dir),  # Don't pollute CWD
            '--skip-bids-validation',  # Empty files make BIDS sad
        ]
    )
    assert config.execution.layout.root == str(minimal_bids)
    _reset_config()


def test_bids_filter_file(tmp_path, capsys):
    bids_path = tmp_path / 'data'
    out_path = tmp_path / 'out'
    bff = tmp_path / 'filter.json'
    args = [str(bids_path), str(out_path), 'participant', '--bids-filter-file', str(bff)]
    bids_path.mkdir()

    parser = _build_parser()

    with pytest.raises(SystemExit):
        parser.parse_args(args)

    err = capsys.readouterr().err
    assert 'Path does not exist:' in err

    bff.write_text('{"invalid json": }')

    with pytest.raises(SystemExit):
        parser.parse_args(args)

    err = capsys.readouterr().err
    assert 'JSON syntax error in:' in err
    _reset_config()


@pytest.mark.parametrize('st_ref', (None, '0', '1', '0.5', 'start', 'middle'))  # noqa: PT007
def test_slice_time_ref(tmp_path, st_ref):
    bids_path = tmp_path / 'data'
    out_path = tmp_path / 'out'
    args = [str(bids_path), str(out_path), 'participant']
    if st_ref:
        args.extend(['--slice-time-ref', st_ref])
    bids_path.mkdir()

    parser = _build_parser()

    parser.parse_args(args)
    _reset_config()


@pytest.mark.parametrize(
    ('args', 'expectation'),
    [
        ([], False),
        (['--use-syn-sdc'], 'error'),
        (['--use-syn-sdc', 'error'], 'error'),
        (['--use-syn-sdc', 'warn'], 'warn'),
        (['--use-syn-sdc', 'other'], (SystemExit, ArgumentError)),
    ],
)
def test_use_syn_sdc(tmp_path, args, expectation):
    bids_path = tmp_path / 'data'
    out_path = tmp_path / 'out'
    args = [str(bids_path), str(out_path), 'participant'] + args
    bids_path.mkdir()

    parser = _build_parser()

    cm = nullcontext()
    if isinstance(expectation, tuple):
        cm = pytest.raises(expectation)

    with cm:
        opts = parser.parse_args(args)

    if not isinstance(expectation, tuple):
        assert opts.use_syn_sdc == expectation

    _reset_config()


@pytest.mark.parametrize(
    ('args', 'force'),
    [
        ([], []),
        (['--force', 'bbr', 'syn-sdc'], ['bbr', 'syn-sdc']),
        (['--force-bbr'], []),
        (['--force-no-bbr'], []),
        (['--force-syn'], []),
    ],
)
def test_force(tmp_path, capsys, args, force):
    bids_path = tmp_path / 'data'
    out_path = tmp_path / 'out'
    bids_path.mkdir()

    opts = _build_parser().parse_args([str(bids_path), str(out_path), 'participant'] + args)
    assert opts.force == force
    if args and args[0] != '--force':
        assert 'deprecated' in capsys.readouterr().err
    _reset_config()


@pytest.mark.parametrize(
    ('args', 'match'),
    [
        (['--force', 'bbr', 'no-bbr'], 'boundary-based registration'),
        (['--force', 'fmap-jacobian', '--ignore', 'fmap-jacobian'], 'Jacobian'),
    ],
)
def test_force_conflict(tmp_path, minimal_bids, args, match):
    with pytest.raises(ValueError, match=match):
        parse_args(
            args=[
                str(minimal_bids),
                str(tmp_path / 'out'),
                'participant',
                '-w',
                str(tmp_path / 'work'),
                '--skip-bids-validation',
                *args,
            ]
        )
    _reset_config()


@pytest.mark.parametrize(
    ('value', 'expectation'),
    [
        ('0.05', 0.05),
        ('estimated', 'estimated'),
        ('other', SystemExit),
    ],
)
def test_fallback_total_readout_time(tmp_path, value, expectation):
    bids_path = tmp_path / 'data'
    out_path = tmp_path / 'out'
    bids_path.mkdir()
    args = [str(bids_path), str(out_path), 'participant', '--fallback-total-readout-time', value]

    parser = _build_parser()
    if expectation is SystemExit:
        with pytest.raises(SystemExit):
            parser.parse_args(args)
    else:
        assert parser.parse_args(args).fallback_total_readout_time == expectation
    _reset_config()


def test_derivatives(tmp_path):
    """Check the correct parsing of the derivatives argument."""
    bids_path = tmp_path / 'data'
    out_path = tmp_path / 'out'
    args = [str(bids_path), str(out_path), 'participant']
    bids_path.mkdir()

    parser = _build_parser()

    # Providing --derivatives without a path should raise an error
    temp_args = args + ['--derivatives']
    with pytest.raises((SystemExit, ArgumentError)):
        parser.parse_args(temp_args)
    _reset_config()

    # Providing --derivatives without names should automatically label them
    temp_args = args + ['--derivatives', str(bids_path / 'derivatives/smriprep')]
    opts = parser.parse_args(temp_args)
    assert opts.derivatives == {'smriprep': bids_path / 'derivatives/smriprep'}
    _reset_config()

    # Providing --derivatives with names should use them
    temp_args = args + [
        '--derivatives',
        f'anat={bids_path / "derivatives/smriprep"}',
    ]
    opts = parser.parse_args(temp_args)
    assert opts.derivatives == {'anat': bids_path / 'derivatives/smriprep'}
    _reset_config()

    # Providing multiple unlabeled derivatives with the same name should raise an error
    temp_args = args + [
        '--derivatives',
        str(bids_path / 'derivatives_01/smriprep'),
        str(bids_path / 'derivatives_02/smriprep'),
    ]
    with pytest.raises(ValueError, match='Received duplicate derivative name'):
        parser.parse_args(temp_args)

    _reset_config()


@pytest.mark.parametrize(
    ('args', 'expectation'),
    [
        ([], 'auto'),
        (['--surface-recon-method', 'auto'], 'auto'),
        (['--surface-recon-method', 'mcribs'], 'mcribs'),
        (['--surface-recon-method', 'infantfs'], 'infantfs'),
        (['--surface-recon-method', 'freesurfer'], 'freesurfer'),
        (['--surface-recon-method', 'none'], None),
        (['--surface-recon-method', 'None'], None),
        (['--surface-recon-method', 123], (TypeError,)),
    ],
)
def test_surface_recon_method(tmp_path, args, expectation):
    """Check the correct parsing of the memory argument."""
    datapath = tmp_path / 'data'
    datapath.mkdir(exist_ok=True)
    _fs_file = tmp_path / 'license.txt'
    _fs_file.write_text('')

    args = [str(datapath)] + MIN_ARGS[1:] + ['--fs-license-file', str(_fs_file)] + args

    cm = nullcontext()
    if isinstance(expectation, tuple):
        cm = pytest.raises(expectation)

    with cm:
        opts = _build_parser().parse_args(args)
        assert opts.surface_recon_method == expectation


@pytest.mark.parametrize(
    ('supp_args', 'opt', 'expected'),
    [
        (['--bold-coreg-upsample'], 'bold_coreg_upsample', True),
        (['--no-bold-coreg-upsample'], 'bold_coreg_upsample', False),
        ([], 'bold_coreg_upsample', True),
        (['--no-submm-recon'], 'hires', False),
        (['--submm-recon'], 'hires', True),
        ([], 'hires', True),
    ],
)
def test_optional_booleans(tmp_path, supp_args, opt, expected):
    out_path = str(tmp_path / 'out')
    args = [str(tmp_path), out_path, 'participant'] + supp_args
    pargs = _build_parser().parse_args(args)
    assert getattr(pargs, opt) == expected
    _reset_config()


def test_reuse_config(tmp_path):
    from niworkflows.utils.testing import generate_bids_skeleton

    # Mirror the test config input
    bids_dir = tmp_path / 'ds000005'
    generate_bids_skeleton(bids_dir, {'01': {'anat': {'suffix': 'T1w'}}})
    # Avoid requiring validator installation
    cli_args = [str(bids_dir), str(tmp_path / 'out'), 'participant', '--skip-bids-validation']

    parse_args(cli_args + ['--random-seed', '42'])
    default_config = config.get(flat=True)
    assert 'execution.output_spaces' not in default_config
    # Deferred initialization still applies the requested seed
    assert config.seeds.master == 42
    _reset_config()

    config_file = data.load('tests/config.toml')
    config_args = ['--config-file', str(config_file)]
    parse_args(cli_args + config_args)
    reused_config = config.get(flat=True)
    # Reusing the config will apply same values
    assert reused_config['execution.output_spaces'] == 'MNIInfant:cohort-1'
    # But some will still differ
    assert reused_config['execution.log_dir'] not in config_file.read_text()
    _reset_config()

    overridden_args = cli_args + config_args + ['--output-spaces', 'MNI152NLin6Asym']
    # set new output directory
    overridden_args[1] = str(tmp_path / 'out2')
    parse_args(overridden_args)
    overridden_config = config.get(flat=True)

    # Passed in argument will override
    assert overridden_config['execution.output_spaces'] == 'MNI152NLin6Asym:res-native'

    # But some values will still differ
    for v in ('execution.run_uuid', 'execution.nibabies_dir'):
        assert reused_config[v] != overridden_config[v]
    _reset_config()


@pytest.mark.parametrize(
    ('output_layout', 'expected_rel'),
    [
        ('bids', ('sourcedata', 'mcribs')),
        ('legacy', ('mcribs',)),
        ('multiverse', None),
    ],
)
def test_mcribs_dir_defaults(tmp_path, minimal_bids, output_layout, expected_rel):
    """Ensure default mcribs_dir follows output_layout when --mcribs-dir is omitted."""
    out_dir = tmp_path / 'out'
    work_dir = tmp_path / 'work'

    parse_args(
        args=[
            str(minimal_bids),
            str(out_dir),
            'participant',
            '-w',
            str(work_dir),
            '--skip-bids-validation',
            '--surface-recon-method',
            'mcribs',
            '--output-layout',
            output_layout,
        ]
    )
    if expected_rel is not None:
        expected = out_dir.joinpath(*expected_rel).absolute()
    else:
        expected = (
            config.execution.nibabies_dir
            / 'sourcedata'
            / f'mcribs-{config.execution.parameters_hash}'
        )
    assert config.execution.mcribs_dir == expected
    assert config.execution.mcribs_dir.is_dir()
    _reset_config()


@pytest.mark.parametrize('output_layout', ['bids', 'legacy', 'multiverse'])
@pytest.mark.parametrize('recon_method', ['mcribs', 'auto'])
def test_mcribs_dir_override(tmp_path, minimal_bids, output_layout, recon_method):
    """Ensure --mcribs-dir overrides defaults across output layouts and recon methods."""
    out_dir = tmp_path / 'out'
    work_dir = tmp_path / 'work'
    custom_mcribs = tmp_path / 'shared' / 'mcribs'

    parse_args(
        args=[
            str(minimal_bids),
            str(out_dir),
            'participant',
            '-w',
            str(work_dir),
            '--skip-bids-validation',
            '--surface-recon-method',
            recon_method,
            '--output-layout',
            output_layout,
            '--mcribs-dir',
            str(custom_mcribs),
        ]
    )
    assert config.execution.mcribs_dir == custom_mcribs.absolute()
    assert custom_mcribs.is_dir()
    assert not (out_dir / 'sourcedata' / 'mcribs').exists()
    assert not (out_dir / 'mcribs').exists()
    _reset_config()


def test_mcribs_dir_not_set_by_default(tmp_path, minimal_bids):
    """Do not set or create mcribs_dir in parse_args unless requested or recon is mcribs."""
    out_dir = tmp_path / 'out'
    work_dir = tmp_path / 'work'

    parse_args(
        args=[
            str(minimal_bids),
            str(out_dir),
            'participant',
            '-w',
            str(work_dir),
            '--skip-bids-validation',
        ]
    )
    assert config.execution.mcribs_dir is None
    assert not (out_dir / 'sourcedata' / 'mcribs').exists()
    _reset_config()


def test_mcribs_dir_config_file_reuse_and_override(tmp_path, minimal_bids):
    """Ensure mcribs_dir persists via --config-file and can be overridden on CLI."""
    out_dir = tmp_path / 'out'
    work_dir = tmp_path / 'work'
    saved_mcribs = tmp_path / 'saved_mcribs'
    override_mcribs = tmp_path / 'override_mcribs'
    cfg_file = tmp_path / 'config.toml'

    base_args = [
        str(minimal_bids),
        str(out_dir),
        'participant',
        '-w',
        str(work_dir),
        '--skip-bids-validation',
        '--surface-recon-method',
        'mcribs',
    ]

    parse_args(base_args + ['--mcribs-dir', str(saved_mcribs)])
    config.to_filename(cfg_file)
    _reset_config()

    parse_args(base_args + ['--config-file', str(cfg_file)])
    assert config.execution.mcribs_dir == saved_mcribs.absolute()
    _reset_config()

    parse_args(base_args + ['--config-file', str(cfg_file), '--mcribs-dir', str(override_mcribs)])
    assert config.execution.mcribs_dir == override_mcribs.absolute()
    assert override_mcribs.is_dir()
    _reset_config()


def test_mcribs_dir_workflow_log_and_fit_handoff(tmp_path, minimal_bids, monkeypatch):
    """Ensure workflow build logs mcribs_dir and hands custom path into MCRIBReconAll."""
    from unittest.mock import MagicMock

    from nibabies.cli.workflow import build_workflow
    from nibabies.workflows.anatomical.surfaces import init_mcribs_surface_recon_wf

    custom_mcribs = tmp_path / 'precomputed_mcribs'
    custom_mcribs.mkdir()

    wf = init_mcribs_surface_recon_wf(
        omp_nthreads=1,
        use_aseg=True,
        precomputed={},
        mcribs_dir=str(custom_mcribs),
    )
    assert wf.get_node('mcribs_recon').inputs.outdir == str(custom_mcribs)

    # Verify build_workflow logs Pre-run M-CRIB-S output directory
    out_dir = tmp_path / 'out'
    out_dir.mkdir()
    cfg_file = tmp_path / 'wf_config.toml'
    config.execution.bids_dir = minimal_bids
    config.execution.output_dir = out_dir
    config.execution.nibabies_dir = out_dir
    config.execution.work_dir = tmp_path / 'work'
    config.execution.unique_labels = [('01', None)]
    config.execution.mcribs_dir = custom_mcribs
    config.to_filename(cfg_file)
    _reset_config()

    logged = []
    fake_wf = MagicMock()
    fake_wf._get_all_nodes.return_value = []
    monkeypatch.setattr('nibabies.workflows.base.init_nibabies_wf', lambda labels: fake_wf)
    monkeypatch.setattr('nibabies.utils.misc.check_deps', lambda wf: [])
    monkeypatch.setattr('niworkflows.utils.misc.check_valid_fs_license', lambda: True)
    monkeypatch.setattr(
        config.loggers.workflow,
        'log',
        lambda level, msg, *args: logged.append(msg % args if args else msg),
    )

    retval = build_workflow(cfg_file)
    assert retval['return_code'] == 0
    assert any(f'Pre-run M-CRIB-S output directory: {custom_mcribs}' in m for m in logged)
    _reset_config()


@pytest.mark.parametrize(
    ('output_layout', 'custom', 'expected_suffix'),
    [
        ('bids', False, ('out', 'sourcedata', 'mcribs')),
        ('legacy', False, ('out', 'mcribs')),
        ('multiverse', False, ('out', 'sourcedata', 'mcribs-deadbeef')),
        ('bids', True, ('custom_mcribs',)),
    ],
)
def test_auto_recon_mcribs_dir_resolution(
    tmp_path, minimal_bids, monkeypatch, output_layout, custom, expected_suffix
):
    """Ensure auto surface recon resolving to mcribs preserves --mcribs-dir or sets defaults."""
    from niworkflows.utils.spaces import SpatialReferences

    from nibabies.workflows.base import init_single_subject_wf

    out_dir = tmp_path / 'out'
    out_dir.mkdir()
    t2w_file = minimal_bids / 'sub-01' / 'anat' / 'sub-01_T2w.nii.gz'
    t2w_file.parent.mkdir(parents=True, exist_ok=True)
    t2w_file.touch()
    aseg_file = tmp_path / 'sub-01_space-T2w_desc-aseg_dseg.nii.gz'
    aseg_file.touch()
    deriv_dir = tmp_path / 'derivs'
    deriv_dir.mkdir()

    class _StopAfterResolve(RuntimeError):
        pass

    config.execution.bids_dir = minimal_bids
    config.execution.output_dir = out_dir
    config.execution.nibabies_dir = out_dir
    config.execution.output_layout = output_layout
    config.execution.parameters_hash = 'deadbeef'
    config.execution.derivatives = {'anat': deriv_dir}
    config.workflow.anat_only = True
    config.workflow.ignore = []
    config.workflow.surface_recon_method = 'auto'
    if custom:
        custom_dir = tmp_path / 'custom_mcribs'
        custom_dir.mkdir()
        config.execution.mcribs_dir = custom_dir
    else:
        config.execution.mcribs_dir = None

    monkeypatch.setattr(
        'niworkflows.utils.bids.collect_data',
        lambda *args, **kwargs: ({'t1w': [], 't2w': [str(t2w_file)], 'bold': [], 'roi': []}, {}),
    )
    monkeypatch.setattr(
        'nibabies.utils.derivatives.collect_anat_derivatives',
        lambda *args, **kwargs: {'images': {'t2w_aseg': str(aseg_file)}},
    )
    monkeypatch.setattr(
        'niworkflows.interfaces.bids.BIDSDataGrabber',
        lambda **kwargs: (_ for _ in ()).throw(_StopAfterResolve()),
    )

    try:
        with pytest.raises(_StopAfterResolve):
            init_single_subject_wf(
                subject_id='01',
                age=1,
                session_id=None,
                spaces=SpatialReferences(),
            )

        expected = tmp_path.joinpath(*expected_suffix)
        assert config.execution.mcribs_dir == expected
        assert config.execution.mcribs_dir.is_dir()
    finally:
        _reset_config()
