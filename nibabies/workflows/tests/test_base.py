from contextlib import nullcontext
from copy import deepcopy
from pathlib import Path
from unittest.mock import patch

import bids
import nibabel as nb
import numpy as np
import pandas as pd
import pytest
from nipype.pipeline.engine.utils import generate_expanded_graph
from niworkflows.utils.testing import generate_bids_skeleton
from sdcflows.fieldmaps import clear_registry
from sdcflows.utils.wrangler import find_estimators

from ... import config
from ...utils.testing import write_derivatives
from ..base import get_estimator, init_nibabies_wf, map_fieldmap_estimation
from ..tests import mock_config

BASE_LAYOUT = {
    '01': {
        'anat': [
            {'run': 1, 'suffix': 'T1w'},
            {'run': 2, 'suffix': 'T1w'},
            {'suffix': 'T2w'},
        ],
        'func': [
            *(
                {
                    'task': 'rest',
                    'run': i,
                    'suffix': suffix,
                    'metadata': {
                        'RepetitionTime': 2.0,
                        'PhaseEncodingDirection': 'j',
                        'TotalReadoutTime': 0.6,
                        'EchoTime': 0.03,
                        'SliceTiming': [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8],
                    },
                }
                for suffix in ('bold', 'sbref')
                for i in range(1, 3)
            ),
            *(
                {
                    'task': 'nback',
                    'echo': i,
                    'suffix': 'bold',
                    'metadata': {
                        'RepetitionTime': 2.0,
                        'PhaseEncodingDirection': 'j',
                        'TotalReadoutTime': 0.6,
                        'EchoTime': 0.015 * i,
                        'SliceTiming': [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8],
                    },
                }
                for i in range(1, 4)
            ),
        ],
        'fmap': [
            {'suffix': 'phasediff', 'metadata': {'EchoTime1': 0.005, 'EchoTime2': 0.007}},
            {'suffix': 'magnitude1', 'metadata': {'EchoTime': 0.005}},
            {
                'suffix': 'epi',
                'dir': 'PA',
                'metadata': {'PhaseEncodingDirection': 'j', 'TotalReadoutTime': 0.6},
            },
            {
                'suffix': 'epi',
                'dir': 'AP',
                'metadata': {'PhaseEncodingDirection': 'j-', 'TotalReadoutTime': 0.6},
            },
        ],
    },
}


T1W_ONLY = BASE_LAYOUT.copy()
T1W_ONLY['01']['anat'] = [{'suffix': 'T1w'}]

T2W_ONLY = T1W_ONLY.copy()
T2W_ONLY['01']['anat'] = [{'suffix': 'T2w'}]


@pytest.fixture(scope='module', autouse=True)
def _quiet_logger():
    import logging

    logger = logging.getLogger('nipype.workflow')
    old_level = logger.getEffectiveLevel()
    logger.setLevel(logging.ERROR)
    yield
    logger.setLevel(old_level)


@pytest.fixture(autouse=True)
def _reset_sdcflows_registry():
    yield
    clear_registry()


@pytest.fixture(scope='module', params=[BASE_LAYOUT, T1W_ONLY, T2W_ONLY])
def bids_root(tmp_path_factory, request):
    """
    Create a BIDS skeleton for various input types:
    - Full inputs (T1w + T2w)
    - T1w only
    - T2w only
    """
    base = tmp_path_factory.mktemp('base')
    bids_dir = base / 'bids'
    generate_bids_skeleton(bids_dir, request.param)

    # Ensure age information is available
    df = pd.DataFrame({'participant_id': ['sub-01'], 'age_months': ['1']})
    df.to_csv(str(bids_dir / 'participants.tsv'), sep='\t', index=False)

    img = nb.Nifti1Image(np.zeros((10, 10, 10, 10)), np.eye(4))

    for bold_path in bids_dir.glob('sub-01/*/*.nii.gz'):
        img.to_filename(bold_path)

    return bids_dir


def _make_params(
    bold2anat_init: str = 'auto',
    dummy_scans: int | None = None,
    me_output_echos: bool = False,
    medial_surface_nan: bool = False,
    project_goodvoxels: bool = False,
    cifti_output: bool | str = False,
    run_msmsulc: bool = True,
    skull_strip_anat: str = 'auto',
    use_syn_sdc: str | bool = False,
    surface_recon_method: str | None = 'auto',
    ignore: list[str] | None = None,
    force: list[str] | None = None,
    bids_filters: dict | None = None,
    norm_csf: bool = False,
    multi_step_reg: bool = True,
    hmc_bold_frame: int | str = 16,
    output_spaces: str | None = None,
    bold_coreg_level: str = 'run',
):
    if ignore is None:
        ignore = []
    if force is None:
        force = []
    if bids_filters is None:
        bids_filters = {}
    return (
        bold2anat_init,
        dummy_scans,
        me_output_echos,
        medial_surface_nan,
        project_goodvoxels,
        cifti_output,
        run_msmsulc,
        skull_strip_anat,
        use_syn_sdc,
        surface_recon_method,
        ignore,
        force,
        bids_filters,
        norm_csf,
        multi_step_reg,
        hmc_bold_frame,
        output_spaces,
        bold_coreg_level,
    )


def _patch_output_spaces(output_spaces: str | None):
    if output_spaces is None:
        return nullcontext()
    return patch.object(config.execution, 'output_spaces', output_spaces)


@pytest.mark.parametrize('level', ['minimal', 'resampling', 'full'])
@pytest.mark.parametrize('anat_only', [False, True])
@pytest.mark.parametrize(
    (
        'bold2anat_init',
        'dummy_scans',
        'me_output_echos',
        'medial_surface_nan',
        'project_goodvoxels',
        'cifti_output',
        'run_msmsulc',
        'skull_strip_anat',
        'use_syn_sdc',
        'surface_recon_method',
        'ignore',
        'force',
        'bids_filters',
        'norm_csf',
        'multi_step_reg',
        'hmc_bold_frame',
        'output_spaces',
        'bold_coreg_level',
    ),
    [
        _make_params(),
        _make_params(bold2anat_init='t1w'),
        _make_params(bold2anat_init='t2w'),
        _make_params(bold2anat_init='header'),
        _make_params(force=['bbr']),
        _make_params(force=['no-bbr']),
        _make_params(bold2anat_init='header', force=['bbr']),
        # Currently disabled
        # _make_params(bold2anat_init="header", force=['no-bbr']),
        _make_params(dummy_scans=2),
        _make_params(me_output_echos=True),
        _make_params(medial_surface_nan=True),
        _make_params(cifti_output='91k'),
        _make_params(cifti_output='91k', project_goodvoxels=True),
        _make_params(cifti_output='91k', run_msmsulc=False),
        _make_params(skull_strip_anat='force'),
        _make_params(skull_strip_anat='skip'),
        # _make_params(use_syn_sdc='warn', ignore=['fieldmaps'], force=['syn-sdc']),
        _make_params(surface_recon_method=None),
        _make_params(surface_recon_method=None, force=['bbr']),
        _make_params(surface_recon_method=None, force=['no-bbr']),
        _make_params(surface_recon_method=None, output_spaces='T1w'),
        _make_params(surface_recon_method='auto'),
        # _make_params(surface_recon_method='mcribs'),  # Requires precomputed segmentation
        _make_params(surface_recon_method='infantfs'),
        _make_params(surface_recon_method='freesurfer'),
        _make_params(surface_recon_method='freesurfer', output_spaces='fsaverage'),
        # Currently unsupported:
        # _make_params(freesurfer=False, bold2anat_init="header"),
        # _make_params(freesurfer=False, bold2anat_init="header", force=['bbr']),
        # _make_params(freesurfer=False, bold2anat_init="header", force=['no-bbr']),
        # Regression test for gh-3154:
        _make_params(bids_filters={'sbref': {'suffix': 'sbref'}}),
        _make_params(norm_csf=True),
        _make_params(multi_step_reg=False),
        _make_params(hmc_bold_frame='auto'),
        _make_params(bold_coreg_level='session'),
    ],
)
def test_init_nibabies_wf(
    monkeypatch,
    bids_root: Path,
    tmp_path: Path,
    level: str,
    anat_only: bool,
    bold2anat_init: str,
    dummy_scans: int | None,
    me_output_echos: bool,
    medial_surface_nan: bool,
    project_goodvoxels: bool,
    cifti_output: bool | str,
    run_msmsulc: bool,
    skull_strip_anat: str,
    use_syn_sdc: str | bool,
    surface_recon_method: str | None,
    ignore: list[str],
    force: list[str],
    bids_filters: dict,
    norm_csf: bool,
    multi_step_reg: bool,
    hmc_bold_frame: int | str,
    output_spaces: str | None,
    bold_coreg_level: str,
):
    monkeypatch.setenv('SUBJECTS_DIR', '/opt/freesurfer/subjects')
    with mock_config(bids_dir=bids_root):
        monkeypatch.setattr(config.workflow, 'level', level)
        monkeypatch.setattr(config.workflow, 'anat_only', anat_only)
        config.workflow.bold2anat_init = bold2anat_init
        config.workflow.dummy_scans = dummy_scans
        config.execution.me_output_echos = me_output_echos
        config.workflow.medial_surface_nan = medial_surface_nan
        config.workflow.project_goodvoxels = project_goodvoxels
        config.workflow.norm_csf = norm_csf
        config.workflow.multi_step_reg = multi_step_reg
        config.workflow.bold_coreg_level = bold_coreg_level
        # config.workflow.run_msmsulc = run_msmsulc
        config.workflow.skull_strip_anat = skull_strip_anat
        config.workflow.cifti_output = cifti_output
        config.workflow.surface_recon_method = surface_recon_method
        config.workflow.ignore = ignore
        config.workflow.force = force
        config.workflow.hmc_bold_frame = hmc_bold_frame
        before = config.get(flat=True)
        with (
            _patch_output_spaces(output_spaces),
            patch.dict('nibabies.config.execution.bids_filters', bids_filters),
        ):
            wf = init_nibabies_wf(
                [
                    ('01', None),
                ]
            )
        assert config.get(flat=True) == before

    generate_expanded_graph(wf._create_flat_graph())


def test_init_nibabies_wf_sanitize_fmaps(monkeypatch, tmp_path):
    monkeypatch.setenv('SUBJECTS_DIR', '/opt/freesurfer/subjects')
    bids_dir = tmp_path / 'bids'

    spec = deepcopy(BASE_LAYOUT)
    spec['01']['func'][0]['metadata']['B0FieldSource'] = 'epi<<run1>>'
    spec['01']['fmap'][2]['metadata']['B0FieldIdentifier'] = 'epi<<run1>>'
    spec['01']['fmap'][3]['metadata']['B0FieldIdentifier'] = 'epi<<run1>>'
    del spec['01']['func'][4:]

    generate_bids_skeleton(bids_dir, spec)
    df = pd.DataFrame({'participant_id': ['sub-01'], 'age_months': ['1']})
    df.to_csv(str(bids_dir / 'participants.tsv'), sep='\t', index=False)
    img = nb.Nifti1Image(np.zeros((10, 10, 10, 10)), np.eye(4))
    for img_path in bids_dir.glob('sub-01/*/*.nii.gz'):
        img.to_filename(img_path)

    with mock_config(bids_dir=bids_dir):
        config.workflow.bold_coreg_level = 'run'
        wf = init_nibabies_wf([('01', None)])
    generate_expanded_graph(wf._create_flat_graph())


def test_init_nibabies_wf_sanitize_plus(monkeypatch, tmp_path):
    monkeypatch.setenv('SUBJECTS_DIR', '/opt/freesurfer/subjects')
    bids_dir = tmp_path / 'bids'

    spec = deepcopy(BASE_LAYOUT)
    spec['01']['func'][0]['acquisition'] = 'mb4+pf68th'
    spec['01']['anat'][0]['acquisition'] = 'memprage+rms'
    spec['01']['fmap'][2]['acquisition'] = 'sbref+pf68th'
    spec['01']['fmap'][3]['acquisition'] = 'sbref+pf68th'
    del spec['01']['func'][4:]

    generate_bids_skeleton(bids_dir, spec)
    df = pd.DataFrame({'participant_id': ['sub-01'], 'age_months': ['1']})
    df.to_csv(str(bids_dir / 'participants.tsv'), sep='\t', index=False)
    img = nb.Nifti1Image(np.zeros((10, 10, 10, 10)), np.eye(4))
    for img_path in bids_dir.glob('sub-01/*/*.nii.gz'):
        img.to_filename(img_path)

    with mock_config(bids_dir=bids_dir):
        config.workflow.bold_coreg_level = 'run'
        wf = init_nibabies_wf([('01', None)])
    generate_expanded_graph(wf._create_flat_graph())


def test_init_nibabies_wf_monomodal_pepolar(monkeypatch, tmp_path):
    monkeypatch.setenv('SUBJECTS_DIR', '/opt/freesurfer/subjects')
    bids_dir = tmp_path / 'bids'

    spec = deepcopy(BASE_LAYOUT)
    spec['01']['func'][0]['metadata']['B0FieldSource'] = 'pepolar'
    spec['01']['fmap'] = [
        {
            'suffix': 'epi',
            'dir': pe_dir,
            'metadata': {
                'PhaseEncodingDirection': pe,
                'TotalReadoutTime': 0.6,
                'B0FieldIdentifier': 'pepolar',
            },
        }
        for pe_dir, pe in (('PA', 'j'), ('AP', 'j-'), ('LR', 'i'), ('RL', 'i-'))
    ]
    del spec['01']['func'][4:]

    generate_bids_skeleton(bids_dir, spec)
    df = pd.DataFrame({'participant_id': ['sub-01'], 'age_months': ['1']})
    df.to_csv(str(bids_dir / 'participants.tsv'), sep='\t', index=False)
    img = nb.Nifti1Image(np.zeros((10, 10, 10, 10)), np.eye(4))
    for img_path in bids_dir.glob('sub-01/*/*.nii.gz'):
        img.to_filename(img_path)

    with mock_config(bids_dir=bids_dir):
        config.workflow.bold_coreg_level = 'run'
        wf = init_nibabies_wf([('01', None)])

    (fmap_inputs,) = [
        wf.get_node(n) for n in wf.list_node_names() if n.endswith('fmap_preproc_wf.in_pepolar')
    ]
    assert len(fmap_inputs.inputs.in_data) == 4


@pytest.mark.parametrize(
    ('fmap', 'option', 'jacobian'),
    [
        ('pepolar', None, True),
        ('pepolar', 'ignore', False),
        ('phasediff', None, False),
        ('phasediff', 'force', True),
    ],
)
def test_init_nibabies_wf_fmap_jacobian(monkeypatch, tmp_path, fmap, option, jacobian):
    from nibabies.interfaces.resampling import ResampleSeries

    monkeypatch.setenv('SUBJECTS_DIR', '/opt/freesurfer/subjects')
    bids_dir = tmp_path / 'bids'

    spec = deepcopy(BASE_LAYOUT)
    del spec['01']['func'][1:]
    spec['01']['func'][0]['metadata']['B0FieldSource'] = fmap
    spec['01']['fmap'] = [
        f for f in spec['01']['fmap'] if (f['suffix'] == 'epi') is (fmap == 'pepolar')
    ]
    for f in spec['01']['fmap']:
        f['metadata']['B0FieldIdentifier'] = fmap

    generate_bids_skeleton(bids_dir, spec)
    df = pd.DataFrame({'participant_id': ['sub-01'], 'age_months': ['1']})
    df.to_csv(str(bids_dir / 'participants.tsv'), sep='\t', index=False)
    img = nb.Nifti1Image(np.zeros((10, 10, 10, 10)), np.eye(4))
    for img_path in bids_dir.glob('sub-01/*/*.nii.gz'):
        img.to_filename(img_path)

    with mock_config(bids_dir=bids_dir):
        config.workflow.bold_coreg_level = 'run'
        monkeypatch.setattr(config.workflow, 'force', ['fmap-jacobian'] * (option == 'force'))
        monkeypatch.setattr(config.workflow, 'ignore', ['fmap-jacobian'] * (option == 'ignore'))
        wf = init_nibabies_wf([('01', None)])

    graph = wf._create_flat_graph()
    resampler_inputs = [
        {dest for _, _, data in graph.in_edges(node, data=True) for _, dest in data['connect']}
        for node in graph.nodes
        if isinstance(node.interface, ResampleSeries)
    ]
    corrected = [inputs for inputs in resampler_inputs if 'fieldmap' in inputs]
    assert corrected
    assert all(('fieldmap_gradient' in inputs) is jacobian for inputs in corrected)


@pytest.mark.parametrize('fallback', [None, 0.05, 'estimated'])
def test_init_nibabies_wf_fallback_trt(monkeypatch, tmp_path, fallback):
    from nibabies.interfaces.resampling import DistortionParameters

    monkeypatch.setenv('SUBJECTS_DIR', '/opt/freesurfer/subjects')
    bids_dir = tmp_path / 'bids'

    spec = deepcopy(BASE_LAYOUT)
    del spec['01']['func'][1:]
    spec['01']['func'][0]['metadata']['B0FieldSource'] = 'pepolar'
    spec['01']['fmap'] = [f for f in spec['01']['fmap'] if f['suffix'] == 'epi']
    for f in spec['01']['fmap']:
        f['metadata']['B0FieldIdentifier'] = 'pepolar'

    generate_bids_skeleton(bids_dir, spec)
    df = pd.DataFrame({'participant_id': ['sub-01'], 'age_months': ['1']})
    df.to_csv(str(bids_dir / 'participants.tsv'), sep='\t', index=False)
    img = nb.Nifti1Image(np.zeros((10, 10, 10, 10)), np.eye(4))
    for img_path in bids_dir.glob('sub-01/*/*.nii.gz'):
        img.to_filename(img_path)

    with mock_config(bids_dir=bids_dir):
        config.workflow.bold_coreg_level = 'run'
        monkeypatch.setattr(config.workflow, 'fallback_total_readout_time', fallback)
        wf = init_nibabies_wf([('01', None)])

    params = [
        node
        for node in (wf.get_node(n) for n in wf.list_node_names())
        if isinstance(node.interface, DistortionParameters)
    ]
    assert params
    assert all(node.inputs.fallback == fallback for node in params)


@pytest.mark.parametrize('precomputed', [False, True])
def test_init_nibabies_wf_precomputed_fmap(monkeypatch, tmp_path, precomputed):
    monkeypatch.setenv('SUBJECTS_DIR', '/opt/freesurfer/subjects')
    bids_dir = tmp_path / 'bids'

    spec = deepcopy(BASE_LAYOUT)
    del spec['01']['func'][1:]
    spec['01']['func'][0]['metadata']['B0FieldSource'] = 'pepolar'
    spec['01']['fmap'] = [f for f in spec['01']['fmap'] if f['suffix'] == 'epi']
    for f in spec['01']['fmap']:
        f['metadata']['B0FieldIdentifier'] = 'pepolar'

    generate_bids_skeleton(bids_dir, spec)
    df = pd.DataFrame({'participant_id': ['sub-01'], 'age_months': ['1']})
    df.to_csv(str(bids_dir / 'participants.tsv'), sep='\t', index=False)
    img = nb.Nifti1Image(np.zeros((10, 10, 10, 10)), np.eye(4))
    for img_path in bids_dir.glob('sub-01/*/*.nii.gz'):
        img.to_filename(img_path)

    derivatives = {}
    if precomputed:
        derivatives['nibabies'] = write_derivatives(
            tmp_path / 'deriv',
            ['fieldmap', 'coeffs', 'magnitude', 'run2fmap'],
            run=1,
            fmapid='pepolar',
        )

    with mock_config(bids_dir=bids_dir):
        config.workflow.bold_coreg_level = 'run'
        monkeypatch.setattr(config.execution, 'derivatives', derivatives)
        wf = init_nibabies_wf([('01', None)])

    names = wf.list_node_names()
    assert any('fmap_preproc_wf' in name for name in names) is not precomputed
    (sdc_method,) = [wf.get_node(n) for n in names if n.endswith('.sdc_method_merge')]
    if precomputed:
        assert sdc_method.inputs.in1 == ['precomputed']
    # The run selects its fieldmap from the merged precomputed and estimated fieldmaps
    (fmap_select,) = [wf.get_node(n) for n in names if '.fmap_select_' in n]
    assert fmap_select.inputs.key == 'pepolar'


def _medic_spec():
    """Multi-echo complex BOLD with MEDIC estimation inputs and an SBRef."""
    metadata = {
        'RepetitionTime': 2.0,
        'PhaseEncodingDirection': 'j',
        'TotalReadoutTime': 0.6,
    }
    spec = deepcopy(BASE_LAYOUT)
    spec['01']['func'] = [
        *(
            {
                'task': 'rest',
                'run': 1,
                'echo': echo,
                'part': part,
                'suffix': 'bold',
                'metadata': {
                    **metadata,
                    'EchoTime': 0.015 * echo,
                    # Every mag and phase echo is an input to the estimation;
                    # only the magnitude echoes are corrected by it.
                    'B0FieldIdentifier': 'medicrun1',
                    **({'B0FieldSource': 'medicrun1'} if part == 'mag' else {}),
                },
            }
            for echo in (1, 2)
            for part in ('mag', 'phase')
        ),
        {'task': 'rest', 'run': 1, 'suffix': 'sbref', 'metadata': {**metadata, 'EchoTime': 0.03}},
    ]
    del spec['01']['fmap']
    return spec


def _medic_bids(tmp_path):
    bids_dir = tmp_path / 'bids'
    generate_bids_skeleton(bids_dir, _medic_spec())
    df = pd.DataFrame({'participant_id': ['sub-01'], 'age_months': ['1']})
    df.to_csv(str(bids_dir / 'participants.tsv'), sep='\t', index=False)
    img = nb.Nifti1Image(np.zeros((10, 10, 10, 10)), np.eye(4))
    for img_path in bids_dir.glob('sub-01/*/*.nii.gz'):
        img.to_filename(img_path)
    return bids_dir


def _edges(wf, src, dst):
    """Return the ``(source_field, destination_field)`` connections from src to dst."""
    return [
        conn
        for u, v, data in wf._graph.edges(data=True)
        if u is src and v is dst
        for conn in data['connect']
    ]


@pytest.mark.parametrize('ignore_fieldmaps', [True, False])
@pytest.mark.parametrize('ignore_medic', [True, False])
def test_map_fieldmap_estimation_medic(tmp_path, ignore_medic, ignore_fieldmaps):
    """MEDIC estimators are discovered unless MEDIC or all fieldmaps are ignored."""
    bids_dir = tmp_path / 'bids'
    generate_bids_skeleton(bids_dir, _medic_spec())
    layout = bids.BIDSLayout(bids_dir)
    bold_data = [
        sorted(
            layout.get(
                subject='01',
                suffix='bold',
                part='mag',
                extension='.nii.gz',
                return_type='file',
            ),
            key=lambda f: layout.get_metadata(f)['EchoTime'],
        )
    ]

    estimators, _ = map_fieldmap_estimation(
        layout=layout,
        subject_id='01',
        session_id=None,
        bold_data=bold_data,
        ignore_fieldmaps=ignore_fieldmaps,
        ignore_medic=ignore_medic,
        use_syn=False,
        force_syn=False,
        filters=None,
    )

    assert any(est.is_dynamic for est in estimators) is (not ignore_medic and not ignore_fieldmaps)


@pytest.mark.parametrize('bold_coreg_level', ['run', 'session'])
def test_init_nibabies_wf_medic(monkeypatch, tmp_path, bold_coreg_level):
    from niworkflows import data as nwdata

    monkeypatch.setenv('SUBJECTS_DIR', '/opt/freesurfer/subjects')
    bids_dir = _medic_bids(tmp_path)
    with mock_config(bids_dir=bids_dir):
        config.workflow.bold_coreg_level = bold_coreg_level
        # Two echoes are fewer than multi-echo processing needs: process the first
        monkeypatch.setattr(config.execution, 'echo_idx', 1)
        wf = init_nibabies_wf([('01', None)])

    sub_wf = wf.get_node('single_subject_sub-01_wf')

    def get_one(prefix):
        nodes = [n for n in sub_wf._graph.nodes if n.name.startswith(prefix)]
        assert len(nodes) == 1, prefix
        return nodes[0]

    fmap_select = get_one('fmap_select_')
    bold_fit = get_one('bold_fit_')
    bold_apply = get_one('bold_apply_')
    reports = get_one('func_fit_reports_')

    # The MEDIC fieldmap reaches the fit and apply workflows through the estimator-keyed selector
    assert ('fmap', 'inputnode.fmap') in _edges(sub_wf, fmap_select, bold_fit)
    assert ('fmap', 'inputnode.fmap') in _edges(sub_wf, fmap_select, bold_apply)

    # The report's fieldmap reference is the HMC boldref, on the BOLD grid, so the
    # run-to-fieldmap transform is the identity
    assert ('outputnode.hmc_boldref', 'inputnode.fmap_ref') in _edges(sub_wf, bold_fit, reports)
    assert ('fmap_ref', 'inputnode.fmap_ref') not in _edges(sub_wf, fmap_select, reports)
    assert reports.get_node('inputnode').inputs.run2fmap_xfm == str(
        nwdata.load('itkIdentityTransform.txt')
    )

    # The per-frame field is applied in the source space of each volume
    assert bold_fit.get_node('check_fmap') is not None
    assert bold_fit.get_node('unwarp_boldref').inputs.fieldmap_space == 'source'


def test_init_nibabies_wf_precomputed_medic_fmap(monkeypatch, tmp_path):
    monkeypatch.setenv('SUBJECTS_DIR', '/opt/freesurfer/subjects')
    bids_dir = _medic_bids(tmp_path)
    # A dynamic fieldmap has no coefficients
    deriv_dir = write_derivatives(
        tmp_path / 'derivatives', ['fieldmap', 'magnitude'], fmapid='medicrun1'
    )

    with mock_config(bids_dir=bids_dir):
        config.workflow.bold_coreg_level = 'run'
        monkeypatch.setattr(config.execution, 'echo_idx', 1)
        monkeypatch.setattr(config.execution, 'derivatives', {'nibabies': deriv_dir})
        wf = init_nibabies_wf([('01', None)])

    names = wf.list_node_names()

    def get_one(suffix):
        (node,) = [wf.get_node(n) for n in names if n.endswith(suffix)]
        return node

    fmap = deriv_dir / 'sub-01' / 'fmap'
    assert not any('fmap_preproc_wf' in name for name in names)
    assert get_one('.fmap_id_merge').inputs.in1 == ['medicrun1']
    assert get_one('.fmap_coeff_merge').inputs.in1 == [None]
    assert get_one('.fmap_merge').inputs.in1 == [
        str(fmap / 'sub-01_fmapid-medicrun1_desc-preproc_fieldmap.nii.gz')
    ]


@pytest.mark.parametrize('space', ['T1w', 'T2w'])
def test_init_nibabies_wf_goodvoxels_mask(monkeypatch, tmp_path, space):
    monkeypatch.setenv('SUBJECTS_DIR', '/opt/freesurfer/subjects')
    bids_dir = tmp_path / 'bids'

    spec = deepcopy(BASE_LAYOUT)
    spec['01']['anat'] = [{'suffix': space}]
    del spec['01']['func'][1:]

    generate_bids_skeleton(bids_dir, spec)
    df = pd.DataFrame({'participant_id': ['sub-01'], 'age_months': ['1']})
    df.to_csv(str(bids_dir / 'participants.tsv'), sep='\t', index=False)
    img = nb.Nifti1Image(np.zeros((10, 10, 10, 10)), np.eye(4))
    for img_path in bids_dir.glob('sub-01/*/*.nii.gz'):
        img.to_filename(img_path)

    with mock_config(bids_dir=bids_dir):
        config.workflow.bold_coreg_level = 'run'
        monkeypatch.setattr(config.workflow, 'surface_recon_method', 'infantfs')
        monkeypatch.setattr(config.workflow, 'cifti_output', '91k')
        monkeypatch.setattr(config.workflow, 'project_goodvoxels', True)
        wf = init_nibabies_wf([('01', None)])

    (ds_goodvoxels,) = [
        wf.get_node(n) for n in wf.list_node_names() if n.endswith('.ds_goodvoxels_mask')
    ]
    assert ds_goodvoxels.inputs.space == space
    assert ds_goodvoxels.inputs.desc == 'goodvoxels'
    (source_file,) = ds_goodvoxels.inputs.source_file
    assert source_file.endswith('_bold.nii.gz')


@pytest.mark.parametrize(
    ('force', 'bbregister'), [([], False), (['no-bbr'], False), (['bbr'], True)]
)
def test_init_nibabies_wf_bbr_opt_in(monkeypatch, tmp_path, force, bbregister):
    monkeypatch.setenv('SUBJECTS_DIR', '/opt/freesurfer/subjects')
    bids_dir = tmp_path / 'bids'

    spec = deepcopy(BASE_LAYOUT)
    del spec['01']['func'][1:]

    generate_bids_skeleton(bids_dir, spec)
    df = pd.DataFrame({'participant_id': ['sub-01'], 'age_months': ['1']})
    df.to_csv(str(bids_dir / 'participants.tsv'), sep='\t', index=False)
    img = nb.Nifti1Image(np.zeros((10, 10, 10, 10)), np.eye(4))
    for img_path in bids_dir.glob('sub-01/*/*.nii.gz'):
        img.to_filename(img_path)

    with mock_config(bids_dir=bids_dir):
        config.workflow.bold_coreg_level = 'run'
        monkeypatch.setattr(config.workflow, 'surface_recon_method', 'infantfs')
        monkeypatch.setattr(config.workflow, 'force', force)
        wf = init_nibabies_wf([('01', None)])

    names = wf.list_node_names()
    assert any(n.endswith('.bbreg_wf.mri_coreg') for n in names)
    assert any(n.endswith('.bbreg_wf.bbregister') for n in names) is bbregister


@pytest.mark.parametrize(
    ('precomputed', 'is_aseg'),
    [
        (None, False),
        ('aseg', True),
        ('tpms', False),
    ],
)
def test_init_nibabies_wf_acompcor_tpms(monkeypatch, tmp_path, precomputed, is_aseg):
    monkeypatch.setenv('SUBJECTS_DIR', '/opt/freesurfer/subjects')
    bids_dir = tmp_path / 'bids'

    spec = deepcopy(BASE_LAYOUT)
    del spec['01']['func'][1:]

    generate_bids_skeleton(bids_dir, spec)
    df = pd.DataFrame({'participant_id': ['sub-01'], 'age_months': ['1']})
    df.to_csv(str(bids_dir / 'participants.tsv'), sep='\t', index=False)
    img = nb.Nifti1Image(np.zeros((10, 10, 10, 10)), np.eye(4))
    for img_path in bids_dir.glob('sub-01/*/*.nii.gz'):
        img.to_filename(img_path)

    derivatives = {}
    if precomputed:
        if precomputed == 'aseg':
            entities = [{'desc': 'aseg', 'suffix': 'dseg'}]
        else:
            # A prior nibabies run: FAST dseg and TPMs, no aseg
            entities = [{'suffix': 'dseg'}] + [
                {'label': label, 'suffix': 'probseg'} for label in ('GM', 'WM', 'CSF')
            ]
        deriv_dir = tmp_path / 'deriv'
        generate_bids_skeleton(
            deriv_dir,
            {
                'dataset_description': {'Name': precomputed, 'DatasetType': 'derivative'},
                '01': {
                    'anat': [
                        {'space': space, **ents} for space in ('T1w', 'T2w') for ents in entities
                    ]
                },
            },
        )
        derivatives = {precomputed: deriv_dir}

    with mock_config(bids_dir=bids_dir):
        config.workflow.bold_coreg_level = 'run'
        monkeypatch.setattr(config.execution, 'derivatives', derivatives)
        monkeypatch.setattr(config.workflow, 'surface_recon_method', None)
        wf = init_nibabies_wf([('01', None)])

    acc_masks = [wf.get_node(n) for n in wf.list_node_names() if n.endswith('.acc_masks')]
    assert acc_masks
    assert all(node.inputs.is_aseg is is_aseg for node in acc_masks)


def test_get_estimator_none(tmp_path):
    bids_dir = tmp_path / 'bids'

    # No IntendedFors/B0Fields
    generate_bids_skeleton(bids_dir, BASE_LAYOUT)
    layout = bids.BIDSLayout(bids_dir)
    bold_files = sorted(
        layout.get(suffix='bold', task='rest', extension='.nii.gz', return_type='file')
    )

    assert get_estimator(layout, bold_files[0]) == ()
    assert get_estimator(layout, bold_files[1]) == ()


def test_get_estimator_b0field_and_intendedfor(tmp_path):
    bids_dir = tmp_path / 'bids'

    # Set B0FieldSource for run 1
    spec = deepcopy(BASE_LAYOUT)
    spec['01']['func'][0]['metadata']['B0FieldSource'] = 'epi'
    spec['01']['fmap'][2]['metadata']['B0FieldIdentifier'] = 'epi'
    spec['01']['fmap'][3]['metadata']['B0FieldIdentifier'] = 'epi'

    # Set IntendedFor for run 2
    spec['01']['fmap'][0]['metadata']['IntendedFor'] = 'func/sub-01_task-rest_run-2_bold.nii.gz'

    generate_bids_skeleton(bids_dir, spec)
    layout = bids.BIDSLayout(bids_dir)
    _ = find_estimators(layout=layout, subject='01')

    bold_files = sorted(
        layout.get(suffix='bold', task='rest', extension='.nii.gz', return_type='file')
    )

    assert get_estimator(layout, bold_files[0]) == ('epi',)
    # if B0FieldIdentifiers are found, IntendedFor will not be used
    assert get_estimator(layout, bold_files[1]) == ()


def test_get_estimator_intendedfor(tmp_path):
    bids_dir = tmp_path / 'bids'

    # Set B0FieldSource for run 1
    spec = deepcopy(BASE_LAYOUT)
    spec['01']['fmap'][0]['metadata']['IntendedFor'] = 'func/sub-01_task-rest_run-2_bold.nii.gz'

    generate_bids_skeleton(bids_dir, spec)
    layout = bids.BIDSLayout(bids_dir)
    _ = find_estimators(layout=layout, subject='01')

    bold_files = sorted(
        layout.get(suffix='bold', task='rest', extension='.nii.gz', return_type='file')
    )

    assert get_estimator(layout, bold_files[1]) == ('auto_00000',)


def test_get_estimator_overlapping_specs(tmp_path):
    bids_dir = tmp_path / 'bids'

    # Set B0FieldSource for both runs
    spec = deepcopy(BASE_LAYOUT)
    spec['01']['func'][0]['metadata']['B0FieldSource'] = 'epi'
    spec['01']['func'][1]['metadata']['B0FieldSource'] = 'epi'
    spec['01']['fmap'][2]['metadata']['B0FieldIdentifier'] = 'epi'
    spec['01']['fmap'][3]['metadata']['B0FieldIdentifier'] = 'epi'

    # Set IntendedFor for both runs
    spec['01']['fmap'][0]['metadata']['IntendedFor'] = [
        'func/sub-01_task-rest_run-1_bold.nii.gz',
        'func/sub-01_task-rest_run-2_bold.nii.gz',
    ]

    generate_bids_skeleton(bids_dir, spec)
    layout = bids.BIDSLayout(bids_dir)
    _ = find_estimators(layout=layout, subject='01')

    bold_files = sorted(
        layout.get(suffix='bold', task='rest', extension='.nii.gz', return_type='file')
    )

    # B0Fields take precedence
    assert get_estimator(layout, bold_files[0]) == ('epi',)
    assert get_estimator(layout, bold_files[1]) == ('epi',)


def test_get_estimator_multiple_b0fields(tmp_path):
    bids_dir = tmp_path / 'bids'

    # Set B0FieldSource for both runs
    spec = deepcopy(BASE_LAYOUT)
    spec['01']['func'][0]['metadata']['B0FieldSource'] = ('epi', 'phasediff')
    spec['01']['func'][1]['metadata']['B0FieldSource'] = 'epi'
    spec['01']['fmap'][0]['metadata']['B0FieldIdentifier'] = 'phasediff'
    spec['01']['fmap'][1]['metadata']['B0FieldIdentifier'] = 'phasediff'
    spec['01']['fmap'][2]['metadata']['B0FieldIdentifier'] = 'epi'
    spec['01']['fmap'][3]['metadata']['B0FieldIdentifier'] = 'epi'

    generate_bids_skeleton(bids_dir, spec)
    layout = bids.BIDSLayout(bids_dir)
    _ = find_estimators(layout=layout, subject='01')

    bold_files = sorted(
        layout.get(suffix='bold', task='rest', extension='.nii.gz', return_type='file')
    )

    # Always get an iterable; don't care if it's a list or tuple
    assert get_estimator(layout, bold_files[0]) == ['epi', 'phasediff']
    assert get_estimator(layout, bold_files[1]) == ('epi',)


@pytest.mark.parametrize(
    ('compress_svgs', 'expected'),
    [(True, 'auto'), (False, False)],
)
def test_configure_workflow_compress_svgs(compress_svgs, expected):
    """``configure_workflow`` propagates the compress-svgs switch to reportlet nodes."""
    import nipype.pipeline.engine as pe
    from nipype.interfaces import utility as niu
    from nireports.interfaces.reporting.base import SimpleBeforeAfterRPT

    from ..base import configure_workflow

    wf = pe.Workflow(name='test_compress_svgs')
    wf.add_nodes(
        [
            pe.Node(SimpleBeforeAfterRPT(), name='rpt'),
            pe.Node(niu.IdentityInterface(fields=['x']), name='plain'),
        ]
    )

    with patch.object(config.execution, 'compress_svgs', compress_svgs):
        configure_workflow(wf)

    assert wf.get_node('rpt').interface.inputs.compress_report == expected
    # Nodes without the trait are left untouched
    assert 'compress_report' not in wf.get_node('plain').interface.inputs.traits()
