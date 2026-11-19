# emacs: -*- mode: python; py-indent-offset: 4; indent-tabs-mode: nil -*-
# vi: set ft=python sts=4 ts=4 sw=4 et:
#
# STATEMENT OF CHANGES: This file is derived from sources licensed under the Apache-2.0 terms,
# and this file has been changed.
# The original file this work derives from is found at:
# https://github.com/nipreps/fmriprep/blob/a4fd718/fmriprep/workflows/bold/base.py
#
# [January 2022] CHANGES:
#   * `init_nibabies_wf` now takes in a dictionary composed of participant/session key/values.
#   * `init_single_subject_wf` now differentiates between participant sessions.
#     This change is to treat sessions as a "first-class" identifier, to better handle the
#     potential rapid changing of brain morphometry.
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
"""
NiBabies base processing workflows
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. autofunction:: init_nibabies_wf
.. autofunction:: init_single_subject_wf

"""

from __future__ import annotations

import os
import pprint
import sys
import typing as ty
import warnings
from copy import deepcopy

import nibabel as nb
from nipype.interfaces import utility as niu
from nipype.pipeline import engine as pe
from niworkflows.interfaces.utility import KeySelect
from niworkflows.utils.connections import listify
from packaging.version import Version
from smriprep.workflows.outputs import init_template_iterator_wf

from nibabies import config
from nibabies.interfaces import DerivativesDataSink
from nibabies.interfaces.reports import AboutSummary, FunctionalSummary, SubjectSummary
from nibabies.utils.bids import extract_entities, parse_bids_for_age_months
from nibabies.workflows.anatomical.apply import init_infant_anat_apply_wf
from nibabies.workflows.anatomical.fit import (
    init_infant_anat_fit_wf,
    init_infant_single_anat_fit_wf,
)
from nibabies.workflows.bold.base import init_bold_apply_wf
from nibabies.workflows.bold.coreg import init_bold_anat_coreg_wf
from nibabies.workflows.bold.fit import init_bold_fit_wf
from nibabies.workflows.bold.outputs import init_func_fit_reports_wf

LOGGER = config.loggers.workflow

if ty.TYPE_CHECKING:
    from bids.layout import BIDSLayout
    from niworkflows.utils.spaces import SpatialReferences

    SubjectSession = tuple[str, str | None]


MCRIBS_RECOMMEND_AGE_CAP = 3


def _filter_short_bold_runs(bold_runs: list, min_vols: int = 5) -> list:
    """Exclude BOLD runs that are too short to process."""

    filtered_bolds = []
    for run in bold_runs:
        bold_file = listify(run)[0]
        img = nb.load(bold_file)
        if len(img.shape) < 4 or img.shape[3] < min_vols:
            LOGGER.warning(
                f'Too short BOLD series (<= {min_vols} timepoints). '
                f'Skipping processing of <{bold_file}>.'
            )
            continue
        filtered_bolds.append(run)

    return filtered_bolds


def init_nibabies_wf(subworkflows_list: list[SubjectSession]):
    """
    Build *NiBabies*'s pipeline.

    This workflow organizes the execution of NiBabies, with a sub-workflow for
    each subject.

    If FreeSurfer's ``infant_recon_all`` is to be run, a corresponding folder is created
    and populated with any needed template subjects under the derivatives folder.

    Workflow Graph
        .. workflow::
            :graph2use: orig
            :simple_form: yes

            from nibabies.workflows.tests import mock_config
            from nibabies.workflows.base import init_nibabies_wf
            with mock_config():
                wf = init_nibabies_wf(['01', None])

    Parameters
    ----------
    subworkflows_list: :obj:`list` of :obj:`tuple`
        A list of the subworkflows to create.
        Each subject session is run as an individual workflow.
    """
    from niworkflows.engine.workflows import LiterateWorkflow as Workflow
    from niworkflows.interfaces.bids import BIDSFreeSurferDir

    ver = Version(config.environment.version)
    nibabies_wf = Workflow(name=f'nibabies_{ver.major}_{ver.minor}_wf')
    nibabies_wf.base_dir = config.execution.work_dir

    execution_spaces = init_execution_spaces()
    surface_recon = config.workflow.surface_recon_method is not None
    if surface_recon:
        fsdir = pe.Node(
            BIDSFreeSurferDir(
                derivatives=config.execution.output_dir,
                freesurfer_home=os.getenv('FREESURFER_HOME'),
                spaces=execution_spaces.get_fs_spaces(),
            ),
            name=f'fsdir_run_{config.execution.run_uuid.replace("-", "_")}',
            run_without_submitting=True,
        )
        if config.execution.fs_subjects_dir is not None:
            fsdir.inputs.subjects_dir = str(config.execution.fs_subjects_dir.absolute())

    for subject_id, session_id in subworkflows_list:
        # Calculate the age and age-specific spaces
        age = parse_bids_for_age_months(config.execution.bids_dir, subject_id, session_id)
        if config.workflow.age_months:
            config.loggers.cli.warning(
                '`--age-months` is deprecated and will be removed in a future release.'
                'Please use a `sessions.tsv` or `participants.tsv` file to track participants age.'
            )
            age = config.workflow.age_months
        if age is None:
            raise RuntimeError(
                'Could not find age for sub-{subject}{session}'.format(
                    subject=subject_id, session=f'_ses-{session_id}' if session_id else ''
                )
            )
        output_spaces = init_workflow_spaces(execution_spaces, age)

        bids_level = [f'sub-{subject_id}']
        if session_id is not None:
            bids_level.append(f'ses-{session_id}')

        log_dir = (
            config.execution.nibabies_dir.joinpath(*bids_level) / 'log' / config.execution.run_uuid
        )
        # skull strip template cohort
        single_subject_wf = init_single_subject_wf(
            subject_id=subject_id,
            age=age,
            session_id=session_id,
            spaces=output_spaces,
        )

        single_subject_wf.config['execution']['crashdump_dir'] = str(log_dir)
        for node in single_subject_wf._get_all_nodes():
            node.config = deepcopy(single_subject_wf.config)
        if surface_recon:
            nibabies_wf.connect(fsdir, 'subjects_dir', single_subject_wf, 'inputnode.subjects_dir')
        else:
            nibabies_wf.add_nodes([single_subject_wf])

        # Dump a copy of the config file into the log directory
        log_dir.mkdir(exist_ok=True, parents=True)
        config.to_filename(log_dir / 'nibabies.toml')

    return nibabies_wf


def init_single_subject_wf(
    *,
    subject_id: str,
    age: int,
    session_id: str | None = None,
    spaces: SpatialReferences | None = None,
):
    """
    Organize the preprocessing pipeline for a single subject, at a single session.

    It collects and reports information about the subject, and prepares
    sub-workflows to perform anatomical and functional preprocessing.
    Anatomical preprocessing is performed in a single workflow, regardless of
    the number of sessions.
    Functional preprocessing is performed using a separate workflow for each
    individual BOLD series.

    Workflow Graph
        .. workflow::
            :graph2use: orig
            :simple_form: yes

            from nibabies.workflows.tests import mock_config
            from nibabies.workflows.base import init_single_subject_wf
            with mock_config():
                wf = init_single_subject_wf('01')

    Parameters
    ----------
    subject_id : :obj:`str`
        Subject label for this single-subject workflow.
    session_id : :obj:`str` or None
        Session identifier.
    age: :obj:`int` or None
        Age (in months) of subject.

    Inputs
    ------
    subjects_dir : :obj:`str`
        FreeSurfer's ``$SUBJECTS_DIR``.

    """
    from niworkflows.engine.workflows import LiterateWorkflow as Workflow
    from niworkflows.interfaces.bids import BIDSDataGrabber, BIDSInfo
    from niworkflows.interfaces.nilearn import NILEARN_VERSION
    from niworkflows.utils.bids import collect_data
    from niworkflows.utils.spaces import Reference

    from ..utils.misc import fix_multi_source_name

    subject_session_id = _subject_session_id(subject_id, session_id)
    workflow = Workflow(name=f'single_subject_{subject_session_id}_wf')
    workflow.__desc__ = f"""
Results included in this manuscript come from preprocessing
performed using *NiBabies* {config.environment.version},
derived from fMRIPrep (@fmriprep1; @fmriprep2; RRID:SCR_016216).
The underlying workflow engine used is *Nipype* {config.environment.nipype_version}
(@nipype1; @nipype2; RRID:SCR_002502).

"""
    workflow.__postdesc__ = f"""

Many internal operations of *NiBabies* use
*Nilearn* {NILEARN_VERSION} [@nilearn, RRID:SCR_001362],
mostly within the functional processing workflow.
For more details of the pipeline, see [the section corresponding
to workflows in *nibabies*'s documentation]\
(https://nibabies.readthedocs.io/en/latest/workflows.html \
"NiBabies's documentation").


### Copyright Waiver

The above boilerplate text was automatically generated by NiBabies
with the express intention that users should copy and paste this
text into their manuscripts *unchanged*.
It is released under the [CC0]\
(https://creativecommons.org/publicdomain/zero/1.0/) license.

### References

"""

    subject_data = collect_data(
        config.execution.layout,
        subject_id,
        session_id=session_id,
        task=config.execution.task_id,
        echo=config.execution.echo_idx,
        bids_filters=config.execution.bids_filters,
    )[0]

    subject_data['bold'] = _filter_short_bold_runs(subject_data['bold'])

    if 'flair' in config.workflow.ignore:
        subject_data['flair'] = []
    if 't1w' in config.workflow.ignore:
        subject_data['t1w'] = []
    if 't2w' in config.workflow.ignore:
        subject_data['t2w'] = []

    anat_only = config.workflow.anat_only
    # Make sure we always go through these two checks
    if not anat_only and not subject_data['bold']:
        task_id = config.execution.task_id
        raise RuntimeError(
            'No BOLD images found for participant {} and task {}. '
            'All workflows require BOLD images.'.format(
                subject_id, task_id if task_id else '<all>'
            )
        )

    bold_runs = [
        sorted(
            listify(run),
            key=lambda fl: config.execution.layout.get_metadata(fl).get('EchoTime', 0),
        )
        for run in subject_data['bold']
    ]

    if subject_data['roi']:
        warnings.warn(
            f'Lesion mask {subject_data["roi"]} found. '
            'Future versions of NiBabies will use alternative conventions. '
            'Please refer to the documentation before upgrading.',
            FutureWarning,
            stacklevel=1,
        )

    recon_method = config.workflow.surface_recon_method
    msm_sulc = False

    anatomical_cache = {}
    if config.execution.derivatives:
        from nibabies.utils.derivatives import collect_anat_derivatives

        anatomical_cache = collect_anat_derivatives(
            config.execution.derivatives.values(),
            subject_id,
            spaces.get_spaces(nonstandard=False, dim=(3,)),
            session_id=session_id,
        )

        if config.execution.copy_derivatives:
            from nibabies.utils.derivatives import copy_derivatives

            LOGGER.info('Copying found anat derivatives into output directory')
            copy_derivatives(
                derivs=anatomical_cache,
                outdir=config.execution.nibabies_dir,
                modality='anat',
                subject_id=f'sub-{subject_id}',
                session_id=f'ses-{session_id}' if session_id else None,
                config_hash=config.execution.parameters_hash
                if config.execution.output_layout == 'multiverse'
                else None,
            )

    anat_images = anatomical_cache.get('images', {})

    # Determine some session level options here, as we should have
    # all the required information
    if recon_method == 'auto':
        if age <= MCRIBS_RECOMMEND_AGE_CAP and anat_images.get('t2w_aseg'):
            # do not force mcribs without a vetted segmentation
            recon_method = 'mcribs'
        elif age <= 24:
            recon_method = 'infantfs'
        else:
            recon_method = 'freesurfer'

    requested_anat = config.execution.reference_anat
    t1w = subject_data['t1w']
    t2w = subject_data['t2w']
    single_anat = False

    if not (t1w and t2w):
        single_anat = True
        reference_anat = 'T1w' if t1w else 'T2w'
        if requested_anat and reference_anat != requested_anat:
            raise AttributeError(
                f'Requested to use {requested_anat} as anatomical reference but none available'
            )
    elif (reference_anat := requested_anat) is None:  # Both available with no preference
        reference_anat = (
            'T2w'
            if any(
                (
                    recon_method is None and age <= MCRIBS_RECOMMEND_AGE_CAP,
                    recon_method == 'mcribs',
                )
            )
            else 'T1w'
        )

    anat = reference_anat.lower()  # To be used for workflow connections
    # Precomputed TPMs without an aseg are assumed to be continuous, as written by FAST
    tpms_from_aseg = bool(
        anat_images.get(f'{anat}_aseg') or config.execution.segmentation_atlases_dir
    )
    LOGGER.info(
        'Collected the following data for %s:\nRaw:\n%s\n\nDerivatives:\n\n%s\n',
        f'sub-{subject_id}' if not session_id else f'sub-{subject_id}_ses-{session_id}',
        pprint.pformat(subject_data),
        pprint.pformat(anatomical_cache),
    )

    bids_root = str(config.execution.bids_dir)
    output_dir = str(config.execution.nibabies_dir)
    omp_nthreads = config.nipype.omp_nthreads

    inputnode = pe.Node(niu.IdentityInterface(fields=['subjects_dir']), name='inputnode')

    bidssrc = pe.Node(
        BIDSDataGrabber(
            subject_data=subject_data,
            anat_only=config.workflow.anat_only,
            anat_derivatives=anatomical_cache or None,
            subject_id=subject_id,
            require_t1w=False,
        ),
        name='bidssrc',
    )

    bids_info = pe.Node(
        BIDSInfo(bids_dir=config.execution.bids_dir, bids_validate=False),
        name='bids_info',
    )

    summary = pe.Node(
        SubjectSummary(
            anatomical_reference=reference_anat,
            recon_method=recon_method,
            std_spaces=spaces.get_spaces(nonstandard=False),
            nstd_spaces=spaces.get_spaces(standard=False),
            age=age,
        ),
        name='summary',
        run_without_submitting=True,
    )

    about = pe.Node(
        AboutSummary(version=config.environment.version, command=' '.join(sys.argv)),
        name='about',
        run_without_submitting=True,
    )

    ds_report_summary = pe.Node(
        DerivativesDataSink(
            base_directory=output_dir,
            desc='summary',
            datatype='figures',
            dismiss_entities=('echo',),
        ),
        name='ds_report_summary',
        run_without_submitting=True,
    )

    ds_report_about = pe.Node(
        DerivativesDataSink(
            base_directory=output_dir,
            desc='about',
            datatype='figures',
            dismiss_entities=('echo',),
        ),
        name='ds_report_about',
        run_without_submitting=True,
    )

    output_dir = config.execution.nibabies_dir
    sloppy = config.execution.sloppy
    cifti_output = config.workflow.cifti_output

    wf_args = {
        'age_months': age,
        't1w': t1w,
        't2w': t2w,
        'flair': subject_data['flair'],
        'bids_root': bids_root,
        'longitudinal': config.workflow.longitudinal,
        'msm_sulc': msm_sulc,
        'omp_nthreads': omp_nthreads,
        'output_dir': output_dir,
        'precomputed': anatomical_cache,
        'segmentation_atlases': config.execution.segmentation_atlases_dir,
        'skull_strip_fixed_seed': config.workflow.skull_strip_fixed_seed,
        'skull_strip_mode': config.workflow.skull_strip_anat,
        'skull_strip_template': Reference.from_string(config.workflow.skull_strip_template)[0],
        'recon_method': recon_method,
        'reference_anat': reference_anat,
        'sloppy': sloppy,
        'spaces': spaces,
        'cifti_output': cifti_output,
    }

    fit_wf = init_infant_single_anat_fit_wf if single_anat else init_infant_anat_fit_wf
    anat_fit_wf = fit_wf(**wf_args)

    # allow to run with anat-fast-track on fMRI-only dataset
    if f'{anat}_preproc' in anat_images and not subject_data[anat]:
        workflow.connect([
            (bidssrc, bids_info, [(('bold', fix_multi_source_name), 'in_file')]),
            (anat_fit_wf, summary, [('outputnode.anat_preproc', anat)]),
            (anat_fit_wf, ds_report_summary, [('outputnode.anat_preproc', 'source_file')]),
            (anat_fit_wf, ds_report_about, [('outputnode.anat_preproc', 'source_file')]),
        ])  # fmt:skip
    else:
        workflow.connect([
            (bidssrc, bids_info, [((anat, fix_multi_source_name), 'in_file')]),
            (bidssrc, summary, [('t1w', 't1w')]),
            (bidssrc, ds_report_summary, [((anat, fix_multi_source_name), 'source_file')]),
            (bidssrc, ds_report_about, [((anat, fix_multi_source_name), 'source_file')]),
        ])  # fmt:skip

    if single_anat:
        workflow.connect(bidssrc, anat, anat_fit_wf, 'inputnode.anat')

    workflow.connect([
        (inputnode, anat_fit_wf, [('subjects_dir', 'inputnode.subjects_dir')]),
        (bidssrc, anat_fit_wf, [
            ('t1w', 'inputnode.t1w'),
            ('t2w', 'inputnode.t2w'),
            ('roi', 'inputnode.roi'),
            ('flair', 'inputnode.flair'),
        ]),
        # Reporting connections
        (inputnode, summary, [('subjects_dir', 'subjects_dir')]),
        (bidssrc, summary, [('t2w', 't2w'), ('bold', 'bold')]),
        (bids_info, summary, [
            ('subject', 'subject_id'),
            ('session', 'session_id'),
        ]),
        (summary, ds_report_summary, [('out_report', 'in_file')]),
        (summary, anat_fit_wf, [('subject_id', 'inputnode.subject_id')]),
        (about, ds_report_about, [('out_report', 'in_file')]),
    ])  # fmt:skip

    reg_sphere = f'sphere_reg_{"msm" if msm_sulc else "fsLR"}'
    template_iterator_wf = None
    select_MNIInfant_xfm = None
    anat_apply_wf = None
    std_output_spaces = spaces.cached.get_spaces(nonstandard=False, dim=(3,))
    if config.workflow.level == 'full':
        # anat_apply_wf only produces standard-space volume and/or surface derivatives
        # TODO: Refactor name
        if recon_method is not None or std_output_spaces:
            anat_apply_wf = init_infant_anat_apply_wf(
                bids_root=bids_root,
                cifti_output=cifti_output,
                msm_sulc=msm_sulc,
                omp_nthreads=omp_nthreads,
                output_dir=output_dir,
                precomputed=anatomical_cache,
                recon_method=recon_method,
                reference_anat=reference_anat,
                spaces=spaces,
            )
            workflow.connect([
                (anat_fit_wf, anat_apply_wf, [
                    ('outputnode.anat_valid_list', 'inputnode.anat_valid_list'),
                    ('outputnode.anat_preproc', 'inputnode.anat_preproc'),
                    ('outputnode.anat_mask', 'inputnode.anat_mask'),
                    ('outputnode.anat_dseg', 'inputnode.anat_dseg'),
                    ('outputnode.anat_tpms', 'inputnode.anat_tpms'),
                    ('outputnode.fsnative2anat_xfm', 'inputnode.fsnative2anat_xfm'),
                    ('outputnode.white', 'inputnode.white'),
                    ('outputnode.pial', 'inputnode.pial'),
                    ('outputnode.midthickness', 'inputnode.midthickness'),
                    ('outputnode.cortex_mask', 'inputnode.cortex_mask'),
                    (f'outputnode.{reg_sphere}', f'inputnode.{reg_sphere}'),
                    ('outputnode.sulc', 'inputnode.sulc'),
                    ('outputnode.subjects_dir', 'inputnode.subjects_dir'),
                    ('outputnode.subject_id', 'inputnode.subject_id'),
                    ('outputnode.thickness', 'inputnode.thickness'),
                ]),
            ])  # fmt:skip

        if cifti_output and 'MNIInfant' in [ref.space for ref in spaces.references]:
            mniinfant_res = 2 if config.workflow.cifti_output == '91k' else 1

            select_MNIInfant_xfm = pe.Node(
                KeySelect(
                    fields=['anat2std_xfm', 'std2anat_xfm'],
                    key=get_MNIInfant_key(spaces, mniinfant_res),
                ),
                name='select_MNIInfant_xfm',
                run_without_submitting=True,
            )

            workflow.connect([
                (anat_fit_wf, select_MNIInfant_xfm, [
                    ('outputnode.std2anat_xfm', 'std2anat_xfm'),
                    ('outputnode.anat2std_xfm', 'anat2std_xfm'),
                    ('outputnode.template', 'keys'),
                ]),
            ])  # fmt:skip

        if std_output_spaces:
            template_iterator_wf = init_template_iterator_wf(spaces=spaces, sloppy=sloppy)

            workflow.connect([
                (anat_fit_wf, template_iterator_wf, [
                    ('outputnode.template', 'inputnode.template'),
                    ('outputnode.anat2std_xfm', 'inputnode.anat2std_xfm'),
                ]),
                (template_iterator_wf, anat_apply_wf, [
                    ('outputnode.std_t1w', 'inputnode.std_t1w',),
                    ('outputnode.anat2std_xfm', 'inputnode.anat2std_xfm'),
                    ('outputnode.space', 'inputnode.std_space'),
                    ('outputnode.resolution', 'inputnode.std_resolution'),
                ]),
            ])  # fmt:skip

    if config.workflow.anat_only:
        return configure_workflow(workflow)

    all_estimators, estimator_map = map_fieldmap_estimation(
        layout=config.execution.layout,
        subject_id=subject_id,
        session_id=session_id,
        bold_data=bold_runs,
        ignore_fieldmaps='fieldmaps' in config.workflow.ignore,
        use_syn=config.workflow.use_syn_sdc,
        force_syn='syn-sdc' in config.workflow.force,
        filters=config.execution.get().get('bids_filters', {}).get('fmap'),
    )

    fmap_buffers = {
        field: pe.Node(niu.Merge(2), name=f'{field}_merge', run_without_submitting=True)
        for field in ['fmap', 'fmap_ref', 'fmap_coeff', 'fmap_mask', 'fmap_id', 'sdc_method']
    }

    estimator_types = {est.bids_id: est.method for est in all_estimators}
    fmap_estimators = []
    if all_estimators:
        from nipost.bids import sanitize_fieldmap_id

        from nibabies.utils.derivatives import collect_fmap_derivatives

        # Find precomputed fieldmaps that apply to this workflow. An estimator may come from
        # another session than the BOLD runs it serves, so look in its own session.
        fmap_caches = {}
        pared_cache = {}
        for est in all_estimators:
            fmap_session = next(
                f.entities.get('session') for f in est.sources if f.suffix not in ('T1w', 'T2w')
            )
            if fmap_session not in fmap_caches:
                fmap_caches[fmap_session] = collect_fmap_derivatives(
                    (config.execution.derivatives or {}).values(), subject_id, fmap_session
                )
            if found := fmap_caches[fmap_session].get(sanitize_fieldmap_id(est.bids_id)):
                pared_cache[est.bids_id] = found
            else:
                fmap_estimators.append(est)

        if pared_cache:
            LOGGER.info(
                'Precomputed B0 field inhomogeneity maps found for the following '
                f'{len(pared_cache)} estimator(s): {list(pared_cache)}.'
            )

            fieldmaps = [fmap['fieldmap'] for fmap in pared_cache.values()]
            refs = [fmap['magnitude'] for fmap in pared_cache.values()]
            coeffs = [fmap['coeffs'] for fmap in pared_cache.values()]
            LOGGER.debug(f'Reusing fieldmaps: {fieldmaps}')
            LOGGER.debug(f'Reusing references: {refs}')
            LOGGER.debug(f'Reusing coefficients: {coeffs}')

            fmap_buffers['fmap'].inputs.in1 = fieldmaps
            fmap_buffers['fmap_ref'].inputs.in1 = refs
            fmap_buffers['fmap_coeff'].inputs.in1 = coeffs

            # Note that masks are not emitted. The BOLD-fmap transforms cannot be
            # computed with precomputed fieldmaps until we either start emitting masks
            # or start skull-stripping references on the fly.
            fmap_buffers['fmap_mask'].inputs.in1 = [
                pared_cache[fmapid].get('mask', 'MISSING') for fmapid in pared_cache
            ]
            fmap_buffers['fmap_id'].inputs.in1 = list(pared_cache)
            fmap_buffers['sdc_method'].inputs.in1 = ['precomputed'] * len(pared_cache)

    # Estimators without precomputed fieldmaps
    if fmap_estimators:
        LOGGER.info(
            'B0 field inhomogeneity map will be estimated with the following '
            f'{len(fmap_estimators)} estimator(s): '
            f'{[e.method for e in fmap_estimators]}.'
        )

        from sdcflows import fieldmaps as fm
        from sdcflows.workflows.base import init_fmap_preproc_wf

        fallback_trt = config.workflow.fallback_total_readout_time
        try:
            fmap_wf = init_fmap_preproc_wf(
                use_metadata_estimates=fallback_trt == 'estimated',
                fallback_total_readout_time=fallback_trt
                if isinstance(fallback_trt, float)
                else None,
                debug='fieldmaps' in config.execution.debug,
                estimators=fmap_estimators,
                omp_nthreads=omp_nthreads,
                output_dir=output_dir,
                subject=subject_id,
                topup_config=config.execution.topup_config,
                sd_prior=False,  # No priors for infants yet
            )
        except RuntimeError:
            message = (
                'Missing readout time information. '
                'See documentation for `--fallback-total-readout-time`.'
            )
            config.loggers.workflow.critical(message, exc_info=True)
            sys.exit(os.EX_DATAERR)

        fmap_wf.__desc__ = f"""

Preprocessing of B<sub>0</sub> inhomogeneity mappings

: A total of {len(fmap_estimators)} fieldmaps were found available within the input
BIDS structure for this particular subject.
"""

        # Overwrite ``out_path_base`` of sdcflows's DataSinks
        for node in fmap_wf.list_node_names():
            if node.split('.')[-1].startswith('ds_'):
                fmap_wf.get_node(node).interface.out_path_base = ''

        workflow.connect([
            (fmap_wf, fmap_buffers[field], [
                # We get "sdc_method" as "method" from estimator workflows
                # All else stays the same, and no other sdc_ prefixes are used
                (f'outputnode.{field.removeprefix("sdc_")}', 'in2'),
            ])
            for field in fmap_buffers
        ])  # fmt:skip

        sdc_prior = config.workflow.sdc_prior
        fmap_select_std = None
        if sdc_prior is not None and any(
            estimator.method == fm.EstimatorType.ANAT for estimator in fmap_estimators
        ):
            from niworkflows.utils.spaces import Reference

            prior_space = Reference(*sdc_prior_space(sdc_prior)).fullname
            fmap_select_std = pe.Node(
                KeySelect(fields=['std2anat_xfm'], key=prior_space),
                name='fmap_select_std',
                run_without_submitting=True,
            )
            workflow.connect([
                (anat_fit_wf, fmap_select_std, [
                    ('outputnode.std2anat_xfm', 'std2anat_xfm'),
                    ('outputnode.template', 'keys'),
                ]),
            ])  # fmt:skip

        for estimator in fmap_estimators:
            LOGGER.info(
                f"""\
Setting-up fieldmap "{estimator.bids_id}" ({estimator.method}) with \
<{', '.join(s.path.name for s in estimator.sources)}>"""
            )

            # Mapped and phasediff can be connected internally by SDCFlows
            if estimator.method in (fm.EstimatorType.MAPPED, fm.EstimatorType.PHASEDIFF):
                continue

            suffices = [s.suffix for s in estimator.sources]

            if estimator.method == fm.EstimatorType.PEPOLAR:
                # "Sophisticated" PEPOLAR schemes should be run "manually" with SDCFlows
                # The following two cases are not considered sophisticated:
                # 1. All PEPOLAR entities are the same modality
                #    (typically, more than two EPI PE directions), or
                # 2. Two modalities are involved, with at most two images to pass
                #    into FSL TOPUP.
                if len(set(suffices)) == 1 or (
                    len(suffices) == 2 and all(suf in ('epi', 'bold', 'sbref') for suf in suffices)
                ):
                    wf_inputs = getattr(fmap_wf.inputs, f'in_{estimator.sanitized_id}')
                    wf_inputs.in_data = [str(s.path) for s in estimator.sources]
                    wf_inputs.metadata = [s.metadata for s in estimator.sources]
                else:
                    raise NotImplementedError('Sophisticated PEPOLAR schemes are unsupported.')

            elif estimator.method == fm.EstimatorType.ANAT:
                from sdcflows.workflows.fit.syn import init_syn_preprocessing_wf

                sources = [str(s.path) for s in estimator.sources if s.suffix in ('bold', 'sbref')]
                source_meta = [
                    s.metadata for s in estimator.sources if s.suffix in ('bold', 'sbref')
                ]
                prior_threshold = 3
                if fmap_select_std is not None:
                    prior_threshold = displacement_to_ppm(
                        config.workflow.sdc_prior_threshold,
                        sources[0],
                        source_meta[0],
                        fallback_trt=config.workflow.fallback_total_readout_time,
                    )
                    LOGGER.info(
                        'SyN-SDC prior <%s> thresholded at %.4g ppm (%g mm)',
                        estimator.bids_id,
                        prior_threshold,
                        config.workflow.sdc_prior_threshold,
                    )
                syn_preprocessing_wf = init_syn_preprocessing_wf(
                    omp_nthreads=omp_nthreads,
                    debug=config.execution.sloppy,
                    auto_bold_nss=True,
                    t1w_inversion=False,
                    sd_prior=fmap_select_std is not None,
                    atlas_threshold=prior_threshold,
                    name=f'syn_preprocessing_{estimator.sanitized_id}',
                )
                if fmap_select_std is not None:
                    use_template_prior(syn_preprocessing_wf, sdc_prior)
                    workflow.connect([
                        (fmap_select_std, syn_preprocessing_wf, [
                            ('std2anat_xfm', 'inputnode.std2anat_xfm'),
                        ]),
                    ])  # fmt:skip
                syn_preprocessing_wf.inputs.inputnode.in_epis = sources
                syn_preprocessing_wf.inputs.inputnode.in_meta = source_meta

                workflow.connect([
                    (anat_fit_wf, syn_preprocessing_wf, [
                        ('outputnode.anat_preproc', 'inputnode.in_anat'),
                        ('outputnode.anat_mask', 'inputnode.mask_anat'),
                    ]),
                    (syn_preprocessing_wf, fmap_wf, [
                        ('outputnode.epi_ref', f'in_{estimator.sanitized_id}.epi_ref'),
                        ('outputnode.epi_mask', f'in_{estimator.sanitized_id}.epi_mask'),
                        ('outputnode.anat_ref', f'in_{estimator.sanitized_id}.anat_ref'),
                        ('outputnode.anat_mask', f'in_{estimator.sanitized_id}.anat_mask'),
                        ('outputnode.sd_prior', f'in_{estimator.sanitized_id}.sd_prior'),
                    ]),
                ])  # fmt:skip

    # Append the functional section to the existing anatomical excerpt
    # That way we do not need to stream down the number of bold datasets
    func_pre_desc = f"""
Functional data preprocessing

: For each of the {len(bold_runs)} BOLD runs found per subject (across all
tasks and sessions), the following preprocessing was performed.
"""

    # Before initializing BOLD workflow, select/verify anatomical target for coregistration
    bold2anat_init = config.workflow.bold2anat_init
    if bold2anat_init in ('auto', 't2w'):
        has_t2w = subject_data['t2w'] or 't2w_preproc' in anat_images
        if bold2anat_init == 't2w' and not has_t2w:
            raise OSError(
                'A T2w image is expected for BOLD-to-anatomical coregistration and was not found'
            )
        bold2anat_init = 't2w' if has_t2w else 't1w'

    bold_coreg_level = config.workflow.bold_coreg_level

    if bold_coreg_level != 'run':
        # First check if common template is possible
        from nibabies.utils.bids import is_valid_bold_template

        if not is_valid_bold_template(bold_runs, estimator_map, config.execution.layout):
            bold_refs = '\n'.join(f'  - {listify(series)[0]}' for series in bold_runs)
            raise RuntimeError(
                'Error when creating BOLD coregistration template: '
                'Either only some runs have SDC applied, all are SDC-less '
                'runs but contain multiple phase-encoding directions, '
                'or the runs were acquired at differing voxel sizes.\n'
                f'BOLD runs:\n{bold_refs}'
            )

    functional_caches = []
    for bold_series in bold_runs:
        cache = {}
        if config.execution.derivatives:
            from nibabies.utils.derivatives import collect_func_derivatives

            cache = collect_func_derivatives(
                config.execution.derivatives.values(),
                extract_entities(bold_series),
                fieldmap_id=estimator_map.get(bold_series[0]),
            )

            if config.execution.copy_derivatives:
                from nibabies.utils.derivatives import copy_derivatives

                LOGGER.info('Copying found func derivatives into output directory')
                copy_derivatives(
                    derivs=cache,
                    outdir=config.execution.nibabies_dir,
                    modality='func',
                    subject_id=f'sub-{subject_id}',
                    session_id=f'ses-{session_id}' if session_id else None,
                    config_hash=config.execution.parameters_hash
                    if config.execution.output_layout == 'multiverse'
                    else None,
                )
        functional_caches.append(cache)

    # Coregister all BOLD run references to anatomical space. When every
    # run→template transform (and template reference) is available, the template
    # calculation can be skipped and reused for the run references.
    from nibabies.utils.derivatives import aggregate_coreg_precomputed

    coreg_precomputed = aggregate_coreg_precomputed(functional_caches, bold_coreg_level)

    # Unlike fMRIPrep, BBR is opt-in: infant reconstructions may lack the inputs it requires.
    # Header initialization has no affine step to fall back on, so it always implies BBR.
    use_bbr = 'bbr' in config.workflow.force or (
        bold2anat_init == 'header' and 'no-bbr' not in config.workflow.force
    )

    def _jacobian_for(fieldmap_id):
        if not fieldmap_id:
            return False
        if 'fmap-jacobian' in config.workflow.force:
            return True
        if 'fmap-jacobian' not in config.workflow.ignore:
            # Default behavior is to only use Jacobians for PEPOLAR fieldmaps
            est_type = estimator_types[fieldmap_id]
            return est_type == est_type.__class__.PEPOLAR
        return False

    bold_anat_coreg_wf = init_bold_anat_coreg_wf(
        bold_files=[series[0] for series in bold_runs],
        coreg_space=bold_coreg_level,
        bold2anat_dof=config.workflow.bold2anat_dof,
        bold2anat_init=bold2anat_init,
        use_bbr=use_bbr,
        freesurfer=recon_method is not None,
        omp_nthreads=omp_nthreads,
        mem_gb=2,  # Estimated
        sloppy=config.execution.sloppy,
        output_dir=config.execution.nibabies_dir,
        reference_anat=reference_anat,
        precomputed=coreg_precomputed,
        upsample=config.workflow.bold_coreg_upsample,
    )

    n_runs = len(bold_runs)
    merge_fit_boldrefs = pe.Node(
        niu.Merge(n_runs), name='merge_fit_boldrefs', run_without_submitting=True
    )

    workflow.connect([
        (anat_fit_wf, bold_anat_coreg_wf, [
            ('outputnode.anat_preproc', 'inputnode.anat_preproc'),
            ('outputnode.anat_mask', 'inputnode.anat_mask'),
            ('outputnode.anat_dseg', 'inputnode.anat_dseg'),
            # Undefined if --fs-no-reconall, but this is safe
            ('outputnode.subjects_dir', 'inputnode.subjects_dir'),
            ('outputnode.subject_id', 'inputnode.subject_id'),
            ('outputnode.fsnative2anat_xfm', 'inputnode.fsnative2anat_xfm'),
        ]),
        (merge_fit_boldrefs, bold_anat_coreg_wf, [('out', 'inputnode.run_boldrefs')]),
    ])  # fmt:skip

    for i, bold_series in enumerate(bold_runs):
        bold_file = bold_series[0]
        entities = extract_entities(bold_series)
        metadata = config.execution.layout.get_metadata(bold_file)
        fieldmap_id = estimator_map.get(bold_file)
        jacobian = _jacobian_for(fieldmap_id)

        bold_id = _get_wf_name(bold_file, None).removesuffix('_wf')

        functional_cache = functional_caches[i]

        # HMC, STC, SDC (within-run)
        bold_fit_wf = init_bold_fit_wf(
            bold_series=bold_series,
            precomputed=functional_cache,
            fieldmap_id=fieldmap_id,
            jacobian=jacobian,
            fallback_total_readout_time=config.workflow.fallback_total_readout_time,
            omp_nthreads=omp_nthreads,
            name=f'bold_fit_{bold_id}_wf',
        )
        bold_fit_wf.__desc__ = func_pre_desc + (bold_fit_wf.__desc__ or '')

        # Buffer for BOLD reference files regardless of `coreg_bolds`
        boldref_buffer = pe.Node(
            niu.IdentityInterface(
                fields=[
                    'bold_file',
                    'template2anat_xfm',
                    'run2template_xfm',
                    'template_boldref',
                    'run_boldref',
                    'run_mask',
                    'run2anat_xfm',
                    'boldref_template',
                ],
            ),
            name=f'boldref_buffer_{bold_id}',
        )
        boldref_buffer.inputs.bold_file = bold_file

        # Summary - used for func fit reports
        func_fit_summary = pe.Node(
            FunctionalSummary(
                distortion_correction='None',  # Can override with connection
                registration='FreeSurfer' if recon_method else 'FSL',
                registration_dof=config.workflow.bold2anat_dof,
                registration_init=bold2anat_init,
                pe_direction=metadata.get('PhaseEncodingDirection'),
                echo_idx=entities.get('echo', []),
                tr=metadata['RepetitionTime'],
                orientation=''.join(nb.aff2axcodes(nb.load(bold_file).affine)),
                dummy_scans=config.workflow.dummy_scans,
                bold_coreg_level=bold_coreg_level,
            ),
            name=f'func_fit_summary_{bold_id}',
            mem_gb=config.DEFAULT_MEMORY_MIN_GB,
            run_without_submitting=True,
        )

        func_fit_reports_wf = init_func_fit_reports_wf(
            reference_anat=reference_anat,
            sdc_correction=fieldmap_id is not None,
            output_dir=config.execution.output_dir,
            name=f'func_fit_reports_{bold_id}_wf',
        )

        workflow.connect([
            (bold_fit_wf, func_fit_summary, [
                ('outputnode.algo_dummy_scans', 'algo_dummy_scans'),
            ]),
            (func_fit_summary, func_fit_reports_wf, [
                ('out_report', 'inputnode.summary_report'),
            ]),
            (anat_fit_wf, func_fit_reports_wf, [
                ('outputnode.anat_preproc', 'inputnode.anat_preproc'),
                ('outputnode.anat_mask', 'inputnode.anat_mask'),
                ('outputnode.anat_dseg', 'inputnode.anat_dseg'),
                ('outputnode.subjects_dir', 'inputnode.subjects_dir'),
                ('outputnode.subject_id', 'inputnode.subject_id'),
            ]),
            (bold_fit_wf, func_fit_reports_wf, [
                ('outputnode.validation_report', 'inputnode.validation_report'),
                ('outputnode.sdc_boldref', 'inputnode.sdc_boldref'),
                ('outputnode.fieldmap', 'inputnode.fieldmap'),
                ('outputnode.run2fmap_xfm', 'inputnode.run2fmap_xfm'),
            ]),
            (boldref_buffer, func_fit_reports_wf, [
                ('bold_file', 'inputnode.source_file'),
                ('run_boldref', 'inputnode.run_boldref'),
                ('run_mask', 'inputnode.run_mask'),
                ('run2template_xfm', 'inputnode.run2template_xfm'),
                ('template2anat_xfm', 'inputnode.template2anat_xfm'),
            ]),
        ])  # fmt:skip

        if fieldmap_id:
            # Select fieldmap files relevant to this run
            fmap_select = pe.Node(
                KeySelect(
                    fields=['fmap', 'fmap_ref', 'fmap_coeff', 'fmap_mask', 'sdc_method'],
                    key=fieldmap_id,
                ),
                name=f'fmap_select_{bold_id}',
                run_without_submitting=True,
            )

            workflow.connect([
                (fmap_buffers['fmap'], fmap_select, [('out', 'fmap')]),
                (fmap_buffers['fmap_ref'], fmap_select, [('out', 'fmap_ref')]),
                (fmap_buffers['fmap_coeff'], fmap_select, [('out', 'fmap_coeff')]),
                (fmap_buffers['fmap_mask'], fmap_select, [('out', 'fmap_mask')]),
                (fmap_buffers['sdc_method'], fmap_select, [('out', 'sdc_method')]),
                (fmap_buffers['fmap_id'], fmap_select, [('out', 'keys')]),
                (fmap_select, bold_fit_wf, [
                    ('fmap_ref', 'inputnode.fmap_ref'),
                    ('fmap_coeff', 'inputnode.fmap_coeff'),
                    ('fmap_mask', 'inputnode.fmap_mask'),
                ]),
                (fmap_select, func_fit_summary, [
                    ('sdc_method', 'distortion_correction'),
                ]),
                (fmap_select, func_fit_reports_wf, [
                    ('fmap_ref', 'inputnode.fmap_ref'),
                ]),
            ])  # fmt:skip

        # Feed this run's fit reference/mask into the shared coregistration wf and
        # fan its matched per-run list outputs back into boldref_buffer.
        select_template_boldref = pe.Node(
            niu.Select(index=i),
            name=f'select_template_boldref_{bold_id}',
            run_without_submitting=True,
        )
        select_run2template = pe.Node(
            niu.Select(index=i), name=f'select_run2template_{bold_id}', run_without_submitting=True
        )
        select_template2anat = pe.Node(
            niu.Select(index=i),
            name=f'select_template2anat_{bold_id}',
            run_without_submitting=True,
        )
        select_run2anat = pe.Node(
            niu.Select(index=i), name=f'select_run2anat_{bold_id}', run_without_submitting=True
        )
        select_fallback = pe.Node(
            niu.Select(index=i), name=f'select_fallback_{bold_id}', run_without_submitting=True
        )

        workflow.connect([
            (bold_fit_wf, merge_fit_boldrefs, [('outputnode.run_boldref', f'in{i + 1}')]),
            # run_boldref/run_mask are the run's own fit outputs
            (bold_fit_wf, boldref_buffer, [
                ('outputnode.run_boldref', 'run_boldref'),
                ('outputnode.run_mask', 'run_mask'),
            ]),
            (bold_anat_coreg_wf, select_template_boldref, [('outputnode.template_boldrefs', 'inlist')]),
            (bold_anat_coreg_wf, select_run2template, [('outputnode.run2template_xfms', 'inlist')]),
            (bold_anat_coreg_wf, select_template2anat, [('outputnode.template2anat_xfms', 'inlist')]),
            (bold_anat_coreg_wf, select_run2anat, [('outputnode.run2anat_xfms', 'inlist')]),
            (bold_anat_coreg_wf, select_fallback, [('outputnode.fallbacks', 'inlist')]),
            (select_template_boldref, boldref_buffer, [('out', 'template_boldref')]),
            (select_run2template, boldref_buffer, [('out', 'run2template_xfm')]),
            (select_template2anat, boldref_buffer, [('out', 'template2anat_xfm')]),
            (select_run2anat, boldref_buffer, [('out', 'run2anat_xfm')]),
            (bold_anat_coreg_wf, boldref_buffer, [('outputnode.boldref_template', 'boldref_template')]),
            (select_fallback, func_fit_summary, [('out', 'fallback')]),
        ])  # fmt:skip

        if config.workflow.level == 'minimal':
            continue

        # Slice timing correction will be present in outputs
        func_fit_summary.inputs.slice_timing = (
            bool(metadata.get('SliceTiming')) and 'slicetiming' not in config.workflow.ignore
        )

        bold_apply_wf = init_bold_apply_wf(
            bold_series=bold_series,
            fieldmap_id=fieldmap_id,
            jacobian=jacobian,
            fallback_total_readout_time=config.workflow.fallback_total_readout_time,
            spaces=spaces,
            reference_anat=reference_anat,
            coreg_space=bold_coreg_level,
            tpms_from_aseg=tpms_from_aseg,
            name=f'bold_apply_{bold_id}_wf',
        )

        workflow.connect([
            (anat_fit_wf, bold_apply_wf, [
                ('outputnode.anat_preproc', 'inputnode.anat_preproc'),
                ('outputnode.anat_mask', 'inputnode.anat_mask'),
                ('outputnode.anat_dseg', 'inputnode.anat_dseg'),
                ('outputnode.anat_tpms', 'inputnode.anat_tpms'),
                ('outputnode.subjects_dir', 'inputnode.subjects_dir'),
                ('outputnode.subject_id', 'inputnode.subject_id'),
                ('outputnode.fsnative2anat_xfm', 'inputnode.fsnative2anat_xfm'),
                ('outputnode.white', 'inputnode.white'),
                ('outputnode.pial', 'inputnode.pial'),
                ('outputnode.midthickness', 'inputnode.midthickness'),
                ('outputnode.anat_ribbon', 'inputnode.anat_ribbon'),
                (f'outputnode.{reg_sphere}', 'inputnode.sphere_reg_fsLR'),
            ]),
            (bold_fit_wf, bold_apply_wf, [
                ('outputnode.hmc_boldref', 'inputnode.hmc_boldref'),
                ('outputnode.motion_xfm', 'inputnode.motion_xfm'),
                ('outputnode.run2fmap_xfm', 'inputnode.run2fmap_xfm'),
                ('outputnode.dummy_scans', 'inputnode.dummy_scans'),
            ]),
            (boldref_buffer, bold_apply_wf, [
                ('template2anat_xfm', 'inputnode.template2anat_xfm'),
                ('run2template_xfm', 'inputnode.run2template_xfm'),
                ('template_boldref', 'inputnode.template_boldref'),
                ('run_boldref', 'inputnode.run_boldref'),
                ('run_mask', 'inputnode.run_mask'),
                ('run2anat_xfm', 'inputnode.run2anat_xfm'),
                ('boldref_template', 'inputnode.boldref_template'),
            ]),
        ])  # fmt:skip

        if fieldmap_id:
            workflow.connect([
                (fmap_select, bold_apply_wf, [
                    ('fmap_ref', 'inputnode.fmap_ref'),
                    ('fmap_coeff', 'inputnode.fmap_coeff'),
                ]),
            ])  # fmt:skip

        if template_iterator_wf is not None:
            workflow.connect([
                (template_iterator_wf, bold_apply_wf, [
                    ('outputnode.space', 'inputnode.std_space'),
                    ('outputnode.resolution', 'inputnode.std_resolution'),
                    ('outputnode.cohort', 'inputnode.std_cohort'),
                    ('outputnode.std_t1w', 'inputnode.std_t1w'),
                    ('outputnode.std_mask', 'inputnode.std_mask'),
                    ('outputnode.anat2std_xfm', 'inputnode.anat2std_xfm'),
                ]),
            ])  # fmt:skip

        if select_MNIInfant_xfm is not None:
            workflow.connect([
                (select_MNIInfant_xfm, bold_apply_wf, [
                    ('std2anat_xfm', 'inputnode.mniinfant2anat_xfm'),
                    ('anat2std_xfm', 'inputnode.anat2mniinfant_xfm')
                ]),
            ])  # fmt:skip

        if config.workflow.cifti_output:
            workflow.connect([
                (anat_fit_wf, bold_apply_wf, [
                    ('outputnode.cortex_mask', 'inputnode.cortex_mask'),
                ]),
            ])  # fmt:skip
            if anat_apply_wf is not None:
                workflow.connect([
                    (anat_apply_wf, bold_apply_wf, [
                        ('outputnode.midthickness_fsLR', 'inputnode.midthickness_fsLR'),
                        ('outputnode.anat_aseg', 'inputnode.anat_aseg'),
                    ]),
                ])  # fmt:skip

    return configure_workflow(workflow)


def _subject_session_id(subject_id: str, session_id: str | None) -> str:
    """
    Combine a subject ID with a session ID (if available).

    >>> _subject_session_id('01', None)
    'sub-01'
    >>> _subject_session_id('sub-01', '01')
    'sub-01_ses-01'
    >>> _subject_session_id('01', 'ses-03')
    'sub-01_ses-03'
    """
    entities = []
    entities.append(f'sub-{subject_id}' if not subject_id.startswith('sub-') else subject_id)
    if session_id is not None:
        entities.append(f'ses-{session_id}' if not session_id.startswith('ses-') else session_id)
    return '_'.join(entities)


def configure_workflow(workflow: pe.Workflow) -> pe.Workflow:
    """
    Per-node configuration of a workflow once constructed.

    Specifically:
    - Alters DataSink nodes to write to output directory
    - Adds config hash to DataSink nodes if multiverse layout is requested
    - Compress SVG reportlets if requested and supported
    """
    compress = 'auto' if config.execution.compress_svgs else False
    for node in workflow._get_all_nodes():
        # Overwrite ``out_path_base`` of smriprep's DataSinks
        if node.name.startswith('ds_'):
            node.interface.out_path_base = ''
            node.interface.inputs.base_directory = config.execution.nibabies_dir

            if config.execution.output_layout == 'multiverse':
                node.interface.inputs.hash = config.execution.parameters_hash

        # Reportlet-generating nodes expose ``compress_report`` regardless of node name
        if 'compress_report' in node.interface.inputs.traits():
            node.interface.inputs.compress_report = compress
    return workflow


def init_workflow_spaces(execution_spaces: SpatialReferences, age_months: int):
    """
    Create output spaces at a per-subworkflow level.

    This address the case where a multi-session subject is run,
    and requires separate template cohorts.
    """
    from niworkflows.utils.spaces import Reference

    from nibabies.utils.misc import cohort_by_months

    spaces = deepcopy(execution_spaces)

    if age_months is None:
        raise RuntimeError('Participant age (in months) is required.')

    if not spaces.references:
        # Ensure age specific template is added if nothing is present
        cohort = cohort_by_months('MNIInfant', age_months)
        spaces.add(('MNIInfant', {'res': 'native', 'cohort': cohort}))
        LOGGER.debug('No references specified, MNIInfant:cohort-%s as default', cohort)

    if not spaces.is_cached():
        spaces.checkpoint()

    # Ensure one cohort of MNIInfant is always available as an internal space
    if not any(
        space.startswith('MNIInfant') for space in spaces.get_spaces(nonstandard=False, dim=(3,))
    ):
        cohort = cohort_by_months('MNIInfant', age_months)
        spaces.add(Reference('MNIInfant', {'cohort': cohort}))
        LOGGER.debug('Missing internal space, adding MNIInfant:cohort-%s', cohort)

    if config.workflow.sdc_prior is not None:
        space, spec = sdc_prior_space(config.workflow.sdc_prior)
        # Not last: the last MNIInfant reference becomes the registration intermediate.
        spaces.insert(0, Reference(space, spec), error=False)
        LOGGER.debug('Adding %s for the experimental SyN-SDC prior', space)

    if config.workflow.cifti_output:
        # CIFTI grayordinates to corresponding FSL-MNI resolutions.
        vol_res = '2' if config.workflow.cifti_output == '91k' else '1'
        spaces.add(Reference('MNI152NLin6Asym', {'res': vol_res}))
        # Ensure a non-native version of MNIInfant is added as a target
        cohort = cohort_by_months('MNIInfant', age_months)
        spaces.add(Reference('MNIInfant', {'cohort': cohort, 'res': vol_res}))
        LOGGER.debug(
            'Adding MNI152NLin6Asym:res-%s, MNIInfant:cohort-%s:res-%s',
            vol_res,
            cohort,
            vol_res,
        )

    LOGGER.debug('Workflow spaces: %s', spaces.get_spaces())
    if not any(
        space.startswith('MNIInfant') for space in spaces.get_spaces(nonstandard=False, dim=(3,))
    ):
        raise RuntimeError(
            'MNIInfant space is required but not found, likely due to a stale templateflow cache. '
            'Clear the cache (default: $HOME/.cache/templateflow) and retry.'
        )
    return spaces


def init_execution_spaces():
    """Initialize the spaces to be saved.

    Either invoked by ``--output-spaces``,
    or an empty :py:class:`~niworkflows.utils.spaces.SpatialReferences`
    """
    from niworkflows.utils.spaces import Reference, SpatialReferences

    spaces = config.execution.output_spaces or SpatialReferences()
    if not isinstance(spaces, SpatialReferences):
        spaces = SpatialReferences(
            [ref for s in spaces.split(' ') for ref in Reference.from_string(s)]
        )
    LOGGER.debug('Execution spaces: %s', spaces.get_spaces())
    return spaces


def map_fieldmap_estimation(
    layout: BIDSLayout,
    subject_id: str,
    session_id: str | list[str] | None,
    bold_data: list[list[str]],
    ignore_fieldmaps: bool,
    use_syn: bool | str,
    force_syn: bool,
    filters: dict | None,
) -> tuple[list, dict]:
    if not any((not ignore_fieldmaps, use_syn, force_syn)):
        return [], {}

    from sdcflows import fieldmaps as fm
    from sdcflows.utils.wrangler import find_estimators

    # In the case where fieldmaps are ignored and `--use-syn-sdc` is requested,
    # SDCFlows `find_estimators` still receives a full layout (which includes the fmap modality)
    # and will not calculate fmapless schemes.
    # Similarly, if fieldmaps are ignored and `--force syn-sdc` is requested,
    # `fmapless` should be set to True to ensure BOLD targets are found to be corrected.
    fmap_estimators = find_estimators(
        layout=layout,
        subject=subject_id,
        sessions=[session_id] if isinstance(session_id, str) else session_id,
        fmapless=bool(use_syn) or (ignore_fieldmaps and force_syn),
        force_fmapless=force_syn or (ignore_fieldmaps and use_syn),
        bids_filters=filters,
        anat_suffix=['T1w', 'T2w'],
    )

    if not fmap_estimators:
        if use_syn:
            message = (
                'Fieldmap-less (SyN) estimation was requested, but PhaseEncodingDirection '
                'information appears to be absent.'
            )
            LOGGER.error(message)
            if use_syn == 'error':
                raise ValueError(message)
        return [], {}

    if ignore_fieldmaps:
        if any(f.method == fm.EstimatorType.ANAT for f in fmap_estimators):
            LOGGER.info(
                'Option "--ignore fieldmaps" was set, but either "--use-syn-sdc" '
                'or "--force syn-sdc" were given, so fieldmap-less estimation will be executed.'
            )
            fmap_estimators = [f for f in fmap_estimators if f.method == fm.EstimatorType.ANAT]
        else:
            LOGGER.info('Ignoring fieldmaps - no estimators will be used.')
            return [], {}

    # Pare down estimators to those that are actually used
    # If fmap_estimators == [], all loops/comprehensions terminate immediately
    all_ids = {fmap.bids_id for fmap in fmap_estimators}
    bold_files = (bold_series[0] for bold_series in bold_data)

    all_estimators = {
        bold_file: [fmap_id for fmap_id in get_estimator(layout, bold_file) if fmap_id in all_ids]
        for bold_file in bold_files
    }

    for bold_file, estimator_key in all_estimators.items():
        if len(estimator_key) > 1:
            LOGGER.warning(
                f'Several fieldmaps <{", ".join(estimator_key)}> are '
                f"'IntendedFor' <{bold_file}>, using {estimator_key[0]}"
            )
            estimator_key[1:] = []

    # Final, 1-1 map, dropping uncorrected BOLD
    estimator_map = {
        bold_file: estimator_key[0]
        for bold_file, estimator_key in all_estimators.items()
        if estimator_key
    }

    fmap_estimators = [f for f in fmap_estimators if f.bids_id in estimator_map.values()]

    return fmap_estimators, estimator_map


def get_estimator(layout, fname):
    field_source = layout.get_metadata(fname).get('B0FieldSource')
    if isinstance(field_source, str):
        field_source = (field_source,)

    if field_source is None:
        import re
        from pathlib import Path

        from sdcflows.fieldmaps import get_identifier

        # Fallback to IntendedFor
        intended_rel = re.sub(r'^sub-[a-zA-Z0-9]*/', '', str(Path(fname).relative_to(layout.root)))
        field_source = get_identifier(intended_rel)

    return field_source


def use_template_prior(syn_preprocessing_wf, prior):
    """Swap SDCFlows' bundled MNI152 prior for a map already in the registered template.

    SDCFlows maps its atlas with ``[epi2anat, std2anat, atlas2MNI152NLin2009cAsym]``.
    A TemplateFlow-space map needs no atlas-to-template affine, so that last
    transform is dropped.
    """
    from nipype.interfaces.base import Undefined

    syn_preprocessing_wf.get_node('transform_list').inputs.in3 = Undefined
    prior2epi = syn_preprocessing_wf.get_node('prior2epi')
    prior2epi.inputs.input_image = str(prior)
    prior2epi.inputs.invert_transform_flags = [True, False]


def displacement_to_ppm(threshold_mm, bold_file, metadata, fallback_trt=None):
    """Express a displacement threshold as off-resonance (ppm) for one BOLD run.

    A field of ``f`` ppm displaces voxels by ``f * frequency_MHz * TRT_s`` voxels
    along the phase-encoding axis.
    """
    from sdcflows.utils.epimanip import get_trt

    trt = get_trt(
        metadata,
        in_file=bold_file,
        use_estimate=fallback_trt == 'estimated',
        fallback=fallback_trt if isinstance(fallback_trt, float) else None,
    )
    axis = 'ijk'.index(metadata['PhaseEncodingDirection'][0])
    voxel_mm = float(nb.load(bold_file).header.get_zooms()[axis])
    if metadata.get('ImagingFrequency'):
        frequency = float(metadata['ImagingFrequency'])
    elif metadata.get('MagneticFieldStrength'):
        frequency = float(metadata['MagneticFieldStrength']) * 42.577478518
    else:
        LOGGER.warning(
            'No ImagingFrequency or MagneticFieldStrength for <%s>; assuming 3 T', bold_file
        )
        frequency = 3 * 42.577478518
    return threshold_mm / (voxel_mm * trt * frequency)


def sdc_prior_space(prior) -> tuple[str, dict]:
    """Read the template (and cohort) a prior map lies in from its file name.

    >>> sdc_prior_space('/p/fmap_MNIInfant+4.nii.gz')
    ('MNIInfant', {'cohort': '4'})
    >>> sdc_prior_space('fmap_MNI152NLin2009cAsym.nii.gz')
    ('MNI152NLin2009cAsym', {})
    >>> sdc_prior_space('/p/tpl-MNIInfant_cohort-4_res-1_desc-sdprior_fieldmap.nii.gz')
    ('MNIInfant', {'cohort': '4'})
    >>> sdc_prior_space('fmap_atlas.nii.gz')
    Traceback (most recent call last):
    ValueError: ...
    """
    from pathlib import Path

    from templateflow.api import templates

    name = Path(prior).name.removesuffix('.gz').removesuffix('.nii')
    entities = dict(part.split('-', 1) for part in name.split('_') if '-' in part)
    if 'tpl' in entities:
        template, cohort = entities['tpl'], entities.get('cohort')
    else:
        template, _, cohort = name.removeprefix('fmap_').partition('+')
    if template not in templates():
        raise ValueError(
            'SyN-SDC prior must be named fmap_<template>[+<cohort>].nii.gz or '
            f'tpl-<template>[_cohort-<label>]_*.nii.gz: {prior}'
        )
    return template, {'cohort': cohort} if cohort else {}


def get_MNIInfant_key(spaces: SpatialReferences, res: str | int) -> str:
    """Parse spaces and return matching MNIInfant space, including cohort."""
    for ref in spaces.references:
        if ref.space == 'MNIInfant' and f'res-{res}' in str(ref):
            return ref.fullname

    raise KeyError(f'MNIInfant (resolution {res}) not found in SpatialReferences: {spaces}')


def _get_wf_name(bold_fname, prefix):
    """
    Derive the workflow name for supplied BOLD file.

    >>> _get_wf_name("/completely/made/up/path/sub-01_task-nback_bold.nii.gz", "bold")
    'bold_task_nback_wf'
    >>> _get_wf_name(
    ...     "/completely/made/up/path/sub-01_task-nback_run-01_echo-1_bold.nii.gz",
    ...     "preproc",
    ... )
    'preproc_task_nback_run_01_echo_1_wf'
    >>> _get_wf_name("/completely/made/up/path/sub-01_task-rest_acq-mb4+pf68th_bold.nii.gz", None)
    'task-rest_acq-mb4_pf68th_wf'

    """
    from nipype.utils.filemanip import split_filename

    fname = split_filename(bold_fname)[1]
    fname_sanitized = '_'.join(fname.split('_')[1:-1]).replace('+', '_')
    if prefix is None:
        return f'{fname_sanitized}_wf'
    return f'{prefix}_{fname_sanitized.replace("-", "_")}_wf'
