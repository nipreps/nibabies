# Usage

## The BIDS format

The *NiBabies* workflow takes as principal input the path of the dataset
that is to be processed.
The input dataset is required to be in valid
{abbr}`BIDS (The Brain Imaging Data Structure)` format,
and it must include at least one T1-weighted and
one T2-weighted structural image and
a BOLD series (unless using the `--anat-only` flag).

We highly recommend that you validate your dataset with the free, online
[BIDS Validator](http://bids-standard.github.io/bids-validator/).

### Participant Ages
*NiBabies* will attempt to automatically extract participant ages (in months) from the BIDS layout.
Specifically, these two files will be checked:
- [Sessions file](https://bids-specification.readthedocs.io/en/stable/03-modality-agnostic-files.html#sessions-file): `<bids-root>/<subject>/subject_sessions.tsv`
- [Participants file](https://bids-specification.readthedocs.io/en/stable/03-modality-agnostic-files.html#participants-file): `<bids-root>/participants.tsv`

Either file should include `age` (or if you wish to be more explicit: `age_months`) columns, and it is
recommended to have an accompanying JSON file to further describe these fields, and explicitly state the values are in months.

Age is used to choose the optimal surface reconstruction method when the flag `--surface-recon-method auto` is employed for surface reconstruction:

 - M-CRIB-S: 0-3 months old (only if T2w and segmentation in T2w space is present)
 - Infant FreeSurfer: 4-24 months old (or 0-24 months old if no T2w/T2w segmentation is present)
 - FreeSurfer (standard FreeSurfer developed from adult data): >24 months old

Some in-depth comparisons across different reconstruction methods can be found [here](./surface_comparisons.md).

## The FreeSurfer license

*NiBabies* uses FreeSurfer tools, which require a license to run.

To obtain a FreeSurfer license, simply register for free at https://surfer.nmr.mgh.harvard.edu/registration.html.

FreeSurfer will search for a license key file first using the `$FS_LICENSE` environment variable and then in the default path to the license key file (`$FREESURFER_HOME`/license.txt). If `$FS_LICENSE` is set, the [`nibabies-wrapper`](#using-the-nibabies-wrapper) will automatically handle setting the license within the container.
Otherwise, you will need to use the `--fs-license-file` flag to ensure the license is available.


## Example command

The exact command to run *NiBabies* depends on the [Installation](./installation.md) method.
The common parts of the command follow the
[BIDS-Apps](https://github.com/BIDS-Apps) definition.
Example:

```Shell
$ nibabies data/bids_root/ out/ participant -w work/ --participant-label 01
```

Further information about BIDS and BIDS-Apps can be found at the
[NiPreps portal](https://www.nipreps.org/apps/framework/).

## Command-Line Arguments
```{argparse}
:ref: nibabies.cli.parser._build_parser
:prog: nibabies
:nodefaultconst:
```

## More information on command-line arguments

At minimum, the following *positional* arguments are required.

- **`bids_dir`** - the root folder of a BIDS valid dataset.
- **`output_dir`** - folder to store outputs and reports.
- **`level`** - processing stage to be run, currently can only be `participant`.

However, as infant brains can vastly differ depending on age, providing the following arguments is highly recommended:

- **`--participant-label`** - participant ID

- **`--session-id`** - session ID

- **`--segmentation-atlases-dir`** - directory containing pre-labeled segmentations to use for Joint Label Fusion.

:::{admonition} Tip
:class: tip

The segmentation directory layout should consist of one or more template directories containing:
* A segmented and labeled NIfTI that includes `Segmentation` in the filename.
* A brainmasked T1w NIfTI that includes `T1w` in the filename.

:::

### BOLD coregistration level (`--bold-coreg-level`)

By default (`run`), each BOLD run is independently registered to the anatomical image.
The `session` option instead builds a session-wide mean BOLD template from all runs before
registering that template to the anatomical image.
This can improve BOLD-to-anatomical registration quality by averaging signal across runs
before coregistration.

This approach, and the upsampling described below, follow the within-individual
alignment strategy of the [iProc](https://github.com/harvard-nrg/iProc) pipeline.

The session-level pipeline follows five steps:

1. Head-motion correction (HMC) is applied per-volume within each run.
2. Susceptibility distortion correction (SDC) is applied to each run's BOLD reference image.
3. Each run's SDC-corrected boldref is upsampled and registered to a session-wide BOLD template space using FreeSurfer's `mri_robust_template`.
4. The template image is computed as the voxelwise median of the intensity-normalized run references, each resampled once from its acquired grid into the template space.
5. The session template is registered to the anatomical image.

:::{note}
Upsampling the run references improves spatial accuracy, but results in slower
template construction and larger BOLD reference outputs.
The template is isotropic at 1.2mm, or at the finest acquired voxel size if that
is smaller.
Acquisitions already isotropic at or finer than 1.2mm are left as acquired.
To disable the upsampling, use the `--no-bold-coreg-upsample` flag.
:::

The full transform chain applied during resampling is therefore (`<coreg>` is `run` or `session`):
`bold volume → run boldref (HMC) → <coreg> boldref (run→coreg) → anat (coreg→anat) → standard space (anat2std)`.

If `session` is selected, *NiBabies* first validates whether all runs can contribute to a common template.
If the data are incompatible (for example, when only some runs have SDC applied, when all runs are SDC-less but have mixed phase-encoding directions, or when the runs were acquired at differing voxel sizes), *NiBabies* raises an error identifying the offending runs.

### Dynamic fieldmaps (MEDIC)

Multi-echo BOLD runs with both magnitude and phase images can be corrected with
MEDIC ([Van et al., 2026](https://doi.org/10.1162/IMAG.a.1262)), which estimates one fieldmap per volume from the phase of the
BOLD series itself.
The run must have at least two echoes, each with a `part-mag` and a `part-phase`
image with matching `EchoTime`.
*NiBabies* processes multi-echo runs with three or more echoes.
For a run with two echoes, MEDIC still estimates the fieldmaps from both echoes,
and *NiBabies* processes each echo as a separate run corrected with those fieldmaps;
use `--echo-idx` to process only one of them.

To use MEDIC, give every echo of both parts of a run the same `B0FieldIdentifier`,
unique to that run.
Set `B0FieldSource` to that identifier on the `part-mag` images only, which are
the images to correct.
For example, for two runs:

```
sub-01/
  func/
    sub-01_task-rest_run-1_echo-1_part-mag_bold.json    {"B0FieldIdentifier": "medicrun1", "B0FieldSource": "medicrun1"}
    sub-01_task-rest_run-1_echo-1_part-phase_bold.json  {"B0FieldIdentifier": "medicrun1"}
    sub-01_task-rest_run-1_echo-2_part-mag_bold.json    {"B0FieldIdentifier": "medicrun1", "B0FieldSource": "medicrun1"}
    sub-01_task-rest_run-1_echo-2_part-phase_bold.json  {"B0FieldIdentifier": "medicrun1"}
    ...
    sub-01_task-rest_run-2_echo-1_part-mag_bold.json    {"B0FieldIdentifier": "medicrun2", "B0FieldSource": "medicrun2"}
    sub-01_task-rest_run-2_echo-1_part-phase_bold.json  {"B0FieldIdentifier": "medicrun2"}
    sub-01_task-rest_run-2_echo-2_part-mag_bold.json    {"B0FieldIdentifier": "medicrun2", "B0FieldSource": "medicrun2"}
    sub-01_task-rest_run-2_echo-2_part-phase_bold.json  {"B0FieldIdentifier": "medicrun2"}
    ...
```

Each volume's fieldmap is applied to that volume in the one-shot resampling of the
BOLD series, along with head-motion correction.
The fieldmap is on the grid of the BOLD series, so no fieldmap-to-BOLD registration
is computed.
The BOLD reference used for coregistration is corrected with the average of the
fieldmaps, after aligning each one to the reference with the head-motion transforms.

Intensities are not modulated by the Jacobian of the distortion by default; use
`--force fmap-jacobian` to enable it.
To disable MEDIC, use `--ignore medic`.

## Using the nibabies wrapper

The wrapper will generate a Docker or Singularity command line for you, print it out for reporting purposes, and then execute it without further action needed.
For installation instructions, please see [](installation.md#installing-the-nibabies-wrapper)

### Sample Docker usage

```
$ nibabies-wrapper docker /path/to/data /path/to/output participant --fs-license-file /usr/freesurfer/license.txt

RUNNING: docker run --rm -e DOCKER_VERSION_8395080871=20.10.6 -it -v /path/to/data:/data:ro \
-v /path/to/output:/out -v /usr/freesurfer/license.txt:/opt/freesurfer/license.txt:ro \
nipreps/nibabies:23.0.0 /data /out participant
...
```

:::{admonition} Docker usage warning
:class: warning

When using Docker, the wrapper will default to using the same version of `nibabies` as the wrapper.
This can be overridden by using the `-i` flag to specify a particular Docker image.
:::

### Sample Singularity usage

```
$ nibabies-wrapper singularity /path/to/data /path/to/output participant -i nibabies-23.0.0.sif --fs-license-file /usr/freesurfer/license.txt

RUNNING: singularity run --cleanenv -B /path/to/data:/data:ro \
-B /path/to/output:/out -B /usr/freesurfer/license.txt:/opt/freesurfer/license.txt:ro \
nibabies-23.0.0.sif /data /out participant
...
```

:::{admonition} Singularity usage warning
:class: warning

Note that the `-i` flag is required when using Singularity, and should be the path to the already built Singularity image file.
:::

## TemplateFlow

*NiBabies* uses [TemplateFlow](https://www.templateflow.org/) to fetch standard-space
templates and the transforms between them on demand. Downloaded files are cached in the
directory pointed to by the `TEMPLATEFLOW_HOME` environment variable, which defaults to
`$HOME/.cache/templateflow`.

Apptainer/Singularity bind mounts your home directory by default, so this cache generally
persists on the host across runs without any extra configuration. If you would rather keep
the cache in a dedicated location, or your setup does not mount `$HOME`, point
`TEMPLATEFLOW_HOME` at a host directory that you bind-mount into the container:

```shell
apptainer run \
    --env TEMPLATEFLOW_HOME=/opt/templateflow \
    -B /path/to/templateflow:/opt/templateflow \
    nibabies.sif \
    /data /out participant [OPTIONS]
```

The command-line interface of the nibabies wrapper
------------------------------------------------

```{argparse}
:ref: nibabies_wrapper.get_parser
:prog: nibabies-wrapper
:nodefault:
:nodefaultconst:
```
