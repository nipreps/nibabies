import pytest

from nibabies.workflows.anatomical.segmentation import init_segmentation_wf


@pytest.fixture
def jlf_atlases(tmp_path):
    atlas_dir = tmp_path / 'atlases'
    for sub in ('01', '02'):
        sub_dir = atlas_dir / f'sub-{sub}'
        sub_dir.mkdir(parents=True)
        (sub_dir / f'sub-{sub}_desc-aseg_dseg.nii.gz').touch()
        (sub_dir / f'sub-{sub}_T2w.nii.gz').touch()
    return atlas_dir


def test_jlf_segmentation_wf(jlf_atlases):
    wf = init_segmentation_wf(sloppy=True, method='jlf', jlf_template_dir=jlf_atlases)

    jlf_wf = wf.get_node('jlf_wf')
    apply_template = jlf_wf.get_node('apply_template')
    assert sorted(apply_template.inputs.input_image) == sorted(
        str(p) for p in jlf_atlases.glob('sub-*/*_T2w.nii.gz')
    )

    graph = wf._create_flat_graph()
    names = {node.fullname.split('.')[-1] for node in graph.nodes}
    assert {'norm_templates', 'apply_template', 'apply_seg', 'jointfusion'} <= names


def test_jlf_requires_atlases():
    with pytest.raises(RuntimeError, match='template directory'):
        init_segmentation_wf(sloppy=True, method='jlf')
