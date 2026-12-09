from nibabel.optpkg import optional_package

from .. import __version__, config

migas, have_migas, _ = optional_package('migas')


def setup_migas(init_ping: bool = True):
    """
    Prepare the migas python client to communicate with a migas server, and track this run.

    If ``init_ping`` is ``True``, send an initial breadcrumb. Returns the tracker, which reports
    the exit status when used as a context manager around the run, or on termination by signal.
    If migas is not installed, returns a no-op context manager.
    """
    if not have_migas:
        from contextlib import nullcontext

        return nullcontext()

    # generate session UUID from generated run UUID
    session_id = None
    if config.execution.run_uuid:
        session_id = config.execution.run_uuid.split('_', 1)[-1]

    migas.setup(session_id=session_id)
    return migas.track(
        'nipreps/nibabies', __version__, error_handlers='nipype', init_ping=init_ping
    )
