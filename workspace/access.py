"""
Access-scoping helpers for Galaxy datasets, histories, and BLAST runs.

NGPhylogeny talks to the backing Galaxy server through a single shared
API key (see galaxy.decorator.connection_galaxy). Every view that takes a
Galaxy dataset or history ID from the request must verify that it belongs
to a non-deleted WorkspaceHistory managed by NGPhylogeny on the active
Galaxy server before proxying file bytes, job parameters, provenance, or
job output.

Mutating/destructive actions on histories and BLAST runs additionally
require session or account ownership (or staff privileges).
"""
from django.http import Http404

from workspace.models import WorkspaceHistory


def is_managed_history(history_id, galaxy_server):
    """
    Return True iff history_id is a non-deleted NGPhylogeny WorkspaceHistory
    on galaxy_server.
    """
    if not history_id or galaxy_server is None:
        return False
    return WorkspaceHistory.objects.filter(
        history=history_id,
        galaxy_server=galaxy_server,
        deleted=False,
    ).exists()


def get_managed_dataset(gi, galaxy_server, file_id):
    """
    Fetch Galaxy dataset metadata for file_id and confirm that its parent
    history is a non-deleted NGPhylogeny WorkspaceHistory on galaxy_server.
    Raises Http404 otherwise so NGPhylogeny's shared Galaxy API key cannot
    be abused to proxy arbitrary datasets or jobs on the Galaxy server.
    """
    if not file_id:
        raise Http404("Dataset not found")
    data = gi.datasets.show_dataset(dataset_id=file_id)
    if not isinstance(data, dict):
        raise Http404("Dataset not found")
    if not is_managed_history(data.get('history_id'), galaxy_server):
        raise Http404("Dataset not found")
    return data


def can_modify_history(request, wsph):
    """
    Return True iff the caller is authorized to mutate or delete wsph:
    - staff / superuser,
    - the authenticated owner of wsph, or
    - a browser session that holds wsph.history in session['histories'].
    """
    if request is None or wsph is None:
        return False
    user = getattr(request, 'user', None)
    if user is not None and getattr(user, 'is_authenticated', False):
        if getattr(user, 'is_staff', False) or getattr(user, 'is_superuser', False):
            return True
        if wsph.user_id is not None and wsph.user_id == user.pk:
            return True
    session = getattr(request, 'session', None)
    if session is not None and wsph.history in (session.get('histories') or []):
        return True
    return False


def can_modify_blastrun(request, blastrun):
    """
    Return True iff the caller is authorized to mutate or delete blastrun
    (or its subjects): staff/superuser or a browser session containing the
    run's UUID in session['blastruns'].
    """
    if request is None or blastrun is None:
        return False
    user = getattr(request, 'user', None)
    if user is not None and getattr(user, 'is_authenticated', False):
        if getattr(user, 'is_staff', False) or getattr(user, 'is_superuser', False):
            return True
    session = getattr(request, 'session', None)
    if session is not None and str(blastrun.id) in (session.get('blastruns') or []):
        return True
    return False
