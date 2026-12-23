"""
Access-scoping helpers for Galaxy datasets and histories.

NGPhylogeny talks to the backing Galaxy server through a single shared
API key (see galaxy.decorator.connection_galaxy). Every view that takes a
Galaxy dataset or history ID from the request must verify that it belongs
to a non-deleted WorkspaceHistory managed by NGPhylogeny on the active
Galaxy server before proxying file bytes, job parameters, provenance, or
job output.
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
