from urllib.error import HTTPError, URLError
from urllib.parse import urljoin, urlsplit
from urllib.request import urlopen, Request
import io
import json
import re

import tempfile
import requests
from django.conf import settings
from django.http import HttpResponse
from django.http import JsonResponse
from django.shortcuts import render, redirect
from django.urls import reverse, reverse_lazy
from django.utils.decorators import method_decorator
from django.views.decorators.http import require_POST
from django.views.generic.edit import FormView
from .models import ExampleFile
from .forms import UploadForm
from . import seqfetch
from galaxy.decorator import connection_galaxy
from workspace.access import get_managed_dataset
from workspace.views import get_or_create_history
from blast.models import BlastRun
from utils import biofile
from utils.ratelimit import check_fetcher_rate_limit


MAX_DATASET_DOWNLOAD_BYTES = 100 * 1024 * 1024
MAX_DATASET_DISPLAY_BYTES = 25 * 1024 * 1024


def _open_galaxy_download_url(gi, dlurl):
    """
    Raw (non-bioblend) fetch of a dataset's actual file content, once
    get_managed_dataset() has already succeeded and handed back a download_url
    (see CLAUDE.md's "x-api-key header" note on why this bypasses
    bioblend entirely). Verifies the resolved URL stays on gi.base_url's
    origin before sending the Galaxy API key. Raises HTTPError/URLError
    uncaught by design - callers render a clean error page instead.
    """
    url = urljoin(gi.base_url, dlurl)
    base = urlsplit(gi.base_url)
    target = urlsplit(url)
    if (not target.scheme or not target.netloc
            or target.scheme != base.scheme or target.netloc != base.netloc):
        raise URLError("Download URL host mismatch")
    req = Request(url, headers={'x-api-key': gi.key})
    return urlopen(req, timeout=30)


def _sanitize_download_filename(name, ext):
    cleaned = re.sub(r'[^A-Za-z0-9._-]+', '_', (name or 'download').strip()).strip('._')
    if not cleaned:
        cleaned = 'download'
    ext_clean = re.sub(r'[^A-Za-z0-9]+', '', (ext or '').strip())
    if ext_clean and not cleaned.lower().endswith('.' + ext_clean.lower()):
        return '%s.%s' % (cleaned, ext_clean)
    return cleaned


def _sanitize_job_params(job):
    """
    Allowlist only the fields templates/display_params.html needs,
    avoiding leaking internal Galaxy job metadata (runner IDs, user
    emails, server paths/env, metrics, etc.) from gi.jobs.show_job().
    """
    if not isinstance(job, dict):
        return {'tool_id': '', 'params': {}, 'command_line': ''}
    raw_params = job.get('params')
    safe_params = {}
    if isinstance(raw_params, dict):
        for k, v in raw_params.items():
            if (k in ('__workflow_invocation_uuid__', 'chromInfo', 'dbkey')
                    or str(k).startswith('__')):
                continue
            safe_params[k] = v
    return {
        'tool_id': job.get('tool_id') or '',
        'params': safe_params,
        'command_line': job.get('command_line') or '',
    }


def _galaxy_download_error_response(request, exc):
    return render(request, 'error.html', {
        'errortitle': 'Error downloading file',
        'errormessage': 'This file is no longer available on the Galaxy '
                         'server (%s).' % exc})


class UploadMixin(object):
    def upload_content(self, content, history_id=None, name="pasted_data"):
        """
            send content into galaxy history: return galaxy response
        """
        if history_id:
            self.history_id = history_id
        else:
            self.history_id = get_or_create_history(self.request)

        # Rewrite sequence ids to something every downstream Galaxy
        # tool in the pipeline (MAFFT, PhyML/PhyML-SMS, newick_utilities'
        # nw_display, ...) will tokenize identically - see
        # biofile.sanitize_fasta_content's own docstring for the real
        # production bug this prevents from recurring, and
        # sanitize_sequence_content's for why this dispatches on
        # detected format rather than calling sanitize_fasta_content
        # directly (PHYLIP input is a real, supported path here too).
        content = biofile.sanitize_sequence_content(content)

        return self.request.galaxy.tools.paste_content(content=content, file_name=name,
                                                       history_id=self.history_id)

    def upload_file(self, file, history_id=None):
        """
            upload file into galaxy history: return galaxy response
        """
        if history_id:
            self.history_id = history_id
        else:
            self.history_id = get_or_create_history(self.request)

        with tempfile.NamedTemporaryFile() as tmpfile:
            for chunk in file.chunks():
                tmpfile.write(chunk)
            tmpfile.flush()

            # Same sanitization as upload_content() above - see
            # biofile.sanitize_sequence_content's own docstring.
            tmpfile.seek(0)
            sanitized = biofile.sanitize_sequence_content(tmpfile.read())
            tmpfile.seek(0)
            tmpfile.truncate()
            tmpfile.write(sanitized)
            tmpfile.flush()

            return self.request.galaxy.tools.upload_file(
                path=tmpfile.name, file_name=file.name, history_id=self.history_id)


@method_decorator(connection_galaxy, name="dispatch")
class UploadView(UploadMixin, FormView):
    """
       Upload file into Galaxy Server
    """

    template_name = 'upload_form.html'
    form_class = UploadForm
    success_url = reverse_lazy("home")

    # Add blast runs (id,name) to kwargs
    # Used by UploadForm to get blastruns ids
    def get_form_kwargs(self):
        kwargs = super(UploadView, self).get_form_kwargs()
        blastruns = []
        seen_ids = set()
        if self.request.session.get('blastruns'):
            for b in BlastRun.objects.filter(pk__in=self.request.session['blastruns'], deleted=False, status='F').order_by('-date').all():
                bid = str(b.id)
                blastruns.append((bid, b.query_id))
                seen_ids.add(bid)

        preselect_blast = (self.request.GET.get('blast') or '').strip()
        if preselect_blast:
            try:
                b = BlastRun.objects.filter(
                    pk=preselect_blast, deleted=False, status=BlastRun.FINISHED
                ).first()
            except Exception:
                b = None
            if b is not None:
                bid = str(b.id)
                if bid not in seen_ids:
                    blastruns.insert(0, (bid, b.query_id))
                    seen_ids.add(bid)
                initial = dict(kwargs.get('initial') or {})
                initial['blast_run'] = bid
                kwargs['initial'] = initial

        if blastruns:
            kwargs['blastruns'] = blastruns

        if self.request.session.get('files'):
            compatibleinputs = []
            for key, sf in self.request.session.get('files').items():
                if sf.get('ext') == 'fasta':
                    compatibleinputs.append(sf)
            kwargs['compatibleinputs'] = compatibleinputs

        return kwargs

    
    def form_valid(self, form):
        if form.cleaned_data.get('input_file') is not None:
            myfile = form.cleaned_data.get('input_file')
            outputs = self.upload_file(myfile)
        elif form.cleaned_data.get('pasted_text') is not None:
            p_content = form.cleaned_data['pasted_text']
            outputs = self.upload_content(p_content)
        elif form.cleaned_data.get('blast_run') is not None:
            # We treat blastrun id as fasta content
            b = BlastRun.objects.get(pk=form.cleaned_data.get('blast_run'))
            p_content = b.to_fasta()
            outputs = self.upload_content(p_content)

        self.success_url = reverse_lazy("history_detail", kwargs={'history_id': self.history_id}, )

        return super(UploadView, self).form_valid(form)
    

def measure_managed_galaxy_dataset(gi, galaxy_server, file_id):
    """
    Validate that file_id belongs to a managed NGPhylogeny history and,
    if downloadable, measure (nseq, length, seqaa) so Tool.rejection_reason()
    cannot be bypassed by passing an existing Galaxy dataset ID.
    """
    data = get_managed_dataset(gi, galaxy_server, file_id)
    dlurl = data.get('download_url')
    if not dlurl:
        return (0, 0, False)
    max_bytes = (
        getattr(settings, 'NGPHYLO_MAX_UPLOAD_MB', 50)
        + getattr(settings, 'UPLOAD_FORM_OVERHEAD_MB', 1)
    ) * 1024 * 1024
    try:
        response = _open_galaxy_download_url(gi, dlurl)
    except (HTTPError, URLError):
        raise ValueError("Could not verify selected session file size.")
    try:
        raw = response.read(max_bytes + 1)
    finally:
        response.close()
    if len(raw) > max_bytes:
        raise ValueError("Selected session file exceeds the maximum allowed size.")
    nseq, length, seqaa = biofile.valid_fasta(io.BytesIO(raw))
    if nseq > 0:
        return (nseq, length, seqaa)
    with tempfile.NamedTemporaryFile() as tmp:
        tmp.write(raw)
        tmp.flush()
        dtype = biofile.detect_type(tmp.name)
        if dtype in ('fasta', 'phylip'):
            return biofile.nb_sequences(tmp.name, dtype)
    return (0, 0, False)


def _fetch_managed_dataset_bytes(request, file_id, max_bytes=MAX_DATASET_DOWNLOAD_BYTES):
    gi = request.galaxy
    data = get_managed_dataset(gi, request.galaxy_server, file_id)
    dlurl = data.get('download_url')
    if not dlurl:
        return data, None, HttpResponse(
            "No file download URL corresponds to the given dataset.",
            content_type='text/plain; charset=utf-8',
            status=404,
        )
    try:
        response = _open_galaxy_download_url(gi, dlurl)
    except (HTTPError, URLError) as e:
        return data, None, _galaxy_download_error_response(request, e)
    try:
        payload = response.read(max_bytes + 1)
    finally:
        response.close()
    if len(payload) > max_bytes:
        return data, None, HttpResponse(
            "Dataset exceeds the maximum size allowed for this operation.",
            content_type='text/plain; charset=utf-8',
            status=413,
        )
    return data, payload, None


@connection_galaxy
def download_file(request, file_id):
    """Allow the user to download a managed Galaxy dataset."""
    data, payload, error_response = _fetch_managed_dataset_bytes(request, file_id)
    if error_response is not None:
        return error_response
    safe_name = _sanitize_download_filename(data.get('name'), data.get('file_ext'))
    # HttpResponse, not StreamingHttpResponse: payload is already bytes in
    # memory, and iterating bytes in Python 3 yields ints rather than chunks.
    stream_response = HttpResponse(payload, content_type='application/octet-stream')
    stream_response['Content-Disposition'] = 'attachment; filename="%s"' % safe_name
    stream_response['X-Content-Type-Options'] = 'nosniff'
    return stream_response


@connection_galaxy
def display_raw(request, file_id):
    """Display raw dataset content safely as sandboxed plain text."""
    _, payload, error_response = _fetch_managed_dataset_bytes(
        request, file_id, max_bytes=MAX_DATASET_DISPLAY_BYTES)
    if error_response is not None:
        return error_response
    stream_response = HttpResponse(payload, content_type='text/plain; charset=utf-8')
    stream_response['X-Content-Type-Options'] = 'nosniff'
    stream_response['Content-Security-Policy'] = "default-src 'none'; sandbox"
    return stream_response


@connection_galaxy
def display_file(request, file_id):
    """Display file content to the web browser """
    gi = request.galaxy
    data = get_managed_dataset(gi, request.galaxy_server, file_id)
    historyid = data.get('history_id')
    if request.headers.get('x-requested-with') == 'XMLHttpRequest':
        return display_raw(request, file_id)
    return render(request, 'display.html', {'history_id': historyid})


@connection_galaxy
def display_params(request, file_id):
    """Display tool run parameters """
    gi = request.galaxy
    data = get_managed_dataset(gi, request.galaxy_server, file_id)
    job_id = data.get('creating_job')
    if job_id:
        if request.headers.get('x-requested-with') == 'XMLHttpRequest':
            job = gi.jobs.show_job(job_id)
            return JsonResponse(_sanitize_job_params(job))
        else:
            return render(request, 'display_params.html', {'history_id': data.get('history_id')})
    return render(request, 'error.html', {
        'errortitle': 'Error querying galaxy',
        'errormessage': 'No job parameters are available for this dataset.',
    })


@connection_galaxy
def display_msa(request, file_id):
    """Display multiple alignment file content to the web browser """
    gi = request.galaxy
    data = get_managed_dataset(gi, request.galaxy_server, file_id)
    historyid = data.get('history_id')
    if request.headers.get('x-requested-with') == 'XMLHttpRequest':
        return display_raw(request, file_id)
    return render(request, 'msaviz/msa.html', {'history_id': historyid})


@connection_galaxy
def tree_visualization(request, file_id):

    gi = request.galaxy
    data = get_managed_dataset(gi, request.galaxy_server, file_id)
    dlurl = data.get('download_url')
    historyid = data.get('history_id')
    if dlurl and historyid:
        try:
            response = _open_galaxy_download_url(gi, dlurl)
        except (HTTPError, URLError) as e:
            return _galaxy_download_error_response(request, e)
        try:
            raw_tree = response.read(MAX_DATASET_DISPLAY_BYTES + 1)
        finally:
            response.close()
        if len(raw_tree) > MAX_DATASET_DISPLAY_BYTES:
            return HttpResponse(
                "Tree dataset exceeds the maximum size allowed for visualization.",
                content_type='text/plain; charset=utf-8',
                status=413,
            )
        # .decode(): the template embeds this in a JS string literal
        # via {{ newick_tree|escapejs }} (see treeviz/tree.html).
        return render(request,
                      template_name='treeviz/tree.html',
                      context={'newick_tree': raw_tree.decode('utf-8', errors='replace'),
                               'history_id': historyid})
    return render(request, 'error.html', {
        'errortitle': 'Error querying galaxy',
        'errormessage': 'No downloadable tree file is available for this dataset.',
    })


@connection_galaxy
def display_tree_msa(request, tree_id, msa_id):
    """Linked phylogenetic tree + tree-ordered multiple sequence alignment viewer."""
    gi = request.galaxy
    tree_data = get_managed_dataset(gi, request.galaxy_server, tree_id)
    msa_data = get_managed_dataset(gi, request.galaxy_server, msa_id)
    dlurl = tree_data.get('download_url')
    historyid = tree_data.get('history_id') or msa_data.get('history_id')
    if dlurl and historyid:
        try:
            response = _open_galaxy_download_url(gi, dlurl)
        except (HTTPError, URLError) as e:
            return _galaxy_download_error_response(request, e)
        try:
            raw_tree = response.read(MAX_DATASET_DISPLAY_BYTES + 1)
        finally:
            response.close()
        if len(raw_tree) > MAX_DATASET_DISPLAY_BYTES:
            return HttpResponse(
                "Tree dataset exceeds the maximum size allowed for visualization.",
                content_type='text/plain; charset=utf-8',
                status=413,
            )
        return render(
            request,
            template_name='msaviz/tree_msa.html',
            context={
                'newick_tree': raw_tree.decode('utf-8', errors='replace'),
                'msa_raw_url': reverse('display_raw', kwargs={'file_id': msa_id}),
                'tree_id': tree_id,
                'msa_id': msa_id,
                'tree_name': tree_data.get('name') or 'Phylogenetic tree',
                'msa_name': msa_data.get('name') or 'Multiple sequence alignment',
                'history_id': historyid,
            },
        )
    return render(request, 'error.html', {
        'errortitle': 'Error querying galaxy',
        'errormessage': 'No downloadable tree file is available for this dataset.',
    })


ALLOWED_ITOL_HOSTS = frozenset({'itol.embl.de', 'www.itol.embl.de'})


@require_POST
@connection_galaxy
def export_to_itol(request, file_id):
    # retrieve newick from galaxy server
    gi = request.galaxy
    data = get_managed_dataset(gi, request.galaxy_server, file_id)
    dlurl = data.get('download_url')
    if dlurl:
        try:
            response = _open_galaxy_download_url(gi, dlurl)
        except (HTTPError, URLError) as e:
            return _galaxy_download_error_response(request, e)
        try:
            raw_tree = response.read(MAX_DATASET_DISPLAY_BYTES + 1)
        finally:
            response.close()
        if len(raw_tree) > MAX_DATASET_DISPLAY_BYTES:
            return HttpResponse(
                "Tree dataset exceeds the maximum size allowed for export.",
                content_type='text/plain; charset=utf-8',
                status=413,
            )
        with tempfile.NamedTemporaryFile() as tmpfile:
            tmpfile.write(raw_tree)
            tmpfile.flush()
            # send file to itol server
            url_itol = 'https://itol.embl.de/upload.cgi'
            with open(tmpfile.name, 'rb') as fh:
                r = requests.post(url_itol, files={'tname': "", 'tfile': fh}, timeout=30)
            target = urlsplit(r.url)
            if target.scheme not in ('http', 'https') or target.hostname not in ALLOWED_ITOL_HOSTS:
                return render(request, 'error.html', {
                    'errortitle': 'Error exporting to iTOL',
                    'errormessage': 'Unexpected redirect received from iTOL.',
                }, status=502)
            return redirect(r.url)
    return render(request, 'error.html', {
        'errortitle': 'Error querying galaxy',
        'errormessage': 'No downloadable tree file is available for this dataset.',
    })

def get_example(request):
    """return example file according to ext_file found """

    tool_id = ''
    if request.POST:
        # ext_file = ast.literal_eval((request.POST.get('ext_file', [])))
        tool_id = request.POST.get('tool_id', '')
        tool_input = request.POST.get('input_name', '')
    if tool_id and tool_input:
        example_file = ExampleFile.objects.filter(toolinputdata__tool_id=tool_id,
                                                  toolinputdata__name=tool_input).first()
    else:
        ext_file = request.GET.get('ext_file')
        example_file = ExampleFile.objects.filter(ext=ext_file).first()

    if example_file:
        with open(example_file.upload.path, 'rb') as fh:
            return HttpResponse(fh.read(), content_type='text/plain; charset=utf-8')

    return HttpResponse('', content_type='text/plain; charset=utf-8')

@require_POST
@connection_galaxy
def add_file_to_session(request, file_id):
    """
    Adds a Galaxy result file to the session,
    in order to use it in an other workflow
    then redirects to the history detail page
    """
    gi = request.galaxy
    data = get_managed_dataset(gi, request.galaxy_server, file_id)
    if not request.session.get('files'):
        request.session['files'] = {}
    fdict = request.session['files']
    if file_id not in fdict:
        fdict[file_id] = {
            'id': file_id,
            'ext': data.get('file_ext'),
            'history': data.get('history_id'),
            'name': data.get('name'),
        }
        request.session.modified = True
    return redirect('history_detail', history_id=data.get('history_id'))


@require_POST
@connection_galaxy
def remove_file_from_session(request, file_id):
    """
    Remove a Galaxy result file from the session
    """
    gi = request.galaxy
    data = get_managed_dataset(gi, request.galaxy_server, file_id)
    if not request.session.get('files'):
        request.session['files'] = {}
    fdict = request.session['files']
    if file_id in fdict:
        del fdict[file_id]
        request.session.modified = True
    return redirect('history_detail', history_id=data.get('history_id'))


def _fetcher_rate_limited_response(request):
    allowed, retry_after = check_fetcher_rate_limit(request)
    if allowed:
        return None
    resp = JsonResponse(
        {'error': 'Too many sequence lookup requests. Please wait a moment and try again.'},
        status=429,
    )
    resp['Retry-After'] = str(retry_after)
    return resp


def fetch_accession_view(request):
    """Fetch one or more sequences by NCBI/UniProt accession as JSON."""
    limited = _fetcher_rate_limited_response(request)
    if limited is not None:
        return limited
    raw = request.GET.get('q', '')
    if not raw.strip():
        return JsonResponse({'fasta': '', 'fetched': [], 'not_found': [], 'error': 'Please enter at least one accession.'}, status=400)
    try:
        max_items = min(int(request.GET.get('max', seqfetch.MAX_ACCESSIONS)), seqfetch.MAX_ACCESSIONS)
    except ValueError:
        max_items = seqfetch.MAX_ACCESSIONS
    result = seqfetch.fetch_accessions(raw, max_items=max(1, max_items))
    return JsonResponse(result)


def orthodb_search_view(request):
    """Search OrthoDB orthologous groups by gene name and optional taxonomy level."""
    limited = _fetcher_rate_limited_response(request)
    if limited is not None:
        return limited
    query = request.GET.get('query', '')
    level = request.GET.get('level', '')
    result = seqfetch.search_orthodb_groups(query, level=level)
    return JsonResponse(result)


def orthodb_fasta_view(request):
    """Fetch FASTA sequences for an OrthoDB group ID."""
    limited = _fetcher_rate_limited_response(request)
    if limited is not None:
        return limited
    group_id = request.GET.get('id', '')
    one_per_species = request.GET.get('one_per_species', '1') not in ('0', 'false', 'False')
    try:
        max_seqs = int(request.GET.get('max_seqs', 60))
    except ValueError:
        max_seqs = 60
    result = seqfetch.fetch_orthodb_fasta(group_id, one_per_species=one_per_species, max_seqs=max_seqs)
    status = 400 if result.get('error') and not result.get('fasta') else 200
    return JsonResponse(result, status=status)
