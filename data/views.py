from urllib.error import HTTPError, URLError
from urllib.parse import urljoin
from urllib.request import urlopen, Request
import json

import tempfile
import requests
from django.http import StreamingHttpResponse
from django.http import HttpResponse
from django.http import JsonResponse
from django.shortcuts import render, redirect
from django.urls import reverse, reverse_lazy
from django.utils.decorators import method_decorator
from django.views.generic.edit import FormView
from .models import ExampleFile
from .forms import UploadForm
from . import seqfetch
from galaxy.decorator import connection_galaxy
from workspace.views import get_or_create_history
from blast.models import BlastRun
from utils import biofile
from utils.ratelimit import check_fetcher_rate_limit


def _open_galaxy_download_url(gi, dlurl):
    """
    Raw (non-bioblend) fetch of a dataset's actual file content, once
    show_dataset() has already succeeded and handed back a download_url
    (see CLAUDE.md's "x-api-key header" note on why this bypasses
    bioblend entirely). show_dataset() succeeding doesn't guarantee this
    still will: workspace.tasks.deleteoldgalaxyhistory() purges a
    history's actual files on Galaxy (delete_history(..., purge=True))
    while the dataset's own metadata row can remain queryable - and none
    of download_file/tree_visualization/export_to_itol have an ownership
    check, so an old dataset id stays directly reachable long after its
    real data is gone (a real production 500: urllib.error.HTTPError:
    HTTP Error 404: Not Found, uncaught). Raises HTTPError/URLError
    uncaught by design - callers render a clean error page instead.
    """
    url = urljoin(gi.base_url, dlurl)
    req = Request(url, headers={'x-api-key': gi.key})
    return urlopen(req)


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

        tmpfile = tempfile.NamedTemporaryFile()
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

        if history_id:
            self.history_id = history_id
        else:
            self.history_id = get_or_create_history(self.request)

        return self.request.galaxy.tools.upload_file(path=tmpfile.name, file_name=file.name, history_id=self.history_id)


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
    

@connection_galaxy
def download_file(request, file_id):
    """permet a l'utilisateur de telecharger le fichier grace a l'api"""
    gi = request.galaxy
    data = gi.datasets.show_dataset(dataset_id=file_id)
    name = "error"
    if isinstance(data, dict):
        dlurl = data.get('download_url')
        name = data.get('name')
        name = name.replace(" ","_")
        name = name + "." + data.get('file_ext')
        if not name:
            name = "download"
        if dlurl:
            try:
                response = _open_galaxy_download_url(gi, dlurl)
            except (HTTPError, URLError) as e:
                return _galaxy_download_error_response(request, e)
            # HttpResponse, not StreamingHttpResponse: response.read()
            # already reads the whole thing into memory, so there's no
            # actual streaming happening here - and passing bytes
            # straight to StreamingHttpResponse is broken under Python 3
            # regardless (iterating a bytes object yields ints, one per
            # byte, which StreamingHttpResponse then writes out each as
            # its own chunk - "Hello World" came out as
            # "721011081081113287111114108100", each byte's decimal
            # value concatenated, instead of the actual content).
            stream_response = HttpResponse(response.read())
            stream_response['Content-Disposition'] = 'attachment; filename=' + name
        else:
            stream_response = HttpResponse("No file download URL corresponds to the given dataset id " + file_id)

    else:
        stream_response = HttpResponse(data)
    return stream_response

@connection_galaxy
def display_raw(request, file_id):
    """Display file content to the web browser """
    stream_response = download_file(request, file_id)
    del stream_response['Content-Disposition']
    return stream_response


@connection_galaxy
def display_file(request, file_id):
    """Display file content to the web browser """
    gi = request.galaxy
    data = gi.datasets.show_dataset(dataset_id=file_id)
    if isinstance(data, dict):
        historyid = data.get('history_id')
        if historyid:
            if request.headers.get('x-requested-with') == 'XMLHttpRequest':
                return display_raw(request, file_id)
            else:
                return render(request, 'display.html', {'history_id': historyid})
    return render(request, 'error.html', {'errortitle': 'Error querying galaxy', 'errormessage': data})

@connection_galaxy
def display_params(request, file_id):
    """Display tool run parameters """
    gi = request.galaxy
    data = gi.datasets.show_dataset(dataset_id=file_id)
    if isinstance(data, dict):
        job_id = data.get('creating_job')
        if job_id:
            if request.headers.get('x-requested-with') == 'XMLHttpRequest':
                job = gi.jobs.show_job(job_id)
                return JsonResponse(job)
            else:
                return render(request, 'display_params.html', {'history_id': data.get('history_id')})
    return render(request, 'error.html', {'errortitle': 'Error querying galaxy', 'errormessage': data})

@connection_galaxy
def display_msa(request, file_id):
    """Display multiple alignment file content to the web browser """
    gi = request.galaxy
    data = gi.datasets.show_dataset(dataset_id=file_id)
    if isinstance(data, dict):
        historyid = data.get('history_id')
        if historyid:
            if request.headers.get('x-requested-with') == 'XMLHttpRequest':
                return display_raw(request, file_id)
            else:
                return render(request, 'msaviz/msa.html', {'history_id': historyid})
    return render(request, 'error.html', {'errortitle': 'Error querying galaxy', 'errormessage': data})


@connection_galaxy
def tree_visualization(request, file_id):

    gi = request.galaxy
    data = gi.datasets.show_dataset(dataset_id=file_id)
    if isinstance(data, dict):
        dlurl = data.get('download_url')
        historyid = data.get('history_id')
        if dlurl and historyid:
            try:
                response = _open_galaxy_download_url(gi, dlurl)
            except (HTTPError, URLError) as e:
                return _galaxy_download_error_response(request, e)
            # .decode(): the template embeds this in a JS string literal
            # via {{ newick_tree|escapejs }} (see treeviz/tree.html) -
            # passing raw bytes through, Django's template rendering
            # calls str() on it, which for bytes produces the Python
            # repr ("b'(A:0.1,B:0.2);\\n'", literal b-quote-backslash-n
            # and all) instead of the actual tree text, breaking every
            # tree visualization.
            return render(request,
                          template_name='treeviz/tree.html',
                          context={'newick_tree': response.read().decode('utf-8'),
                                   'history_id': historyid})
    return render(request, 'error.html', {'errortitle': 'Error querying galaxy', 'errormessage': data})


@connection_galaxy
def display_tree_msa(request, tree_id, msa_id):
    """Linked phylogenetic tree + tree-ordered multiple sequence alignment viewer."""
    gi = request.galaxy
    tree_data = gi.datasets.show_dataset(dataset_id=tree_id)
    msa_data = gi.datasets.show_dataset(dataset_id=msa_id)
    if isinstance(tree_data, dict) and isinstance(msa_data, dict):
        dlurl = tree_data.get('download_url')
        historyid = tree_data.get('history_id') or msa_data.get('history_id')
        if dlurl and historyid:
            try:
                response = _open_galaxy_download_url(gi, dlurl)
            except (HTTPError, URLError) as e:
                return _galaxy_download_error_response(request, e)
            return render(
                request,
                template_name='msaviz/tree_msa.html',
                context={
                    'newick_tree': response.read().decode('utf-8'),
                    'msa_raw_url': reverse('display_raw', kwargs={'file_id': msa_id}),
                    'tree_id': tree_id,
                    'msa_id': msa_id,
                    'tree_name': tree_data.get('name') or 'Phylogenetic tree',
                    'msa_name': msa_data.get('name') or 'Multiple sequence alignment',
                    'history_id': historyid,
                },
            )
    return render(request, 'error.html', {'errortitle': 'Error querying galaxy', 'errormessage': tree_data})


@connection_galaxy
def export_to_itol(request, file_id):
    # retrieve newick from galaxy server
    gi = request.galaxy
    data = gi.datasets.show_dataset(dataset_id=file_id)

    if isinstance(data, dict):
        dlurl = data.get('download_url')
        if dlurl:
            try:
                response = _open_galaxy_download_url(gi, dlurl)
            except (HTTPError, URLError) as e:
                return _galaxy_download_error_response(request, e)
            tmpfile = tempfile.NamedTemporaryFile()
            tmpfile.write(response.read())
            tmpfile.flush()
            # send file to itol server
            url_itol = 'https://itol.embl.de/upload.cgi'
            payload = {'tname': "", 'tfile': open(tmpfile.name, 'rb'), }
            r = requests.post(url_itol, files=payload)
            return redirect(r.url)
    return render(request, 'error.html', {'errortitle': 'Error querying galaxy', 'errormessage': data})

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
        stream_response = StreamingHttpResponse(open(example_file.upload.path).read())
        return stream_response

    return StreamingHttpResponse()

@connection_galaxy
def add_file_to_session(request, file_id):
    """
    Adds a Galaxy result file to the session,
    in order to use it in an other workflow
    then redirects to the history detail page
    """
    gi = request.galaxy
    data = gi.datasets.show_dataset(dataset_id=file_id)
    if isinstance(data, dict):
        if not request.session.get('files'):
            request.session['files']={}
        fdict = request.session['files']
        if file_id not in fdict:
            fdict[file_id]={'id': file_id, 'ext' : data.get('file_ext'), 'history' : data.get('history_id'), 'name': data.get('name')}
        return redirect('history_detail', history_id=data.get('history_id'))
    return render(request, 'error.html', {'errortitle': 'Error while adding file to session', 'errormessage': 'File id does not exist'})

@connection_galaxy
def remove_file_from_session(request, file_id):
    """
    Remove a Galaxy result file from the session
    """
    gi = request.galaxy
    data = gi.datasets.show_dataset(dataset_id=file_id)
    if isinstance(data, dict):
        if not request.session.get('files'):
            request.session['files'] = {}
        fdict = request.session['files']
        if file_id in fdict:
            del fdict[file_id]
        return redirect('history_detail', history_id=data.get('history_id'))
    return render(request, 'error.html', {'errortitle': 'Error while remove file from session', 'errormessage': 'File id does not exist'})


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
