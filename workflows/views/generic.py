import logging
import uuid

from django.urls import reverse_lazy
from django.http import HttpResponse, HttpResponseRedirect
from django.shortcuts import render
from django.utils.decorators import method_decorator
from django.utils.functional import cached_property
from django.views.generic import ListView, DetailView
from django.shortcuts import get_object_or_404
from django.views.generic.base import RedirectView
from django.db.models import Q

from data.views import UploadView, measure_managed_galaxy_dataset
from galaxy.decorator import connection_galaxy
from workflows.models import Workflow, WorkflowStepInformation
from workspace.views import create_history, delete_history
from tools.models import Tool
from blast.models import BlastRun
from workspace.tasks import initializeworkspacejob

import tempfile
from io import StringIO

from utils import biofile
from utils.antispam import HONEYPOT_FIELD
from utils.ratelimit import (
    check_rate_limit, check_submission_quota, client_ip, record_submission)

logger = logging.getLogger(__name__)


def galaxy_unavailable_response(request, exception=None):
    """
    A plain, friendly 503 page instead of a 500 - called by
    GalaxyUnavailableMiddleware whenever a request's Galaxy call fails
    with a real outage (see galaxy.outage.is_galaxy_outage). NGPhylogeny.fr
    does no computation of its own (see CLAUDE.md's "What this is") - a
    Galaxy outage genuinely means these pages can't be shown at all, so
    this isn't a bug to recover from, just a clearer response than the
    generic templates/500.html for a case that's expected to happen and
    resolve on its own.
    """
    if exception is not None:
        logger.warning(
            "Galaxy server unreachable while serving %s (%s: %.300s)",
            request.path, type(exception).__name__, exception)
    else:
        logger.warning(
            "Galaxy server unreachable while serving %s", request.path)
    return render(
        request, 'workflows/galaxy_unavailable.html', status=503)


@method_decorator(connection_galaxy, name="dispatch")
class WorkflowListView(ListView):
    """
    Generic class-based ListView
    """
    model = Workflow
    context_object_name = "workflow_list"
    template_name = 'workflows/workflows_list.html'

    @cached_property
    def workflow_list(self):
        gi = self.request.galaxy
        workflow_queryset = Workflow.objects.filter(
            galaxy_server__current=True).filter(category='base').select_related()

        for workflow in workflow_queryset:
            workflow.fetch_details(gi, self.restricted_toolset)
        return workflow_queryset

    def get_queryset(self):
        return self.workflow_list


@method_decorator(connection_galaxy, name="dispatch")
class WorkflowFormView(UploadView, DetailView):
    """
    Generic Workflow form view, upload one file and run workflow
    """
    #model = Workflow
    template_name = 'workflows/workflows_form.html'
    restricted_toolset = None

    def get_context_data(self, **kwargs):
        gi = self.request.galaxy
        context = super(WorkflowFormView, self).get_context_data(**kwargs)
        # get workflows
        wk = self.get_object()
        wk.fetch_details(gi, self.restricted_toolset)
        if context.get('form') is None:
            context['form'] = UploadView.form()
        if hasattr(wk, 'json'):
            # parse galaxy workflow json information
            context["inputs"] = list(wk.json['inputs'].keys())
            # add workfow galaxy information
            context["steps"] = WorkflowStepInformation(
                wk.json, tools=self.restricted_toolset,
            ).steps_tooldict
        context["workflow"] = wk
        return context

    def post(self, request, *args, **kwargs):
        # determines which form is being submitted
        # uses the name of the form's submit button
        form = self.get_form()
        # validate
        if form.is_valid():
            return self.form_valid(form)
        else:
            return self.form_invalid(form)

    def form_valid(self, form):
        if form.cleaned_data.get(HONEYPOT_FIELD):
            form.add_error(
                None, "We couldn't verify this submission. Please try again.")
            return self.form_invalid(form)
        quota_ok, quota_err = check_submission_quota(self.request)
        if not quota_ok:
            form.add_error(None, quota_err)
            return self.form_invalid(form)

        gi = self.request.galaxy
        wk = self.get_object()
        workflow = wk.duplicate(gi)
        workflow.fetch_details(gi, self.restricted_toolset)
        workflow.save()
        # create new history
    
        # upload user file or pasted content
        submitted_file = form.cleaned_data.get('input_file')
        pasted_text = form.cleaned_data.get('pasted_text')
        blast_run   = form.cleaned_data.get('blast_run')
        galaxy_file = form.cleaned_data.get("galaxyfile")
        nseq = 0
        length=0
        seqaa=False
        
        file_id = ""
        # We check that all the tools of the workflow oneclick are allowed to
        # run on this size of data
        if submitted_file:
            submitted_file.seek(0)
            nseq, length, seqaa = biofile.valid_fasta(submitted_file)
            submitted_file.seek(0)
        elif pasted_text:
            nseq, length, seqaa = biofile.valid_fasta(StringIO(str(pasted_text)))
        elif blast_run != '--':
            b = None
            try:
                uuid.UUID(str(blast_run))
                b = BlastRun.objects.filter(
                    pk=blast_run, deleted=False, status=BlastRun.FINISHED
                ).first()
            except (ValueError, TypeError):
                b = None
            if b is None:
                form.add_error('input_file', "Selected BLAST run is not available.")
                workflow.delete_from_galaxy(gi)
                return self.form_invalid(form)
            nseq, length, seqaa = biofile.valid_fasta(StringIO(str(b.to_fasta())))
        elif galaxy_file != "--":
            if galaxy_file not in (self.request.session.get('files') or {}):
                form.add_error(
                    'input_file', "Selected session file is not available in your session.")
                workflow.delete_from_galaxy(gi)
                return self.form_invalid(form)
            try:
                nseq, length, seqaa = measure_managed_galaxy_dataset(
                    gi, self.request.galaxy_server, galaxy_file)
            except Exception as exc:
                form.add_error('input_file', str(exc))
                workflow.delete_from_galaxy(gi)
                return self.form_invalid(form)
            file_id = galaxy_file
        else:
            form.add_error(
                'input_file',"No input file given")
            workflow.delete_from_galaxy(gi)
            return self.form_invalid(form)

        if submitted_file or pasted_text or blast_run != '--':
            if nseq == 0 :
                form.add_error(
                    'input_file', "Input file format is not FASTA or file is empty")
                workflow.delete_from_galaxy(gi)
                return self.form_invalid(form)
            elif nseq <= 3:
                form.add_error(
                    'input_file',"Input file should contain more than 3 sequences")
                workflow.delete_from_galaxy(gi)
                return self.form_invalid(form)
            
        for k,v in workflow.json.get('steps',dict()).items():
             tid = v.get('tool_id',None)
             if tid :
                 t = Tool.objects.get(id_galaxy=tid)
                 reason = t.rejection_reason(nseq, length, -1, seqaa)
                 if reason:
                     form.add_error(
                         'input_file',
                         "Input data is too large for the workflow (%s): %s" % (t.name, reason))
                     workflow.delete_from_galaxy(gi)
                     return self.form_invalid(form)

        wksph = create_history(
            self.request,
            name="NGPhylogeny Analyse - " + workflow.name,
            wf_category="OneClick",
            wf_steps=workflow.tooldesc,
        )

        if submitted_file:
            u_file = self.upload_file(submitted_file, wksph.history)
            file_id = u_file.get('outputs')[0].get('id')
        # or upload user pasted content
        elif pasted_text:
            u_file = self.upload_content(pasted_text)
            file_id = u_file.get('outputs')[0].get('id')
        elif blast_run != '--':
            u_file = self.upload_content(b.to_fasta(),name="Blast_%s_%s" % (b.query_id,str(blast_run)))
            file_id = u_file.get('outputs')[0].get('id')
        # else if galaxy: : file_id is already set
        
        i_input = list(workflow.json['inputs'].keys())[0]
        
        # input file
        dataset_map = dict()
        dataset_map[i_input] = {'id': file_id, 'src': 'hda'}
        try:
            # run workflow
            # run_workflow() (dataset_map=...) was removed from
            # bioblend; invoke_workflow() (inputs=...) is the direct
            # replacement - same role, new name - matching the
            # invoke_workflow() call already used for the advanced/a
            # la carte flow in workflows/views/wkadvanced.py.
            self.outputs = gi.workflows.invoke_workflow(
                workflow_id=workflow.id_galaxy,
                history_id=wksph.history,
                inputs=dataset_map,
                allow_tool_state_corrections=True,
            )
        except Exception as galaxy_exception:
            workflow.delete_from_galaxy(gi)
            delete_history(self.request, wksph.history)
            raise galaxy_exception
        #finally:
        #    workflow.delete(gi)
        self.success_url = reverse_lazy("history_detail", kwargs={
                                        'history_id': wksph.history}, )
        # Start monitoring
        wksph.monitored = True
        wksph.workflow = workflow
        initializeworkspacejob.delay(wksph.history)
        wksph.save()
        record_submission(self.request)
        return HttpResponseRedirect(self.get_success_url())


@method_decorator(connection_galaxy, name="dispatch")
class RerunWorkflow(RedirectView):
    """
    POST-only workflow duplication (prevents unauthenticated GET flooding
    and CSRF duplication of Galaxy workflows).
    """
    http_method_names = ['post']
    permanent = False
    query_string = True
    pattern_name = 'workflow_maker_form'

    def post(self, request, *args, **kwargs):
        allowed, _, retry_after = check_rate_limit(
            'workflow_rerun', client_ip(request), 20, 3600, increment=True)
        if not allowed:
            resp = HttpResponse(
                "Too many workflow reuse requests. Please try again later.",
                content_type='text/plain; charset=utf-8',
                status=429,
            )
            resp['Retry-After'] = str(retry_after)
            return resp
        return super().post(request, *args, **kwargs)

    # We duplicate the workflow and go to the workflow maker form
    def get_redirect_url(self, *args, **kwargs):
        # Duplicate workflow using ID and go to wmaker url...
        gi = self.request.galaxy
        wk = get_object_or_404(
            Workflow, id_galaxy=kwargs['id'],
            galaxy_server=self.request.galaxy_server, deleted=False)
        workflow = wk.duplicate(gi)
        workflow.save()
        kwargs['id'] = workflow.id_galaxy
        return super(RerunWorkflow, self).get_redirect_url(*args, **kwargs)
