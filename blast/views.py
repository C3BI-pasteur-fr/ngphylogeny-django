# -*- coding: utf-8 -*-
from __future__ import unicode_literals

from django.views.generic.edit import FormView
from django.views.generic import DetailView, DeleteView, TemplateView, View
from django.urls import reverse_lazy
from django.http import HttpResponseRedirect
from django.conf import settings
from django.http import HttpResponse

from .forms import BlastForm
from .tasks import launch_ncbi_blast, launch_pasteur_blast, build_tree
from .models import BlastRun, BlastSubject
from workflows.models import Workflow
from utils.antispam import HONEYPOT_FIELD
from utils.ratelimit import check_submission_quota, record_submission

import json

def add_blast_id_to_session(request, blastrunid):
    if not request.session.get('blastruns'):
        request.session['blastruns'] = []
    rundict = request.session['blastruns']
    if blastrunid not in rundict:
        rundict.append(blastrunid)
        request.session["blastruns"] = rundict

def available_blasts_servers(request):
    """
    Ajax: return possible blasts servers : {id:name}
    """
    context = BlastRun.blast_servers()
    return HttpResponse(json.dumps(context), content_type='application/json')

def available_blasts_progs(request, server):
    """
    Ajax: return possible blasts progs : {id:name}
    """
    context = BlastRun.blast_progs(server)
    return HttpResponse(json.dumps(context), content_type='application/json')

def available_blasts_dbs(request, server, prog):
    """
    Ajax: return possible blasts databases : {id, name}
    """
    
    context = BlastRun.blast_dbs(server, prog)
    return HttpResponse(json.dumps(context), content_type='application/json')

def blast_example(request, server, prog):
    """
    Ajax: return fasta sequence (prot or nt depending on prog)
    """
    context = BlastRun.blast_example(server, prog)
    return HttpResponse(json.dumps(context), content_type='application/json')


class BlastView(FormView, TemplateView):
    template_name = "blast/blast.html"
    form_class = BlastForm
    success_url = 'blast_view'
    runid = ""
    model = BlastRun

    def form_valid(self, form):
        # This method is called when valid form data has been POSTed.
        # It should return an HttpResponse.
        if form.cleaned_data.get(HONEYPOT_FIELD):
            form.add_error(
                None, "We couldn't verify this submission. Please try again.")
            return self.form_invalid(form)
        quota_ok, quota_err = check_submission_quota(self.request)
        if not quota_ok:
            form.add_error(None, quota_err)
            return self.form_invalid(form)

        seq = form.cleaned_data.get('sequence')
        prog = form.cleaned_data.get('program')
        server = form.cleaned_data.get('server')
        db = form.cleaned_data.get('database')
        maxseqs = form.cleaned_data.get('hitslimit')
        evalue = form.cleaned_data.get('evalue')
        coverage = form.cleaned_data.get('coverage')
        email = form.cleaned_data.get('email')
        b = BlastRun()
        b.query_id = ""
        b.query_seq = ""
        b.server = server
        b.blastprog = prog
        b.database = db
        b.evalue = evalue
        b.coverage = coverage
        b.maxseqs = maxseqs
        b.email = email
        b.save()
        self.runid = b.id
        if server == 'pasteur':
            launch_pasteur_blast.delay(b.id, seq, prog, db, evalue, coverage, maxseqs)
        else:
            launch_ncbi_blast.delay(b.id, seq, prog, db, evalue, coverage, maxseqs)
        add_blast_id_to_session(self.request, str(b.id))
        record_submission(self.request)
        return super(BlastView, self).form_valid(form)

    def get_success_url(self):
        return reverse_lazy(self.success_url, kwargs={'pk': str(self.runid)})

    # We take only blast runs whose id are in the session
    def get_context_data(self, **kwargs):
        context = super(BlastView, self).get_context_data(**kwargs)
        sessionids = []
        if self.request.session.get('blastruns'):
            sessionids = self.request.session.get('blastruns')
        queryset = self.model.objects.filter(pk__in=sessionids, deleted=False).order_by('-date')
        context["blast_runs"] = queryset
        return context


def compute_blast_hit_metrics(query_seq, subject_seq, subject_fullseq):
    """
    Derive % identity, % query coverage, gap %, and full length for a BlastSubject
    directly from the stored pseudo-MSA (query_seq vs subject_seq) and full sequence,
    requiring no DB schema changes.
    """
    q = (query_seq or '').strip().upper()
    s = (subject_seq or '').strip().upper()
    full_clean = (subject_fullseq or '').replace('-', '').replace('\n', '').replace('\r', '').strip()
    full_len = len(full_clean)

    q_ungapped = sum(1 for c in q if c not in ('-', '.', ' ', '\n', '\r', '*'))
    aligned_cols = 0
    identical = 0
    covered_query = 0
    subj_gaps = 0
    n = min(len(q), len(s))
    for i in range(n):
        qc = q[i]
        sc = s[i]
        if qc in (' ', '\n', '\r') or sc in (' ', '\n', '\r'):
            continue
        q_is_gap = qc in ('-', '.')
        s_is_gap = sc in ('-', '.')
        if s_is_gap:
            subj_gaps += 1
        if not q_is_gap and not s_is_gap:
            aligned_cols += 1
            covered_query += 1
            if qc == sc:
                identical += 1

    identity_pct = round((identical / aligned_cols) * 100.0, 1) if aligned_cols else 0.0
    coverage_pct = round(min(100.0, (covered_query / q_ungapped) * 100.0), 1) if q_ungapped else 0.0
    gap_pct = round((subj_gaps / n) * 100.0, 1) if n else 0.0
    return {
        'identity_pct': identity_pct,
        'coverage_pct': coverage_pct,
        'gap_pct': gap_pct,
        'full_length': full_len,
        'aligned_cols': aligned_cols,
    }


class BlastRunView(DetailView):
    model = BlastRun
    template_name = 'blast/result.html'

    def get_object(self):
        o = super(BlastRunView, self).get_object()
        add_blast_id_to_session(self.request, str(o.id))
        return o

    def get_context_data(self, **kwargs):
        context = super(BlastRunView, self).get_context_data(**kwargs)
        run = self.object
        hit_rows = []
        for s in run.blastsubject_set.all():
            metrics = compute_blast_hit_metrics(run.query_seq, s.subject_seq, s.subject_fullseq)
            hit_rows.append({
                'subject': s,
                'identity_pct': metrics['identity_pct'],
                'coverage_pct': metrics['coverage_pct'],
                'gap_pct': metrics['gap_pct'],
                'full_length': metrics['full_length'],
            })
        context['hit_rows'] = hit_rows
        context['total_seqs'] = len(hit_rows) + (1 if run.query_seq else 0)
        context['base_workflows'] = list(
            Workflow.objects.filter(
                galaxy_server__current=True,
                category='base',
                deleted=False,
            ).order_by('rank', 'name')
        )
        return context


class DeleteBlastSubjectView(DeleteView):
    """
    No confirmation template - both GET and POST delete the single hit
    directly, mark the parent BlastRun as RUNNING, and queue build_tree.
    Same Django 4.x+ BaseDeleteView/FormMixin fix as DeleteBlastRunView
    below (calling self.post() from get() built an unbound form whose
    form_invalid() tried to render a nonexistent confirmation template,
    producing a 500 TemplateDoesNotExist).
    """
    model = BlastSubject
    success_url = 'blast_view'

    def get(self, request, *args, **kwargs):
        return self._delete_and_redirect()

    def post(self, request, *args, **kwargs):
        return self._delete_and_redirect()

    def _delete_and_redirect(self):
        subject = self.get_object()
        blastrun = subject.blastrun
        subject.delete()
        blastrun.tree = ""
        blastrun.status = blastrun.RUNNING
        blastrun.save()
        build_tree.delay(blastrun.id)
        return HttpResponseRedirect(
            reverse_lazy(self.success_url, kwargs={'pk': blastrun.id})
        )


class DeleteBlastSequences(View):

    def post(self, request, *args, **kwargs):
        id = self.kwargs['pk']
        blastrun = BlastRun.objects.get(pk=id)

        for seqid in request.POST.getlist('todelete[]'):
            BlastSubject.objects.filter(blastrun__id=id, subject_id=seqid).delete()
            
        blastrun.tree = ""
        blastrun.status = blastrun.RUNNING
        blastrun.save()
        build_tree.delay(id)
        
        return HttpResponseRedirect(reverse_lazy('blast_view', kwargs=kwargs))

    def get(self, request, *args, **kwargs):
        return HttpResponseRedirect(reverse_lazy('blast_view', kwargs=kwargs))
    
class DeleteBlastRunView(DeleteView):
    """
    No confirmation template - both GET and POST soft-delete straight
    away. Django 4.x's BaseDeleteView.post() was rewritten to go through
    FormMixin (get_form()/form_valid()/form_invalid()) and no longer
    calls self.delete() at all - a get() that forwards to self.post()
    (the old way to skip DeleteView's confirmation page) now builds an
    unbound form (get_form_kwargs() only binds request.POST/FILES when
    self.request.method is actually 'POST', which it isn't for a GET
    request even though we're calling post() by hand), so
    form.is_valid() is always False and it falls through to
    form_invalid()'s default: render the (nonexistent, we never wanted
    one) blastrun_confirm_delete.html - "TemplateDoesNotExist" instead
    of a redirect. Overriding delete() no longer has any effect either
    (see the DeleteViewCustomDeleteWarning this used to trigger) since
    post() never calls it any more. Fixed by handling GET/POST directly,
    bypassing FormMixin's form machinery entirely - this view never had
    an actual form/confirmation page to validate against.
    """
    model = BlastRun
    success_url = reverse_lazy('blast_form')

    def get(self, request, *args, **kwargs):
        return self._soft_delete_and_redirect()

    def post(self, request, *args, **kwargs):
        return self._soft_delete_and_redirect()

    def _soft_delete_and_redirect(self):
        self.get_object().soft_delete()
        return HttpResponseRedirect(self.success_url)


class BlastRunFasta(DetailView):
    model = BlastRun
    template_name = 'blast/result_fasta.txt'
    content_type = 'text/plain'

    def get_object(self):
        o = super(BlastRunFasta, self).get_object()
        add_blast_id_to_session(self.request, str(o.id))
        return o

