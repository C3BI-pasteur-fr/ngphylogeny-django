from __future__ import unicode_literals

import ast
import json
import tempfile

import requests
from bioblend.galaxy.tools.inputs import inputs
from django.urls import reverse, reverse_lazy
from django.forms import ValidationError
from django.http import HttpResponse, JsonResponse
from django.shortcuts import render, get_object_or_404, redirect
from django.views.generic import DetailView, ListView
from bioblend.galaxyclient import ConnectionError
from django.db.utils import OperationalError

from galaxy.decorator import connection_galaxy, galaxy_connection
from workspace.views import create_history, delete_history
from .biotools import extract_galaxy_biotools_xrefs, fetch_biotools_info
from .forms import ToolForm
from .models import Tool, ToolFieldWhiteList, ToolFlag
from workspace.tasks import initializeworkspacejob

from utils import biofile
from utils.powcaptcha import render_pow_widget, verify_pow_data
from utils.ratelimit import check_submission_quota, record_submission

class ToolListView(ListView):
    """
        Display the list of executable tool
    """
    CATEGORY = ['algn',
                'clean',
                'tree',
                'visu',
                ]

    def get_queryset(self):
        CATEGORY = ToolFlag.objects.filter(rank=0).values_list(
            'name', flat=True) or self.CATEGORY
        tool_list = Tool.objects.filter(galaxy_server__current=True,
                                        visible=True,
                                        toolflag__name__in=CATEGORY).prefetch_related('toolflag_set')
        # Precompute a plain attribute here rather than having the
        # template call toolflag_set.first() via {% regroup %}/dictsort:
        # dictsort's variable resolver stopped auto-calling methods
        # starting Django 3.1 (a security hardening against triggering
        # side-effecting methods via sort keys), so
        # dictsort:"toolflag_set.first.verbose_name" silently resolved
        # to "" and the whole list appeared empty.
        for tool in tool_list:
            tool.first_flag = tool.toolflag_set.first()
        return tool_list


class ToolDetailView(DetailView):
    queryset = Tool.objects.filter(galaxy_server__current=True, visible=True)


def _format_extensions(raw):
    if not raw:
        return []
    if isinstance(raw, (list, tuple)):
        return [str(x) for x in raw if x]
    try:
        parsed = ast.literal_eval(raw)
        if isinstance(parsed, (list, tuple)):
            return [str(x) for x in parsed if x]
    except (ValueError, SyntaxError):
        pass
    return [str(raw)]


def tool_info_json(request, pk):
    """
    Return rich metadata for a single visible Tool as JSON for the /tools/
    information modal: local DB fields, I/O extensions, execution limits,
    citations, plus best-effort Galaxy xrefs and bio.tools metadata.
    """
    tool = get_object_or_404(
        Tool.objects.filter(galaxy_server__current=True, visible=True)
        .prefetch_related(
            'toolflag_set', 'citation_set',
            'toolinputdata_set', 'tooloutputdata_set',
        ),
        pk=pk,
    )

    galaxy_xrefs = []
    try:
        gi = galaxy_connection()
        if gi is not None:
            tool_json = gi.tools.show_tool(tool_id=tool.id_galaxy)
            galaxy_xrefs = extract_galaxy_biotools_xrefs(tool_json)
    except Exception:
        # Galaxy being unreachable or unconfigured must never break the
        # local tool info modal.
        pass

    biotools = fetch_biotools_info(tool, galaxy_xrefs=galaxy_xrefs)

    inputs_data = [
        {
            'name': inp.name,
            'extensions': _format_extensions(inp.extensions),
        }
        for inp in tool.toolinputdata_set.all()
    ]
    outputs_data = [
        {
            'name': out.name,
            'extension': out.extension or '',
        }
        for out in tool.tooloutputdata_set.all()
    ]

    limits = {}
    if tool.max_nbseq > 0:
        limits['max_nbseq'] = tool.max_nbseq
    if tool.max_boot > 0:
        limits['max_boot'] = tool.max_boot
    if tool.max_length_x_nbseq > 0:
        limits['max_length_x_nbseq'] = tool.max_length_x_nbseq
    if tool.aa_scale_factor > 1 and limits:
        limits['aa_scale_factor'] = tool.aa_scale_factor

    return JsonResponse({
        'id': tool.pk,
        'name': tool.name,
        'version': tool.version,
        'description': tool.description,
        'id_galaxy': tool.id_galaxy,
        'toolshed': tool.toolshed or '',
        'toolshed_revision': tool.toolshed_revision or '',
        'categories': [f.verbose_name for f in tool.toolflag_set.all()],
        'inputs': inputs_data,
        'outputs': outputs_data,
        'limits': limits,
        'citations': tool.citations,
        'form_url': reverse('tool_form', kwargs={'pk': tool.pk}),
        'biotools': biotools,
    })


@connection_galaxy
def tool_exec_view(request, pk, store_output=None):
    """
    :param request:
    :param pk:
    :param store_output:
    :return:
    """

    gi = request.galaxy
    message = ""

    tool_obj = get_object_or_404(Tool, pk=pk)

    toolfield, created = ToolFieldWhiteList.objects.get_or_create(
        tool=tool_obj, context='t')
    tool_visible_field = toolfield.saved_params

    tool_inputs_details = gi.tools.show_tool(
        tool_id=tool_obj.id_galaxy, io_details='true')
    tool_form = ToolForm(tool_params=tool_inputs_details['inputs'],
                         tool_id=pk, whitelist=tool_visible_field,
                         data=request.POST or None,
                         session_files=request.session.get('files')
                         )

    hid = {}
    if request.method == 'POST':
        pow_ok, pow_err = verify_pow_data(request.POST, consume=True)
        quota_ok, quota_err = (check_submission_quota(request) if pow_ok else (True, ''))
        if not pow_ok:
            message = pow_err
        elif not quota_ok:
            message = quota_err
        elif tool_form.is_valid():
            try:
                wksph = None 
                tool_inputs = inputs()

                # mapping between form id to galaxy params names
                fields = tool_form.fields_ids_mapping
                exts = tool_form.fields_ext_mapping

                inputs_data = set(tool_form.input_file_ids)
                nboot = 0
                boot = False
                for key, value in request.POST.items():
                    if not key in inputs_data:
                        if fields.get(key,"") == 'bootstrap|replicates':
                            nboot = value
                        if (fields.get(key,"") == 'bootstrap|do_bootstrap' and value == 'true' or
                            fields.get(key,"") == 'bootstrap|support' and (value == 'boot' or value == '1')):
                            boot = True
                        tool_inputs.set_param(fields.get(key), value)
                if not boot:
                    nboot = 0
                for inputfile in inputs_data:
                    outputs = ""
                    uploaded_file = ""
                    if request.FILES:
                        uploaded_file = request.FILES.get(inputfile, '')

                    tmp_file = tempfile.NamedTemporaryFile()
                    if uploaded_file:
                        for chunk in uploaded_file.chunks():
                            tmp_file.write(chunk)
                        tmp_file.flush()
                        # Rewrite sequence ids to something every
                        # downstream Galaxy tool will tokenize
                        # identically - see
                        # biofile.sanitize_fasta_content's own
                        # docstring for the real production bug this
                        # prevents from recurring. Same code as
                        # data.views.UploadMixin.upload_file() and
                        # workflows.views.wkadvanced.
                        # process_file_to_upload() - not covered by its
                        # own dedicated view-level test here (this
                        # view's own setup - ToolForm/
                        # ToolFieldWhiteList/gi.tools.show_tool - is
                        # substantial and unrelated to what's being
                        # verified), see data.tests.
                        # UploadMixinSanitizesFastaTest and workflows.
                        # tests.ProcessFileToUploadTest for the same
                        # sanitize_fasta_content() call proven correct
                        # against the other two submission paths.
                        # sanitize_sequence_content, not
                        # sanitize_fasta_content directly - this view
                        # explicitly accepts "phylip" as a real type
                        # below (type in ["fasta", "phylip"]), unlike
                        # the other two submission paths.
                        tmp_file.seek(0)
                        sanitized = biofile.sanitize_sequence_content(tmp_file.read())
                        tmp_file.seek(0)
                        tmp_file.truncate()
                        tmp_file.write(sanitized)
                        tmp_file.flush()
                        # send file to galaxy after verifying the
                        # allowed extensions
                        type = biofile.detect_type(tmp_file.name)
                        nseq, length, seqaa = biofile.nb_sequences(tmp_file.name, type)
                        if type in ["fasta", "phylip"] and nseq <= 3:
                            msg='Input Sequence file should contain more than 3 sequences for field %s' % (
                                fields.get(inputfile))
                            raise ValueError(msg)
                        if type in ["fasta", "phylip"]:
                            reason = tool_obj.rejection_reason(nseq, length, nboot, seqaa)
                            if reason:
                                raise ValueError('Given data is too large to run with this tool: %s' % reason)
                        if type in exts.get(inputfile, ""):
                            if wksph is None:
                                wksph = create_history(request,
                                                       name="Analyse with " + tool_obj.name,
                                                       wf_category="Tool",
                                                       wf_steps=tool_obj.name)
                            outputs = gi.tools.upload_file(path=tmp_file.name,
                                                           file_name=uploaded_file.name,
                                                           history_id=wksph.history,
                                                           file_type=type)
                        else:
                            raise ValueError('File format of file %s is not allowed for field %s' % (
                                uploaded_file.name, fields.get(inputfile)))
                    else:
                        # else paste content
                        content = request.POST.get(inputfile)
                        galaxyfile = request.POST.get(
                            "galaxyfile_" + inputfile)
                        if content:
                            tmp_file = tempfile.NamedTemporaryFile()
                            tmp_file.write(content)
                            tmp_file.flush()
                            # Same sanitization as the uploaded_file
                            # branch above - see
                            # biofile.sanitize_sequence_content's own
                            # docstring.
                            tmp_file.seek(0)
                            sanitized = biofile.sanitize_sequence_content(tmp_file.read())
                            tmp_file.seek(0)
                            tmp_file.truncate()
                            tmp_file.write(sanitized)
                            tmp_file.flush()
                            # send file to galaxy after verifying the
                            # allowed extensions
                            input_fieldname = fields.get(inputfile)
                            type = biofile.detect_type(tmp_file.name)
                            nseq, length, seqaa = biofile.nb_sequences(tmp_file.name, type)
                            if type in ["fasta", "phylip"] and nseq <= 3:
                                msg='Input Sequence file should contain more than 3 sequences for field %s' % (
                                    fields.get(inputfile))
                                raise ValueError(msg)
                            if type in ["fasta", "phylip"]:
                                reason = tool_obj.rejection_reason(nseq, length, nboot, seqaa)
                                if reason:
                                    raise ValueError('Given data is too large to run with this tool: %s' % reason)
                            if type in exts.get(inputfile, ""):
                                if wksph is None:
                                    wksph = create_history(request,
                                                           name="Analyse with " + tool_obj.name,
                                                           wf_category="Tool",
                                                           wf_steps=tool_obj.name)
                                outputs = gi.tools.upload_file(path=tmp_file.name,
                                                               file_name=input_fieldname + " pasted_sequence",
                                                               history_id=wksph.history,
                                                               file_type=type)
                            else:
                                raise ValueError(
                                    'This file format is not allowed for field %s' % (input_fieldname))
                        # Else we look at galaxy file ids
                        else:
                            if galaxyfile:
                                file_id = galaxyfile
                                hid[inputfile] = file_id
                            elif inputfile == "1":
                                # It should be the initial input file
                                # and is required
                                raise ValueError('No input file given')
                    if outputs:
                        file_id = outputs.get('outputs')[0].get('id')
                        hid[inputfile] = file_id

                for h, file_id in hid.items():
                    tool_inputs.set_dataset_param(fields.get(h), file_id)

                if wksph is None:
                    wksph = create_history(request,
                                           name="Analyse with " + tool_obj.name,
                                           wf_category="Tool",
                                           wf_steps=tool_obj.name)
                    
                tool_outputs = gi.tools.run_tool(history_id=wksph.history,
                                                 tool_id=tool_obj.id_galaxy,
                                                 tool_inputs=tool_inputs)
                # Start monitoring (for sending emails)
                initializeworkspacejob.delay(wksph.history)
                wksph.monitored = True
                wksph.save()
                record_submission(request)

                if store_output:
                    request.session['output'] = tool_outputs

                return redirect(reverse_lazy("history_detail", kwargs={'history_id': wksph.history}))

            except ValueError as ve:
                message = str(ve)
                # A ValueError raised here (too-large data, too few
                # sequences, disallowed format, no input given, ...) can
                # fire after an earlier input field already created wksph
                # (a multi-input-field tool) - without this, that history
                # was left orphaned until the normal 14-day retention
                # cleanup, unlike the generic except Exception branch
                # below, which already cleans up correctly.
                if wksph is not None:
                    delete_history(request, wksph.history)
            except ConnectionError as ce:
                message = str(ce)
            except NameError as ne:
                message = str(ne)
            except OperationalError as oe:
                message = str(oe)
            except AttributeError as ae:
                message = str(ae)
            except TypeError as te:
                message = str(te)
            except Exception as e:
                raw_message = ast.literal_eval(e)
                reverse_dict_field = {
                    v: k for k, v in tool_form.fields_ids_mapping.items()}
                err_data = raw_message.get('err_data')

                if err_data:
                    for field, err_msg in err_data.items():
                        tool_form.add_error(reverse_dict_field.get(field),
                                            ValidationError(err_msg, code='invalid'))
                else:
                    message = raw_message

                delete_history(request, wksph.history)

    context = {"toolform": tool_form,
               "tool": tool_obj,
               "message": message,
               "pow_widget": render_pow_widget(id_prefix='tool')}

    return render(request, 'tools/tool_form.html', context)


@connection_galaxy
def get_tool_name(request):
    """
    Find the name of tool from an id_tool (used by AJAX)
    """
    context = dict()

    if request.POST:
        toolid = request.POST.get('tool_id')

        if toolid:
            # This app already mirrors every tool it actually runs
            # locally (Tool, keyed by galaxy_server+id_galaxy - see
            # CLAUDE.md's "App responsibilities") - a local lookup avoids
            # a Galaxy API round trip (and a dependency on Galaxy being
            # reachable at all) for a tool that's almost always already
            # known here, since NGPhylogeny only ever submits its own
            # preconfigured/imported workflows. Falls back to Galaxy only
            # for a tool this app doesn't know about yet.
            local_tool = Tool.objects.filter(
                galaxy_server=request.galaxy_server, id_galaxy=toolid).first()
            if local_tool:
                context.update({'tool_id': toolid, 'name': local_tool.name})
                return HttpResponse(json.dumps(context), content_type='application/json')

            gi = request.galaxy
            try:
                # get_tools(tool_id=...) was removed from bioblend (its
                # signature still accepts the kwarg, but the
                # implementation now just raises ValueError telling you
                # to use this instead) - show_tool() is the direct
                # replacement and returns a single dict, not a list.
                tool = gi.tools.show_tool(tool_id=toolid)
                context.update({'tool_id': toolid, 'name': tool.get('name')})
            except (ConnectionError, requests.exceptions.RequestException):
                # Same transient-Galaxy-failure reasoning as
                # workspace.views.get_dataset_toolprovenance (including
                # why both exception types are caught, not just
                # bioblend's own ConnectionError) - this endpoint is now
                # polled frequently too (once per tool group, every 10s -
                # see the history detail page's step chain/table), so a
                # single hiccup shouldn't turn into an unhandled Django
                # 500 on every failed poll. The caller
                # already keeps its placeholder text if no 'name' comes
                # back (see history_contents_refreshable.html).
                return HttpResponse(
                    json.dumps({'tool_id': toolid}),
                    content_type='application/json', status=502)

    return HttpResponse(json.dumps(context), content_type='application/json')

