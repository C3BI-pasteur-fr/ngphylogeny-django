from datetime import timedelta
from unittest.mock import Mock, patch

import requests
from bioblend.galaxy.client import ConnectionError
from django.contrib.auth.models import AnonymousUser, User
from django.core.management import call_command
from django.http import HttpResponse
from django.test import RequestFactory, TestCase, override_settings
from django.urls import reverse
from django.utils import timezone

from galaxy.models import GalaxyUser, Server
from tools.models import Tool
from workflows.exceptions import (
    WorkflowInputFileFormatError, WorkflowInvalidFormError)
from workflows.models import Workflow, WorkflowStepInformation
from workflows.tasks import deleteoldgalaxyworkflows
from workflows.views.wkadvanced import WorkflowAdvancedFormView
from workspace.models import WorkspaceHistory


class WorkflowStepInformationTest(TestCase):
    """
    Regression test: WorkflowStepInformation.update_dict_tools() drops
    steps whose tool isn't locally known by deleting from
    self.steps_tooldict while iterating it. That relied on Python 2's
    dict.items() returning a list snapshot; under Python 3 (a live
    view), it raised "RuntimeError: dictionary changed size during
    iteration" for any real Galaxy workflow containing a step this
    app's Tool table doesn't have a matching row for - only caught by
    testing against real (restored production) data, not by any of
    the existing unit tests, which never exercised the "unknown tool"
    branch.
    """

    def test_step_with_unknown_tool_is_dropped_without_error(self):
        workflow_json = {
            "steps": {
                "0": {"tool_id": None},
                "1": {
                    "tool_id": "toolshed.example.org/repos/x/y/unknown_tool/1.0",
                    "annotation": "",
                    "tool_inputs": {},
                },
            }
        }
        # No Tool rows exist in the test DB, so the step's tool is
        # necessarily unknown - exercising the deletion branch.
        self.assertEqual(Tool.objects.count(), 0)
        info = WorkflowStepInformation(workflow_json)
        self.assertEqual(info.steps_tooldict, {})
        self.assertEqual(info.sorted_tool_list, [])


class ImportWorkflowsCommandTest(TestCase):
    """
    Regression test: import_workflows() used to build a new Workflow row
    for every matching Galaxy workflow on every run, with no dedup. The
    Galaxy image used in deployment re-imports its bundled workflows (with
    a fresh id_galaxy each time) on every restart, so re-running this
    command against the same server crashed with "duplicate key value
    violates unique constraint workflows_workflow_slug_key" instead of
    refreshing the existing row - only caught by running the actual
    docker-compose deployment's init step twice against a real Galaxy
    server.
    """

    def setUp(self):
        user = User.objects.create_user('admin')
        # Server.save() itself pings <url>/api/version on creation.
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        GalaxyUser.objects.create(
            user=user, galaxy_server=self.server, api_key='fakekey',
            anonymous=True)

    @staticmethod
    def _mock_workflow_list(id_galaxy):
        return Mock(status_code=200, json=lambda: [
            {'id': id_galaxy, 'name': 'PhyML OneClick'},
        ])

    def test_rerunning_against_the_same_server_updates_not_duplicates(self):
        with patch('tools.management.commands.importworkflows.requests.get',
                   return_value=self._mock_workflow_list('galaxyid1')):
            call_command('importworkflows', galaxyurl=self.server.url,
                         wfnamefile='wfnames.txt')

        self.assertEqual(Workflow.objects.count(), 1)
        self.assertEqual(Workflow.objects.get().id_galaxy, 'galaxyid1')

        # Simulate Galaxy re-importing its bundled workflow on restart:
        # same name, fresh id_galaxy.
        with patch('tools.management.commands.importworkflows.requests.get',
                   return_value=self._mock_workflow_list('galaxyid2')):
            call_command('importworkflows', galaxyurl=self.server.url,
                         wfnamefile='wfnames.txt')

        self.assertEqual(Workflow.objects.count(), 1)
        self.assertEqual(Workflow.objects.get().id_galaxy, 'galaxyid2')

    def test_wfids_imports_directly_by_id(self):
        """
        --wfids fetches specific known workflow ids directly
        (/api/workflows/{id}, one GET per id) instead of listing/filtering
        the server's whole workflow collection - precise and fast once
        the target Galaxy's stable base-workflow ids are already known
        (e.g. from a database dump), unlike the oldest-N heuristic
        import_workflows() uses.
        """
        mock_response = Mock(status_code=200, json=lambda: {
            'id': 'known-id', 'name': 'FastME OneClick'})
        with patch('tools.management.commands.importworkflows.requests.get',
                   return_value=mock_response):
            call_command('importworkflows', galaxyurl=self.server.url,
                         wfids='known-id')

        self.assertEqual(Workflow.objects.count(), 1)
        wf = Workflow.objects.get()
        self.assertEqual(wf.id_galaxy, 'known-id')
        self.assertEqual(wf.category, 'base')

    def test_ignores_per_run_duplicates_sharing_the_same_name(self):
        """
        Regression test: Workflow.duplicate() gives every real user run its
        own Galaxy-side copy of the base workflow (same name, fresh
        Galaxy id, tracked locally as its own category='duplicated' row -
        see workflows/models.py). Galaxy's /api/workflows/ list returns
        those alongside the one true base workflow, all sharing the exact
        same name and therefore the exact same slug. Re-running
        importworkflows used to try to collapse every one of them into
        the single 'base' row via update_or_create(slug=...), which
        crashed with "duplicate key value violates unique constraint
        workflows_workflow_id_galaxy_key" as soon as one of those already
        belonged to an existing 'duplicated' row - only caught by
        redeploying against a real Galaxy server that had accumulated
        real workflow runs.
        """
        base = Workflow.objects.create(
            galaxy_server=self.server, id_galaxy='base-id',
            name='PhyML OneClick', category='base',
            description='PhyML OneClick', slug='phyml-oneclick')
        Workflow.objects.create(
            galaxy_server=self.server, id_galaxy='dup-id',
            name='PhyML OneClick', category='duplicated',
            description='PhyML OneClick',
            slug='dup-id_PhyML OneClick_copy')

        mock_response = Mock(status_code=200, json=lambda: [
            {'id': 'dup-id', 'name': 'PhyML OneClick'},
            {'id': 'base-id', 'name': 'PhyML OneClick'},
        ])
        with patch('tools.management.commands.importworkflows.requests.get',
                   return_value=mock_response):
            call_command('importworkflows', galaxyurl=self.server.url,
                         wfnamefile='wfnames.txt')

        self.assertEqual(Workflow.objects.count(), 2)
        base.refresh_from_db()
        self.assertEqual(base.id_galaxy, 'base-id')


class DeleteOldGalaxyWorkflowsTest(TestCase):
    """
    Regression tests for deleteoldgalaxyworkflows(): it used to call
    Galaxy's delete_workflow() directly and unconditionally follow up with
    w.delete() (a hard delete of the Django row) regardless of whether the
    Galaxy call actually succeeded - delete_workflow() failures only
    surfaced as an exception caught by the loop's own try/except, which
    logged a warning and then aborted the *entire* remaining batch for
    that run (rather than skipping just the one problem row), and any
    workflow processed before the failure was already gone from Django
    even on runs where the Galaxy-side delete silently didn't take
    effect. Only caught by code review, not by any existing test.
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)

    def _make_orphan_workflow(self, id_galaxy):
        return Workflow.objects.create(
            galaxy_server=self.server, id_galaxy=id_galaxy,
            name='PhyML OneClick', category='duplicated',
            description='PhyML OneClick',
            slug='%s_PhyML OneClick_copy' % id_galaxy,
            # Older than deleteoldgalaxyworkflows()'s cutoff
            # (Workflow.RETENTION_DAYS - configurable, see CLAUDE.md/
            # settings/base.py's NGPHYLO_WORKFLOW_RETENTION_DAYS).
            date=timezone.now() - timedelta(days=Workflow.RETENTION_DAYS + 1))

    def test_deletes_orphaned_workflow_on_success(self):
        wf = self._make_orphan_workflow('orphan-ok')
        with patch('workflows.tasks.deletegalaxyworkflow',
                   return_value=True):
            deleteoldgalaxyworkflows()
        self.assertFalse(Workflow.objects.filter(pk=wf.pk).exists())

    def test_keeps_workflow_row_when_galaxy_delete_fails(self):
        wf = self._make_orphan_workflow('orphan-fail')
        with patch('workflows.tasks.deletegalaxyworkflow',
                   return_value=False):
            deleteoldgalaxyworkflows()
        self.assertTrue(Workflow.objects.filter(pk=wf.pk).exists())

    def test_one_failure_does_not_block_the_rest_of_the_batch(self):
        wf_fail = self._make_orphan_workflow('orphan-fail')
        wf_ok = self._make_orphan_workflow('orphan-ok')

        def fake_delete(id_galaxy):
            return id_galaxy != 'orphan-fail'

        with patch('workflows.tasks.deletegalaxyworkflow',
                   side_effect=fake_delete):
            deleteoldgalaxyworkflows()

        self.assertTrue(Workflow.objects.filter(pk=wf_fail.pk).exists())
        self.assertFalse(Workflow.objects.filter(pk=wf_ok.pk).exists())

    def test_workflow_associated_with_a_history_is_also_deleted(self):
        """
        deleteoldgalaxyworkflows() no longer skips a workflow just because
        a WorkspaceHistory references it - real usage left hundreds of
        thousands of old, actually-run duplicated workflows never cleaned
        up by either this task (originally never-run-only) or
        deleteoldgalaxyhistory's own narrower per-history cleanup. A
        workflow's Galaxy definition is safe to drop independently of its
        history's own (much longer) retention window, since the history's
        actual data lives separately from the workflow "recipe" that
        launched it.
        """
        wf = self._make_orphan_workflow('in-use')
        history = WorkspaceHistory.objects.create(
            history='hist1', name='test', email='', monitored=True,
            finished=False, source_ip='127.0.0.1',
            workflow_category='OneClick', workflow_steps='',
            galaxy_server=self.server, workflow=wf)
        with patch('workflows.tasks.deletegalaxyworkflow',
                   return_value=True) as mock_delete:
            deleteoldgalaxyworkflows()
        mock_delete.assert_called_once_with('in-use')
        self.assertFalse(Workflow.objects.filter(pk=wf.pk).exists())
        # w.delete() SET_NULLs any WorkspaceHistory.workflow FK pointing
        # here - deleteoldgalaxyhistory relies on seeing workflow=None to
        # know there's nothing left to delete if it processes this same
        # history afterwards.
        history.refresh_from_db()
        self.assertIsNone(history.workflow)


class ProcessFileToUploadTest(TestCase):
    """
    Regression test: process_file_to_upload()'s non-uploaded-file branch
    (request.POST.get("file") for pasted text, or a BlastRun.to_fasta()
    result) used to crash with "TypeError: a bytes-like object is required,
    not 'str'" - it wrote a plain str straight into a NamedTemporaryFile(),
    which defaults to binary mode. Only caught by actually pasting text
    through the live A La Carte/advanced form (POST /workflows/wkmake/<id>),
    not by any existing test.
    """

    def test_pasted_text_str_input_does_not_crash(self):
        view = WorkflowAdvancedFormView()
        fasta = ">s1\nACGT\n>s2\nACGT\n>s3\nACGT\n>s4\nACGT\n"
        tmp_file, name, nseq, length, seqaa = view.process_file_to_upload(
            fasta, "pasted.fasta")
        self.assertEqual(nseq, 4)
        self.assertEqual(length, 4)

    def test_sequence_ids_are_sanitized_before_upload(self):
        """
        Regression test: a real user's PhyML+SMS OneClick run failed at
        the "Tree image" step ("ERROR: missing ')' at line 0 near
        '_1_364'") because a non-breaking space survived, untouched,
        all the way from the uploaded FASTA into the output tree - see
        utils.biofile.sanitize_fasta_id's own docstring. This confirms
        the fix is actually wired into the Advanced/Workflow Maker
        upload path (process_file_to_upload), not just that the
        sanitizer function itself works in isolation.
        """
        view = WorkflowAdvancedFormView()
        fasta = (">A0A1Q2MHV5\xa0_1_364\nACGT\n>s2\nACGT\n"
                 ">s3\nACGT\n>s4\nACGT\n")
        tmp_file, name, nseq, length, seqaa = view.process_file_to_upload(
            fasta, "pasted.fasta")
        tmp_file.seek(0)
        content = tmp_file.read().decode('utf-8')
        self.assertIn('>A0A1Q2MHV5_1_364\n', content)
        self.assertNotIn('\xa0', content)
        self.assertEqual(nseq, 4)

    def test_non_utf8_uploaded_file_raises_clean_error_not_unicodedecodeerror(self):
        """
        Regression test: hit live in production - process_file_to_upload()
        re-opened the just-written temp file with a plain open(tmp_file.name)
        (text mode, the default) and handed it to biofile.valid_fasta(),
        which is written to accept either bytes or str and branches on
        isinstance(raw, bytes) to decode with errors='replace' - but a
        text-mode open() already tries to decode as UTF-8 *inside*
        fasta_file.read() itself, before valid_fasta() ever gets a
        chance to handle it. Real traceback: UnicodeDecodeError: 'utf-8'
        codec can't decode byte 0xff in position 15: invalid start byte
        - a genuine UTF-16 fasta file (0xFF as the first byte is a
        UTF-16LE BOM, plausible from Windows Notepad/Excel), 500ing the
        page instead of the existing "malformed/too few sequences"
        WorkflowInputFileFormatError this same function already raises
        for other bad input. Fixed by opening in binary mode, matching
        what valid_fasta()'s own bytes branch expects.
        """
        view = WorkflowAdvancedFormView()
        fasta = (">s1\nACGT\n>s2\nACGT\n>s3\nACGT\n>s4\nACGT\n"
                 ).encode('utf-16')
        with self.assertRaises(WorkflowInputFileFormatError):
            view.process_file_to_upload(fasta, "utf16.fasta")


class GalaxyUnavailableTest(TestCase):
    """
    Regression test: a Galaxy outage (e.g. Galaxy's own maintenance
    mode, returning a 503) used to 500 every workflow list/form page -
    WorkflowListView.workflow_list, WorkflowFormView.get_context_data()
    and WorkflowAdvancedFormView.get_context_data() all called
    bioblend's show_workflow() with nothing catching a connection
    failure. Real traceback this reproduces: bioblend.ConnectionError
    ("Site Maintenance") raised straight out of workflows/models.py's
    fetch_details(), from a plain GET /workflows/advanced/. All three
    pages should now render workflows/galaxy_unavailable.html with a
    503 instead of Django's generic 500 page.
    """

    def setUp(self):
        user = User.objects.create_user('admin')
        # Server.save() itself pings <url>/api/version on creation.
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        GalaxyUser.objects.create(
            user=user, galaxy_server=self.server, api_key='fakekey',
            anonymous=True)
        self.workflow = Workflow.objects.create(
            galaxy_server=self.server, id_galaxy='galaxyid1',
            name='PhyML OneClick', category='base', description='d',
            slug='phyml-oneclick')

    @staticmethod
    def _galaxy_unreachable():
        return patch(
            'bioblend.galaxy.workflows.WorkflowClient.show_workflow',
            side_effect=ConnectionError(
                "GET: error 503: b'Site Maintenance'", status_code=503))

    def test_maintenance_page_on_a_data_view_returns_503(self):
        """
        Real shape of the production outage: the maintenance page comes
        back as a 200 with an HTML body, not a 503, so bioblend raises
        "invalid JSON" with status_code=200.
        """
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   side_effect=ConnectionError(
                       "GET: invalid JSON : b'<html>'", status_code=200)):
            response = self.client.get(
                reverse('display_raw', kwargs={'file_id': 'abc'}))
        self.assertEqual(response.status_code, 503)
        self.assertTemplateUsed(
            response, 'workflows/galaxy_unavailable.html')

    def test_maintenance_redirect_on_alacarte_post_returns_503(self):
        from tools.models import ToolFlag
        with patch('tools.models.requests.get',
                   return_value=Mock(status_code=200, json=lambda: {
                       'id': 'mafft', 'name': 'ignored', 'version': '1.0',
                       'inputs': [], 'outputs': [],
                   })):
            tool = Tool.objects.create(
                galaxy_server=self.server, id_galaxy='mafft',
                name='MAFFT', description='Alignment', version='1.0')
        wmake_flag, _ = ToolFlag.objects.get_or_create(
            name='wmake', defaults={'verbose_name': 'Workflow Maker', 'rank': 0})
        wmake_flag.tool.add(tool)
        from utils.powcaptcha import make_pow_proof
        payload = {'algn': tool.pk}
        payload.update(make_pow_proof(difficulty=1))
        with patch('bioblend.galaxy.histories.HistoryClient.create_history',
                   side_effect=ConnectionError(
                       'Unexpected HTTP status code: 302', status_code=302)):
            response = self.client.post(
                reverse('workflows_alacarte'), payload)
        self.assertEqual(response.status_code, 503)

    def test_alacarte_post_without_pow_is_rejected_before_calling_galaxy(self):
        with patch('bioblend.galaxy.histories.HistoryClient.create_history') as create_hist:
            response = self.client.post(reverse('workflows_alacarte'), {'algn': 1})
        self.assertEqual(response.status_code, 200)
        create_hist.assert_not_called()

    @override_settings(NGPHYLO_MAX_CONCURRENT_JOBS_PER_IP=1)
    def test_submission_quota_blocks_when_concurrent_limit_reached(self):
        from django.core.cache import cache
        from workspace.models import WorkspaceHistory
        from utils.ratelimit import check_submission_quota
        cache.clear()
        WorkspaceHistory.objects.create(
            history='running-h1', name='Active run', email='',
            monitored=True, finished=False, deleted=False,
            source_ip='9.8.7.6', workflow_category='OneClick',
            workflow_steps='MAFFT', galaxy_server=self.server)
        req = self.client.get('/').wsgi_request
        req.META['REMOTE_ADDR'] = '9.8.7.6'
        ok, msg = check_submission_quota(req)
        self.assertFalse(ok)
        self.assertIn('concurrent analyses', msg)
        # Staff user is exempt
        req.user = User.objects.create_user('staff_q', is_staff=True)
        ok_staff, _ = check_submission_quota(req)
        self.assertTrue(ok_staff)

    def test_request_timeout_returns_503(self):
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   side_effect=requests.exceptions.ReadTimeout('slow')):
            response = self.client.get(
                reverse('display_raw', kwargs={'file_id': 'abc'}))
        self.assertEqual(response.status_code, 503)

    def test_a_real_galaxy_4xx_is_not_reported_as_an_outage(self):
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   side_effect=ConnectionError(
                       "GET: error 403: b'Access denied'", status_code=403)):
            with self.assertRaises(ConnectionError):
                self.client.get(
                    reverse('display_raw', kwargs={'file_id': 'abc'}))

    def test_oneclick_list_view_returns_503_not_500(self):
        with self._galaxy_unreachable():
            response = self.client.get(reverse('workflow_oneclick_list'))
        self.assertEqual(response.status_code, 503)
        self.assertTemplateUsed(
            response, 'workflows/galaxy_unavailable.html')

    def test_advanced_list_view_returns_503_not_500(self):
        with self._galaxy_unreachable():
            response = self.client.get(reverse('workflows_advanced'))
        self.assertEqual(response.status_code, 503)
        self.assertTemplateUsed(
            response, 'workflows/galaxy_unavailable.html')

    def test_oneclick_form_view_returns_503_not_500(self):
        with self._galaxy_unreachable():
            response = self.client.get(reverse(
                'workflow_oneclick_form',
                kwargs={'slug': self.workflow.slug}))
        self.assertEqual(response.status_code, 503)
        self.assertTemplateUsed(
            response, 'workflows/galaxy_unavailable.html')

    def test_advanced_form_view_returns_503_not_500(self):
        with self._galaxy_unreachable():
            response = self.client.get(reverse(
                'workflows_advanced_fullsteps',
                kwargs={'slug': self.workflow.slug}))
        self.assertEqual(response.status_code, 503)
        self.assertTemplateUsed(
            response, 'workflows/galaxy_unavailable.html')

    def test_workflow_views_do_not_mask_401_or_403_as_503_outage(self):
        """
        Regression test: Galaxy returning 401/403 (e.g. an invalid or
        dropped API key after a Galaxy upgrade) used to be swallowed by
        WorkflowListView/WorkflowFormView/WorkflowAdvancedFormView as a
        503 "server temporarily unavailable" without logging the error.
        """
        urls = [
            reverse('workflow_oneclick_list'),
            reverse('workflows_advanced'),
            reverse('workflow_oneclick_form', kwargs={'slug': self.workflow.slug}),
            reverse('workflows_advanced_fullsteps', kwargs={'slug': self.workflow.slug}),
        ]
        for status_code in (401, 403):
            with patch(
                'bioblend.galaxy.workflows.WorkflowClient.show_workflow',
                side_effect=ConnectionError(
                    'GET: error %d: {"err_msg": "Provided API key is not valid."}' % status_code,
                    status_code=status_code)):
                for url in urls:
                    with self.assertRaises(ConnectionError, msg='%s (%d)' % (url, status_code)):
                        self.client.get(url)

    def test_outage_warning_logs_exception_details(self):
        with self._galaxy_unreachable(), \
             self.assertLogs('workflows.views.generic', level='WARNING') as cm:
            response = self.client.get(reverse('workflow_oneclick_list'))
        self.assertEqual(response.status_code, 503)
        self.assertTrue(
            any('ConnectionError' in line and 'Site Maintenance' in line for line in cm.output),
            cm.output)


class WorkflowMakerMissingObjectTest(TestCase):
    """
    Regression test: WorkflowMakerView.get_object() (workflows/views/
    wkmaker.py) used to do Workflow.objects.filter(id_galaxy=...)
    .exclude(category='base').first() and then unconditionally set
    wk_obj.json - a real production 500 (AttributeError: 'NoneType'
    object has no attribute 'json') on GET /workflows/wkmake/<id> for
    any id with no matching *non-base* local row, even though
    show_workflow() above it can still succeed (Galaxy still knows the
    workflow - this only crashes on the local DB lookup, not on a
    Galaxy call). Two real ways to hit this: an id that's only ever
    known locally as the category='base' row (always excluded here - a
    maker-built workflow is never 'base'), and an id whose duplicated
    row was already cleaned up by workflows.tasks.
    deleteoldgalaxyworkflows()'s own cutoff (Workflow.RETENTION_DAYS -
    see CLAUDE.md) while a
    stale link/bookmark to it still exists. Fixed with
    get_object_or_404, matching the same pattern already used by
    RerunWorkflow (workflows/views/generic.py) - both should now 404
    instead of 500.
    """

    def setUp(self):
        user = User.objects.create_user('admin')
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        GalaxyUser.objects.create(
            user=user, galaxy_server=self.server, api_key='fakekey',
            anonymous=True)

    @staticmethod
    def _galaxy_show_workflow_ok():
        return patch(
            'bioblend.galaxy.workflows.WorkflowClient.show_workflow',
            return_value={'id': 'galaxyid1', 'name': 'PhyML OneClick',
                          'steps': {}})

    def test_base_workflow_id_returns_404_not_500(self):
        Workflow.objects.create(
            galaxy_server=self.server, id_galaxy='galaxyid1',
            name='PhyML OneClick', category='base', description='d',
            slug='phyml-oneclick')
        with self._galaxy_show_workflow_ok():
            response = self.client.get(reverse(
                'workflow_maker_form', kwargs={'id': 'galaxyid1'}))
        self.assertEqual(response.status_code, 404)

    def test_unknown_workflow_id_returns_404_not_500(self):
        with self._galaxy_show_workflow_ok():
            response = self.client.get(reverse(
                'workflow_maker_form', kwargs={'id': 'does-not-exist'}))
        self.assertEqual(response.status_code, 404)


class WorkflowAdvancedSubmitCleanupTest(TestCase):
    """
    Regression test: WorkflowAdvancedFormView.post() (workflows/views/
    wkadvanced.py) called delete_history(wksph.history) - a single
    positional string argument - at both of its cleanup call sites (the
    WorkflowInvalidFormError branch, and the final except Exception:
    around invoke_workflow). delete_history (workspace/views.py) is
    @connection_galaxy-decorated with signature (request, history_id) -
    passing only the history id string bound it to the *request*
    parameter instead, and connection_galaxy's wrapper then crashed with
    AttributeError: 'str' object has no attribute 'session' on
    request.session.get(...). That AttributeError was itself caught by
    the decorator's own broad except Exception (logged, HttpResponseGone
    returned) rather than propagating - so the cleanup silently never
    ran, on every failed Advanced-workflow submission. Real production
    case that surfaced this: Galaxy rejecting a "randstart" tool
    parameter outside its valid [0, 10] range with a 400, at which point
    invoke_workflow's except Exception: block tried (and silently
    failed) to clean up the just-created, now-orphaned history.
    tools/views.py's own call site already used the correct
    (request, history_id) form - matched here.

    Drives WorkflowAdvancedFormView.post() directly (not through the
    full URL/connection_galaxy pipeline) with get_object/
    get_context_data/check_form_validity/analyze_forms/create_history
    all mocked out, keeping this focused on the one thing being tested:
    what delete_history is actually called with once something fails.
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        user = User.objects.create_user('admin')
        GalaxyUser.objects.create(
            user=user, galaxy_server=self.server, api_key='fakekey',
            anonymous=True)

    def _make_view_and_request(self, with_pow=True):
        from utils.powcaptcha import make_pow_proof
        data = {
            'blastrun': '--', 'galaxyfile': 'fakedatasetid',
        }
        if with_pow:
            data.update(make_pow_proof(difficulty=1))
        request = RequestFactory().post('/workflows/advanced/fake/full', data)
        request.session = self.client.session
        request.session['files'] = {'fakedatasetid': {'id': 'fakedatasetid'}}
        request.user = AnonymousUser()
        request.galaxy_server = self.server
        request.galaxy = Mock()

        workflow = Mock()
        workflow.category = 'duplicated'
        workflow.json = {'inputs': {'in1': {}}, 'steps': {}}
        workflow.tooldesc = 'step.tool'
        workflow.description = 'desc'

        view = WorkflowAdvancedFormView()
        view.request = request
        view.kwargs = {'slug': 'fake'}
        view.object = None
        view.get_object = Mock(return_value=workflow)
        view.get_context_data = Mock(return_value={})
        view.check_form_validity = Mock(return_value=True)

        return view, request, workflow

    def test_invoke_workflow_failure_calls_delete_history_correctly(self):
        view, request, workflow = self._make_view_and_request()
        view.analyze_forms = Mock()
        request.galaxy.workflows.invoke_workflow = Mock(
            side_effect=Exception('boom'))

        with patch('workflows.views.wkadvanced.create_history',
                   return_value=Mock(history='fakehistid')), \
             patch('workflows.views.wkadvanced.measure_managed_galaxy_dataset',
                   return_value=(4, 10, False)), \
             patch('workflows.views.wkadvanced.delete_history') as delete_history_mock:
            with self.assertRaises(Exception):
                view.post(request)

        delete_history_mock.assert_called_once_with(request, 'fakehistid')

    def test_invalid_form_failure_calls_delete_history_correctly(self):
        view, request, workflow = self._make_view_and_request()
        view.analyze_forms = Mock(side_effect=WorkflowInvalidFormError('bad'))
        view.get = Mock(return_value=HttpResponse())

        with patch('workflows.views.wkadvanced.create_history',
                   return_value=Mock(history='fakehistid')), \
             patch('workflows.views.wkadvanced.measure_managed_galaxy_dataset',
                   return_value=(4, 10, False)), \
             patch('workflows.views.wkadvanced.delete_history') as delete_history_mock:
            view.post(request)

        delete_history_mock.assert_called_once_with(request, 'fakehistid')

    def test_input_too_large_failure_calls_delete_history_correctly(self):
        """
        Regression test: unlike the two branches above,
        WorkflowInputFileFormatError (raised by analyze_forms() when
        Tool.can_run_on_data() rejects the input as too large - see
        CLAUDE.md's Tool input-size-limits section) never called
        delete_history() at all - the just-created wksph/Galaxy history
        was silently orphaned on every Advanced-workflow submission
        rejected for being too large, unlike OneClick (which checks
        before ever creating a history) or the sibling
        WorkflowInvalidFormError branch right above this one.
        """
        view, request, workflow = self._make_view_and_request()
        view.analyze_forms = Mock(
            side_effect=WorkflowInputFileFormatError('too large'))

        with patch('workflows.views.wkadvanced.create_history',
                   return_value=Mock(history='fakehistid')), \
             patch('workflows.views.wkadvanced.measure_managed_galaxy_dataset',
                   return_value=(4, 10, False)), \
             patch('workflows.views.wkadvanced.delete_history') as delete_history_mock, \
             patch('workflows.views.wkadvanced.render',
                   return_value=HttpResponse()):
            view.post(request)

        delete_history_mock.assert_called_once_with(request, 'fakehistid')

    def _reject_form(self, view, request):
        view.check_form_validity = Mock(return_value=False)
        view.get = Mock(return_value=HttpResponse())
        with patch('workflows.views.wkadvanced.measure_managed_galaxy_dataset',
                   return_value=(4, 10, False)):
            view.post(request)
        view.get.assert_called_once()

    def test_rejected_form_keeps_the_users_own_workflow(self):
        """
        wkmake and rerun submit the user's own workflow rather than a copy,
        so deleting it here left them nothing to correct and resubmit.
        """
        for category in ('automaker', 'duplicated'):
            view, request, workflow = self._make_view_and_request()
            workflow.category = category
            self._reject_form(view, request)
            workflow.delete_from_galaxy.assert_not_called()

    def test_rejected_form_deletes_the_copy_of_a_base_workflow(self):
        view, request, workflow = self._make_view_and_request()
        workflow.category = 'base'
        copy = Mock(json=workflow.json)
        workflow.duplicate.return_value = copy
        self._reject_form(view, request)
        copy.delete_from_galaxy.assert_called_once_with(request.galaxy)
        workflow.delete_from_galaxy.assert_not_called()


class WorkflowAdvancedBootstrapDetectionTest(TestCase):
    """
    Regression test: WorkflowAdvancedFormView.analyze_forms() only
    recognized the 'bootstrap|do_bootstrap' == 'true' toggle (FastME's/
    FastTree's own convention, confirmed against their real tool XML in
    NGPhylogeny_fr_galaxytools) - PhyML and PhyML-SMS instead expose
    their bootstrap toggle as 'bootstrap|support' == '1'/'boot'
    respectively (also confirmed directly against their real tool XML,
    not guessed). Missing that second convention meant `boot` never
    became True for either tool on the Advanced-workflow submission path,
    and the subsequent `if not boot: nboot = 0` silently zeroed out
    whatever replicate count the user actually entered - making
    can_run_on_data()'s max_boot check a permanent no-op for both tools
    here, even though tools/views.py's single-tool form path already
    checked both conventions correctly. Reported live: a PhyML-SMS
    Advanced submission with 1000 bootstrap replicates ran on production
    despite a configured max_boot=300.
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        with patch('tools.models.requests.get',
                   return_value=Mock(status_code=200, json=lambda: {
                       'id': 'phyml_sms', 'name': 'PhyML-SMS', 'version': '1.0',
                       'inputs': [], 'outputs': [],
                   })):
            self.tool = Tool.objects.create(
                galaxy_server=self.server, id_galaxy='phyml_sms',
                name='PhyML-SMS', description='A tool', version='1.0',
                max_boot=300)

    def _make_view(self):
        view = WorkflowAdvancedFormView()
        view.request = RequestFactory().post('/workflows/advanced/fake/full')
        return view

    def _make_tool_form(self, support_value):
        form = Mock()
        form.is_valid.return_value = True
        form.prefix = 'p'
        form.tool_id = 'phyml_sms'
        form.fields_ids_mapping = {
            'f_support': 'bootstrap|support',
            'f_replicates': 'bootstrap|replicates',
        }
        form.input_file_ids = []
        form.cleaned_data = {
            'f_support': support_value,
            'f_replicates': 1000,
        }
        return form

    def _run(self, support_value):
        view = self._make_view()
        workflow = Mock()
        workflow.json = {'steps': {}}
        context = {'form_list': [self._make_tool_form(support_value)]}
        view.analyze_forms(view.request, context, workflow, {}, Mock(),
                           Mock(history='h1'), nseq=10, length=100, seqaa=False)

    def test_phyml_sms_boot_value_is_recognized_and_enforced(self):
        with self.assertRaises(WorkflowInputFileFormatError) as ctx:
            self._run('boot')
        self.assertIn('too many bootstrap replicates', str(ctx.exception))
        self.assertIn('1000 given', str(ctx.exception))

    def test_phyml_boot_value_is_recognized_and_enforced(self):
        # Plain PhyML uses '1' rather than 'boot' for the same toggle.
        with self.assertRaises(WorkflowInputFileFormatError) as ctx:
            self._run('1')
        self.assertIn('too many bootstrap replicates', str(ctx.exception))

    def test_non_bootstrap_support_choice_does_not_falsely_reject(self):
        # 'sh' (SH-like aLRT) is not bootstrap - a real submission
        # wouldn't even include the replicates field here, but even with
        # it lingering, `boot` should stay False and nboot get zeroed.
        try:
            self._run('sh')
        except WorkflowInputFileFormatError:
            self.fail("should not reject: bootstrap wasn't actually selected")


class WorkflowSecurityHardeningTest(TestCase):
    """
    Security regression tests for F-08, F-09, F-13:
    - RerunWorkflow rejects GET (405), ignores deleted workflows (404), and enforces rate limits (429)
    - workflows_alacarte_build rejects non-wmake/hidden tools
    - workflows_form.html escapes HTML in step.annotation
    """

    def setUp(self):
        from django.core.cache import cache
        cache.clear()
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        user = User.objects.create_user('wf-sec-admin')
        GalaxyUser.objects.create(
            user=user, galaxy_server=self.server, api_key='fakekey',
            anonymous=True)
        self.wf = Workflow.objects.create(
            galaxy_server=self.server, id_galaxy='wf-live',
            name='Live WF', category='duplicated', description='d',
            slug='wf-live-slug', deleted=False)
        self.deleted_wf = Workflow.objects.create(
            galaxy_server=self.server, id_galaxy='wf-del',
            name='Deleted WF', category='duplicated', description='d',
            slug='wf-del-slug', deleted=True)

    def test_rerun_workflow_rejects_get_and_deleted_and_rate_limits(self):
        url = reverse('workflow_rerun', kwargs={'id': self.wf.id_galaxy})
        self.assertEqual(self.client.get(url).status_code, 405)

        del_url = reverse('workflow_rerun', kwargs={'id': self.deleted_wf.id_galaxy})
        self.assertEqual(self.client.post(del_url).status_code, 404)

        with patch('workflows.views.generic.check_rate_limit',
                   return_value=(False, 21, 120)):
            resp = self.client.post(url)
        self.assertEqual(resp.status_code, 429)
        self.assertEqual(resp['Retry-After'], '120')

    def test_alacarte_rejects_tool_without_wmake_flag(self):
        from utils.powcaptcha import make_pow_proof
        with patch('tools.models.requests.get',
                   return_value=Mock(status_code=200, json=lambda: {
                       'id': 'non_wmake', 'name': 'NonWmake', 'version': '1.0',
                       'inputs': [], 'outputs': [],
                   })):
            tool = Tool.objects.create(
                galaxy_server=self.server, id_galaxy='non_wmake',
                name='NonWmake', description='d', version='1.0', visible=True)
        payload = {'algn': tool.pk}
        payload.update(make_pow_proof(difficulty=1))
        with patch('bioblend.galaxy.histories.HistoryClient.create_history') as create_hist:
            resp = self.client.post(reverse('workflows_alacarte'), payload)
        self.assertEqual(resp.status_code, 200)
        create_hist.assert_not_called()

    def test_workflows_form_template_does_not_mark_annotation_safe(self):
        from django.template.loader import get_template
        source = get_template('workflows/workflows_form.html').template.source
        self.assertNotIn('step.annotation | safe', source)
        self.assertNotIn('step.annotation|safe', source)
