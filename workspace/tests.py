import io
import json
import zipfile
from datetime import datetime, timedelta, timezone as dt_timezone
from unittest.mock import Mock, patch

import requests
from bioblend.galaxy.client import ConnectionError
from django.contrib.auth.models import User
from django.core import mail, signing
from django.core.cache import cache
from django.db import connection
from django.template.loader import render_to_string
from django.test import RequestFactory, TestCase, override_settings
from django.urls import reverse

from django.utils import timezone

from blast.models import BlastRun
from galaxy.models import GalaxyUser, Server
from galaxy.outage import galaxy_polling_paused, pause_galaxy_polling
from tools.models import Tool
from workflows.models import Workflow
from workspace.emails import build_job_completion_email, send_job_completion_email
from workspace.models import WorkspaceHistory
from workspace.reports import (WEEKLY_TO_MONTHLY_SPAN_DAYS,
                                build_report_context, build_report_web_context,
                                gather_all_time, gather_last_7_days,
                                gather_period_totals, gather_user_growth,
                                render_report_html)
from workspace.reports import _gather_all
from workspace.tasks import (LOCK_EXPIRE_SHORT, LOCK_EXPIRE_WAITING,
                             deleteoldgalaxyhistory,
                              launchmonitorworkspaces, send_daily_report,
                              updateworkspacestatus)
from workspace.rocrate import build_rocrate_metadata
from workspace.views import (PERMALINK_SALT, build_citations,
                             build_history_run_info, delete_history,
                             resolve_dataset_tools)


class DeleteOldGalaxyHistoryTest(TestCase):
    """
    Regression tests for deleteoldgalaxyhistory(): it used to mark a
    WorkspaceHistory (and its associated Workflow) as deleted=True
    unconditionally, even when the actual Galaxy-side
    delete_history()/delete_workflow() call silently failed (both
    deletegalaxyhistory() and deletegalaxyworkflow() swallow their own
    exceptions and just log a warning). Since every future run only
    looks at deleted=False rows, a transient Galaxy failure at cleanup
    time made the row look "cleaned up" forever - the data could still
    exist on Galaxy with no way for this task to ever notice or retry.
    Only caught by code review, not by any existing test.
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)

    def _make_old_history(self, workflow=None):
        h = WorkspaceHistory.objects.create(
            history='hist1', name='test', email='', monitored=True,
            finished=True, source_ip='127.0.0.1',
            workflow_category='OneClick', workflow_steps='',
            galaxy_server=self.server, workflow=workflow,
            history_content_json='{"some": "content"}',
            history_info_json='{"more": "content"}')
        # created_date is auto_now_add - .save()/.create() always stamp it
        # with "now", so backdate it via a queryset update (bypasses
        # auto_now_add) to simulate an old, finished history.
        WorkspaceHistory.objects.filter(pk=h.pk).update(
            created_date=timezone.now() - timedelta(days=15))
        h.refresh_from_db()
        return h

    def test_marks_deleted_and_clears_json_on_success(self):
        h = self._make_old_history()
        with patch('workspace.tasks.deletegalaxyhistory', return_value=True):
            deleteoldgalaxyhistory()
        h.refresh_from_db()
        self.assertTrue(h.deleted)
        self.assertEqual(h.history_content_json, "")
        self.assertEqual(h.history_info_json, "")

    def test_leaves_deleted_false_when_galaxy_history_delete_fails(self):
        h = self._make_old_history()
        with patch('workspace.tasks.deletegalaxyhistory', return_value=False):
            deleteoldgalaxyhistory()
        h.refresh_from_db()
        self.assertFalse(h.deleted)
        # Not touched either - still there to retry against next run.
        self.assertEqual(h.history_content_json, '{"some": "content"}')

    def test_leaves_deleted_false_when_associated_workflow_delete_fails(self):
        wf = Workflow.objects.create(
            galaxy_server=self.server, id_galaxy='wfid1',
            name='PhyML OneClick', category='duplicated',
            description='PhyML OneClick',
            slug='wfid1_PhyML OneClick_copy')
        h = self._make_old_history(workflow=wf)
        with patch('workspace.tasks.deletegalaxyworkflow',
                   return_value=False), \
             patch('workspace.tasks.deletegalaxyhistory',
                   return_value=True):
            deleteoldgalaxyhistory()
        h.refresh_from_db()
        wf.refresh_from_db()
        self.assertFalse(h.deleted)
        self.assertFalse(wf.deleted)

    def test_one_failing_history_does_not_block_the_others(self):
        h_fail = self._make_old_history()
        h_fail.history = 'hist-fail'
        h_fail.save()
        h_ok = self._make_old_history()
        h_ok.history = 'hist-ok'
        h_ok.save()
        # Re-backdate: .save() above didn't touch created_date (not
        # auto_now), so both are still old - just confirm the setup.
        h_fail.refresh_from_db()
        h_ok.refresh_from_db()

        def fake_delete_history(historyid):
            return historyid != 'hist-fail'

        with patch('workspace.tasks.deletegalaxyhistory',
                   side_effect=fake_delete_history):
            deleteoldgalaxyhistory()

        h_fail.refresh_from_db()
        h_ok.refresh_from_db()
        self.assertFalse(h_fail.deleted)
        self.assertTrue(h_ok.deleted)

    def test_concurrently_deleted_linked_workflow_does_not_block_the_history(self):
        """
        Real production incident, caught live: workflows.tasks.
        deleteoldgalaxyworkflows() runs at the exact same scheduled time
        as this task, on a separate worker process (CELERY_BEAT_SCHEDULE).
        When it deletes a Workflow this task's own already-fetched
        WorkspaceHistory row still points to, e.workflow_id is stale in
        memory - accessing e.workflow used to raise Workflow.DoesNotExist
        uncaught, aborting that row via the generic except Exception
        below (399 rows hit this in a single real run on 2026-10-09).

        Deletes the Workflow via raw SQL, not wf.delete()/the ORM - the
        ORM's own SET_NULL emulation would correctly null out
        workspace_workspacehistory.workflow_id as part of that delete,
        which wouldn't reproduce the bug at all (a freshly re-fetched row
        would just see workflow=None, no exception). The real race is
        specifically that Django's SET_NULL never touches an *already*
        in-memory Python object fetched before the concurrent delete -
        this reproduces that exact stale-reference condition.
        """
        wf = Workflow.objects.create(
            galaxy_server=self.server, id_galaxy='wfid-race',
            name='FastME OneClick', category='duplicated',
            description='FastME OneClick', slug='wfid-race_copy')
        h = self._make_old_history(workflow=wf)
        with connection.cursor() as cursor:
            cursor.execute(
                'DELETE FROM workflows_workflow WHERE id = %s', [wf.pk])

        with patch('workspace.tasks.deletegalaxyhistory', return_value=True):
            deleteoldgalaxyhistory()

        h.refresh_from_db()
        self.assertTrue(h.deleted)
        # The row's own workflow_id is still the deliberately-dangling
        # value from the raw DELETE above (real-world, Django's SET_NULL
        # emulation would have updated it - see this test's own docstring
        # for why that's not usable here) - TestCase's own teardown runs
        # a real FK constraint check against the test DB, which would
        # otherwise fail on exactly the inconsistent state this test
        # intentionally created. Clean it up now that the assertions
        # that needed it are done.
        WorkspaceHistory.objects.filter(pk=h.pk).update(workflow_id=None)

    def test_does_not_rewrite_a_stale_workflow_id_on_the_final_save(self):
        """
        The other half of the same race: if the concurrent delete lands
        between the e.workflow access above and this task's own final
        e.save(), a bare save() would rewrite every field as loaded in
        memory - including the now-stale workflow_id - which Postgres's
        own FK constraint rejects outright ("violates foreign key
        constraint ...workflow_id", 6 occurrences in the same real run).
        update_fields restricts the UPDATE to just what this task
        actually changes, so workflow_id is never part of it regardless
        of what happened to it concurrently - checked directly against
        the real save() call, not just that the row ends up correct
        (which test_marks_deleted_and_clears_json_on_success above
        already covers and wouldn't, on its own, catch a regression back
        to a bare save()).
        """
        h = self._make_old_history()
        with patch('workspace.tasks.deletegalaxyhistory', return_value=True), \
             patch('workspace.models.WorkspaceHistory.save',
                   autospec=True) as mock_save:
            deleteoldgalaxyhistory()
        mock_save.assert_called_once()
        _, kwargs = mock_save.call_args
        self.assertEqual(
            set(kwargs.get('update_fields', [])),
            {'deleted', 'history_content_json', 'history_info_json'})


class UpdateWorkspaceStatusStaleRunTest(TestCase):
    """
    Regression tests for updateworkspacestatus()'s new staleness check:
    a WorkspaceHistory used to stay finished=False forever if its Galaxy
    jobs got stuck (a hung cluster node, a tool that never returns) -
    launchmonitorworkspaces just keeps polling it, and
    deleteoldgalaxyhistory only ever looks at finished=True rows, so
    nothing ever cleaned it up either. Same class of gap
    blast.tests.CheckBlastRunsTest already covers for BLAST
    (PASTEUR_RUN_STALE_AFTER) - this is that same fix for regular
    workflow/tool runs (WORKFLOW_RUN_STALE_AFTER, 24h).

    Goes through galaxy_connection() for real (not request.galaxy/
    connection_galaxy - this is a Celery task, not a view) - same
    Server + anonymous GalaxyUser DB fixture established elsewhere this
    session (e.g. tools.tests.GetToolNameViewTest), with the specific
    bioblend client methods actually called patched directly.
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

    def _make_history(self, age, history_content):
        h = WorkspaceHistory.objects.create(
            history='hist1', name='test', email='', monitored=True,
            finished=False, source_ip='127.0.0.1',
            workflow_category='OneClick', workflow_steps='',
            galaxy_server=self.server,
            history_content_json=json.dumps(history_content),
            history_info_json=json.dumps({'id': 'hist1', 'name': 'test'}))
        WorkspaceHistory.objects.filter(pk=h.pk).update(
            created_date=timezone.now() - age)
        h.refresh_from_db()
        return h

    def _fake_show_history(self, history_content):
        def fake(history_id, contents=False, **kwargs):
            if contents:
                return history_content
            return {'id': history_id, 'name': 'test'}
        return fake

    def test_cancels_stale_jobs_and_marks_running_datasets_as_error(self):
        history_content = [
            {'id': 'd1', 'hid': 1, 'name': 'input.fasta', 'state': 'ok',
             'visible': True, 'extension': 'fasta'},
            {'id': 'd2', 'hid': 2, 'name': 'still going', 'state': 'running',
             'visible': True, 'extension': 'fasta'},
        ]
        h = self._make_history(timedelta(hours=25), history_content)
        jobs = [
            {'id': 'job-finished', 'state': 'ok'},
            {'id': 'job-stuck', 'state': 'running'},
        ]
        with patch('bioblend.galaxy.histories.HistoryClient.show_history',
                   side_effect=self._fake_show_history(history_content)), \
             patch('bioblend.galaxy.jobs.JobsClient.get_jobs',
                   return_value=jobs) as get_jobs, \
             patch('bioblend.galaxy.jobs.JobsClient.cancel_job') as cancel_job:
            updateworkspacestatus(h.history)

        get_jobs.assert_called_once_with(history_id='hist1')
        cancel_job.assert_called_once_with('job-stuck')

        h.refresh_from_db()
        self.assertTrue(h.finished)
        saved_content = json.loads(h.history_content_json)
        by_id = {f['id']: f['state'] for f in saved_content}
        self.assertEqual(by_id['d1'], 'ok')  # untouched - already done
        self.assertEqual(by_id['d2'], 'error')  # was running, now error

    def test_leaves_a_fresh_still_running_history_alone(self):
        history_content = [
            {'id': 'd1', 'hid': 1, 'name': 'input.fasta', 'state': 'ok',
             'visible': True, 'extension': 'fasta'},
            {'id': 'd2', 'hid': 2, 'name': 'still going', 'state': 'running',
             'visible': True, 'extension': 'fasta'},
        ]
        h = self._make_history(timedelta(hours=1), history_content)
        with patch('bioblend.galaxy.histories.HistoryClient.show_history',
                   side_effect=self._fake_show_history(history_content)), \
             patch('bioblend.galaxy.jobs.JobsClient.get_jobs') as get_jobs, \
             patch('bioblend.galaxy.jobs.JobsClient.cancel_job') as cancel_job:
            updateworkspacestatus(h.history)

        get_jobs.assert_not_called()
        cancel_job.assert_not_called()
        h.refresh_from_db()
        self.assertFalse(h.finished)


class DailyReportTest(TestCase):
    """
    Tests for workspace/reports.py (data gathering + chart/HTML rendering)
    and workspace.tasks.send_daily_report, backing the daily HTML email
    report of workflow usage (CELERY_BEAT_SCHEDULE's
    'workspace-send-daily-report', 8am UTC).
    """

    def setUp(self):
        # build_report_web_context() caches its result (see
        # workspace/reports.py) - clear it so tests don't see a stale
        # value left over from a previous test.
        cache.clear()
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)

    _history_counter = 0

    def _make_history(self, category, workflow=None, workflow_steps='',
                       days_ago=0):
        DailyReportTest._history_counter += 1
        h = WorkspaceHistory.objects.create(
            history='h-%s-%s-%d-%d' % (
                category, workflow_steps, days_ago,
                DailyReportTest._history_counter),
            name='test', email='', monitored=True, finished=True,
            source_ip='127.0.0.1', workflow_category=category,
            workflow_steps=workflow_steps, workflow=workflow,
            galaxy_server=self.server)
        if days_ago:
            WorkspaceHistory.objects.filter(pk=h.pk).update(
                created_date=timezone.now() - timedelta(days=days_ago))
        return h

    def test_gather_last_7_days_buckets_by_day_and_category(self):
        wf = Workflow.objects.create(
            galaxy_server=self.server, id_galaxy='wf1',
            name='FastME OneClick', category='duplicated',
            description='FastME OneClick', slug='wf1-copy')
        self._make_history('OneClick', workflow=wf, days_ago=0)
        self._make_history('OneClick', workflow=wf, days_ago=0)
        self._make_history('Tool', workflow_steps='MAFFT', days_ago=3)
        # Outside the 7-day window - must not be counted here.
        self._make_history('OneClick', workflow=wf, days_ago=10)

        days, by_day_category, by_day_oneclick_workflow = gather_last_7_days()

        today = timezone.localdate()
        self.assertEqual(by_day_category[today]['OneClick'], 2)
        self.assertEqual(by_day_oneclick_workflow[today]['FastME OneClick'], 2)
        three_days_ago = today - timedelta(days=3)
        self.assertEqual(by_day_category[three_days_ago]['Tool'], 1)
        self.assertEqual(sum(sum(c.values()) for c in by_day_category.values()), 3)

    def test_gather_last_7_days_includes_blast_runs_as_a_category(self):
        """
        BlastRun isn't a WorkspaceHistory row at all (blast is a
        parallel, self-contained app - see CLAUDE.md) - gather_last_7_days()
        merges its counts into the same by_day_category dict under a
        synthetic 'blast' key so it shows up as just one more category,
        same as OneClick/Advanced/A La Carte/Single Tool.
        """
        today_run = BlastRun.objects.create(query_id='', query_seq='')
        old_run = BlastRun.objects.create(query_id='', query_seq='')
        BlastRun.objects.filter(pk=old_run.pk).update(
            date=timezone.now() - timedelta(days=10))

        _, by_day_category, _ = gather_last_7_days()

        today = timezone.localdate()
        self.assertEqual(by_day_category[today]['blast'], 1)
        # Outside the 7-day window - must not be counted here.
        self.assertEqual(
            sum(c.get('blast', 0) for c in by_day_category.values()), 1)

    def test_gather_all_time_includes_everything_regardless_of_age(self):
        self._make_history('Tool', workflow_steps='BMGE', days_ago=0)
        self._make_history('Tool', workflow_steps='BMGE', days_ago=400)
        self._make_history('automaker', days_ago=0)

        by_category, by_workflow = gather_all_time()

        self.assertEqual(by_category['Tool'], 2)
        self.assertEqual(by_category['automaker'], 1)
        self.assertEqual(by_workflow['BMGE'], 2)
        self.assertEqual(by_workflow['A La Carte'], 1)

    def test_gather_all_time_includes_blast_runs_regardless_of_deleted(self):
        """
        Same "usage report, not a what's-still-retained report" reasoning
        already applied to WorkspaceHistory (see this module's docstring)
        - a soft-deleted BlastRun (cleaned up by deleteoldblastruns()'s
        14-day cutoff) still counts as a real, historical usage.
        """
        BlastRun.objects.create(query_id='', query_seq='')
        deleted_run = BlastRun.objects.create(query_id='', query_seq='')
        deleted_run.soft_delete()

        by_category, _ = gather_all_time()

        self.assertEqual(by_category['blast'], 2)

    def test_blast_query_length_histogram_renders_when_data_present(self):
        """
        BlastRun.query_length (blast/models.py) is set at submission time
        and re-derived at cleanup time if it was ever missed (see
        blast/tasks.py) - build_report_context() renders it as an
        all-time histogram, separate from the day/category breakdowns
        above since it isn't bucketed by day or category at all. Rows
        with query_length still NULL (not yet set/re-derived) are
        excluded rather than counted as a zero-length search.
        """
        BlastRun.objects.create(query_id='', query_seq='', query_length=120)
        BlastRun.objects.create(query_id='', query_seq='', query_length=350)
        BlastRun.objects.create(query_id='', query_seq='', query_length=None)

        context, images = build_report_context()

        self.assertEqual(context['blast_length_count'], 2)
        cid = context['blast_length_chart']
        self.assertIsNotNone(cid)
        self.assertIn(cid, images)
        self.assertTrue(images[cid].startswith(b'\x89PNG\r\n\x1a\n'))

    def test_gather_period_totals_buckets_across_iso_weeks(self):
        # Two entries on the same day land in the same week's bucket; a
        # third, 3 weeks earlier, leaves at least one fully-empty week in
        # between that must still show up as a zero, not be skipped. Well
        # under WEEKLY_TO_MONTHLY_SPAN_DAYS, so this stays weekly.
        self._make_history('Tool', workflow_steps='MAFFT', days_ago=0)
        self._make_history('Tool', workflow_steps='BMGE', days_ago=0)
        self._make_history('Tool', workflow_steps='MAFFT', days_ago=21)

        granularity, weekly_totals = gather_period_totals()

        self.assertEqual(granularity, 'week')
        self.assertEqual(sum(n for _, n in weekly_totals), 3)
        self.assertIn(0, [n for _, n in weekly_totals])
        # oldest week first, and every consecutive pair is exactly one
        # week apart - no gaps silently dropped.
        self.assertLess(weekly_totals[0][0], weekly_totals[-1][0])
        for (d1, _), (d2, _) in zip(weekly_totals, weekly_totals[1:]):
            self.assertEqual((d2 - d1).days, 7)

    def test_gather_period_totals_switches_to_monthly_for_long_spans(self):
        # A history spanning years (see CLAUDE.md's "Restoring historical
        # workspace_workspacehistory data") would otherwise produce
        # hundreds of weekly bars, crushed illegible by .report-chart's
        # max-width: 100%% once squeezed into a normal page/email width.
        self._make_history('Tool', workflow_steps='MAFFT',
                            days_ago=WEEKLY_TO_MONTHLY_SPAN_DAYS + 30)
        self._make_history('Tool', workflow_steps='BMGE', days_ago=0)

        granularity, monthly_totals = gather_period_totals()

        self.assertEqual(granularity, 'month')
        self.assertEqual(sum(n for _, n in monthly_totals), 2)
        # oldest month first, one calendar month apart between entries -
        # not a fixed 30/31-day step.
        self.assertLess(monthly_totals[0][0], monthly_totals[-1][0])
        for (d1, _), (d2, _) in zip(monthly_totals, monthly_totals[1:]):
            expected_next = (d1.replace(year=d1.year + 1, month=1)
                              if d1.month == 12
                              else d1.replace(month=d1.month + 1))
            self.assertEqual(d2, expected_next)

    _user_counter = 0

    def _make_user(self, days_ago=0):
        DailyReportTest._user_counter += 1
        u = User.objects.create_user(
            username='report-user-%d' % DailyReportTest._user_counter)
        if days_ago:
            # date_joined defaults to timezone.now() at creation but,
            # unlike WorkspaceHistory.created_date, isn't auto_now_add -
            # a plain .update() after the fact works the same way this
            # file's other backdating helpers (_make_history above)
            # already rely on.
            User.objects.filter(pk=u.pk).update(
                date_joined=timezone.now() - timedelta(days=days_ago))
        return u

    def test_gather_user_growth_is_a_cumulative_running_total(self):
        # Two accounts land in the same week's bucket; a third, 3 weeks
        # earlier, leaves at least one fully-empty week in between -
        # the running total must still carry forward across it (stay at
        # 1, not reset to 0), same "no gaps silently dropped" concern
        # as gather_period_totals().
        self._make_user(days_ago=0)
        self._make_user(days_ago=0)
        self._make_user(days_ago=21)

        granularity, weekly_totals = gather_user_growth()

        self.assertEqual(granularity, 'week')
        # Cumulative, not per-period: the running total only ever goes
        # up (or stays flat across an empty period), ending at the
        # grand total of 3.
        self.assertEqual(weekly_totals[-1][1], 3)
        for (_, n1), (_, n2) in zip(weekly_totals, weekly_totals[1:]):
            self.assertGreaterEqual(n2, n1)
        self.assertIn(1, [n for _, n in weekly_totals])

    def test_gather_user_growth_switches_to_monthly_for_long_spans(self):
        self._make_user(days_ago=WEEKLY_TO_MONTHLY_SPAN_DAYS + 30)
        self._make_user(days_ago=0)

        granularity, monthly_totals = gather_user_growth()

        self.assertEqual(granularity, 'month')
        self.assertEqual(monthly_totals[-1][1], 2)

    def test_gather_user_growth_handles_no_users(self):
        # DailyReportTest's own setUp() creates no User at all.
        self.assertEqual(gather_user_growth(), ('week', []))

    def test_single_tool_runs_use_workflow_steps_not_a_workflow_fk(self):
        """
        Regression guard: 'Tool' category WorkspaceHistory rows never get
        a Workflow FK (see tools/views.py's create_history() calls) - only
        workflow_steps carries the tool name. If _workflow_label ever
        started preferring workflow__name unconditionally, every
        single-tool run would collapse into a single 'Unknown' bucket.
        """
        self._make_history('Tool', workflow=None, workflow_steps='Gblocks')
        _, by_workflow = gather_all_time()
        self.assertEqual(by_workflow['Gblocks'], 1)
        self.assertNotIn('Unknown', by_workflow)

    def test_build_report_context_renders_charts_when_data_present(self):
        """
        Charts are inline (Content-ID) attachments, not base64 data: URIs
        - see workspace/reports.py's module docstring for why (many mail
          clients, Outlook included, don't render data: URI images in
          HTML email at all). build_report_context() returns the cid:
          name a chart was rendered under in the context, and the actual
          PNG bytes in a separate images dict for the caller to attach.
        """
        wf = Workflow.objects.create(
            galaxy_server=self.server, id_galaxy='wf2',
            name='PhyML OneClick', category='duplicated',
            description='PhyML OneClick', slug='wf2-copy')
        self._make_history('OneClick', workflow=wf)
        self._make_user()

        context, images = build_report_context()

        self.assertEqual(context['alltime_total'], 1)
        self.assertEqual(context['week_total'], 1)
        self.assertEqual(context['total_users'], 1)
        expected_charts = ['daily_category_chart', 'daily_oneclick_chart',
                            'alltime_category_chart', 'alltime_workflow_chart',
                            'weekly_chart', 'user_growth_chart']
        for key in expected_charts:
            cid = context[key]
            self.assertIsNotNone(cid, key)
            self.assertIn(cid, images)
            self.assertGreater(len(images[cid]), 0)
        # PNG magic bytes - these really are images, not placeholders.
        for png_bytes in images.values():
            self.assertTrue(png_bytes.startswith(b'\x89PNG\r\n\x1a\n'))
        self.assertEqual(len(images), len(expected_charts))

    def test_build_report_context_handles_no_data_at_all(self):
        context, images = build_report_context()
        self.assertEqual(context['alltime_total'], 0)
        self.assertEqual(context['week_total'], 0)
        self.assertIsNone(context['daily_category_chart'])
        self.assertIsNone(context['daily_oneclick_chart'])
        self.assertIsNone(context['alltime_category_chart'])
        self.assertIsNone(context['alltime_workflow_chart'])
        self.assertIsNone(context['weekly_chart'])
        self.assertIsNone(context['blast_length_chart'])
        self.assertEqual(context['blast_length_count'], 0)
        self.assertIsNone(context['user_growth_chart'])
        self.assertEqual(context['total_users'], 0)
        self.assertEqual(images, {})
        # Must still render without error - the template has to handle
        # every chart being None gracefully.
        html = render_report_html(context)
        self.assertIn('NGPhylogeny.fr', html)

    @override_settings(NGPHYLO_REPORT_RECIPIENTS=[])
    def test_send_daily_report_noops_without_recipients(self):
        send_daily_report()
        self.assertEqual(len(mail.outbox), 0)

    @override_settings(NGPHYLO_REPORT_RECIPIENTS=['team@example.org'],
                        NGPHYLO_REPORT_FROM_EMAIL='ngphylo@example.org')
    def test_send_daily_report_sends_html_email_to_configured_recipients(self):
        self._make_history('Tool', workflow_steps='MAFFT')

        send_daily_report()

        self.assertEqual(len(mail.outbox), 1)
        sent = mail.outbox[0]
        self.assertEqual(sent.to, ['team@example.org'])
        self.assertEqual(sent.from_email, 'ngphylo@example.org')
        self.assertEqual(len(sent.alternatives), 1)
        html_body, mimetype = sent.alternatives[0]
        self.assertEqual(mimetype, 'text/html')
        self.assertIn('MAFFT', html_body)
        # multipart/related wrapping the HTML + inline images (not
        # multipart/mixed), and the HTML references charts as cid:, not data:.
        self.assertIn(
            'multipart/related',
            [p.get_content_type() for p in sent.message().iter_parts()])
        self.assertNotIn('data:image', html_body)
        self.assertIn('cid:chart_alltime_category', html_body)
        # The charts are attached as inline images with matching
        # Content-IDs, not as ordinary (non-inline) file attachments.
        self.assertGreater(len(sent.attachments), 0)
        for attachment in sent.attachments:
            self.assertEqual(attachment.get_content_type(), 'image/png')
            self.assertEqual(attachment['Content-Disposition'].split(';')[0],
                              'inline')
            content_id = attachment['Content-ID'].strip('<>')
            self.assertIn('cid:%s' % content_id, html_body)

    def test_build_report_web_context_embeds_interactive_chart_data(self):
        """
        Unlike the emailed report (static matplotlib PNGs - mail clients
        like Outlook don't run JS at all, see reports.py's module
        docstring), the web page is rendered directly in a browser, which
        can run Chart.js - so instead of a rendered image, the context
        carries the raw chart data as JSON (chart_data_json, read by
        templates/workspace/_report_charts_init.html) for the browser's
        own JS to chart interactively. The daily_*_chart/etc. keys mean
        the same "is there data" thing they do for the email (truthy =
        show a chart), just as a plain bool here instead of a cid:/
        data: URI string.
        """
        self._make_history('Tool', workflow_steps='MAFFT')
        context = build_report_web_context()
        self.assertNotIn('data:image/png;base64,', context['chart_data_json'])
        chart_data = json.loads(context['chart_data_json'])
        self.assertEqual(chart_data['alltimeCategory']['labels'], ['Single Tool'])
        self.assertEqual(chart_data['alltimeCategory']['data'], [1])
        self.assertTrue(context['alltime_category_chart'])
        self.assertFalse(context['daily_oneclick_chart'])
        self.assertEqual(chart_data['dailyOneclick']['datasets'], [])

    def test_build_report_web_context_is_cached(self):
        """
        Assembling this report (the gather_* queries) is the actual slow
        part a real user hit - build_report_web_context() caches its
        result rather than rebuilding it from scratch on every call
        within REPORT_WEB_CACHE_TTL.
        """
        self._make_history('Tool', workflow_steps='MAFFT')

        with patch('workspace.reports._gather_all',
                   wraps=_gather_all) as mock_gather:
            first = build_report_web_context()
            second = build_report_web_context()
            self.assertEqual(mock_gather.call_count, 1)
        self.assertEqual(first, second)

        with patch('workspace.reports._gather_all',
                   wraps=_gather_all) as mock_gather:
            build_report_web_context(force_refresh=True)
            self.assertEqual(mock_gather.call_count, 1)


class DailyReportViewTest(TestCase):
    """
    Access-control tests for workspace.views.daily_report_view (URL name
    'daily_report', /workspace/report) - must be admin/staff only.
    """

    def setUp(self):
        cache.clear()
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)

    def test_anonymous_user_is_redirected_to_login(self):
        response = self.client.get('/workspace/report')
        self.assertEqual(response.status_code, 302)
        self.assertIn('/account/login', response.url)

    def test_non_staff_user_is_redirected_to_login(self):
        User.objects.create_user('regularuser', password='pw')
        self.client.login(username='regularuser', password='pw')
        response = self.client.get('/workspace/report')
        self.assertEqual(response.status_code, 302)
        self.assertIn('/account/login', response.url)

    def test_staff_user_sees_the_report(self):
        User.objects.create_user('staffuser', password='pw', is_staff=True)
        self.client.login(username='staffuser', password='pw')
        WorkspaceHistory.objects.create(
            history='view-test', name='test', email='', monitored=True,
            finished=True, source_ip='127.0.0.1', workflow_category='Tool',
            workflow_steps='MAFFT', galaxy_server=self.server)

        response = self.client.get('/workspace/report')

        self.assertEqual(response.status_code, 200)
        content = response.content.decode()
        self.assertIn('Daily Workflow Report', content)
        self.assertIn('MAFFT', content)
        # Interactive Chart.js canvases, not static PNGs - see
        # DailyReportTest.test_build_report_web_context_embeds_interactive_chart_data
        # for the underlying context-data assertions this renders from.
        self.assertIn('chart-alltime-category', content)
        self.assertIn('js/chart-4.5.1.umd.min.js', content)
        self.assertNotIn('data:image/png;base64,', content)

    def test_refresh_param_bypasses_the_cache(self):
        User.objects.create_user('staffuser', password='pw', is_staff=True)
        self.client.login(username='staffuser', password='pw')

        with patch('workspace.views.build_report_web_context',
                   wraps=build_report_web_context) as mock_build:
            self.client.get('/workspace/report')
            self.client.get('/workspace/report')
            self.assertEqual(
                [c.kwargs.get('force_refresh', False)
                 for c in mock_build.call_args_list],
                [False, False])

            self.client.get('/workspace/report?refresh=1')
            self.assertTrue(
                mock_build.call_args_list[-1].kwargs.get('force_refresh'))


class RunningJobsViewTest(TestCase):
    """
    Access-control + content tests for workspace.views.running_jobs_view
    (URL name 'running_jobs', /workspace/running) - admin/staff only,
    same access-control pattern as daily_report_view
    (DailyReportViewTest above). Lists still-running WorkspaceHistory and
    BlastRun rows together, oldest first - finished/deleted rows of
    either kind must not show up, since this is meant to answer "what's
    running right now", not a usage history.
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)

    def test_anonymous_user_is_redirected_to_login(self):
        response = self.client.get('/workspace/running')
        self.assertEqual(response.status_code, 302)
        self.assertIn('/account/login', response.url)

    def test_non_staff_user_is_redirected_to_login(self):
        User.objects.create_user('regularuser', password='pw')
        self.client.login(username='regularuser', password='pw')
        response = self.client.get('/workspace/running')
        self.assertEqual(response.status_code, 302)
        self.assertIn('/account/login', response.url)

    def test_staff_user_sees_running_jobs_oldest_first_with_step_counts(self):
        User.objects.create_user('staffuser', password='pw', is_staff=True)
        self.client.login(username='staffuser', password='pw')

        older = WorkspaceHistory.objects.create(
            history='hist-older', name='Older run', email='', monitored=True,
            finished=False, deleted=False, source_ip='127.0.0.1',
            workflow_category='OneClick', workflow_steps='',
            galaxy_server=self.server,
            history_content_json=json.dumps([
                {'id': 'd1', 'hid': 1, 'name': 'a', 'state': 'ok'},
                {'id': 'd2', 'hid': 2, 'name': 'b', 'state': 'running'},
            ]))
        WorkspaceHistory.objects.filter(pk=older.pk).update(
            created_date=timezone.now() - timedelta(hours=2))

        WorkspaceHistory.objects.create(
            history='hist-newer', name='Newer run', email='', monitored=True,
            finished=False, deleted=False, source_ip='127.0.0.1',
            workflow_category='Tool', workflow_steps='MAFFT',
            galaxy_server=self.server,
            history_content_json=json.dumps([
                {'id': 'd1', 'hid': 1, 'name': 'a', 'state': 'queued'},
            ]))

        # Should NOT show up: finished, or deleted.
        WorkspaceHistory.objects.create(
            history='hist-finished', name='Finished run', email='',
            monitored=True, finished=True, deleted=False,
            source_ip='127.0.0.1', workflow_category='OneClick',
            workflow_steps='', galaxy_server=self.server)
        WorkspaceHistory.objects.create(
            history='hist-deleted', name='Deleted run', email='',
            monitored=True, finished=False, deleted=True,
            source_ip='127.0.0.1', workflow_category='OneClick',
            workflow_steps='', galaxy_server=self.server)

        blast_running = BlastRun.objects.create(
            query_id='query1', status=BlastRun.RUNNING, server=BlastRun.NCBI,
            blastprog='blastn', deleted=False)
        BlastRun.objects.filter(pk=blast_running.pk).update(
            date=timezone.now() - timedelta(hours=1))
        # Should NOT show up: a finished BLAST run.
        BlastRun.objects.create(
            query_id='query2', status=BlastRun.FINISHED, server=BlastRun.NCBI,
            blastprog='blastn', deleted=False)

        response = self.client.get('/workspace/running')

        self.assertEqual(response.status_code, 200)
        content = response.content.decode()
        self.assertIn('Older run', content)
        self.assertIn('Newer run', content)
        self.assertIn('query1', content)
        # Regression guard: BlastRun.BLASTSERVERS used to label NCBI
        # runs as "Pasteur" too (see blast/models.py) - this page's own
        # server_labels lookup would have silently inherited that.
        self.assertIn('NCBI BLAST', content)
        self.assertNotIn('Finished run', content)
        self.assertNotIn('Deleted run', content)
        self.assertNotIn('query2', content)
        # Oldest (2h ago) first, then the BLAST run (1h ago), then the
        # just-created workflow run.
        self.assertLess(content.index('Older run'), content.index('query1'))
        self.assertLess(content.index('query1'), content.index('Newer run'))
        # 1 of "Older run"'s 2 datasets is 'ok'.
        self.assertIn('1 / 2', content)

    def test_runtime_is_rounded_to_whole_seconds(self):
        User.objects.create_user('staffuser', password='pw', is_staff=True)
        self.client.login(username='staffuser', password='pw')

        fixed_now = timezone.now().replace(microsecond=800000)
        ws = WorkspaceHistory.objects.create(
            history='hist-frac', name='Fractional run', email='',
            monitored=True, finished=False, deleted=False,
            source_ip='127.0.0.1', workflow_category='OneClick',
            workflow_steps='', galaxy_server=self.server)
        WorkspaceHistory.objects.filter(pk=ws.pk).update(
            created_date=fixed_now - timedelta(seconds=39, microseconds=226169))

        br = BlastRun.objects.create(
            query_id='blast-frac', status=BlastRun.RUNNING,
            server=BlastRun.NCBI, blastprog='blastn', deleted=False)
        BlastRun.objects.filter(pk=br.pk).update(
            date=fixed_now - timedelta(seconds=12, microseconds=700000))

        with patch('workspace.views.timezone.now', return_value=fixed_now):
            response = self.client.get('/workspace/running')

        self.assertEqual(response.status_code, 200)
        content = response.content.decode()
        self.assertIn('>0:00:39<', content)
        self.assertIn('>0:00:13<', content)
        self.assertNotIn('0:00:39.', content)
        self.assertNotIn('0:00:12.', content)


class JobCompletionEmailTest(TestCase):
    """
    Tests for workspace/emails.py (the HTML job-completion email sent by
    workspace.tasks.updateworkspacestatus once a monitored history's jobs
    are all done) - NGPhylogeny.fr/Institut Pasteur branded, with inline
    (Content-ID) header/footer logos rather than base64 data: URIs (see
    the module docstring - same reasoning as the daily report).
    """

    def _built(self, error=False):
        return build_job_completion_email('hist123', 'user@example.org', error)

    @override_settings(NGPHYLO_REPORT_FROM_EMAIL='ngphylogeny@pasteur.fr')
    def test_success_email_content_and_structure(self):
        msg = self._built(error=False)

        self.assertEqual(msg.to, ['user@example.org'])
        self.assertEqual(msg.from_email, 'ngphylogeny@pasteur.fr')
        self.assertIn('finished', msg.subject)
        self.assertNotIn('error', msg.subject.lower())

        self.assertEqual(len(msg.alternatives), 1)
        html_body, mimetype = msg.alternatives[0]
        self.assertEqual(mimetype, 'text/html')
        self.assertIn('Institut Pasteur', html_body)
        self.assertIn('Finished successfully', html_body)
        self.assertNotIn('Finished with errors', html_body)
        self.assertIn('hist123', html_body)
        self.assertIn('doi.org/10.1093/nar/gkz303', html_body)
        # No C3BI/CNRS branding - just Institut Pasteur.
        self.assertNotIn('C3BI', html_body)
        self.assertNotIn('CNRS', html_body)

        # multipart/related with two inline logo attachments, matching
        # cid: references in the HTML - not data: URIs, and not ordinary
        # (non-inline) file attachments - see reports.py/tasks.py's
        # daily-report email for why this exact structure matters.
        self.assertIn(
            'multipart/related',
            [p.get_content_type() for p in msg.message().iter_parts()])
        self.assertNotIn('data:image', html_body)
        self.assertEqual(len(msg.attachments), 2)
        for attachment in msg.attachments:
            self.assertEqual(attachment.get_content_type(), 'image/png')
            self.assertEqual(attachment['Content-Disposition'].split(';')[0],
                              'inline')
            content_id = attachment['Content-ID'].strip('<>')
            self.assertIn('cid:%s' % content_id, html_body)

    def test_error_email_shows_error_status(self):
        msg = self._built(error=True)
        self.assertIn('error', msg.subject.lower())
        html_body, _ = msg.alternatives[0]
        self.assertIn('Finished with errors', html_body)
        self.assertNotIn('Finished successfully', html_body)

    @override_settings(NGPHYLO_HTTPS_HOST='ngphylogeny.fr')
    def test_results_link_uses_https_when_configured(self):
        msg = self._built()
        html_body, _ = msg.alternatives[0]
        self.assertIn('https://ngphylogeny.fr/workspace/history/hist123',
                       html_body)

    @override_settings(NGPHYLO_HTTPS_HOST=None)
    def test_results_link_falls_back_to_http(self):
        msg = self._built()
        html_body, _ = msg.alternatives[0]
        # Only the site links should fall back to http - the citation's
        # DOI link is always https regardless of site config.
        self.assertIn('http://ngphylogeny.fr/workspace/history/hist123',
                       html_body)
        self.assertNotIn('https://ngphylogeny.fr', html_body)

    def test_send_job_completion_email_actually_sends(self):
        send_job_completion_email('hist456', 'someone@example.org', False)
        self.assertEqual(len(mail.outbox), 1)
        self.assertEqual(mail.outbox[0].to, ['someone@example.org'])

    @override_settings(NGPHYLO_REPORT_FROM_EMAIL='authorized@pasteur.fr')
    def test_sender_reuses_the_report_from_email_setting(self):
        """
        Regression test: this used to hardcode 'ngphylogeny@pasteur.fr' as
        the sender, which the real SMTP account isn't authorized to send
        as (institutional "Send As" restriction) - hit for real sending a
        live test email, exactly like the daily report hit the same class
        of issue earlier. Reuses NGPHYLO_REPORT_FROM_EMAIL instead of a
        second, independently-hardcoded address.
        """
        msg = self._built()
        self.assertEqual(msg.from_email, 'authorized@pasteur.fr')


class HistoryStepChainTemplateTest(TestCase):
    """
    templates/workspace/include/history_contents_refreshable.html's
    graphical step-chain (above the detailed dataset table, included by
    history_contents_provenance_ajax.html into workspace/history.html) -
    one box per tool step, colored by status. Rendered directly against
    the template (not through HistoryDetailView) since Galaxy-connected
    views (galaxy.decorator.connection_galaxy) have no existing
    mocking pattern anywhere in this codebase to build a real
    request/response test on - this covers what's actually new here
    (the template logic/JS it emits), the same way
    DailyReportTest.test_build_report_context_handles_no_data_at_all
    above calls render_report_html() directly rather than through a
    view.
    """

    def _render(self, history_content):
        rf = RequestFactory()
        request = rf.get('/workspace/history/fakehist123')
        request.session = {}

        class FakeObj:
            pass
        obj = FakeObj()
        obj.history_content = history_content
        obj.history_info = {'id': 'fakehist123', 'name': 'Test run'}
        obj.finished = False
        obj.name = 'Test run'
        obj.email = ''
        obj.workflow = None

        return render_to_string('workspace/history.html',
                                 {'object': obj, 'request': request,
                                  'csrf_token': 'faketoken'},
                                 request=request)

    def test_step_chain_container_present_with_multiple_datasets(self):
        html = self._render([
            {'id': 'd1', 'hid': 1, 'name': 'input.fasta', 'state': 'ok',
             'visible': True, 'extension': 'fasta'},
            {'id': 'd2', 'hid': 2, 'name': 'MAFFT alignment', 'state': 'ok',
             'visible': True, 'extension': 'fasta'},
        ])
        self.assertIn('id="workflow-step-chain"', html)
        self.assertIn('var historySteps', html)

    def test_history_steps_emitted_oldest_first_with_id_name_state(self):
        """
        The table below sorts newest-first (dictsortreversed) - the step
        chain deliberately uses the opposite order (dictsort) since a
        left-to-right chain of boxes reads naturally as progress through
        the pipeline, from its first step to its most recent.
        """
        html = self._render([
            {'id': 'd2', 'hid': 2, 'name': 'MAFFT alignment', 'state': 'ok',
             'visible': True, 'extension': 'fasta'},
            {'id': 'd1', 'hid': 1, 'name': 'input.fasta', 'state': 'ok',
             'visible': True, 'extension': 'fasta'},
        ])
        start = html.index('var historySteps')
        end = html.index('];', start)
        snippet = html[start:end]
        self.assertLess(
            snippet.index('input.fasta'), snippet.index('MAFFT alignment'),
            'expected the oldest dataset (hid 1) before the newest (hid 2)')

    def test_history_steps_are_escaped(self):
        """
        Regression guard: dataset names come from Galaxy, not from a
        trusted source - a name containing a quote or HTML must not
        break out of the JS string literal.
        """
        html = self._render([
            {'id': 'd1', 'hid': 1, 'name': 'weird"</script><b>name',
             'state': 'ok', 'visible': True, 'extension': 'fasta'},
            {'id': 'd2', 'hid': 2, 'name': 'second', 'state': 'ok',
             'visible': True, 'extension': 'fasta'},
        ])
        self.assertNotIn('weird"</script>', html)
        self.assertIn('</script>', html)  # the real closing tags survive


class HistoryTableRedesignTest(TestCase):
    """
    Regression tests for the dataset table's redesign (card container,
    color-coded status pills reusing the step-chain's own palette, line-
    art SVG icon buttons with a fixed set of action slots so the same
    action lines up in the same column across rows) - the old plain
    Bootstrap-striped table with bare glyphicon buttons should be
    entirely gone, not just visually superseded.
    """

    def _render(self, history_content):
        rf = RequestFactory()
        request = rf.get('/workspace/history/fakehist123')
        request.session = {}

        class FakeObj:
            pass
        obj = FakeObj()
        obj.history_content = history_content
        obj.history_info = {'id': 'fakehist123', 'name': 'Test run'}
        obj.finished = False
        obj.name = 'Test run'
        obj.email = ''
        obj.workflow = None

        return render_to_string('workspace/history.html',
                                 {'object': obj, 'request': request,
                                  'csrf_token': 'faketoken'},
                                 request=request)

    def test_ok_row_shows_a_done_pill_and_no_old_glyphicons(self):
        html = self._render([
            {'id': 'd1', 'hid': 1, 'name': 'input.fasta', 'state': 'ok',
             'visible': True, 'extension': 'fasta'},
            {'id': 'd2', 'hid': 2, 'name': 'MAFFT alignment', 'state': 'ok',
             'visible': True, 'extension': 'fasta'},
        ])
        self.assertIn('history-table-card', html)
        self.assertIn('status-pill-ok', html)
        self.assertIn('<span class="dot"></span>Done', html)
        # The whole point: no leftover glyphicon-based buttons/status
        # from the previous design.
        self.assertNotIn('glyphicon-ok', html)
        self.assertNotIn('glyphicon-download-alt', html)
        self.assertNotIn('glyphicon-eye-open', html)

    def test_action_slots_stay_aligned_for_a_plain_dataset(self):
        """
        A dataset with no special extension gets the 4 always-present
        actions (session/params/stdout/download/display is 5, actually -
        see below) plus two empty spacer slots (shared tree/MSA viewer
        slot, iTOL slot) so it still lines up with rows that do have
        those actions.
        """
        html = self._render([
            {'id': 'd1', 'hid': 1, 'name': 'input.fasta', 'state': 'ok',
             'visible': True, 'extension': 'fasta'},
            {'id': 'd2', 'hid': 2, 'name': 'some.txt', 'state': 'ok',
             'visible': True, 'extension': 'txt'},
        ])
        # d2 is .txt - no MSAViewer/tree-viewer/iTOL - just the two
        # trailing empty spacer slots.
        self.assertIn(
            '<span class="action-slot"></span>\n              '
            '<span class="action-slot wide"></span>', html)

    def test_error_row_shows_an_error_pill_and_the_messages_button(self):
        html = self._render([
            {'id': 'd1', 'hid': 1, 'name': 'input.fasta', 'state': 'ok',
             'visible': True, 'extension': 'fasta'},
            {'id': 'd2', 'hid': 2, 'name': 'broken output', 'state': 'error',
             'visible': True, 'extension': 'txt'},
        ])
        self.assertIn('status-pill-error', html)
        self.assertIn('<span class="dot"></span>Error', html)
        self.assertIn('icon-btn danger" title="Show messages"', html)


class HistoryPartialRefreshTemplateTest(TestCase):
    """
    Regression test: the history detail page used to poll with a full
    location.reload() every 10s, then (still too slow-feeling) a plain
    $('#history-refreshable-region').load(...) every 10s - .load() blanks
    the region immediately, so the step chain/table visibly disappeared
    and slowly rebuilt (several AJAX round trips for tool-name
    resolution) on every tick. It now loads into a hidden
    #history-refreshable-staging container instead (?staging=1) and lets
    history_contents_refreshable.html's own script build the whole thing
    out of sight, only swapping the finished result into
    #history-refreshable-region once fully resolved. Covers: the outer
    page wiring up window.historyRefreshTimer/the staging container the
    JS targets; a non-staging render (the very first, direct {% include
    %}) targeting the live region directly and never containing the swap
    script (running it there would empty() the live region using the
    otherwise-untouched, empty staging container - see the template's own
    comments); a staging render targeting the staging container and
    containing the swap; and the refreshed fragment's own "the run is
    finished" check knowing to stop polling - re-evaluated fresh on every
    reload rather than only once at the initial page load, unlike before.
    """

    def _obj(self, finished):
        class FakeObj:
            pass
        obj = FakeObj()
        # 2+ datasets - the "please wait" state (see
        # HistoryUnifiedWaitStateTest below) is what history_contents_
        # refreshable.html shows for fewer than that.
        obj.history_content = [
            {'id': 'd1', 'hid': 1, 'name': 'input.fasta', 'state': 'ok',
             'visible': True, 'extension': 'fasta'},
            {'id': 'd2', 'hid': 2, 'name': 'MAFFT alignment', 'state': 'ok',
             'visible': True, 'extension': 'fasta'},
        ]
        obj.history_info = {'id': 'fakehist123', 'name': 'Test run'}
        obj.finished = finished
        obj.monitored = True
        obj.name = 'Test run'
        obj.email = ''
        obj.workflow = None
        return obj

    def _request(self):
        request = RequestFactory().get('/workspace/history/fakehist123')
        request.session = {}
        return request

    def test_outer_page_wires_up_the_refreshable_region_and_timer(self):
        request = self._request()
        html = render_to_string(
            'workspace/history.html',
            {'object': self._obj(False), 'request': request,
             'csrf_token': 'faketoken'},
            request=request)
        self.assertIn('id="history-refreshable-region"', html)
        self.assertIn('id="history-refreshable-staging"', html)
        self.assertIn('window.historyRefreshTimer', html)
        self.assertIn(
            "$('#history-refreshable-staging').load(", html)
        # function refresh() { location.reload(); } is what this
        # replaced - checked for the actual function body, not just the
        # bare phrase "location.reload()", since an explanatory comment
        # in the new code legitimately mentions it too.
        self.assertNotIn('function refresh() {\n\tlocation.reload();', html)

    def test_non_staging_fragment_targets_the_live_region_with_no_swap_script(self):
        request = self._request()
        html = render_to_string(
            'workspace/include/history_contents_refreshable.html',
            {'object': self._obj(False), 'request': request,
             'csrf_token': 'faketoken'},
            request=request)
        self.assertIn("var $root = $('#history-refreshable-region');", html)
        self.assertNotIn(
            '$.when(window.__historyStepChainReady, '
            'window.__historyTableReady).done(function () {', html)

    def test_staging_fragment_targets_the_staging_container_and_has_the_swap(self):
        request = self._request()
        html = render_to_string(
            'workspace/include/history_contents_refreshable.html',
            {'object': self._obj(False), 'request': request,
             'csrf_token': 'faketoken', 'staging': True},
            request=request)
        self.assertIn(
            "var $root = $('#history-refreshable-staging');", html)
        self.assertIn(
            '$.when(window.__historyStepChainReady, '
            'window.__historyTableReady).done(function () {', html)
        self.assertIn(
            "$('#history-refreshable-region').empty()."
            "append($root.contents());", html)

    def test_unfinished_fragment_does_not_stop_polling(self):
        request = self._request()
        html = render_to_string(
            'workspace/include/history_contents_refreshable.html',
            {'object': self._obj(False), 'request': request,
             'csrf_token': 'faketoken'},
            request=request)
        self.assertNotIn('clearInterval(window.historyRefreshTimer)', html)

    def test_finished_fragment_stops_polling(self):
        request = self._request()
        html = render_to_string(
            'workspace/include/history_contents_refreshable.html',
            {'object': self._obj(True), 'request': request,
             'csrf_token': 'faketoken'},
            request=request)
        self.assertIn('clearInterval(window.historyRefreshTimer)', html)

    def test_info_refresh_banner_is_gone(self):
        """
        The "This page is will be refreshed in N sec." banner + countdown
        (#info-refresh) were removed outright - they described the old
        full-page-reload behavior and were never updated for the
        background-staged refresh above, which doesn't visibly reload
        anything for the banner to announce.
        """
        request = self._request()
        html = render_to_string(
            'workspace/history.html',
            {'object': self._obj(False), 'request': request,
             'csrf_token': 'faketoken'},
            request=request)
        self.assertNotIn('info-refresh', html)
        self.assertNotIn('countdown_span', html)

    def test_manual_refresh_button_is_gone(self):
        """
        The manual "Refresh" button (onclick="refresh()") is redundant
        now that the page already refreshes itself in the background
        every 10s - removed, though the refresh() function itself stays
        (still what drives that automatic polling).
        """
        request = self._request()
        html = render_to_string(
            'workspace/history.html',
            {'object': self._obj(False), 'request': request,
             'csrf_token': 'faketoken'},
            request=request)
        self.assertNotIn('onclick="refresh()"', html)
        self.assertIn('function refresh() {', html)

    def test_table_grouping_never_merges_unresolved_rows(self):
        """
        Regression test: the table's grouping script starts id_tool at ''
        and an unresolved dataset's own cell stays at its default data=''
        too (never overwritten - there's nothing to set) - a bare
        `id_tool == toolId` comparison matches '' against '' from the
        very first row onward whenever nothing resolves, collapsing every
        such row into one and $(el).remove()-ing the rest instead of
        leaving each its own visible row with a blank Tool label. Hit for
        real: a bug in the load-reduction refactor above left
        dataset_tool_ids/tool_names completely unresolved on
        HistoryDetailView's first render, and this compounded it further
        - not just blank Tool labels, but most rows vanishing from the
        table outright.
        """
        request = self._request()
        html = render_to_string(
            'workspace/include/history_contents_refreshable.html',
            {'object': self._obj(False), 'request': request,
             'csrf_token': 'faketoken', 'staging': True},
            request=request)
        self.assertIn("toolId !== '' && id_tool === toolId", html)

    def test_citations_are_embedded_server_side_not_fetched_by_ajax(self):
        """
        Regression test: citations used to be fetched via a client-side
        $.getJSON call from within this fragment (itself a fix for an
        even older bug - see git history - where it was only ever
        fetched once from the outer shell, missing anything from a page
        loaded during the "please wait" state). That AJAX call was one
        of three independent, redundant Galaxy-backed AJAX round trips
        this fragment made every 10s poll (see CLAUDE.md's step-chain
        section for the real production incident - pod restarts - this
        contributed to) - now HistoryContentRefreshView.get_context_data
        resolves citations server-side (reusing the same dataset_tool_ids
        it already computes for the step chain/table) and this fragment
        just writes the result into the DOM, no AJAX call left at all.
        """
        request = self._request()
        fragment_html = render_to_string(
            'workspace/include/history_contents_refreshable.html',
            {'object': self._obj(False), 'request': request,
             'csrf_token': 'faketoken', 'staging': True,
             'citations': ['<b>Citation A</b>', '<b>Citation B</b>']},
            request=request)
        self.assertNotIn('$.getJSON(', fragment_html)
        # escapejs turns <b> into <b> (defense in depth against
        # a citation string breaking out of the JS string literal) -
        # check for the actual escaped form, not the raw text.
        self.assertIn('Citation A\\u003C/b\\u003E', fragment_html)
        self.assertIn('Citation B\\u003C/b\\u003E', fragment_html)
        self.assertIn('$("#pub-container").html(citationItems', fragment_html)


class HistoryUnifiedWaitStateTest(TestCase):
    """
    Regression test: workspace/include/history_wait.html used to be a
    completely separate template (full-page location.reload() every 10s,
    its own differently-styled name/email inputs, a Url field, its own
    copy of the info-refresh banner) shown instead of
    history_contents_provenance_ajax.html whenever a history had fewer
    than 2 datasets yet (a run just starting). Deleted - that state is
    now just a branch inside history_contents_refreshable.html (see its
    own top comment), so it automatically gets the exact same shell
    (styled name/email panel, no Url field, no info-refresh banner) and
    the exact same background-staged 10s polling as the real step-chain/
    table view, with nothing bespoke left to drift out of sync again.
    """

    def _obj(self, history_content):
        class FakeObj:
            pass
        obj = FakeObj()
        obj.history_content = history_content
        obj.history_info = {'id': 'fakehist123', 'name': 'Test run'}
        obj.finished = False
        obj.name = 'Test run'
        obj.email = ''
        obj.workflow = None
        return obj

    def _request(self):
        request = RequestFactory().get('/workspace/history/fakehist123')
        request.session = {}
        return request

    def test_no_datasets_yet_shows_the_wait_message_via_the_same_shell(self):
        request = self._request()
        html = render_to_string(
            'workspace/history.html',
            {'object': self._obj([]), 'request': request,
             'csrf_token': 'faketoken'},
            request=request)
        self.assertIn(
            'Analysis is being initialized on the Galaxy server', html)
        # Same shell as the ready state: styled panel, no Url field, no
        # info-refresh banner, same background-staged polling wired up.
        self.assertIn('history-meta-panel', html)
        self.assertIn('id="history-refreshable-region"', html)
        self.assertIn('id="history-refreshable-staging"', html)
        self.assertIn('window.historyRefreshTimer', html)
        self.assertNotIn('info-refresh', html)
        # The old Url field's own clipboard-copy button - a more precise
        # marker than the bare word "Url", which also legitimately shows
        # up in this file's own explanatory CSS comments.
        self.assertNotIn('data-clipboard-text', html)

    def test_exactly_one_dataset_still_shows_the_wait_message(self):
        request = self._request()
        html = render_to_string(
            'workspace/history.html',
            {'object': self._obj([
                {'id': 'd1', 'hid': 1, 'name': 'input.fasta', 'state': 'ok',
                 'visible': True, 'extension': 'fasta'},
            ]), 'request': request, 'csrf_token': 'faketoken'},
            request=request)
        self.assertIn(
            'Analysis is being initialized on the Galaxy server', html)
        self.assertNotIn('id="workflow-step-chain"', html)

    def test_wait_state_resolves_its_readiness_deferreds_immediately(self):
        """
        Nothing async happens in the wait state - the staging-swap script
        (history_contents_refreshable.html) would otherwise wait forever
        on deferreds that only the step-chain/table-building scripts
        (skipped here) ever resolve.
        """
        request = self._request()
        html = render_to_string(
            'workspace/include/history_contents_refreshable.html',
            {'object': self._obj([]), 'request': request,
             'csrf_token': 'faketoken', 'staging': True},
            request=request)
        self.assertIn('window.__historyStepChainReady.resolve();', html)
        self.assertIn('window.__historyTableReady.resolve();', html)
        self.assertIn(
            '$.when(window.__historyStepChainReady, '
            'window.__historyTableReady).done(function () {', html)


class ResolveDatasetToolsTest(TestCase):
    """
    Unit tests for resolve_dataset_tools/build_citations - the helpers
    HistoryContentRefreshView now uses to resolve dataset->tool_id/
    tool_id->name/citations once per poll, shared across the step chain,
    the table, and the citations list (previously three independent,
    redundant rounds of Galaxy-backed AJAX calls every 10s - see
    CLAUDE.md's step-chain section for the real production incident,
    pod restarts, this contributed to). Tested directly against a mocked
    `gi` rather than through the decorated view/HTTP layer - see
    HistoryContentRefreshViewTest below for that.
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        with patch('tools.models.requests.get',
                   return_value=Mock(status_code=200, json=lambda: {
                       'id': 'mafft', 'name': 'ignored', 'version': '1.0',
                       'inputs': [], 'outputs': [],
                   })):
            self.tool = Tool.objects.create(
                galaxy_server=self.server, id_galaxy='mafft',
                name='MAFFT', description='Alignment', version='1.0')

    def test_resolves_tool_ids_and_prefers_the_local_tool_name(self):
        gi = Mock()
        gi.histories.show_dataset_provenance.side_effect = (
            lambda history_id, dataset_id, follow: {'tool_id': 'mafft'})

        dataset_tool_ids, tool_names = resolve_dataset_tools(
            gi, self.server, 'hist1', ['d1', 'd2'])

        self.assertEqual(dataset_tool_ids, {'d1': 'mafft', 'd2': 'mafft'})
        self.assertEqual(tool_names, {'mafft': 'MAFFT'})
        # The whole point: a tool already known locally shouldn't need a
        # Galaxy API call at all to get its name.
        gi.tools.show_tool.assert_not_called()

    def test_second_poll_makes_no_galaxy_calls(self):
        """
        The real load problem: every 10s poll re-fetched provenance for
        every dataset, though a dataset's tool never changes.
        """
        gi = Mock()
        gi.histories.show_dataset_provenance.return_value = {'tool_id': 'unknown_tool'}
        gi.tools.show_tool.return_value = {'name': 'Unknown Tool'}

        first = resolve_dataset_tools(gi, self.server, 'hist1', ['d1', 'd2'])
        gi.histories.show_dataset_provenance.reset_mock()
        gi.tools.show_tool.reset_mock()
        second = resolve_dataset_tools(gi, self.server, 'hist1', ['d1', 'd2'])

        self.assertEqual(first, second)
        gi.histories.show_dataset_provenance.assert_not_called()
        gi.tools.show_tool.assert_not_called()

    def test_only_a_new_dataset_is_fetched(self):
        gi = Mock()
        gi.histories.show_dataset_provenance.return_value = {'tool_id': 'mafft'}
        resolve_dataset_tools(gi, self.server, 'hist1', ['d1'])
        gi.histories.show_dataset_provenance.reset_mock()

        dataset_tool_ids, _ = resolve_dataset_tools(
            gi, self.server, 'hist1', ['d1', 'd2'])

        self.assertEqual(dataset_tool_ids, {'d1': 'mafft', 'd2': 'mafft'})
        gi.histories.show_dataset_provenance.assert_called_once_with(
            'hist1', 'd2', follow=False)

    def test_failed_or_unassigned_dataset_is_retried_on_the_next_poll(self):
        gi = Mock()
        gi.histories.show_dataset_provenance.side_effect = [
            ConnectionError('boom'), {'tool_id': None}]
        dataset_tool_ids, _ = resolve_dataset_tools(
            gi, self.server, 'hist1', ['d1', 'd2'])
        self.assertEqual(dataset_tool_ids, {})

        gi.histories.show_dataset_provenance.side_effect = None
        gi.histories.show_dataset_provenance.return_value = {'tool_id': 'mafft'}
        dataset_tool_ids, _ = resolve_dataset_tools(
            gi, self.server, 'hist1', ['d1', 'd2'])
        self.assertEqual(dataset_tool_ids, {'d1': 'mafft', 'd2': 'mafft'})

    def test_cache_is_per_history(self):
        gi = Mock()
        gi.histories.show_dataset_provenance.return_value = {'tool_id': 'mafft'}
        resolve_dataset_tools(gi, self.server, 'hist1', ['d1'])
        gi.histories.show_dataset_provenance.reset_mock()

        resolve_dataset_tools(gi, self.server, 'hist2', ['d1'])

        gi.histories.show_dataset_provenance.assert_called_once()

    def test_falls_back_to_galaxy_for_an_unknown_tool(self):
        gi = Mock()
        gi.histories.show_dataset_provenance.return_value = {'tool_id': 'unknown_tool'}
        gi.tools.show_tool.return_value = {'name': 'Unknown Tool'}

        dataset_tool_ids, tool_names = resolve_dataset_tools(
            gi, self.server, 'hist1', ['d1'])

        self.assertEqual(tool_names, {'unknown_tool': 'Unknown Tool'})
        gi.tools.show_tool.assert_called_once_with(tool_id='unknown_tool')

    def test_a_dataset_that_fails_to_resolve_is_just_left_out(self):
        gi = Mock()
        gi.histories.show_dataset_provenance.side_effect = requests.exceptions.Timeout('boom')

        dataset_tool_ids, tool_names = resolve_dataset_tools(
            gi, self.server, 'hist1', ['d1'])

        self.assertEqual(dataset_tool_ids, {})
        self.assertEqual(tool_names, {})

    def test_build_citations_includes_ngphylo_plus_resolved_tools(self):
        # self.tool has no Citation rows of its own here - just checks
        # ngphylo's own citation is always present regardless.
        refs = build_citations({'d1': 'mafft'})
        self.assertEqual(len(refs), 1)
        self.assertIn('NGPhylogeny.fr', refs[0])

    def test_build_citations_extends_with_a_resolved_tools_own_citations(self):
        from tools.models import Citation
        Citation.objects.create(
            tool=self.tool, reference='@article{a,title={MAFFT paper}}')
        refs = build_citations({'d1': 'mafft'})
        self.assertEqual(len(refs), 2)
        self.assertTrue(any('MAFFT paper' in r for r in refs))


class RoCrateMetadataTest(TestCase):
    """
    Unit tests for build_rocrate_metadata (workspace/rocrate.py) - pure
    function, given already-resolved dataset_tool_ids/tool_names (see
    ResolveDatasetToolsTest above for that half), so no Galaxy/bioblend
    mocking needed here, just a real WorkspaceHistory/Tool/Citation
    fixture to build the crate from.
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        with patch('tools.models.requests.get',
                   return_value=Mock(status_code=200, json=lambda: {
                       'id': 'mafft', 'name': 'ignored', 'version': '1.0',
                       'inputs': [], 'outputs': [],
                   })):
            self.tool = Tool.objects.create(
                galaxy_server=self.server, id_galaxy='mafft',
                name='MAFFT', description='Alignment', version='1.0')
        from tools.models import Citation
        Citation.objects.create(
            tool=self.tool,
            reference='@article{a,author={Katoh K},title={MAFFT},'
                      'journal={NAR},year={2013}}')

        self.history = WorkspaceHistory.objects.create(
            history='hist1', name='My analysis', email='',
            monitored=True, finished=True, source_ip='127.0.0.1',
            workflow_category='OneClick', workflow_steps='MAFFT.BMGE',
            galaxy_server=self.server)
        self.history.history_content = [
            {'id': 'd1', 'hid': 1, 'name': 'input.fasta', 'state': 'ok',
             'extension': 'fasta'},
            {'id': 'd2', 'hid': 2, 'name': 'MAFFT alignment', 'state': 'ok',
             'extension': 'fasta'},
        ]
        self.history.history_info = {
            'id': 'hist1', 'create_time': '2026-09-01T10:00:00.000000',
            'update_time': '2026-09-01T10:05:00.000000'}

    def test_root_dataset_and_context(self):
        metadata = build_rocrate_metadata(self.history, {'d1': 'mafft'},
                                          {'mafft': 'MAFFT'})
        self.assertEqual(
            metadata['@context'], 'https://w3id.org/ro/crate/1.2/context')
        by_id = {e['@id']: e for e in metadata['@graph']}
        root = by_id['./']
        self.assertEqual(root['@type'], 'Dataset')
        self.assertIn('My analysis', root['name'])
        self.assertEqual(root['mainEntity'], {'@id': '#action'})
        self.assertEqual(len(root['hasPart']), 2)

    def test_dataset_file_entities_reference_the_real_download_url(self):
        metadata = build_rocrate_metadata(
            self.history, {'d1': 'mafft'}, {'mafft': 'MAFFT'})
        file_entities = [e for e in metadata['@graph'] if e.get('@type') == 'File']
        self.assertEqual(len(file_entities), 2)
        d1 = next(e for e in file_entities if e['name'] == 'input.fasta')
        self.assertIn('/data/download/d1', d1['@id'])
        self.assertEqual(d1['contentUrl'], d1['@id'])
        self.assertEqual(d1['encodingFormat'], 'fasta')

    def test_per_tool_step_create_action_links_tool_to_its_output_files(self):
        # The spec-correct way to say "this file came from this tool" -
        # not a resultOf property on the File itself (not valid
        # RO-Crate vocabulary - see this module's own docstring).
        metadata = build_rocrate_metadata(
            self.history, {'d1': 'mafft'}, {'mafft': 'MAFFT'})
        by_id = {e['@id']: e for e in metadata['@graph']}
        step = by_id['#step-mafft']
        self.assertEqual(step['@type'], 'CreateAction')
        self.assertEqual(step['instrument'], {'@id': '#tool-mafft'})
        self.assertEqual(
            step['result'],
            [{'@id': 'http://ngphylogeny.fr/data/download/d1'}])
        # d2 wasn't resolved to a tool (not in dataset_tool_ids) - no
        # step action references it, not a crash.
        self.assertNotIn(
            {'@id': 'http://ngphylogeny.fr/data/download/d2'},
            step['result'])

    def test_tool_entity_includes_local_version_and_citation(self):
        metadata = build_rocrate_metadata(
            self.history, {'d1': 'mafft'}, {'mafft': 'MAFFT'})
        by_id = {e['@id']: e for e in metadata['@graph']}
        tool_entity = by_id['#tool-mafft']
        self.assertEqual(tool_entity['@type'], 'SoftwareApplication')
        self.assertEqual(tool_entity['version'], '1.0')
        self.assertIn('url', tool_entity)
        self.assertTrue(any('Katoh' in c for c in tool_entity['citation']))

    def test_tool_entity_without_a_local_tool_row_still_gets_url_and_version(self):
        # "upload1" is a Galaxy builtin never imported into this app's
        # own Tool table - RO-Crate 1.2 still requires url/version on
        # every SoftwareApplication, so both need a real fallback.
        metadata = build_rocrate_metadata(
            self.history, {'d1': 'upload1'}, {'upload1': 'Upload File'})
        by_id = {e['@id']: e for e in metadata['@graph']}
        tool_entity = by_id['#tool-upload1']
        self.assertIn('url', tool_entity)
        self.assertEqual(tool_entity['version'], 'unknown')

    def test_workflow_entity_has_the_required_multi_type(self):
        metadata = build_rocrate_metadata(self.history, {}, {})
        by_id = {e['@id']: e for e in metadata['@graph']}
        self.assertEqual(
            set(by_id['#workflow']['@type']),
            {'File', 'SoftwareSourceCode', 'ComputationalWorkflow'})

    def test_root_has_a_license(self):
        metadata = build_rocrate_metadata(self.history, {}, {})
        by_id = {e['@id']: e for e in metadata['@graph']}
        self.assertIn('license', by_id['./'])
        license_id = by_id['./']['license']['@id']
        self.assertIn(license_id, by_id)

    def test_action_uses_real_galaxy_timestamps_when_available(self):
        metadata = build_rocrate_metadata(
            self.history, {'d1': 'mafft'}, {'mafft': 'MAFFT'})
        by_id = {e['@id']: e for e in metadata['@graph']}
        action = by_id['#action']
        self.assertEqual(action['@type'], 'CreateAction')
        self.assertEqual(action['startTime'], '2026-09-01T10:00:00.000000')
        self.assertEqual(action['endTime'], '2026-09-01T10:05:00.000000')
        self.assertEqual(len(action['result']), 2)

    def test_ngphylo_citation_present_and_linked_from_root(self):
        metadata = build_rocrate_metadata(self.history, {}, {})
        by_id = {e['@id']: e for e in metadata['@graph']}
        citation = by_id['https://doi.org/10.1093/nar/gkz303']
        self.assertEqual(citation['@type'], 'ScholarlyArticle')
        self.assertEqual(
            by_id['./']['citation'],
            {'@id': 'https://doi.org/10.1093/nar/gkz303'})

    def test_no_datasets_or_tools_does_not_crash(self):
        self.history.history_content = []
        metadata = build_rocrate_metadata(self.history, {}, {})
        by_id = {e['@id']: e for e in metadata['@graph']}
        self.assertEqual(by_id['./']['hasPart'], [])
        self.assertEqual(by_id['#action']['result'], [])


class ExportRoCrateViewTest(TestCase):
    """
    Integration test for workspace.views.export_rocrate, through the
    real @connection_galaxy-decorated view - same established pattern as
    HistoryContentRefreshViewTest below (a real Server/anonymous
    GalaxyUser/local Tool DB fixture, bioblend's own
    show_dataset_provenance patched directly).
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
        with patch('tools.models.requests.get',
                   return_value=Mock(status_code=200, json=lambda: {
                       'id': 'mafft', 'name': 'ignored', 'version': '1.0',
                       'inputs': [], 'outputs': [],
                   })):
            Tool.objects.create(
                galaxy_server=self.server, id_galaxy='mafft',
                name='MAFFT', description='Alignment', version='1.0')

        history_content = [
            {'id': 'd1', 'hid': 1, 'name': 'input.fasta', 'state': 'ok',
             'extension': 'fasta'},
        ]
        WorkspaceHistory.objects.create(
            history='hist1', name='Test run', email='', monitored=True,
            finished=True, source_ip='127.0.0.1',
            workflow_category='OneClick', workflow_steps='',
            galaxy_server=self.server,
            history_content_json=json.dumps(history_content),
            history_info_json=json.dumps({'id': 'hist1', 'name': 'Test run'}))

    def test_download_is_a_zip_containing_a_valid_ro_crate(self):
        with patch('bioblend.galaxy.histories.HistoryClient.show_dataset_provenance',
                   return_value={'tool_id': 'mafft'}), \
             patch('workspace.views.updateworkspacestatus.delay'):
            response = self.client.get(
                reverse('history_rocrate', kwargs={'history_id': 'hist1'}))

        self.assertEqual(response.status_code, 200)
        self.assertEqual(response['Content-Type'], 'application/zip')
        self.assertIn('ngphylogeny-hist1-rocrate.zip',
                      response['Content-Disposition'])

        zf = zipfile.ZipFile(io.BytesIO(response.content))
        self.assertEqual(zf.namelist(), ['ro-crate-metadata.json'])
        metadata = json.loads(zf.read('ro-crate-metadata.json'))
        by_id = {e['@id']: e for e in metadata['@graph']}
        self.assertIn('./', by_id)
        self.assertEqual(by_id['#tool-mafft']['name'], 'MAFFT')

    def test_history_without_galaxy_call_failure_still_returns_a_crate(self):
        # Galaxy provenance lookup fails entirely - resolve_dataset_tools
        # already handles this by leaving datasets unresolved (see
        # ResolveDatasetToolsTest) - the crate should still download,
        # just without any per-tool-step CreateAction/SoftwareApplication
        # entities (nothing was resolved to build them from).
        with patch('bioblend.galaxy.histories.HistoryClient.show_dataset_provenance',
                   side_effect=requests.exceptions.Timeout('boom')), \
             patch('workspace.views.updateworkspacestatus.delay'):
            response = self.client.get(
                reverse('history_rocrate', kwargs={'history_id': 'hist1'}))
        self.assertEqual(response.status_code, 200)
        zf = zipfile.ZipFile(io.BytesIO(response.content))
        metadata = json.loads(zf.read('ro-crate-metadata.json'))
        file_entities = [e for e in metadata['@graph'] if e.get('@type') == 'File']
        self.assertEqual(len(file_entities), 1)
        step_actions = [e for e in metadata['@graph']
                        if e.get('@type') == 'CreateAction' and e['@id'] != '#action']
        self.assertEqual(step_actions, [])


class HistoryContentRefreshViewTest(TestCase):
    """
    Integration test for HistoryContentRefreshView going through the
    actual decorated view (galaxy.decorator.connection_galaxy), not just
    rendering the template directly like this file's other history-
    detail-page tests. tools.tests.GetToolNameViewTest already
    established that this is workable for a Galaxy-connected view: a
    real Server + anonymous GalaxyUser DB fixture, then patching the
    specific bioblend client methods actually called - no need to mock
    HTTP directly, and no need for CELERY_TASK_ALWAYS_EAGER either,
    since updateworkspacestatus.delay() is patched out (this test cares
    about what the view renders from the history_content already stored
    on the row, not about that Celery task refreshing it).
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
        with patch('tools.models.requests.get',
                   return_value=Mock(status_code=200, json=lambda: {
                       'id': 'mafft', 'name': 'ignored', 'version': '1.0',
                       'inputs': [], 'outputs': [],
                   })):
            Tool.objects.create(
                galaxy_server=self.server, id_galaxy='mafft',
                name='MAFFT', description='Alignment', version='1.0')

        history_content = [
            {'id': 'd1', 'hid': 1, 'name': 'input.fasta', 'state': 'ok',
             'visible': True, 'extension': 'fasta'},
            {'id': 'd2', 'hid': 2, 'name': 'MAFFT alignment', 'state': 'ok',
             'visible': True, 'extension': 'fasta'},
        ]
        self.history = WorkspaceHistory.objects.create(
            history='hist1', name='Test run', email='', monitored=True,
            finished=False, source_ip='127.0.0.1',
            workflow_category='OneClick', workflow_steps='',
            galaxy_server=self.server,
            history_content_json=json.dumps(history_content),
            history_info_json=json.dumps({'id': 'hist1', 'name': 'Test run'}))

    def test_resolves_and_embeds_tool_names_with_no_client_ajax_left(self):
        with patch('bioblend.galaxy.histories.HistoryClient.show_dataset_provenance',
                   return_value={'tool_id': 'mafft'}), \
             patch('workspace.views.updateworkspacestatus.delay'):
            response = self.client.get(
                reverse('history_content_refresh', kwargs={'history_id': 'hist1'}))

        self.assertEqual(response.status_code, 200)
        html = response.content.decode()
        self.assertIn('MAFFT', html)
        # The whole point of this change: the rendered fragment no
        # longer contains any of the client-side AJAX calls it used to
        # make to resolve this same data every poll.
        self.assertNotIn('get_dataset_tool', html)
        self.assertNotIn('get_tool_name', html)
        self.assertNotIn('get_dataset_citations', html)
        self.assertIn('NGPhylogeny.fr', html)

    def test_history_detail_view_also_resolves_tool_names_on_first_load(self):
        """
        Regression test: dataset_tool_ids/tool_names/citations used to be
        computed only by HistoryContentRefreshView.get_context_data() -
        HistoryDetailView (the very first render, before any poll) never
        set them at all. Harmless for a still-running history (the first
        poll, moments later, would backfill it) but permanently broken
        for an *already-finished* one: object.finished being true clears
        the client's own polling timer before it ever fires once (see
        history_contents_provenance_ajax.html), so /refresh is never
        called and the step chain/table/citations stay unresolved
        forever. Real bug, hit live on a finished production run - see
        CLAUDE.md's step-chain section. Fixed by moving the computation
        up into WorkspaceHistoryObjectMixin.get_context_data(), shared by
        both views.
        """
        WorkspaceHistory.objects.filter(pk=self.history.pk).update(finished=True)
        with patch('bioblend.galaxy.histories.HistoryClient.show_dataset_provenance',
                   return_value={'tool_id': 'mafft'}), \
             patch('workspace.views.updateworkspacestatus.delay'):
            response = self.client.get(
                reverse('history_detail', kwargs={'history_id': 'hist1'}))
        self.assertEqual(response.status_code, 200)
        html = response.content.decode()
        self.assertIn('MAFFT', html)
        self.assertIn('"d1": "mafft"', html)

    def test_malformed_history_content_does_not_crash_the_view(self):
        """
        Regression test: hit live on a real deploy-dev history - one
        specific history's history_content_json held plain strings, not
        the usual list of dataset dicts (AttributeError: 'str' object
        has no attribute 'get', 500ing the whole page from
        get_context_data's own `f.get('id')`). The template rendering
        this exact same data never crashed on it (Django template
        attribute lookups fail silently, not by raising) - this should
        degrade the same way, not crash.
        """
        WorkspaceHistory.objects.filter(pk=self.history.pk).update(
            history_content_json=json.dumps(['not', 'a', 'list', 'of', 'dicts']))
        with patch('workspace.views.updateworkspacestatus.delay'):
            response = self.client.get(
                reverse('history_detail', kwargs={'history_id': 'hist1'}))
        self.assertEqual(response.status_code, 200)

    def test_wait_state_does_not_call_galaxy_for_tool_resolution(self):
        """
        Fewer than 2 datasets - resolve_dataset_tools shouldn't be
        called at all (nothing to resolve yet, see the template's own
        "please wait" branch).
        """
        WorkspaceHistory.objects.filter(pk=self.history.pk).update(
            history_content_json=json.dumps([
                {'id': 'd1', 'hid': 1, 'name': 'input.fasta', 'state': 'ok',
                 'visible': True, 'extension': 'fasta'},
            ]))
        with patch('bioblend.galaxy.histories.HistoryClient.show_dataset_provenance') as prov, \
             patch('workspace.views.updateworkspacestatus.delay'):
            response = self.client.get(
                reverse('history_content_refresh', kwargs={'history_id': 'hist1'}))
        self.assertEqual(response.status_code, 200)
        prov.assert_not_called()
        self.assertIn('Analysis is being initialized', response.content.decode())

    def test_cleaned_up_history_does_not_crash_the_view(self):
        """
        Regression test: hit live in production -
        workspace.tasks.deleteoldgalaxyhistory() clears a cleaned-up
        history's history_content_json/history_info_json to "" once its
        Galaxy data is purged (see CLAUDE.md), and history_detail has no
        ownership check, so an old, already-deleted history's id stays
        directly reachable. json.loads("") raised an uncaught
        JSONDecodeError ("Expecting value: line 1 column 1 (char 0)"),
        500ing the page instead of degrading gracefully.
        """
        WorkspaceHistory.objects.filter(pk=self.history.pk).update(
            deleted=True, finished=True,
            history_content_json="", history_info_json="")
        with patch('workspace.views.updateworkspacestatus.delay'):
            response = self.client.get(
                reverse('history_detail', kwargs={'history_id': 'hist1'}))
        self.assertEqual(response.status_code, 200)


class TreePreviewTest(TestCase):
    """
    Regression tests for the inline phylotree.js tree preview
    (history_contents_refreshable.html, built by workspace.views.
    WorkspaceHistoryObjectMixin.get_context_data's tree_preview_dataset_id/
    tree_preview_url) - shown above the dataset table, below the
    workflow step chain, as soon as a finished nhx/nwk dataset exists in
    the history. Same setUp fixture as HistoryContentRefreshViewTest.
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
        # Resolves locally (Tool.objects...) rather than falling back to
        # a real Galaxy API call - same reasoning as
        # HistoryContentRefreshViewTest's own fixture: this test only
        # cares about the tree-preview wiring, not tool-name resolution,
        # so avoid a real outbound HTTP attempt to fake-galaxy.example.org.
        with patch('tools.models.requests.get',
                   return_value=Mock(status_code=200, json=lambda: {
                       'id': 'mafft', 'name': 'ignored', 'version': '1.0',
                       'inputs': [], 'outputs': [],
                   })):
            Tool.objects.create(
                galaxy_server=self.server, id_galaxy='mafft',
                name='MAFFT', description='Alignment', version='1.0')

    def _make_history(self, history_content):
        return WorkspaceHistory.objects.create(
            history='hist1', name='Test run', email='', monitored=True,
            finished=False, source_ip='127.0.0.1',
            workflow_category='OneClick', workflow_steps='',
            galaxy_server=self.server,
            history_content_json=json.dumps(history_content),
            history_info_json=json.dumps({'id': 'hist1', 'name': 'Test run'}))

    def test_tree_preview_wired_up_once_a_finished_tree_dataset_exists(self):
        self._make_history([
            {'id': 'd1', 'hid': 1, 'name': 'input.fasta', 'state': 'ok',
             'visible': True, 'extension': 'fasta'},
            {'id': 'd2', 'hid': 2, 'name': 'tree.nhx', 'state': 'ok',
             'visible': True, 'extension': 'nhx'},
        ])
        with patch('bioblend.galaxy.histories.HistoryClient.show_dataset_provenance',
                   return_value={'tool_id': 'mafft'}), \
             patch('workspace.views.updateworkspacestatus.delay'):
            response = self.client.get(
                reverse('history_content_refresh', kwargs={'history_id': 'hist1'}))
        self.assertEqual(response.status_code, 200)
        html = response.content.decode()
        self.assertIn('var treePreviewDatasetId = "d2";', html)
        self.assertIn(reverse('display_raw', kwargs={'file_id': 'd2'}), html)
        self.assertIn('id="tree-preview-anchor"', html)
        # Positioned below the step chain, above the dataset table.
        self.assertLess(html.index('id="workflow-step-chain"'),
                         html.index('id="tree-preview-anchor"'))
        self.assertLess(html.index('id="tree-preview-anchor"'),
                         html.index('id="myTable"'))

    def test_no_tree_preview_wiring_without_a_finished_tree_dataset(self):
        self._make_history([
            {'id': 'd1', 'hid': 1, 'name': 'input.fasta', 'state': 'ok',
             'visible': True, 'extension': 'fasta'},
            {'id': 'd2', 'hid': 2, 'name': 'tree.nhx', 'state': 'running',
             'visible': True, 'extension': 'nhx'},
        ])
        with patch('bioblend.galaxy.histories.HistoryClient.show_dataset_provenance',
                   return_value={'tool_id': 'mafft'}), \
             patch('workspace.views.updateworkspacestatus.delay'):
            response = self.client.get(
                reverse('history_content_refresh', kwargs={'history_id': 'hist1'}))
        self.assertEqual(response.status_code, 200)
        html = response.content.decode()
        self.assertIn('var treePreviewDatasetId = "";', html)
        self.assertIn('id="tree-preview-anchor"', html)

    def test_wrapper_hidden_via_sr_only_not_display_none(self):
        """
        Regression test for a real bug hit on the first deploy-dev
        rollout of this feature: #tree-preview-wrapper started out
        `style="display:none"`, hidden and shown via jQuery's
        .show()/.hide(). phylotree.js's own .layout() measures the SVG
        via getBBox()/getComputedTextLength() to size and place nodes/
        labels - both return zero (or throw) for anything inside a
        display:none ancestor, since that removes it from the render
        tree entirely, not just from view. The very first build (see
        maybeBuildTreePreview in history_contents_provenance_ajax.html)
        always runs while the wrapper is still in its initial hidden
        state, so a display:none wrapper produced a genuinely empty
        tree on the real deployed page (confirmed live: treePreviewUrl
        resolved and returned a valid newick string, but the rendered
        <svg> stayed empty). Fixed by hiding it with Bootstrap's own
        .sr-only (position:absolute + clip, loaded on every page via
        base.html's Bootstrap 3 CDN link) instead - keeps the SVG
        genuinely laid out (measurable) at all times, including before
        it's ever moved into the visible page.
        """
        self._make_history([
            {'id': 'd1', 'hid': 1, 'name': 'input.fasta', 'state': 'ok',
             'visible': True, 'extension': 'fasta'},
            {'id': 'd2', 'hid': 2, 'name': 'tree.nhx', 'state': 'ok',
             'visible': True, 'extension': 'nhx'},
        ])
        with patch('bioblend.galaxy.histories.HistoryClient.show_dataset_provenance',
                   return_value={'tool_id': 'mafft'}), \
             patch('workspace.views.updateworkspacestatus.delay'):
            response = self.client.get(
                reverse('history_detail', kwargs={'history_id': 'hist1'}))
        self.assertEqual(response.status_code, 200)
        html = response.content.decode()
        self.assertIn('id="tree-preview-wrapper" class="card mb-3 visually-hidden"', html)
        self.assertIn("removeClass('visually-hidden')", html)
        self.assertNotIn('<div id="tree-preview-wrapper" class="card mb-3" style="display:none;">', html)


class WorkspacePermalinkTest(TestCase):
    """
    Tests for the workspace/histories permalink feature -
    PreviousHistoryListView.get_context_data()'s permalink_url and
    WorkspacePermalinkView (/workspace/permalink/<token>). The whole
    point: "Workspace" (previous_analyses) only ever shows what's in the
    *current* browser session's 'histories' list - this is the
    session-independent way back to that same list (a different
    browser, a cleared session, or a link handed to a collaborator).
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
        self.history = WorkspaceHistory.objects.create(
            history='hist1', name='Test run', email='', monitored=True,
            finished=True, deleted=False, source_ip='127.0.0.1',
            workflow_category='OneClick', workflow_steps='',
            galaxy_server=self.server)

    def _set_session_histories(self, history_ids):
        session = self.client.session
        session['histories'] = history_ids
        session.save()

    def test_previous_analyses_has_no_permalink_with_an_empty_session(self):
        response = self.client.get(reverse('previous_analyses'))
        self.assertEqual(response.status_code, 200)
        self.assertIsNone(response.context['permalink_url'])

    def test_previous_analyses_shows_a_permalink_url(self):
        self._set_session_histories(['hist1'])
        response = self.client.get(reverse('previous_analyses'))
        permalink_url = response.context['permalink_url']
        self.assertIsNotNone(permalink_url)
        self.assertIn('/workspace/permalink/', permalink_url)
        self.assertContains(response, 'permalink-url')

    def test_following_the_permalink_restores_the_list_in_a_fresh_session(self):
        token = signing.dumps(['hist1'], salt=PERMALINK_SALT)

        # A brand new client - no cookies/session shared with whatever
        # session originally ran 'hist1' - is exactly the scenario this
        # feature exists for.
        from django.test import Client
        fresh_client = Client()
        response = fresh_client.get(
            reverse('workspace_permalink', kwargs={'token': token}),
            follow=True)

        self.assertEqual(response.status_code, 200)
        self.assertEqual(fresh_client.session['histories'], ['hist1'])
        self.assertContains(response, 'Test run')

    def test_following_the_permalink_merges_with_existing_session_histories(self):
        WorkspaceHistory.objects.create(
            history='hist2', name='Second run', email='', monitored=True,
            finished=True, deleted=False, source_ip='127.0.0.1',
            workflow_category='OneClick', workflow_steps='',
            galaxy_server=self.server)
        self._set_session_histories(['hist2'])
        token = signing.dumps(['hist1'], salt=PERMALINK_SALT)

        self.client.get(
            reverse('workspace_permalink', kwargs={'token': token}))

        self.assertEqual(
            set(self.client.session['histories']), {'hist1', 'hist2'})

    def test_tampered_token_redirects_with_an_error_instead_of_crashing(self):
        response = self.client.get(
            reverse('workspace_permalink', kwargs={'token': 'not-a-real-token'}),
            follow=True)
        self.assertEqual(response.status_code, 200)
        self.assertContains(response, 'invalid')


class WorkspaceHistoryDaysUntilDeletionTest(TestCase):
    """
    WorkspaceHistory.days_until_deletion - the estimate shown on the
    Workspace/account pages of how long until workspace.tasks.
    deleteoldgalaxyhistory's daily cleanup removes this history, using
    the exact same RETENTION_DAYS/created_date basis that task itself
    filters on (see that task's own docstring).
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)

    def _make_history(self, age_days):
        h = WorkspaceHistory.objects.create(
            history='h-%s' % age_days, name='test', email='',
            monitored=True, finished=True, deleted=False,
            source_ip='127.0.0.1', workflow_category='OneClick',
            workflow_steps='', galaxy_server=self.server)
        # created_date is auto_now_add - only settable via a direct
        # update() after creation, same approach already established
        # elsewhere in this file for backdating a fixture.
        WorkspaceHistory.objects.filter(pk=h.pk).update(
            created_date=timezone.now() - timedelta(days=age_days))
        h.refresh_from_db()
        return h

    def test_a_fresh_history_has_the_full_retention_window_left(self):
        h = self._make_history(age_days=0)
        self.assertEqual(h.days_until_deletion, WorkspaceHistory.RETENTION_DAYS)

    def test_counts_down_as_the_history_ages(self):
        h = self._make_history(age_days=5)
        self.assertEqual(
            h.days_until_deletion, WorkspaceHistory.RETENTION_DAYS - 5)

    def test_clamped_to_zero_once_past_the_cutoff(self):
        h = self._make_history(age_days=WorkspaceHistory.RETENTION_DAYS + 3)
        self.assertEqual(h.days_until_deletion, 0)

    def test_retention_days_is_wired_to_the_configurable_setting(self):
        # WorkspaceHistory.RETENTION_DAYS is read from settings.
        # NGPHYLO_WORKSPACE_RETENTION_DAYS at class-definition (import)
        # time - configurable via the WORKSPACE_RETENTION_DAYS GitLab
        # CI/CD variable / NGPHYLO_WORKSPACE_RETENTION_DAYS env var (see
        # settings/base.py), not re-read per request. This guards
        # against a future edit silently reintroducing a bare literal
        # here instead - override_settings() can't retroactively change
        # the already-evaluated class attribute (same as every other
        # settings-derived class constant in this codebase, e.g.
        # GalaxyUser.GALAXY_REQUEST_TIMEOUT), so this checks the wiring
        # itself rather than the env var's live effect.
        from django.conf import settings
        self.assertEqual(
            WorkspaceHistory.RETENTION_DAYS,
            settings.NGPHYLO_WORKSPACE_RETENTION_DAYS)


class WorkspaceHistoryTypeAndStepsTest(TestCase):
    """
    WorkspaceHistory.type_label/steps_done/steps_total - the "Type"/
    "Steps done" columns on the Workspace/account history tables
    (templates/workspace/include/history_list_table.html), computed the
    same way workspace.views.running_jobs_view already does for its own
    identically-named columns (CATEGORY_LABELS-mapped workflow_category,
    a count of 'ok'-state entries in history_content_json).
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)

    def _make_history(self, workflow_category, history_content_json='[]'):
        return WorkspaceHistory.objects.create(
            history='h1', name='test', email='', monitored=True,
            finished=True, deleted=False, source_ip='127.0.0.1',
            workflow_category=workflow_category, workflow_steps='',
            galaxy_server=self.server,
            history_content_json=history_content_json)

    def test_type_label_maps_known_categories(self):
        h = self._make_history('duplicated')
        self.assertEqual(h.type_label, 'Advanced')

    def test_type_label_falls_back_to_unknown_for_empty_category(self):
        h = self._make_history('')
        self.assertEqual(h.type_label, 'Unknown')

    def test_steps_done_counts_only_ok_state_entries(self):
        content = json.dumps([
            {'state': 'ok'}, {'state': 'ok'},
            {'state': 'running'}, {'state': 'new'},
        ])
        h = self._make_history('OneClick', history_content_json=content)
        self.assertEqual(h.steps_done, 2)
        self.assertEqual(h.steps_total, 4)

    def test_malformed_history_content_degrades_to_zero_steps(self):
        h = self._make_history('OneClick', history_content_json='not json')
        self.assertEqual(h.steps_done, 0)
        self.assertEqual(h.steps_total, 0)


class PreviousHistoryListViewAccountMergeTest(TestCase):
    """
    PreviousHistoryListView (/workspace/histories, "Workspace") now
    also shows this account's own WorkspaceHistory rows (user=request.
    user) alongside the classic session-based list, when logged in -
    additive, not a replacement: a session-only analysis (anonymous, or
    from a different session) still shows up too.
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        # previous_analyses is connection_galaxy-decorated (see
        # galaxy/decorator.py) - needs the shared anonymous GalaxyUser
        # fixture, same as every other decorated-view test in this file.
        shared_owner = User.objects.create_user(username='ngphylo-shared')
        GalaxyUser.objects.create(
            user=shared_owner, galaxy_server=self.server,
            api_key='fakekey', anonymous=True)
        self.user = User.objects.create_user(
            username='alice', password='secretpass')
        self.other_user = User.objects.create_user(
            username='bob', password='secretpass')

    def _make_history(self, history_id, user=None):
        # A user-owned row now falls back to the shared anonymous
        # GalaxyUser (see WorkspaceHistory.get_galaxy_user()), which
        # this fixture gives a real (fake) api_key - rename() would
        # otherwise try a real outbound HTTP call on save(). Patched
        # out the same way AccountPageOwnHistoriesTest (galaxy/tests.py)
        # already does - rename()'s own Galaxy-side behavior isn't what
        # this test class is about.
        with patch('workspace.models.WorkspaceHistory.rename'):
            return WorkspaceHistory.objects.create(
                history=history_id, name='Analyse ' + history_id, email='',
                monitored=True, finished=True, deleted=False,
                source_ip='127.0.0.1', workflow_category='OneClick',
                workflow_steps='', galaxy_server=self.server, user=user)

    def _set_session_histories(self, history_ids):
        session = self.client.session
        session['histories'] = history_ids
        session.save()

    def test_logged_out_only_sees_the_session_list(self):
        self._make_history('session1')
        self._make_history('mine1', user=self.user)
        self._set_session_histories(['session1'])

        response = self.client.get(reverse('previous_analyses'))

        self.assertEqual(
            [h.history for h in response.context['histories']],
            ['session1'])

    def test_logged_in_sees_session_list_plus_own_account_histories(self):
        self._make_history('session1')
        self._make_history('mine1', user=self.user)
        self._make_history('not-mine', user=self.other_user)
        self._set_session_histories(['session1'])

        self.client.login(username='alice', password='secretpass')
        response = self.client.get(reverse('previous_analyses'))

        self.assertEqual(
            {h.history for h in response.context['histories']},
            {'session1', 'mine1'})

    def test_a_history_both_in_session_and_owned_is_not_duplicated(self):
        self._make_history('mine1', user=self.user)
        self._set_session_histories(['mine1'])

        self.client.login(username='alice', password='secretpass')
        response = self.client.get(reverse('previous_analyses'))

        self.assertEqual(
            [h.history for h in response.context['histories']], ['mine1'])

    def test_account_histories_are_not_added_to_the_session_list(self):
        self._make_history('mine1', user=self.user)

        self.client.login(username='alice', password='secretpass')
        self.client.get(reverse('previous_analyses'))

        self.assertEqual(self.client.session.get('histories', []), [])

    def test_permalink_carries_both_session_and_account_histories(self):
        # PreviousHistoryListView.get_context_data()'s permalink_url
        # used to be built strictly from the session's own history list
        # - once this page started also showing account-owned rows (see
        # the tests above), a permalink built only from session_ids
        # silently dropped the account half every time, even though the
        # page visibly showed it. The token should carry the exact same
        # combined list the page itself is rendering.
        self._make_history('session1')
        self._make_history('mine1', user=self.user)
        self._set_session_histories(['session1'])

        self.client.login(username='alice', password='secretpass')
        response = self.client.get(reverse('previous_analyses'))

        token = response.context['permalink_url'].rsplit('/', 1)[-1]
        decoded = signing.loads(token, salt=PERMALINK_SALT)
        self.assertEqual(set(decoded), {'session1', 'mine1'})

    def test_following_that_permalink_restores_both_into_a_fresh_session(self):
        self._make_history('session1')
        self._make_history('mine1', user=self.user)
        self._set_session_histories(['session1'])

        self.client.login(username='alice', password='secretpass')
        response = self.client.get(reverse('previous_analyses'))
        token = response.context['permalink_url'].rsplit('/', 1)[-1]

        from django.test import Client
        fresh_client = Client()
        fresh_response = fresh_client.get(
            reverse('workspace_permalink', kwargs={'token': token}),
            follow=True)

        self.assertEqual(fresh_response.status_code, 200)
        self.assertEqual(
            set(fresh_client.session['histories']), {'session1', 'mine1'})


class DeleteHistoryEmptySessionTest(TestCase):
    """
    Regression test: delete_history() crashed with IndexError on
    request.session['histories'][-1] whenever the history being deleted
    was the session's *only* one - a brand new session's very first
    submission, rejected before ever getting a second history, hits
    this every time. Reported live: a real production 500 right after
    the max_boot/PhyML-SMS fix (see CLAUDE.md) started actually calling
    delete_history() from workflows/views/wkadvanced.py's
    WorkflowInputFileFormatError branch - the traceback showed the
    *rejection itself* working correctly ("too many bootstrap
    replicates: 1000 given, 300 allowed"), then a second, unrelated
    exception raised from inside delete_history()'s own cleanup.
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
        # No `name` passed - WorkspaceHistory.save()'s own rename() only
        # fires when self.name is truthy, so this stays a plain DB write
        # with no live Galaxy call, same as this file's other fixtures.
        WorkspaceHistory.objects.create(history='h1', galaxy_server=self.server)

    def _make_request(self, histories):
        request = RequestFactory().get('/')
        request.session = self.client.session
        request.session['histories'] = list(histories)
        request.session['last_history'] = histories[-1] if histories else None
        request.galaxy_server = self.server
        return request

    def test_deleting_the_only_history_does_not_raise(self):
        request = self._make_request(['h1'])
        # WorkspaceHistory's own pre_delete signal (workspace/signals.py)
        # queues a real Celery task via .delay() - not relevant to what's
        # being tested here, just needs a broker to avoid a connection
        # error in a test environment with no Redis running.
        with patch('workspace.signals.deletegalaxyhistory.delay'):
            delete_history(request, 'h1')
        self.assertIsNone(request.session['last_history'])
        self.assertEqual(request.session['histories'], [])

    def test_deleting_one_of_several_still_sets_the_new_last_history(self):
        WorkspaceHistory.objects.create(history='h0', galaxy_server=self.server)
        request = self._make_request(['h0', 'h1'])
        with patch('workspace.signals.deletegalaxyhistory.delay'):
            delete_history(request, 'h1')
        self.assertEqual(request.session['last_history'], 'h0')
        self.assertEqual(request.session['histories'], ['h0'])


class WorkspaceDeleteViewTest(TestCase):
    """
    Regression test: WorkspaceDeleteView had the same Django 4.x
    BaseDeleteView bug already fixed once for blast.views.
    DeleteBlastRunView (see that view's own docstring) - except here,
    unlike BLAST, there's a real confirmation page
    (workspacehistory_confirm_delete.html) and GET already worked;
    only POST (the confirmation page's own <form method="post">) was
    affected, since BaseDeleteView.post() calls self.object.delete()
    directly (Django's real hard delete) rather than ever reaching the
    view's own overridden delete() method. Caught live testing a real
    OneClick submission against galaxy.pasteur.fr: posting here hard-
    deleted the local WorkspaceHistory row outright and never queued
    deletegalaxyhistory.delay(), permanently orphaning the real Galaxy-
    side history - both fixed test cases below reproduce that exact
    failure mode against the pre-fix code (a hard self.object.delete()
    would raise WorkspaceHistory.DoesNotExist on the refresh_from_db()
    below, not just leave deleted=False).

    Same established pattern as ExportRoCrateViewTest/
    HistoryContentRefreshViewTest above: a real Server + anonymous
    GalaxyUser DB fixture, connection_galaxy's own Galaxy calls never
    actually exercised by this view, and both updateworkspacestatus.delay()
    (called by WorkspaceHistoryObjectMixin.get_object(), used for every
    GET/POST here) and the two cleanup tasks this view itself queues
    patched out - no broker needed, same "don't need CELERY_TASK_ALWAYS_EAGER,
    just patch .delay()" reasoning as this file's other Celery-task-
    queuing tests.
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

    def _own_in_session(self, history_id):
        session = self.client.session
        session['histories'] = [history_id]
        session.save()

    def test_get_renders_the_confirmation_page_without_deleting_anything(self):
        h = WorkspaceHistory.objects.create(
            history='hist1', name='Test run', galaxy_server=self.server)
        self._own_in_session('hist1')
        with patch('workspace.views.updateworkspacestatus.delay'):
            response = self.client.get(
                reverse('history_delete', kwargs={'history_id': 'hist1'}))
        self.assertEqual(response.status_code, 200)
        self.assertTemplateUsed(
            response, 'workspace/workspacehistory_confirm_delete.html')
        h.refresh_from_db()
        self.assertFalse(h.deleted)

    def test_post_soft_deletes_and_queues_galaxy_cleanup_without_a_workflow(self):
        h = WorkspaceHistory.objects.create(
            history='hist1', name='Test run', galaxy_server=self.server)
        self._own_in_session('hist1')
        with patch('workspace.views.updateworkspacestatus.delay'), \
             patch('workspace.views.deletegalaxyhistory.delay') as mock_delete_history, \
             patch('workspace.views.deletegalaxyworkflow.delay') as mock_delete_workflow:
            response = self.client.post(
                reverse('history_delete', kwargs={'history_id': 'hist1'}))
        self.assertRedirects(response, reverse('previous_analyses'))
        h.refresh_from_db()
        self.assertTrue(h.deleted)
        mock_delete_history.assert_called_once_with('hist1')
        mock_delete_workflow.assert_not_called()

    def test_post_also_marks_the_linked_workflow_deleted_and_queues_its_cleanup(self):
        workflow = Workflow.objects.create(
            galaxy_server=self.server, id_galaxy='wf1', name='FastME/OneClick',
            description='', slug='fastme-oneclick')
        h = WorkspaceHistory.objects.create(
            history='hist1', name='Test run', galaxy_server=self.server,
            workflow=workflow)
        self._own_in_session('hist1')
        with patch('workspace.views.updateworkspacestatus.delay'), \
             patch('workspace.views.deletegalaxyhistory.delay'), \
             patch('workspace.views.deletegalaxyworkflow.delay') as mock_delete_workflow:
            response = self.client.post(
                reverse('history_delete', kwargs={'history_id': 'hist1'}))
        self.assertRedirects(response, reverse('previous_analyses'))
        h.refresh_from_db()
        workflow.refresh_from_db()
        self.assertTrue(h.deleted)
        self.assertTrue(workflow.deleted)
        mock_delete_workflow.assert_called_once_with('wf1')

    def test_non_owner_gets_403_on_delete_rename_and_change_email(self):
        h = WorkspaceHistory.objects.create(
            history='hist-unowned', name='Private run', galaxy_server=self.server)
        with patch('workspace.views.updateworkspacestatus.delay'), \
             patch('workspace.views.deletegalaxyhistory.delay') as mock_del:
            r_del_get = self.client.get(
                reverse('history_delete', kwargs={'history_id': 'hist-unowned'}))
            r_del_post = self.client.post(
                reverse('history_delete', kwargs={'history_id': 'hist-unowned'}))
            r_rename = self.client.post(
                reverse('history_rename', kwargs={'history_id': 'hist-unowned'}),
                {'name': 'Hacked'})
            r_email = self.client.post(
                reverse('change_email', kwargs={'history_id': 'hist-unowned'}),
                {'email': 'attacker@example.com'})
        self.assertEqual(r_del_get.status_code, 403)
        self.assertEqual(r_del_post.status_code, 403)
        self.assertEqual(r_rename.status_code, 403)
        self.assertEqual(r_email.status_code, 403)
        mock_del.assert_not_called()
        h.refresh_from_db()
        self.assertFalse(h.deleted)
        self.assertEqual(h.name, 'Private run')
        self.assertEqual(h.email, '')


class GalaxyLoadTest(TestCase):
    """
    What one monitoring cycle or page view actually asks of Galaxy - see
    CLAUDE.md's "Cutting Galaxy load" section. Every test here counts real
    bioblend client calls.
    """
    RUNNING = [
        {'id': 'd1', 'hid': 1, 'name': 'in', 'state': 'ok', 'visible': True},
        {'id': 'd2', 'hid': 2, 'name': 'out', 'state': 'running',
         'visible': True},
    ]
    DONE = [
        {'id': 'd1', 'hid': 1, 'name': 'in', 'state': 'ok', 'visible': True},
        {'id': 'd2', 'hid': 2, 'name': 'out', 'state': 'ok', 'visible': True},
    ]

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        self.user = User.objects.create_user('admin')
        GalaxyUser.objects.create(
            user=self.user, galaxy_server=self.server, api_key='fakekey',
            anonymous=True)

    @staticmethod
    def _gi():
        gi = Mock()
        gi.tools.show_tool.return_value = {'name': 'MAFFT'}
        return gi

    def _history(self, history_id='hist1', **kwargs):
        fields = dict(
            history=history_id, name='Run', email='', user=self.user,
            monitored=True, finished=False, source_ip='127.0.0.1',
            workflow_category='OneClick', workflow_steps='',
            galaxy_server=self.server,
            history_content_json=json.dumps(self.RUNNING),
            history_info_json=json.dumps({'id': history_id}))
        fields.update(kwargs)
        return WorkspaceHistory.objects.create(**fields)

    def _cycle(self, contents, history_id='hist1'):
        """One updateworkspacestatus run; returns (show_history, update_history) mocks."""
        def show_history(history_id, contents_flag=False, **kwargs):
            return contents if kwargs.get('contents') else {
                'id': history_id, 'update_time': '2026-11-06T10:00:00'}

        with patch('bioblend.galaxy.histories.HistoryClient.show_history',
                   side_effect=lambda hid, **kw: show_history(hid, **kw)) as show, \
             patch('bioblend.galaxy.histories.HistoryClient.update_history') as put:
            updateworkspacestatus(history_id)
        return show, put

    def test_running_cycle_is_a_single_contents_read(self):
        self._history()
        show, put = self._cycle(self.RUNNING)
        show.assert_called_once_with('hist1', contents=True)
        put.assert_not_called()

    def test_finishing_cycle_fetches_history_metadata_once(self):
        self._history()
        show, put = self._cycle(self.DONE)
        self.assertEqual(show.call_count, 2)
        put.assert_not_called()
        w = WorkspaceHistory.objects.get(history='hist1')
        self.assertTrue(w.finished)
        self.assertEqual(json.loads(w.history_info_json)['update_time'],
                         '2026-11-06T10:00:00')

    def test_failed_metadata_fetch_retries_rather_than_finishing(self):
        self._history()
        with patch('bioblend.galaxy.histories.HistoryClient.show_history',
                   side_effect=[self.DONE, ConnectionError('boom')]):
            updateworkspacestatus('hist1')
        self.assertFalse(WorkspaceHistory.objects.get(history='hist1').finished)

    def test_finished_or_unmonitored_history_makes_no_galaxy_call(self):
        self._history('finished', finished=True)
        self._history('unmonitored', monitored=False)
        self._history('deleted', deleted=True)
        for history_id in ('finished', 'unmonitored', 'deleted'):
            show, _ = self._cycle(self.RUNNING, history_id)
            show.assert_not_called()

    def test_second_cycle_within_the_lock_makes_no_galaxy_call(self):
        self._history()
        self._cycle(self.RUNNING)
        show, _ = self._cycle(self.RUNNING)
        show.assert_not_called()

    def test_lock_limits_checks_to_every_30_seconds(self):
        self.assertEqual(LOCK_EXPIRE_SHORT, 30)

    def test_a_history_with_its_datasets_keeps_the_30s_lock(self):
        self._history()
        with patch('workspace.tasks.cache.set') as shorten:
            self._cycle(self.RUNNING)
        shorten.assert_not_called()

    def test_a_run_still_waiting_for_its_datasets_is_rechecked_sooner(self):
        self._history(history_content_json='[]')
        with patch('workspace.tasks.cache.set') as shorten:
            self._cycle(self.RUNNING[:1])
        shorten.assert_called_once_with(
            'lock_ngphylo_workspacemonitoring_hist1', 'true',
            LOCK_EXPIRE_WAITING)
        self.assertLess(LOCK_EXPIRE_WAITING, 10)

    def test_only_a_real_rename_reaches_galaxy(self):
        with patch('bioblend.galaxy.histories.HistoryClient.update_history') as put:
            w = self._history()
            put.assert_not_called()

            w = WorkspaceHistory.objects.get(history='hist1')
            w.email = 'a@example.org'
            w.save()
            put.assert_not_called()

            w.name = 'Renamed'
            w.save()
            put.assert_called_once_with(history_id='hist1', name='Renamed')

            w.save()
            put.assert_called_once()

    def test_page_view_only_queues_monitoring_for_a_running_history(self):
        self._history('running')
        self._history('finished', finished=True)
        self._history('unmonitored', monitored=False)
        with patch('workspace.views.updateworkspacestatus.delay') as delay, \
             patch('bioblend.galaxy.histories.HistoryClient.show_dataset_provenance',
                   return_value={'tool_id': 'mafft'}), \
             patch('bioblend.galaxy.tools.ToolClient.show_tool',
                   return_value={'name': 'MAFFT'}):
            for history_id in ('running', 'finished', 'unmonitored'):
                self.client.get(reverse('history_content_refresh',
                                        kwargs={'history_id': history_id}))
        delay.assert_called_once_with('running')

    def test_client_polling_stops_for_an_unmonitored_history(self):
        self._history('unmonitored', monitored=False)
        self._history('running')
        with patch('workspace.views.updateworkspacestatus.delay'), \
             patch('bioblend.galaxy.histories.HistoryClient.show_dataset_provenance',
                   return_value={'tool_id': 'mafft'}), \
             patch('bioblend.galaxy.tools.ToolClient.show_tool',
                   return_value={'name': 'MAFFT'}):
            unmonitored = self.client.get(reverse(
                'history_content_refresh', kwargs={'history_id': 'unmonitored'}))
            running = self.client.get(reverse(
                'history_content_refresh', kwargs={'history_id': 'running'}))
        stop = 'clearInterval(window.historyRefreshTimer)'
        self.assertContains(unmonitored, stop)
        self.assertNotContains(running, stop)

    def test_pause_outlasts_the_next_monitoring_beat(self):
        """
        Prod: failures land just after a beat and DatabaseCache truncates
        expiry to the second, so a 60s pause was over by the next beat.
        """
        started = 1794000000
        with patch('django.core.cache.backends.base.time.time',
                   return_value=started + 0.36):
            pause_galaxy_polling()
        next_beat = datetime.fromtimestamp(
            started + 60.09, tz=dt_timezone.utc)
        with patch('django.core.cache.backends.db.tz_now',
                   return_value=next_beat):
            self.assertTrue(galaxy_polling_paused())

    def test_outage_pauses_monitoring_for_every_history(self):
        self._history('hist1')
        self._history('hist2')
        with patch('bioblend.galaxy.histories.HistoryClient.show_history',
                   side_effect=ConnectionError(
                       "GET: invalid JSON : b'<html>'", status_code=200)):
            updateworkspacestatus('hist1')
        self.assertTrue(galaxy_polling_paused())

        show, _ = self._cycle(self.RUNNING, 'hist2')
        show.assert_not_called()
        with patch('workspace.tasks.updateworkspacestatus.delay') as delay:
            launchmonitorworkspaces()
        delay.assert_not_called()

    def test_a_real_galaxy_4xx_does_not_pause_monitoring(self):
        self._history()
        with patch('bioblend.galaxy.histories.HistoryClient.show_history',
                   side_effect=ConnectionError(
                       "GET: error 403: b'Access denied'", status_code=403)):
            updateworkspacestatus('hist1')
        self.assertFalse(galaxy_polling_paused())

    def test_two_outage_failures_stop_the_poll_but_keep_cached_datasets(self):
        gi = self._gi()
        gi.histories.show_dataset_provenance.return_value = {'tool_id': 'mafft'}
        resolve_dataset_tools(gi, self.server, 'hist1', ['d1'])

        gi.histories.show_dataset_provenance.reset_mock()
        gi.histories.show_dataset_provenance.side_effect = ConnectionError('down')
        dataset_tool_ids, _ = resolve_dataset_tools(
            gi, self.server, 'hist1', ['d2', 'd3', 'd4', 'd5', 'd1'])

        self.assertEqual(gi.histories.show_dataset_provenance.call_count, 2)
        self.assertEqual(dataset_tool_ids, {'d1': 'mafft'})
        self.assertTrue(galaxy_polling_paused())

    def test_one_failing_dataset_does_not_block_the_others(self):
        gi = self._gi()
        gi.histories.show_dataset_provenance.side_effect = [
            ConnectionError('one bad dataset'), {'tool_id': 'mafft'},
            ConnectionError('another'), {'tool_id': 'mafft'}]
        dataset_tool_ids, _ = resolve_dataset_tools(
            gi, self.server, 'hist1', ['d1', 'd2', 'd3', 'd4'])
        self.assertEqual(dataset_tool_ids, {'d2': 'mafft', 'd4': 'mafft'})
        self.assertFalse(galaxy_polling_paused())

    def test_4xx_answers_never_stop_the_poll(self):
        gi = self._gi()
        gi.histories.show_dataset_provenance.side_effect = [
            ConnectionError('gone', status_code=404),
            ConnectionError('gone', status_code=404),
            ConnectionError('gone', status_code=404),
            {'tool_id': 'mafft'}]
        dataset_tool_ids, _ = resolve_dataset_tools(
            gi, self.server, 'hist1', ['d1', 'd2', 'd3', 'd4'])
        self.assertEqual(dataset_tool_ids, {'d4': 'mafft'})
        self.assertFalse(galaxy_polling_paused())

    def test_paused_polling_makes_no_provenance_calls(self):
        pause_galaxy_polling()
        gi = self._gi()
        dataset_tool_ids, _ = resolve_dataset_tools(
            gi, self.server, 'hist1', ['d1'])
        self.assertEqual(dataset_tool_ids, {})
        gi.histories.show_dataset_provenance.assert_not_called()


class HistoryRunInfoTest(TestCase):
    """
    Tests for build_history_run_info() and the bottom Job information card
    rendered on /workspace/history/<id>.
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        user = User.objects.create_user('runinfo-admin')
        GalaxyUser.objects.create(
            user=user, galaxy_server=self.server, api_key='fakekey',
            anonymous=True)

    def test_running_history_reports_elapsed_runtime_and_step_counts(self):
        h = WorkspaceHistory.objects.create(
            history='hist-run', name='Running analysis', email='',
            monitored=True, finished=False, deleted=False,
            source_ip='127.0.0.1', workflow_category='OneClick',
            workflow_steps='MAFFT.BMGE.PhyML', galaxy_server=self.server,
            history_content_json=json.dumps([
                {'id': 'd1', 'hid': 1, 'name': 'in.fa', 'state': 'ok'},
                {'id': 'd2', 'hid': 2, 'name': 'aln.fa', 'state': 'running'},
                {'id': 'd3', 'hid': 3, 'name': 'tree.nwk', 'state': 'queued'},
            ]),
            history_info_json=json.dumps({'id': 'hist-run'}))
        started = datetime(2026, 12, 4, 10, 0, 0, tzinfo=dt_timezone.utc)
        WorkspaceHistory.objects.filter(pk=h.pk).update(created_date=started)
        h.refresh_from_db()

        now = datetime(2026, 12, 4, 10, 5, 12, tzinfo=dt_timezone.utc)
        info = build_history_run_info(h, now=now)

        self.assertEqual(info['status_key'], 'running')
        self.assertEqual(info['status_label'], 'Running')
        self.assertEqual(info['type_label'], h.type_label)
        self.assertEqual(info['workflow_detail'], 'MAFFT.BMGE.PhyML')
        self.assertEqual(info['steps_done'], 1)
        self.assertEqual(info['steps_running'], 1)
        self.assertEqual(info['steps_waiting'], 1)
        self.assertEqual(info['steps_total'], 3)
        self.assertIsNone(info['finished_at'])
        self.assertEqual(info['runtime'], timedelta(minutes=5, seconds=12))
        self.assertEqual(info['runtime_str'], '0:05:12')

    def test_finished_history_computes_duration_from_galaxy_timestamps(self):
        wf = Workflow.objects.create(
            galaxy_server=self.server, id_galaxy='wf-done',
            name='PhyML+SMS OneClick', category='duplicated',
            description='PhyML+SMS', slug='wf-done-copy')
        h = WorkspaceHistory.objects.create(
            history='hist-done', name='Finished analysis', email='',
            monitored=True, finished=True, deleted=False,
            source_ip='127.0.0.1', workflow_category='OneClick',
            workflow=wf, galaxy_server=self.server,
            history_content_json=json.dumps([
                {'id': 'd1', 'hid': 1, 'name': 'in.fa', 'state': 'ok'},
                {'id': 'd2', 'hid': 2, 'name': 'tree.nwk', 'state': 'ok'},
            ]),
            history_info_json=json.dumps({
                'id': 'hist-done',
                'create_time': '2026-12-04T10:00:00.000000',
                'update_time': '2026-12-04T10:03:45.000000',
            }))

        info = build_history_run_info(h)
        self.assertEqual(info['status_key'], 'ok')
        self.assertEqual(info['status_label'], 'Done')
        self.assertEqual(info['workflow_detail'], 'PhyML+SMS OneClick')
        self.assertEqual(
            info['finished_at'],
            datetime(2026, 12, 4, 10, 3, 45, tzinfo=dt_timezone.utc))
        self.assertEqual(info['runtime'], timedelta(minutes=3, seconds=45))

    def test_error_and_purged_histories_degrade_cleanly(self):
        err_h = WorkspaceHistory.objects.create(
            history='hist-err', name='Failed', email='',
            monitored=True, finished=True, deleted=False,
            source_ip='127.0.0.1', workflow_category='Tool',
            workflow_steps='PhyML', galaxy_server=self.server,
            history_content_json=json.dumps([
                {'id': 'd1', 'hid': 1, 'name': 'in.fa', 'state': 'ok'},
                {'id': 'd2', 'hid': 2, 'name': 'tree.nwk', 'state': 'error'},
            ]),
            history_info_json=json.dumps({'id': 'hist-err'}))
        err_info = build_history_run_info(err_h)
        self.assertEqual(err_info['status_key'], 'error')
        self.assertEqual(err_info['status_label'], 'Error')
        self.assertEqual(err_info['steps_error'], 1)
        self.assertIsNone(err_info['runtime'])

        purged_h = WorkspaceHistory.objects.create(
            history='hist-purged', name='Old', email='',
            monitored=True, finished=True, deleted=True,
            source_ip='127.0.0.1', workflow_category='OneClick',
            galaxy_server=self.server,
            history_content_json='', history_info_json='')
        purged_info = build_history_run_info(purged_h)
        self.assertEqual(purged_info['status_label'], 'Purged')
        self.assertIsNone(purged_info['runtime'])
        self.assertEqual(purged_info['steps_total'], 0)

    def test_history_detail_view_renders_job_information_card(self):
        WorkspaceHistory.objects.create(
            history='hist-view', name='Card check', email='',
            monitored=True, finished=True, deleted=False,
            source_ip='127.0.0.1', workflow_category='OneClick',
            workflow_steps='MAFFT.BMGE.FastTree', galaxy_server=self.server,
            history_content_json=json.dumps([
                {'id': 'd1', 'hid': 1, 'name': 'in.fa', 'state': 'ok',
                 'visible': True, 'extension': 'fasta'},
                {'id': 'd2', 'hid': 2, 'name': 'tree.nwk', 'state': 'ok',
                 'visible': True, 'extension': 'nwk'},
            ]),
            history_info_json=json.dumps({
                'id': 'hist-view',
                'create_time': '2026-12-04T11:00:00.000000',
                'update_time': '2026-12-04T11:02:30.000000',
            }))
        with patch('bioblend.galaxy.histories.HistoryClient.show_dataset_provenance',
                   return_value={'tool_id': 'mafft'}), \
             patch('workspace.views.updateworkspacestatus.delay'):
            response = self.client.get(
                reverse('history_detail', kwargs={'history_id': 'hist-view'}))
        self.assertEqual(response.status_code, 200)
        html = response.content.decode()
        self.assertIn('id="history-run-info"', html)
        self.assertIn('Job information', html)
        self.assertLess(
            html.index('id="history-run-info"'),
            html.index('id="history-citations-card"'))
        self.assertIn('id="history-reproducibility-card"', html)
        self.assertIn('id="history-session-files-card"', html)
        self.assertIn('2026-12-04 11:02:30', html)
        self.assertIn('0:02:30', html)
        self.assertIn('2 / 2 done', html)
        self.assertIn('hist-view', html)


class DownloadAllZipTest(TestCase):
    """
    Tests for export_all_zip() (/workspace/history/<id>/download_all)
    and the Reproducibility & Export card on finished histories.
    """

    def setUp(self):
        cache.clear()
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        user = User.objects.create_user('zip-admin')
        GalaxyUser.objects.create(
            user=user, galaxy_server=self.server, api_key='fakekey',
            anonymous=True)

    def _make_tool(self, id_galaxy, name, version, description):
        with patch.object(Tool, 'fetch_tool_json',
                          return_value={'id': id_galaxy, 'name': name,
                                        'version': version, 'description': description,
                                        'inputs': [], 'outputs': []}):
            return Tool.objects.create(
                galaxy_server=self.server, id_galaxy=id_galaxy,
                name=name, version=version, description=description)

    def test_export_all_zip_bundles_datasets_citations_and_rocrate(self):
        from tools.models import Citation

        t_mafft = self._make_tool('tool_mafft_zip', 'MAFFT', '7.407', 'Aligner')
        Citation.objects.create(
            tool=t_mafft,
            reference='@article{katoh2013, author={Katoh}, title={MAFFT}, year={2013}}')

        WorkspaceHistory.objects.create(
            history='hist-zip', name='Zip test', email='',
            monitored=True, finished=True, deleted=False,
            source_ip='127.0.0.1', workflow_category='OneClick',
            galaxy_server=self.server,
            history_content_json=json.dumps([
                {'id': 'd1', 'hid': 1, 'name': 'Aligned sequences', 'state': 'ok',
                 'visible': True, 'extension': 'fasta'},
                {'id': 'd2', 'hid': 2, 'name': 'Hidden tmp', 'state': 'ok',
                 'visible': False, 'extension': 'txt'},
                {'id': 'd3', 'hid': 3, 'name': 'Final tree', 'state': 'ok',
                 'visible': True, 'extension': 'nwk'},
            ]),
            history_info_json=json.dumps({'id': 'hist-zip'}))

        def fake_show_dataset(dataset_id):
            return {'download_url': f'/api/datasets/{dataset_id}/display', 'name': dataset_id}

        class FakeResp:
            def __init__(self, data):
                self._data = data

            def read(self, n=-1):
                return self._data

            def __enter__(self):
                return self

            def __exit__(self, *args):
                return False

        def fake_urlopen(req, timeout=20):
            if 'd1' in req.full_url:
                return FakeResp(b'>s1\nACGT\n')
            return FakeResp(b'(s1:0.1,s2:0.2);')

        with patch('bioblend.galaxy.histories.HistoryClient.show_dataset_provenance',
                   return_value={'tool_id': 'tool_mafft_zip'}), \
             patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   side_effect=fake_show_dataset), \
             patch('workspace.views.urlopen', side_effect=fake_urlopen):
            response = self.client.get(
                reverse('history_download_all', kwargs={'history_id': 'hist-zip'}))

        self.assertEqual(response.status_code, 200)
        self.assertEqual(response['Content-Type'], 'application/zip')
        self.assertIn('ngphylogeny-hist-zip-results.zip', response['Content-Disposition'])

        zf = zipfile.ZipFile(io.BytesIO(response.content))
        names = set(zf.namelist())
        self.assertIn('ro-crate-metadata.json', names)
        self.assertNotIn('methods.txt', names)
        self.assertIn('citations.bib', names)
        self.assertIn('01_Aligned_sequences.fasta', names)
        self.assertIn('03_Final_tree.nwk', names)
        self.assertNotIn('02_Hidden_tmp.txt', names)
        self.assertEqual(zf.read('01_Aligned_sequences.fasta'), b'>s1\nACGT\n')
        self.assertIn('katoh2013', zf.read('citations.bib').decode())

    def test_history_detail_renders_download_all_for_finished_run(self):
        WorkspaceHistory.objects.create(
            history='hist-zip-ui', name='Finished UI', email='',
            monitored=True, finished=True, deleted=False,
            source_ip='127.0.0.1', workflow_category='OneClick',
            galaxy_server=self.server,
            history_content_json=json.dumps([
                {'id': 'd1', 'hid': 1, 'name': 'in.fa', 'state': 'ok',
                 'visible': True, 'extension': 'fasta'},
                {'id': 'd2', 'hid': 2, 'name': 'tree.nwk', 'state': 'ok',
                 'visible': True, 'extension': 'nwk'},
            ]),
            history_info_json=json.dumps({'id': 'hist-zip-ui'}))

        with patch('bioblend.galaxy.histories.HistoryClient.show_dataset_provenance',
                   return_value={'tool_id': 'mafft'}), \
             patch('workspace.views.updateworkspacestatus.delay'):
            response = self.client.get(
                reverse('history_detail', kwargs={'history_id': 'hist-zip-ui'}))
        self.assertEqual(response.status_code, 200)
        html = response.content.decode()
        self.assertIn('Download all (.zip)', html)
        self.assertIn('/workspace/history/hist-zip-ui/download_all', html)
        self.assertNotIn('Suggested Materials', html)
        self.assertIn('id="tree-preview-msa-link"', html)
        self.assertIn('/data/displaytreemsa/d2/d1', html)


class WorkspaceGalaxyProxyScopeTest(TestCase):
    """
    Security regression tests for F-02 in workspace views:
    - GalaxyErrorView must reject datasets outside managed WorkspaceHistory rows
    - get_dataset_toolprovenance must reject unmanaged history IDs before calling Galaxy
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        self.user = User.objects.create_user('ws-scope-admin')
        GalaxyUser.objects.create(
            user=self.user, galaxy_server=self.server, api_key='fakekey',
            anonymous=True)
        WorkspaceHistory.objects.create(
            history='managed-ws-hist', name='Managed', email='',
            galaxy_server=self.server, user=self.user, deleted=False)
        WorkspaceHistory.objects.create(
            history='deleted-ws-hist', name='Deleted', email='',
            galaxy_server=self.server, user=self.user, deleted=True)

    def test_galaxy_error_view_rejects_unmanaged_dataset_with_404(self):
        for hist_id in ('foreign-hist', 'deleted-ws-hist'):
            with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                       return_value={'history_id': hist_id, 'creating_job': 'j1',
                                     'state': 'error', 'name': 'secret'}), \
                 patch('bioblend.galaxy.jobs.JobsClient.show_job') as mock_job:
                resp = self.client.get(
                    reverse('galaxy_error_url', kwargs={'id': 'ds-foreign'}))
            self.assertEqual(resp.status_code, 404, hist_id)
            mock_job.assert_not_called()

    def test_galaxy_error_view_allows_managed_dataset(self):
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   return_value={'history_id': 'managed-ws-hist', 'creating_job': 'j1',
                                 'state': 'error', 'name': 'PhyML output'}), \
             patch('bioblend.galaxy.jobs.JobsClient.show_job',
                   return_value={'stderr': 'Tool stderr ', 'stdout': 'Tool stdout'}):
            resp = self.client.get(
                reverse('galaxy_error_url', kwargs={'id': 'ds-ok'}))
        self.assertEqual(resp.status_code, 200)
        self.assertContains(resp, 'Tool stderr')
        self.assertContains(resp, 'Tool stdout')

    def test_get_dataset_toolprovenance_rejects_unmanaged_history_with_404(self):
        for hist_id in ('foreign-hist', 'deleted-ws-hist'):
            with patch('bioblend.galaxy.histories.HistoryClient.show_dataset_provenance') as mock_prov:
                resp = self.client.post(
                    reverse('get_dataset_tool', kwargs={'history_id': hist_id}),
                    {'dataset_id': 'ds1'})
            self.assertEqual(resp.status_code, 404, hist_id)
            mock_prov.assert_not_called()

    def test_get_dataset_toolprovenance_allows_managed_history(self):
        with patch('bioblend.galaxy.histories.HistoryClient.show_dataset_provenance',
                   return_value={'tool_id': 'mafft'}):
            resp = self.client.post(
                reverse('get_dataset_tool', kwargs={'history_id': 'managed-ws-hist'}),
                {'dataset_id': 'ds1'})
        self.assertEqual(resp.status_code, 200)
        self.assertEqual(resp.json(), {'tool_id': 'mafft', 'dataset_id': 'ds1'})


class WorkspaceSecurityHardeningTest(TestCase):
    """
    Security regression tests for F-03, F-04, F-09:
    - WorkspaceHistory.source_ip supports full IPv6 addresses (max_length >= 45)
    - WorkspaceChangeEmailView validates email format
    - ngphylo_citation() adds rel="noopener noreferrer"
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        user = User.objects.create_user('ws-hard-admin')
        GalaxyUser.objects.create(
            user=user, galaxy_server=self.server, api_key='fakekey',
            anonymous=True)

    def test_source_ip_field_supports_ipv6_length(self):
        self.assertGreaterEqual(
            WorkspaceHistory._meta.get_field('source_ip').max_length, 45)

    def test_change_email_validates_email_address_for_owner(self):
        h = WorkspaceHistory.objects.create(
            history='hist-mail', name='Mail test', email='',
            galaxy_server=self.server)
        session = self.client.session
        session['histories'] = ['hist-mail']
        session.save()
        with patch('workspace.views.updateworkspacestatus.delay'):
            bad = self.client.post(
                reverse('change_email', kwargs={'history_id': 'hist-mail'}),
                {'email': 'not-an-email'})
        self.assertEqual(bad.status_code, 200)
        h.refresh_from_db()
        self.assertEqual(h.email, '')

        with patch('workspace.views.updateworkspacestatus.delay'):
            good = self.client.post(
                reverse('change_email', kwargs={'history_id': 'hist-mail'}),
                {'email': 'valid@example.org'})
        self.assertRedirects(
            good, reverse('history_detail', kwargs={'history_id': 'hist-mail'}),
            fetch_redirect_response=False)
        h.refresh_from_db()
        self.assertEqual(h.email, 'valid@example.org')

    def test_ngphylo_citation_has_noopener_noreferrer(self):
        from workspace.views import ngphylo_citation
        self.assertIn('rel="noopener noreferrer"', ngphylo_citation())

    def test_shared_permalink_cannot_delete_or_modify_account_owned_history(self):
        alice = User.objects.create_user('alice-owner', 'alice@example.org', 'pw123456789')
        bob = User.objects.create_user('bob-viewer', 'bob@example.org', 'pw123456789')
        anon_user = GalaxyUser.objects.get(galaxy_server=self.server, anonymous=True).user

        alice_h = WorkspaceHistory.objects.create(
            history='alice-hist', name='Alice Private', email='alice@example.org',
            galaxy_server=self.server, user=alice, deleted=False)
        bob_anon_h = WorkspaceHistory.objects.create(
            history='bob-anon-hist', name='Bob Anon', email='',
            galaxy_server=self.server, user=anon_user, deleted=False)

        # Bob starts with his own anonymous history in session, then opens Alice's permalink.
        self.client.login(username='bob-viewer', password='pw123456789')
        session = self.client.session
        session['histories'] = ['bob-anon-hist']
        session.save()

        token = signing.dumps(['alice-hist'], salt=PERMALINK_SALT)
        perm_resp = self.client.get(reverse('workspace_permalink', kwargs={'token': token}))
        self.assertEqual(perm_resp.status_code, 302)

        with patch('workspace.views.updateworkspacestatus.delay'), \
             patch('workspace.views.deletegalaxyhistory.delay') as mock_del:
            self.assertEqual(
                self.client.post(
                    reverse('history_delete', kwargs={'history_id': 'alice-hist'})).status_code,
                403)
            self.assertEqual(
                self.client.post(
                    reverse('history_rename', kwargs={'history_id': 'alice-hist'}),
                    {'name': 'Hijacked'}).status_code,
                403)
            self.assertEqual(
                self.client.post(
                    reverse('change_email', kwargs={'history_id': 'alice-hist'}),
                    {'email': 'bob@example.org'}).status_code,
                403)

            # DeleteAllHistories must skip Alice's account-owned history but delete Bob's anonymous one.
            del_all = self.client.post(reverse('histories_delete'), {'yes': ''})
            self.assertRedirects(del_all, reverse('previous_analyses'), fetch_redirect_response=False)

        alice_h.refresh_from_db()
        bob_anon_h.refresh_from_db()
        self.assertFalse(alice_h.deleted)
        self.assertEqual(alice_h.name, 'Alice Private')
        self.assertTrue(bob_anon_h.deleted)
        mock_del.assert_called_once_with('bob-anon-hist')

    def test_get_dataset_toolprovenance_requires_post_and_validates_dataset_id(self):
        WorkspaceHistory.objects.create(
            history='prov-hist', name='Prov', email='',
            galaxy_server=self.server, deleted=False,
            history_content_json=json.dumps([{'id': 'ds_valid_1', 'hid': 1}]),
        )
        url = reverse('get_dataset_tool', kwargs={'history_id': 'prov-hist'})
        self.assertEqual(self.client.get(url).status_code, 405)

        with patch('bioblend.galaxy.histories.HistoryClient.show_dataset_provenance') as mock_prov:
            bad = self.client.post(url, {'dataset_id': '../other'})
            self.assertEqual(bad.status_code, 400)
            missing = self.client.post(url, {'dataset_id': 'ds_not_in_history'})
            self.assertEqual(missing.status_code, 404)
            mock_prov.assert_not_called()

            mock_prov.return_value = {'tool_id': 'mafft'}
            ok = self.client.post(url, {'dataset_id': 'ds_valid_1'})
            self.assertEqual(ok.status_code, 200)
            self.assertEqual(ok.json(), {'tool_id': 'mafft', 'dataset_id': 'ds_valid_1'})

    def test_export_all_zip_and_rocrate_reject_deleted_histories(self):
        WorkspaceHistory.objects.create(
            history='purged-hist', name='Purged', email='',
            galaxy_server=self.server, deleted=True)
        self.assertEqual(
            self.client.get(reverse('history_download_all', kwargs={'history_id': 'purged-hist'})).status_code,
            404)
        self.assertEqual(
            self.client.get(reverse('history_export_rocrate', kwargs={'history_id': 'purged-hist'})).status_code,
            404)

    def test_history_detail_returns_404_for_missing_history(self):
        resp = self.client.get(
            reverse('history_detail', kwargs={'history_id': 'nonexistent-history-id'}))
        self.assertEqual(resp.status_code, 404)


