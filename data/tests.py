import io
from unittest.mock import Mock, patch

from django.contrib.auth.models import User
from django.core.files.uploadedfile import SimpleUploadedFile
from django.http import HttpResponse
from django.test import TestCase, override_settings
from django.urls import reverse

from galaxy.models import GalaxyUser, Server
from utils import biofile
from data.views import UploadMixin
from workspace.models import WorkspaceHistory


class ValidFastaTest(TestCase):
    """
    Regression test for utils.biofile.valid_fasta(): it used to pass an
    uploaded file's binary handle straight to Bio.SeqIO.parse(), which
    reads bytes lines. Biopython's SimpleFastaParser detects end-of-file
    by comparing a line to "" (str) - a check that never matches b""
    under Python 3, so parsing a real uploaded fasta file always crashed
    with IndexError at the true end of the file, every time (this only
    worked in Python 2, where bytes == str). Only caught by actually
    submitting a real workflow through the live UI - none of this
    codebase's other tests exercise an uploaded (as opposed to pasted or
    on-disk) fasta file.
    """

    def test_uploaded_binary_fasta_is_parsed_without_crashing(self):
        fasta = SimpleUploadedFile(
            "test.fa",
            b">seq1\nACGTACGTACGT\n>seq2\nACGTACGTACGT\n",
            content_type="text/plain",
        )
        # seqaa is intentionally not asserted: a short A/C/G/T-only
        # sequence is inherently ambiguous with the (real) amino acid
        # codes Ala/Cys/Gly/Thr, which is a pre-existing property of
        # check_aa()'s heuristic, unrelated to what's being tested here.
        nseq, length, seqaa = biofile.valid_fasta(fasta)
        self.assertEqual(nseq, 2)
        self.assertEqual(length, 12)


class SanitizeFastaContentTest(TestCase):
    """
    Regression test for utils.biofile.sanitize_fasta_id/
    sanitize_fasta_content: a real user's uploaded FASTA had a
    non-breaking space (U+00A0) embedded inside a sequence id
    ("A0A1Q2MHV5\\xa0_1_364" - plausibly a copy-paste artifact from a
    webpage/spreadsheet). Nothing in the regular OneClick/Advanced/Tool
    submission pipeline sanitized sequence ids at all before this
    (cleanseqname() was only ever called from blast/tasks.py, a
    separate code path) - it survived MAFFT/PhyML/PhyML-SMS untouched
    (those tools don't treat a NBSP as a token delimiter) into the
    output tree, where newick_utilities' own Newick parser *does* treat
    it as one: "ERROR: missing ')' at line 0 near '_1_364'" on the
    "Tree image" step - reported live, with the actual .nhx file
    containing 12 such ids. A more lenient parser (gotree) read the
    same tree back with no complaint.
    """

    def test_sanitize_fasta_id_replaces_non_breaking_space(self):
        self.assertEqual(
            biofile.sanitize_fasta_id('A0A1Q2MHV5\xa0_1_364'),
            'A0A1Q2MHV5_1_364')

    def test_sanitize_fasta_id_replaces_newick_special_characters(self):
        self.assertEqual(
            biofile.sanitize_fasta_id('foo(bar);baz,qux:1'),
            'foo_bar_baz_qux_1')

    def test_sanitize_fasta_id_collapses_and_strips_underscores(self):
        self.assertEqual(biofile.sanitize_fasta_id('a  b'), 'a_b')
        self.assertEqual(biofile.sanitize_fasta_id('_a_'), 'a')

    def test_sanitize_fasta_id_never_returns_empty(self):
        self.assertEqual(biofile.sanitize_fasta_id('   '), 'seq')

    def test_sanitize_fasta_content_rewrites_only_the_id_keeps_description(self):
        content = '>A0A1Q2MHV5\xa0_1_364 some description here\nACGT\n'
        result = biofile.sanitize_fasta_content(content)
        self.assertEqual(
            result,
            '>A0A1Q2MHV5_1_364 some description here\nACGT\n')

    def test_sanitize_fasta_content_leaves_sequence_lines_untouched(self):
        content = '>seq1\nACGT\n>seq2\nACGT\n'
        self.assertEqual(biofile.sanitize_fasta_content(content), content)

    def test_sanitize_fasta_content_accepts_and_returns_bytes(self):
        content = '>A\xa0B\nACGT\n'.encode('utf-8')
        result = biofile.sanitize_fasta_content(content)
        self.assertIsInstance(result, bytes)
        self.assertEqual(result, b'>A_B\nACGT\n')

    def test_sanitize_fasta_content_does_not_change_sequence_counts(self):
        # The actual regression: sanitizing ids must never change what
        # valid_fasta() counts - only the id characters change.
        raw = '>a\xa01\nACGT\n>b\xa02\nACGT\n>c\xa03\nACGT\n>d\xa04\nACGT\n'
        nseq_before, length_before, _ = biofile.valid_fasta(io.StringIO(raw))
        sanitized = biofile.sanitize_fasta_content(raw)
        nseq_after, length_after, _ = biofile.valid_fasta(io.StringIO(sanitized))
        self.assertEqual(nseq_before, nseq_after)
        self.assertEqual(length_before, length_after)

    def test_replaces_question_marks_with_n_for_nucleotide_content(self):
        content = '>seq1\nACGT??ACGT\n>seq2\nAC??GTAC\n'
        self.assertEqual(
            biofile.sanitize_fasta_content(content),
            '>seq1\nACGTNNACGT\n>seq2\nACNNGTAC\n')

    def test_replaces_question_marks_with_x_for_protein_content(self):
        # E/F/I/L/P/Q aren't valid nucleotide-ambiguity letters, so this
        # can only be protein - see _guess_is_protein()'s own docstring
        # for why nucleotide is checked first in the ambiguous cases.
        content = '>seq1\nMEFPIL??QW\n'
        self.assertEqual(
            biofile.sanitize_fasta_content(content),
            '>seq1\nMEFPILXXQW\n')

    def test_leaves_question_marks_when_composition_is_ambiguous(self):
        # Nothing but "?" itself in the sequence - nothing left to
        # guess a composition from, so left untouched rather than
        # guessing wrong.
        content = '>seq1\n??????\n'
        self.assertEqual(biofile.sanitize_fasta_content(content), content)

    def test_does_not_replace_question_marks_inside_a_header(self):
        content = '>seq1?weird header\nACGT?\n'
        result = biofile.sanitize_fasta_content(content)
        self.assertIn('?', result.split('\n')[0])
        self.assertNotIn('?', result.split('\n')[1])

    def test_question_mark_replacement_is_guessed_once_for_the_whole_file(self):
        # Not per-sequence: a lone "?" in one otherwise-too-short-to-
        # classify sequence still gets replaced correctly using the
        # composition guessed from the *other* sequences in the same
        # file - a single phylogenetics input is never a real mix of
        # nucleotide and protein records.
        content = '>seq1\nACGTACGTACGT\n>seq2\n?\n'
        result = biofile.sanitize_fasta_content(content)
        self.assertIn('>seq2\nN\n', result)


class UploadMixinSanitizesFastaTest(TestCase):
    """
    Confirms the sanitizer from SanitizeFastaContentTest above is
    actually wired into UploadMixin.upload_content()/upload_file() -
    the shared choke point both the plain /data/upload page and
    OneClick's own WorkflowFormView.form_valid() (workflows/views/
    generic.py, which inherits these methods) submit through - not
    just that the sanitizer function works in isolation.
    """

    def _mixin(self):
        mixin = UploadMixin()
        mixin.request = Mock()
        return mixin

    def test_upload_content_sanitizes_pasted_text(self):
        mixin = self._mixin()
        mixin.upload_content(
            '>A0A1Q2MHV5\xa0_1_364\nACGT\n', history_id='hist1')
        sent = mixin.request.galaxy.tools.paste_content.call_args.kwargs['content']
        self.assertIn('>A0A1Q2MHV5_1_364\n', sent)
        self.assertNotIn('\xa0', sent)

    def test_upload_file_sanitizes_an_uploaded_file(self):
        mixin = self._mixin()
        fasta = SimpleUploadedFile(
            'test.fa', '>A0A1Q2MHV5\xa0_1_364\nACGT\n'.encode('utf-8'),
            content_type='text/plain')
        captured = {}

        def _capture(path, **kwargs):
            # Read the temp file *while the mocked upload_file() call is
            # still in progress* - it's a NamedTemporaryFile (delete on
            # close), gone by the time upload_file() returns and its
            # own local variable goes out of scope.
            with open(path, 'rb') as f:
                captured['content'] = f.read().decode('utf-8')

        mixin.request.galaxy.tools.upload_file.side_effect = _capture
        mixin.upload_file(fasta, history_id='hist1')
        self.assertIn('>A0A1Q2MHV5_1_364\n', captured['content'])
        self.assertNotIn('\xa0', captured['content'])


class SanitizePhylipContentTest(TestCase):
    """
    Loose/relaxed PHYLIP counterpart to SanitizeFastaContentTest above -
    same real bug class (a non-breaking space embedded in a sequence
    name surviving into a Newick tree, where it's treated as a token
    delimiter unlike everywhere else in the pipeline), but for PHYLIP
    input, which sanitize_fasta_content() itself is a no-op on (none of
    its lines start with ">").
    """

    def test_sanitizes_the_real_reported_bug_case(self):
        # Same id/NBSP shape as SanitizeFastaContentTest's own
        # regression case, just in PHYLIP's "name<whitespace>sequence"
        # shape instead of FASTA's ">id description".
        content = " 1 4\nA0A1Q2MHV5\xa0_1_364 ACGT\n"
        self.assertEqual(
            biofile.sanitize_phylip_content(content),
            " 1 4\nA0A1Q2MHV5_1_364 ACGT\n")

    def test_sanitizes_only_the_declared_number_of_name_lines(self):
        content = (
            " 3 4\n"
            "seq1\xa0a ACGT\n"
            "seq2b    ACGT\n"
            "seq3     ACGT\n"
        )
        self.assertEqual(
            biofile.sanitize_phylip_content(content),
            " 3 4\n"
            "seq1_a ACGT\n"
            "seq2b    ACGT\n"
            "seq3     ACGT\n")

    def test_leaves_interleaved_continuation_lines_untouched(self):
        # N=2 in the header - a third line with no name field at all
        # (an interleaved block's own continuation, pure sequence data)
        # must never be mistaken for a third name line and run through
        # sanitize_fasta_id()'s own character replacements.
        content = (
            " 2 8\n"
            "s1\xa0x ACGT\n"
            "s2      ACGT\n"
            "AC,GT\n"
        )
        result = biofile.sanitize_phylip_content(content)
        self.assertEqual(result, (
            " 2 8\n"
            "s1_x ACGT\n"
            "s2      ACGT\n"
            "AC,GT\n"
        ))

    def test_blank_separator_lines_are_not_counted_or_touched(self):
        content = (
            " 2 4\n"
            "\n"
            "s1\xa0x ACGT\n"
            "s2   ACGT\n"
        )
        result = biofile.sanitize_phylip_content(content)
        self.assertIn("s1_x ACGT", result)
        self.assertIn("s2   ACGT", result)

    def test_malformed_header_leaves_content_untouched(self):
        content = "not a real header\nsome data\n"
        self.assertEqual(biofile.sanitize_phylip_content(content), content)

    def test_accepts_and_returns_bytes(self):
        content = " 1 4\nseq\xa01 ACGT\n".encode('utf-8')
        result = biofile.sanitize_phylip_content(content)
        self.assertIsInstance(result, bytes)
        self.assertEqual(result, b" 1 4\nseq_1 ACGT\n")

    def test_does_not_touch_sequence_data_lines(self):
        # The actual regression to guard against: only name lines
        # change, never the sequence data itself (no dropped/added
        # characters that would shift alignment length or content).
        content = " 2 4\ns1\xa0a ACGT\ns2   TGCA\n"
        result = biofile.sanitize_phylip_content(content)
        self.assertIn("ACGT", result)
        self.assertIn("TGCA", result)

    def test_replaces_question_marks_in_a_name_lines_own_data(self):
        content = " 2 6\ns1 ACGT??\ns2 AC??GT\n"
        self.assertEqual(
            biofile.sanitize_phylip_content(content),
            " 2 6\ns1 ACGTNN\ns2 ACNNGT\n")

    def test_replaces_question_marks_in_interleaved_continuation_lines(self):
        # N=2 - "s1"/"s2" are name lines, the two lines after them are
        # pure sequence-data continuation (no name field at all, per
        # the class docstring above) and must still get the same "?"
        # replacement, just without ever touching a name.
        content = (
            " 2 8\n"
            "s1 ACGT\n"
            "s2 ACGT\n"
            "AC??\n"
            "??GT\n"
        )
        self.assertEqual(
            biofile.sanitize_phylip_content(content),
            " 2 8\n"
            "s1 ACGT\n"
            "s2 ACGT\n"
            "ACNN\n"
            "NNGT\n")

    def test_question_mark_replacement_uses_protein_when_applicable(self):
        content = " 1 8\ns1 MEFPIL??\n"
        self.assertEqual(
            biofile.sanitize_phylip_content(content),
            " 1 8\ns1 MEFPILXX\n")

    def test_question_mark_replacement_is_guessed_once_across_all_lines(self):
        # Same "one guess for the whole file, not per-line" reasoning
        # as sanitize_fasta_content's own equivalent test - a name
        # line's own data can be too short/ambiguous ("?" alone) to
        # classify by itself, but still gets the right replacement from
        # the file's overall composition.
        content = " 2 4\ns1 ACGT\ns2 ?\n"
        result = biofile.sanitize_phylip_content(content)
        self.assertIn("s2 N\n", result)


class SanitizeSequenceContentDispatchTest(TestCase):
    """
    utils.biofile.sanitize_sequence_content() - the entry point every
    upload/paste call site now uses instead of calling
    sanitize_fasta_content() directly, so a PHYLIP submission (a real,
    accepted format on at least the A La Carte/single-tool path - see
    tools/views.py's own "type in ['fasta', 'phylip']" check) actually
    gets sanitized instead of silently passing through untouched.
    """

    def test_dispatches_fasta_content_to_the_fasta_sanitizer(self):
        content = '>a\xa0b\nACGT\n'
        self.assertEqual(
            biofile.sanitize_sequence_content(content),
            biofile.sanitize_fasta_content(content))

    def test_dispatches_phylip_content_to_the_phylip_sanitizer(self):
        content = " 1 4\nseq\xa01 ACGT\n"
        self.assertEqual(
            biofile.sanitize_sequence_content(content),
            biofile.sanitize_phylip_content(content))

    def test_leaves_unrecognized_content_untouched(self):
        content = "just some\xa0random text\n"
        self.assertEqual(biofile.sanitize_sequence_content(content), content)

    def test_works_on_bytes_input_too(self):
        content = b" 1 4\nseq\xc2\xa01 ACGT\n"
        result = biofile.sanitize_sequence_content(content)
        self.assertIsInstance(result, bytes)
        self.assertEqual(result, b" 1 4\nseq_1 ACGT\n")


class StaticPagesSmokeTest(TestCase):
    """
    Basic smoke tests: these pages are plain TemplateViews with no
    Galaxy/DB dependency, so they must render successfully in any
    environment (including CI, which has no Galaxy server or Redis).
    """

    def test_pages_return_200(self):
        paths = [
            '/',
            '/about',
            '/documentation',
            '/analysis',
            '/status',
            # Exercises real crispy_forms + django-simple-captcha
            # rendering (not just app loading), unlike the other pages.
            '/about/feedback',
        ]
        for path in paths:
            response = self.client.get(path)
            self.assertEqual(
                response.status_code, 200,
                "GET %s returned %s" % (path, response.status_code))

    def test_workspace_nav_link_is_always_clickable(self):
        """
        Regression test: templates/base.html's "Workspace" nav link used
        to only get a real href when request.session['histories'] had
        at least one entry - an empty session (a brand new visitor, or
        a logged-in account whose analyses only exist as
        WorkspaceHistory.user rows, not session ids - see
        PreviousHistoryListView, workspace/views.py) rendered it as
        plain muted, unclickable text instead. The Workspace page itself
        already handles an empty/account-only case gracefully (its own
        {% empty %} block, or the account-owned rows merged in by
        PreviousHistoryListView), so gating the link itself on session
        state was never actually necessary - just made the page
        unreachable from the nav in exactly the cases where a logged-in
        user would most want to reach it from a fresh session.
        """
        response = self.client.get('/')
        self.assertContains(response, 'href="/workspace/histories"')
        # Specific to the old broken nav markup (a muted, unclickable
        # <span>/<a> wrapping "Workspace") - not a blanket "text-muted
        # never appears anywhere on the page" check, which would also
        # (correctly) fail once anything else on the page legitimately
        # uses that class (e.g. the footer's maintainer line).
        self.assertNotContains(response, 'text-muted">Workspace')

    def test_feedback_form_renders_exactly_one_pow_captcha_widget(self):
        """
        Regression test, originally written against the old django-
        simple-captcha field (see git history): surveys.forms.FeedbackForm
        used to append a Field('captcha ', ...) (trailing-space typo)
        onto FormHelper(self)'s own auto-built default layout, which
        already includes every form field - including a correctly-named
        'captcha' entry. crispy_forms's FAIL_SILENTLY handling makes an
        unresolvable field name log a warning and render "" rather than
        raise, so test_pages_return_200 above (a plain 200-status check)
        never caught this: the page always returned 200, it just quietly
        never rendered a usable captcha input at all, so no real visitor
        could ever pass this form's captcha check. Naively fixing just
        the typo surfaced a second bug from the same line: the field was
        then genuinely resolved *twice* (once by the implicit default
        layout, once by the explicit append), rendering two captcha
        widgets on the page - caught by actually reloading the page and
        counting the widgets, not assumed. Both fixed together by
        building the layout explicitly instead of appending onto the
        implicit default - still the case now that the captcha itself is
        utils.powcaptcha's proof-of-work field (see CLAUDE.md), so this
        keeps guarding the same class of bug against the new fields.
        """
        response = self.client.get('/about/feedback')
        html = response.content.decode()
        self.assertEqual(html.count('id="id_pow_token"'), 1)
        self.assertEqual(html.count('id="id_pow_nonce"'), 1)
        self.assertIn('data-pow-salt', html)
        self.assertNotIn('Could not resolve form field', html)


class MaintenanceModeTest(TestCase):
    """
    NGPhylogeny_fr.middleware.MaintenanceModeMiddleware: every request
    should get templates/maintenance.html (503) instead of routing
    normally whenever settings.NGPHYLO_MAINTENANCE_MODE is True, and
    normal routing must be completely unaffected when it's False (the
    default).
    """

    @override_settings(NGPHYLO_MAINTENANCE_MODE=True)
    def test_maintenance_mode_on_serves_maintenance_page_for_any_path(self):
        # Including a path that wouldn't otherwise resolve at all - the
        # middleware runs before URL routing, so it overrides even what
        # would normally be a 404, not just real pages.
        for path in ['/', '/about', '/this-path-does-not-exist']:
            response = self.client.get(path)
            self.assertEqual(response.status_code, 503, path)
            self.assertTemplateUsed(response, 'maintenance.html')

    @override_settings(NGPHYLO_MAINTENANCE_MODE=True)
    def test_status_endpoint_stays_up_during_maintenance(self):
        """
        Regression test: manifest.yaml's web Deployment points both its
        readinessProbe and livenessProbe at /status. Before this
        exemption, enabling maintenance mode made those probes see the
        same 503 the middleware sends everywhere else, read that as "the
        container is broken" rather than "intentionally in maintenance",
        and endlessly restart it via failed liveness checks - the
        Service ended up with zero ready endpoints and the site went
        fully down, the opposite of the intended effect. Only caught by
        actually enabling MAINTENANCE=true against a real deployment.
        """
        response = self.client.get('/status')
        self.assertEqual(response.status_code, 200)
        self.assertTemplateNotUsed(response, 'maintenance.html')

    @override_settings(NGPHYLO_MAINTENANCE_MODE=True,
                       NGPHYLO_MAINTENANCE_MESSAGE='Main instance offline.\nBack on January 4, 2027.')
    def test_custom_maintenance_message_is_shown_when_set(self):
        response = self.client.get('/')
        self.assertEqual(response.status_code, 503)
        self.assertContains(
            response, 'Main instance offline.<br>Back on January 4, 2027.',
            status_code=503)
        self.assertNotContains(response, 'back shortly', status_code=503)

    @override_settings(NGPHYLO_MAINTENANCE_MODE=True,
                       NGPHYLO_MAINTENANCE_MESSAGE='')
    def test_default_maintenance_message_shown_when_unset(self):
        response = self.client.get('/')
        self.assertContains(response, 'currently under maintenance', status_code=503)

    @override_settings(NGPHYLO_MAINTENANCE_MODE=True,
                       NGPHYLO_MAINTENANCE_ALTERNATE_URL='https://temp.example.org')
    def test_alternate_url_is_shown_when_set(self):
        response = self.client.get('/')
        self.assertEqual(response.status_code, 503)
        self.assertContains(response, 'href="https://temp.example.org"',
                            status_code=503)

    @override_settings(NGPHYLO_MAINTENANCE_MODE=True,
                       NGPHYLO_MAINTENANCE_ALTERNATE_URL='')
    def test_no_alternate_message_by_default(self):
        response = self.client.get('/')
        self.assertNotContains(response, 'temporary instance',
                               status_code=503)

    @override_settings(NGPHYLO_MAINTENANCE_MODE=False)
    def test_maintenance_mode_off_routes_normally(self):
        response = self.client.get('/')
        self.assertEqual(response.status_code, 200)
        self.assertTemplateUsed(response, 'home.html')


class DisplayViewsAjaxDetectionTest(TestCase):
    """
    Regression test: display_file/display_params/display_msa
    (data/views.py) used to call request.is_ajax(), a method Django
    removed in 3.1 - every real (non-AJAX) page load of a dataset's
    display/params/MSA page crashed with "AttributeError: 'WSGIRequest'
    object has no attribute 'is_ajax'" (reported live against
    /data/display/<id> on the deployed instance; none of these views had
    a test before). Fixed by checking the X-Requested-With header
    directly, which is what is_ajax() itself used to do.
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
        WorkspaceHistory.objects.create(
            history='hist1', name='Test history', email='',
            galaxy_server=self.server, user=user)

    def test_display_file_non_ajax_renders_template_without_crashing(self):
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   return_value={'history_id': 'hist1'}):
            response = self.client.get('/data/display/ff5476bcf6c921fa')
        self.assertEqual(response.status_code, 200)

    def test_display_file_ajax_dispatches_to_display_raw_without_crashing(self):
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   return_value={'history_id': 'hist1'}), \
             patch('data.views.display_raw',
                   return_value=HttpResponse('raw content')) as mock_raw:
            response = self.client.get(
                '/data/display/ff5476bcf6c921fa',
                HTTP_X_REQUESTED_WITH='XMLHttpRequest')
        mock_raw.assert_called_once()
        self.assertEqual(response.status_code, 200)

    def test_display_params_non_ajax_renders_template_without_crashing(self):
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   return_value={'creating_job': 'job1',
                                  'history_id': 'hist1'}):
            response = self.client.get('/data/params/ff5476bcf6c921fa')
        self.assertEqual(response.status_code, 200)

    def test_display_params_ajax_returns_job_json_without_crashing(self):
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   return_value={'creating_job': 'job1',
                                  'history_id': 'hist1'}), \
             patch('bioblend.galaxy.jobs.JobsClient.show_job',
                   return_value={'tool_id': 'mytool'}):
            response = self.client.get(
                '/data/params/ff5476bcf6c921fa',
                HTTP_X_REQUESTED_WITH='XMLHttpRequest')
        self.assertEqual(response.status_code, 200)
        self.assertIn(b'mytool', response.content)

    def test_display_msa_non_ajax_renders_template_without_crashing(self):
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   return_value={'history_id': 'hist1'}):
            response = self.client.get('/data/displaymsa/ff5476bcf6c921fa')
        self.assertEqual(response.status_code, 200)
        self.assertContains(response, 'NGPMSAViewer')
        self.assertContains(response, 'msa_viewer.js')


class RemoveFileFromSessionTest(TestCase):
    """
    Real production 500, KeyError: 'files': with no files in the session,
    this set a plain attribute (request.session.files) instead of the
    session key, then read the key anyway.
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        user = User.objects.create_user('admin')
        GalaxyUser.objects.create(
            user=user, galaxy_server=server,
            api_key='fakekey', anonymous=True)
        WorkspaceHistory.objects.create(
            history='h1', name='Test history', email='',
            galaxy_server=server, user=user)
        self.url = reverse('remove_file_from_session',
                           kwargs={'file_id': 'f1'})

    def _remove(self):
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   return_value={'history_id': 'h1'}):
            return self.client.post(self.url)

    def test_get_returns_405(self):
        response = self.client.get(self.url)
        self.assertEqual(response.status_code, 405)

    def test_session_without_files_redirects_instead_of_crashing(self):
        response = self._remove()
        self.assertRedirects(
            response, reverse('history_detail', kwargs={'history_id': 'h1'}),
            fetch_redirect_response=False)

    def test_removes_only_the_requested_file_and_persists_it(self):
        session = self.client.session
        session['files'] = {'f1': {'id': 'f1'}, 'f2': {'id': 'f2'}}
        session.save()

        self._remove()

        self.assertEqual(
            self.client.session['files'], {'f2': {'id': 'f2'}})


class DownloadFileContentTest(TestCase):
    """
    Regression test: download_file (data/views.py) used to wrap the
    downloaded dataset bytes in a StreamingHttpResponse directly.
    Iterating a bytes object in Python 3 yields one int per byte (unlike
    Python 2, where iterating a str/bytes yielded one character at a
    time) - StreamingHttpResponse then writes out each int as its own
    chunk, so real content came out completely garbled: b'Hello World'
    was served as b'721011081081113287111114108100' (each byte's decimal
    value concatenated) instead of the actual bytes. Reported live via
    /data/display/<id> showing "hex/binary"-looking garbage instead of
    the real dataset content; not covered by any existing test (the
    AJAX-detection tests above mock display_raw/download_file itself, so
    they never exercised this).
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
        WorkspaceHistory.objects.create(
            history='hist1', name='Test history', email='',
            galaxy_server=self.server, user=user)

    def test_downloaded_content_is_served_intact_not_garbled(self):
        original = b'Hello World\nThis is a real dataset.\n'
        fake_response = Mock()
        fake_response.read.return_value = original
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   return_value={'download_url': '/api/datasets/x/display',
                                  'name': 'result', 'file_ext': 'txt',
                                  'history_id': 'hist1'}), \
             patch('data.views.urlopen', return_value=fake_response):
            response = self.client.get(
                '/data/display/ff5476bcf6c921fa',
                HTTP_X_REQUESTED_WITH='XMLHttpRequest')
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.content, original)

    def test_purged_dataset_download_url_404_does_not_crash_the_view(self):
        """
        Regression test: hit live in production - show_dataset() can
        still succeed and hand back a download_url for a dataset whose
        actual file content has already been purged from Galaxy
        (workspace.tasks.deleteoldgalaxyhistory()'s
        delete_history(..., purge=True), see CLAUDE.md) - this endpoint
        has no ownership check, so an old dataset id stays directly
        reachable. urlopen(req) then raised an uncaught
        urllib.error.HTTPError: HTTP Error 404: Not Found, 500ing the
        page instead of degrading gracefully.
        """
        from urllib.error import HTTPError
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   return_value={'download_url': '/api/datasets/x/display',
                                  'name': 'result', 'file_ext': 'txt',
                                  'history_id': 'hist1'}), \
             patch('data.views.urlopen',
                   side_effect=HTTPError(
                       'http://fake-galaxy.example.org/api/datasets/x/display',
                       404, 'Not Found', None, None)):
            response = self.client.get('/data/download/ff5476bcf6c921fa')
        self.assertEqual(response.status_code, 200)


class TreeVisualizationTest(TestCase):
    """
    Regression test: tree_visualization (data/views.py) used to pass the
    downloaded newick bytes straight into the template context.
    treeviz/tree.html embeds it in a JS string literal via
    {{ newick_tree|escapejs }} - Django's template rendering calls str()
    on a non-string context value, which for bytes produces the Python
    repr (e.g. "b'(A:0.1,B:0.2);\\n'", literal b-quote-backslash-n and
    all) instead of the actual tree text, so every tree visualization
    page loaded with garbage instead of a real Newick string. Same root
    cause class as DownloadFileContentTest above, different code path
    (template context, not a raw HttpResponse) - not covered by any
    existing test.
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
        WorkspaceHistory.objects.create(
            history='hist1', name='Test history', email='',
            galaxy_server=self.server, user=user)

    def test_newick_tree_is_rendered_as_real_text_not_a_bytes_repr(self):
        newick = b'(A:0.1,(B:0.2,C:0.3):0.15);'
        fake_response = Mock()
        fake_response.read.return_value = newick
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   return_value={'download_url': '/api/datasets/x/display',
                                  'history_id': 'hist1'}), \
             patch('data.views.urlopen', return_value=fake_response):
            response = self.client.get('/data/displaytree/ff5476bcf6c921fa')

        self.assertEqual(response.status_code, 200)
        content = response.content.decode()
        # escapejs legitimately turns the trailing ";" into a unicode
        # escape for JS-string safety - check the actual tree structure
        # survived intact rather than the exact (escaping-dependent)
        # punctuation.
        self.assertIn('(A:0.1,(B:0.2,C:0.3):0.15)', content)
        self.assertNotIn("b'(A:0.1", content)


class SequenceFetchTest(TestCase):
    """
    Tests for data/seqfetch.py and the JSON fetcher endpoints
    (/data/fetch/accession, /data/fetch/orthodb/search, /data/fetch/orthodb/fasta).
    """

    def setUp(self):
        from django.core.cache import cache
        cache.clear()

    def test_fetch_accessions_routes_uniprot_and_ncbi_and_reports_invalid(self):
        from data.seqfetch import fetch_accessions

        def fake_get(url, params=None, timeout=12):
            resp = Mock()
            if 'rest.uniprot.org/uniprotkb/P69905.fasta' in url:
                resp.status_code = 200
                resp.text = '>sp|P69905|HBA_HUMAN Hemoglobin\nMVLSPADKTNVK\n'
            elif 'eutils.ncbi.nlm.nih.gov' in url and params.get('id') == 'NM_000518.5' and params.get('db') == 'nuccore':
                resp.status_code = 200
                resp.text = '>NM_000518.5 Homo sapiens HBB\nACATTTGCTTCTGACACAAC\n'
            else:
                resp.status_code = 404
                resp.text = ''
            return resp

        with patch('data.seqfetch._http_get', side_effect=fake_get):
            res = fetch_accessions('P69905, NM_000518.5\nINVALID!! MISSING999')

        self.assertEqual(res['fetched'], ['P69905', 'NM_000518.5'])
        self.assertEqual(res['not_found'], ['INVALID!!', 'MISSING999'])
        self.assertIn('>sp|P69905|HBA_HUMAN', res['fasta'])
        self.assertIn('>NM_000518.5', res['fasta'])

    def test_search_orthodb_groups_resolves_taxonomy_and_returns_groups(self):
        from data.seqfetch import search_orthodb_groups

        def fake_get(url, params=None, timeout=12):
            resp = Mock(status_code=200)
            if 'orthodb.org/current/taxonomy' in url:
                resp.json.return_value = {'data': [{'id': '9443', 'name': 'Primates'}]}
            elif 'orthodb.org/current/search' in url:
                self.assertEqual(params.get('level'), '9443')
                resp.json.return_value = {
                    'bigdata': [
                        {
                            'id': '1234at9443',
                            'name': 'TP53 tumor protein',
                            'level_name': 'Primates',
                            'phyletic_profile': {'species_count': 24, 'gene_count': 26},
                        }
                    ]
                }
            else:
                resp.status_code = 404
                resp.json.return_value = {}
            return resp

        with patch('data.seqfetch._http_get', side_effect=fake_get):
            res = search_orthodb_groups('TP53', level='Primates')

        self.assertEqual(res['error'], '')
        self.assertEqual(res['resolved_level'], 'Primates')
        self.assertEqual(len(res['groups']), 1)
        self.assertEqual(res['groups'][0]['id'], '1234at9443')
        self.assertEqual(res['groups'][0]['species_count'], 24)

    def test_parse_orthodb_fasta_deduplicates_species_and_sanitizes_headers(self):
        from data.seqfetch import parse_orthodb_fasta

        raw = (
            '>9606_0:00123 {"organism_name":"Homo sapiens (human)","organism_taxid":9606}\n'
            'MVLSPADKTN\n'
            '>9606_0:00124 {"organism_name":"Homo sapiens (human)","organism_taxid":9606}\n'
            'MVLSPADKTA\n'
            '>9598_0:00010 {"organism_name":"Pan troglodytes","organism_taxid":9598}\n'
            'MVLSPADKTN\n'
        )
        res = parse_orthodb_fasta(raw, one_per_species=True, max_seqs=10)
        self.assertEqual(res['count'], 2)
        self.assertEqual(res['total_in_group'], 3)
        self.assertIn('>Homo_sapiens_human_9606_0_00123\n', res['fasta'])
        self.assertIn('>Pan_troglodytes_9598_0_00010\n', res['fasta'])
        self.assertNotIn('9606_0_00124', res['fasta'])

        res_all = parse_orthodb_fasta(raw, one_per_species=False, max_seqs=10)
        self.assertEqual(res_all['count'], 3)

    def test_fetch_endpoints_return_expected_json(self):
        with patch('data.seqfetch.fetch_accessions',
                   return_value={'fasta': '>P69905\nMVLS\n', 'fetched': ['P69905'],
                                 'not_found': [], 'truncated': False}):
            resp = self.client.get(reverse('fetch_accession'), {'q': 'P69905'})
        self.assertEqual(resp.status_code, 200)
        self.assertEqual(resp.json()['fetched'], ['P69905'])

        empty = self.client.get(reverse('fetch_accession'))
        self.assertEqual(empty.status_code, 400)

        with patch('data.seqfetch.search_orthodb_groups',
                   return_value={'groups': [{'id': '10at9443', 'name': 'HBA1'}],
                                 'resolved_level': 'Primates', 'error': ''}):
            sresp = self.client.get(reverse('orthodb_search'), {'q': 'HBA1', 'level': 'Primates'})
        self.assertEqual(sresp.status_code, 200)
        self.assertEqual(sresp.json()['groups'][0]['id'], '10at9443')

        with patch('data.seqfetch.fetch_orthodb_fasta',
                   return_value={'fasta': '>Homo_sapiens_1\nMVLS\n', 'count': 1,
                                 'total_in_group': 1, 'truncated': False, 'error': ''}):
            fresp = self.client.get(reverse('orthodb_fasta'),
                                    {'group': '10at9443', 'one_per_species': '1', 'max_seqs': '30'})
        self.assertEqual(fresp.status_code, 200)
        self.assertEqual(fresp.json()['count'], 1)


class DisplayTreeMsaViewTest(TestCase):
    """
    Tests for the linked Tree + Alignment viewer (/data/displaytreemsa/<tree>/<msa>).
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        user = User.objects.create_user('treemsa-admin')
        GalaxyUser.objects.create(
            user=user, galaxy_server=self.server, api_key='fakekey',
            anonymous=True)
        WorkspaceHistory.objects.create(
            history='hist1', name='Test history', email='',
            galaxy_server=self.server, user=user)

    def test_display_tree_msa_renders_linked_viewer(self):
        fake_response = Mock()
        fake_response.read.return_value = b'(A:0.1,(B:0.2,C:0.3)95:0.15);'

        def fake_show_dataset(dataset_id):
            if dataset_id == 'tree1':
                return {'download_url': '/api/datasets/tree1/display',
                        'history_id': 'hist1', 'name': 'PhyML Tree'}
            return {'download_url': '/api/datasets/msa1/display',
                    'history_id': 'hist1', 'name': 'MAFFT Alignment'}

        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   side_effect=fake_show_dataset), \
             patch('data.views.urlopen', return_value=fake_response):
            response = self.client.get(
                reverse('display_tree_msa', kwargs={'tree_id': 'tree1', 'msa_id': 'msa1'}))

        self.assertEqual(response.status_code, 200)
        html = response.content.decode()
        self.assertIn('Linked Tree &amp; Alignment Viewer', html)
        self.assertIn('NGPTreeViewer', html)
        self.assertIn('NGPMSAViewer', html)
        self.assertIn('/data/displayraw/msa1', html)
        self.assertIn('PhyML Tree', html)
        self.assertIn('MAFFT Alignment', html)
        self.assertNotIn('Loading ...', html)


class FaviconTest(TestCase):
    def test_home_page_includes_favicon_links(self):
        response = self.client.get(reverse('home'))
        self.assertEqual(response.status_code, 200)
        html = response.content.decode()
        self.assertIn('images/favicon.svg', html)
        self.assertIn('images/favicon.ico', html)
        self.assertIn('images/apple-touch-icon.png', html)

    def test_root_favicon_ico_redirects_to_static_asset(self):
        response = self.client.get('/favicon.ico')
        self.assertEqual(response.status_code, 302)
        self.assertTrue(response['Location'].endswith('images/favicon.ico'))


class AdminAccessMiddlewareTest(TestCase):
    """
    NGPHYLO_ADMIN_ENABLED (off by default) hides Django's /admin/ site
    behind a 404 and removes the navbar wrench link, while letting an
    operator turn it back on via env var (ADMIN_ENABLED in GitLab CI/CD).
    """

    def test_admin_returns_404_by_default_even_for_superuser(self):
        User.objects.create_superuser('su', 'su@example.org', 'pw123456789')
        self.client.login(username='su', password='pw123456789')
        for path in ('/admin', '/admin/', '/admin/login/'):
            response = self.client.get(path)
            self.assertEqual(response.status_code, 404, path)

    @override_settings(DEBUG=False, ALLOWED_HOSTS=['testserver'])
    def test_admin_404_renders_custom_404_template_in_prod_mode(self):
        response = self.client.get('/admin/')
        self.assertEqual(response.status_code, 404)
        self.assertTemplateUsed(response, '404.html')

    def test_navbar_hides_admin_link_when_disabled(self):
        User.objects.create_superuser('su', 'su@example.org', 'pw123456789')
        self.client.login(username='su', password='pw123456789')
        response = self.client.get(reverse('home'))
        self.assertEqual(response.status_code, 200)
        self.assertNotContains(response, 'href="/admin/"')

    @override_settings(NGPHYLO_ADMIN_ENABLED=True)
    def test_admin_is_reachable_and_linked_when_enabled(self):
        login_resp = self.client.get('/admin/login/')
        self.assertEqual(login_resp.status_code, 200)

        User.objects.create_superuser('su', 'su@example.org', 'pw123456789')
        self.client.login(username='su', password='pw123456789')
        self.assertEqual(self.client.get('/admin/').status_code, 200)
        home = self.client.get(reverse('home'))
        self.assertContains(home, 'href="/admin/"')


class SequenceFetcherRateLimitTest(TestCase):
    def setUp(self):
        from django.core.cache import cache
        cache.clear()

    @override_settings(NGPHYLO_FETCHER_RATE_LIMIT_PER_MIN=2)
    def test_fetcher_returns_429_after_limit(self):
        with patch('data.seqfetch.fetch_accessions',
                   return_value={'fasta': '>P69905\nMVLS\n', 'fetched': ['P69905'],
                                 'not_found': [], 'truncated': False}):
            r1 = self.client.get(reverse('fetch_accession'), {'q': 'P69905'})
            r2 = self.client.get(reverse('fetch_accession'), {'q': 'P69905'})
            r3 = self.client.get(reverse('fetch_accession'), {'q': 'P69905'})
        self.assertEqual(r1.status_code, 200)
        self.assertEqual(r2.status_code, 200)
        self.assertEqual(r3.status_code, 429)
        self.assertIn('Retry-After', r3)


class DataViewsXSSHardeningTest(TestCase):
    """
    Security regression tests for F-01:
    - display_raw must serve text/plain + nosniff + sandbox CSP (never text/html)
    - download_file must serve application/octet-stream with a sanitized quoted filename
    - display.html and display_params.html must use safe DOM .text() insertion
    - display_params AJAX must allowlist only safe job metadata fields
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        user = User.objects.create_user('xss-admin')
        GalaxyUser.objects.create(
            user=user, galaxy_server=self.server, api_key='fakekey',
            anonymous=True)
        WorkspaceHistory.objects.create(
            history='hist-xss', name='XSS test', email='',
            galaxy_server=self.server, user=user)

    def test_display_raw_returns_sandboxed_plain_text_not_html(self):
        payload = b'>seq1 <script>alert(1)</script>\nACGT\n'
        fake_resp = Mock()
        fake_resp.read.return_value = payload
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   return_value={'download_url': '/api/datasets/x/display',
                                 'name': 'evil', 'file_ext': 'fasta',
                                 'history_id': 'hist-xss'}), \
             patch('data.views.urlopen', return_value=fake_resp):
            resp = self.client.get(reverse('display_raw', kwargs={'file_id': 'ds-xss'}))

        self.assertEqual(resp.status_code, 200)
        self.assertEqual(resp['Content-Type'], 'text/plain; charset=utf-8')
        self.assertEqual(resp['X-Content-Type-Options'], 'nosniff')
        self.assertEqual(resp['Content-Security-Policy'], "default-src 'none'; sandbox")
        self.assertNotIn('Content-Disposition', resp)
        self.assertEqual(resp.content, payload)

    def test_download_file_returns_octet_stream_with_sanitized_quoted_filename(self):
        fake_resp = Mock()
        fake_resp.read.return_value = b'>s1\nACGT\n'
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   return_value={'download_url': '/api/datasets/x/display',
                                 'name': 'evil"; filename="x.html',
                                 'file_ext': 'fasta',
                                 'history_id': 'hist-xss'}), \
             patch('data.views.urlopen', return_value=fake_resp):
            resp = self.client.get(reverse('download_file', kwargs={'file_id': 'ds-xss'}))

        self.assertEqual(resp.status_code, 200)
        self.assertEqual(resp['Content-Type'], 'application/octet-stream')
        self.assertEqual(resp['X-Content-Type-Options'], 'nosniff')
        cd = resp['Content-Disposition']
        self.assertTrue(cd.startswith('attachment; filename="'))
        self.assertTrue(cd.endswith('"'))
        inner = cd[len('attachment; filename="'):-1]
        self.assertNotIn('"', inner)
        self.assertNotIn(';', inner)
        self.assertTrue(inner.endswith('.fasta'))

    def test_display_template_uses_safe_text_insertion(self):
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   return_value={'history_id': 'hist-xss'}):
            resp = self.client.get(reverse('display_file', kwargs={'file_id': 'ds-xss'}))
        self.assertEqual(resp.status_code, 200)
        html = resp.content.decode()
        self.assertIn('.text(data)', html)
        self.assertNotIn('"<pre>"+data+"</pre>"', html)

    def test_display_params_template_uses_safe_text_insertion(self):
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   return_value={'history_id': 'hist-xss', 'creating_job': 'job1'}):
            resp = self.client.get(reverse('display_params', kwargs={'file_id': 'ds-xss'}))
        self.assertEqual(resp.status_code, 200)
        html = resp.content.decode()
        self.assertNotIn('"+par[p]+"', html)
        self.assertNotIn('"+ par[p]+"', html)
        self.assertNotIn('"+cli+"', html)
        self.assertIn('.text(valText)', html)

    def test_display_params_ajax_allowlists_safe_job_fields(self):
        raw_job = {
            'tool_id': 'mafft',
            'params': {
                '__workflow_invocation_uuid__': 'inv-123',
                '__job_resource': 'internal',
                'chromInfo': '/galaxy/chrom',
                'dbkey': '?',
                'gap_penalty': '1.53',
            },
            'command_line': 'mafft --auto input.fa > out.fa',
            'user_email': 'admin@pasteur.fr',
            'external_id': 'slurm-99999',
            'working_directory': '/srv/galaxy/jobs/001',
        }
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   return_value={'history_id': 'hist-xss', 'creating_job': 'job1'}), \
             patch('bioblend.galaxy.jobs.JobsClient.show_job', return_value=raw_job):
            resp = self.client.get(
                reverse('display_params', kwargs={'file_id': 'ds-xss'}),
                HTTP_X_REQUESTED_WITH='XMLHttpRequest',
            )
        self.assertEqual(resp.status_code, 200)
        payload = resp.json()
        self.assertEqual(payload['tool_id'], 'mafft')
        self.assertEqual(payload['params'], {'gap_penalty': '1.53'})
        self.assertEqual(payload['command_line'], 'mafft --auto input.fa > out.fa')
        self.assertNotIn('user_email', payload)
        self.assertNotIn('external_id', payload)
        self.assertNotIn('working_directory', payload)


class ManagedGalaxyDatasetScopeTest(TestCase):
    """
    Security regression tests for F-02:
    Every /data/* endpoint that proxies Galaxy datasets or job info must
    reject datasets not belonging to a non-deleted NGPhylogeny
    WorkspaceHistory on the active Galaxy server with 404.
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.other_server = Server.objects.create(
                url='http://other-galaxy.example.org', current=False)
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        user = User.objects.create_user('scope-admin')
        GalaxyUser.objects.create(
            user=user, galaxy_server=self.server, api_key='fakekey',
            anonymous=True)
        WorkspaceHistory.objects.create(
            history='managed-hist', name='Managed', email='',
            galaxy_server=self.server, user=user, deleted=False)
        WorkspaceHistory.objects.create(
            history='deleted-hist', name='Deleted', email='',
            galaxy_server=self.server, user=user, deleted=True)
        WorkspaceHistory.objects.create(
            history='other-server-hist', name='Other', email='',
            galaxy_server=self.other_server, user=user, deleted=False)

    def test_unmanaged_dataset_returns_404_across_all_data_endpoints(self):
        foreign_ds = {
            'history_id': 'foreign-private-history',
            'download_url': '/api/datasets/secret/display',
            'creating_job': 'secret-job',
            'name': 'private.fasta',
            'file_ext': 'fasta',
        }
        endpoints = [
            (reverse('download_file', kwargs={'file_id': 'secret1'}), {}),
            (reverse('display_raw', kwargs={'file_id': 'secret1'}), {}),
            (reverse('display_file', kwargs={'file_id': 'secret1'}), {}),
            (reverse('display_file', kwargs={'file_id': 'secret1'}), {'HTTP_X_REQUESTED_WITH': 'XMLHttpRequest'}),
            (reverse('display_params', kwargs={'file_id': 'secret1'}), {}),
            (reverse('display_params', kwargs={'file_id': 'secret1'}), {'HTTP_X_REQUESTED_WITH': 'XMLHttpRequest'}),
            (reverse('display_msa', kwargs={'file_id': 'secret1'}), {}),
            (reverse('display_msa', kwargs={'file_id': 'secret1'}), {'HTTP_X_REQUESTED_WITH': 'XMLHttpRequest'}),
            (reverse('display_tree', kwargs={'file_id': 'secret1'}), {}),
            (reverse('display_tree_msa', kwargs={'tree_id': 'secret1', 'msa_id': 'secret2'}), {}),
        ]
        post_endpoints = [
            reverse('export_to_itol', kwargs={'file_id': 'secret1'}),
            reverse('add_file_to_session', kwargs={'file_id': 'secret1'}),
            reverse('remove_file_from_session', kwargs={'file_id': 'secret1'}),
        ]
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   return_value=foreign_ds), \
             patch('data.views.urlopen') as mock_urlopen, \
             patch('bioblend.galaxy.jobs.JobsClient.show_job') as mock_job, \
             patch('data.views.requests.post') as mock_post:
            for url, headers in endpoints:
                resp = self.client.get(url, **headers)
                self.assertEqual(resp.status_code, 404, f"GET {url} with {headers}")
            for url in post_endpoints:
                resp = self.client.post(url)
                self.assertEqual(resp.status_code, 404, f"POST {url}")
            mock_urlopen.assert_not_called()
            mock_job.assert_not_called()
            mock_post.assert_not_called()

    def test_deleted_and_other_server_histories_return_404(self):
        for hist_id in ('deleted-hist', 'other-server-hist'):
            ds = {
                'history_id': hist_id,
                'download_url': '/api/datasets/x/display',
                'name': 'file', 'file_ext': 'txt',
            }
            with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                       return_value=ds), \
                 patch('data.views.urlopen') as mock_urlopen:
                resp = self.client.get(reverse('display_raw', kwargs={'file_id': 'x'}))
                self.assertEqual(resp.status_code, 404, hist_id)
                mock_urlopen.assert_not_called()

    def test_display_tree_msa_rejects_when_msa_is_unmanaged(self):
        def fake_show(dataset_id):
            if dataset_id == 'tree1':
                return {'history_id': 'managed-hist', 'download_url': '/api/datasets/tree1/display'}
            return {'history_id': 'foreign-private-history', 'download_url': '/api/datasets/msa1/display'}

        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset',
                   side_effect=fake_show), \
             patch('data.views.urlopen') as mock_urlopen:
            resp = self.client.get(
                reverse('display_tree_msa', kwargs={'tree_id': 'tree1', 'msa_id': 'msa1'}))
        self.assertEqual(resp.status_code, 404)
        mock_urlopen.assert_not_called()


class DataSecurityHardeningTest(TestCase):
    """
    Security regression tests for F-08, F-09, F-12:
    - State-changing endpoints (export_to_itol, add_file_to_session,
      remove_file_from_session) reject GET with 405
    - export_to_itol refuses redirecting to untrusted hosts
    - markdown template filter escapes raw HTML
    - seqfetch._http_get aborts responses exceeding MAX_RESPONSE_BYTES
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        user = User.objects.create_user('sec-data-admin')
        GalaxyUser.objects.create(
            user=user, galaxy_server=self.server, api_key='fakekey',
            anonymous=True)
        WorkspaceHistory.objects.create(
            history='sec-hist', name='Sec', email='',
            galaxy_server=self.server, user=user, deleted=False)

    def test_state_changing_data_endpoints_require_post(self):
        for name in ('export_to_itol', 'add_file_to_session', 'remove_file_from_session'):
            resp = self.client.get(reverse(name, kwargs={'file_id': 'f1'}))
            self.assertEqual(resp.status_code, 405, name)

    def test_export_to_itol_validates_redirect_host(self):
        ds = {'history_id': 'sec-hist', 'download_url': '/api/datasets/t/display'}
        fake_dl = Mock()
        fake_dl.read.return_value = b'(A:0.1,B:0.2);'

        evil_resp = Mock(status_code=200, url='https://evil.example.com/phish')
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset', return_value=ds), \
             patch('data.views.urlopen', return_value=fake_dl), \
             patch('data.views.requests.post', return_value=evil_resp):
            resp = self.client.post(reverse('export_to_itol', kwargs={'file_id': 't1'}))
        self.assertEqual(resp.status_code, 502)

        ok_resp = Mock(status_code=200, url='https://itol.embl.de/tree/12345')
        with patch('bioblend.galaxy.datasets.DatasetClient.show_dataset', return_value=ds), \
             patch('data.views.urlopen', return_value=fake_dl), \
             patch('data.views.requests.post', return_value=ok_resp):
            resp = self.client.post(reverse('export_to_itol', kwargs={'file_id': 't1'}))
        self.assertEqual(resp.status_code, 302)
        self.assertEqual(resp['Location'], 'https://itol.embl.de/tree/12345')

    def test_markdown_filter_escapes_raw_html(self):
        from data.templatetags.markdown_extras import markdown_filter
        rendered = markdown_filter('Hello <script>alert(1)</script> **world**')
        self.assertNotIn('<script>', rendered)
        self.assertIn('&lt;script&gt;', rendered)
        self.assertIn('<strong>world</strong>', rendered)

    def test_seqfetch_http_get_enforces_max_response_bytes(self):
        import requests as req_lib
        from data import seqfetch

        fake_resp = Mock()
        fake_resp.iter_content.return_value = [b'A' * 1024, b'B' * 1024]
        with patch('data.seqfetch.MAX_RESPONSE_BYTES', 1500), \
             patch('data.seqfetch.requests.get', return_value=fake_resp):
            with self.assertRaises(req_lib.RequestException):
                seqfetch._http_get('https://rest.uniprot.org/uniprotkb/P69905.fasta')
        fake_resp.close.assert_called_once()

    def test_open_galaxy_download_url_rejects_cross_origin_urls(self):
        from urllib.error import URLError
        from data.views import _open_galaxy_download_url

        gi = Mock(base_url='http://fake-galaxy.example.org', key='secret-key')
        with patch('data.views.urlopen') as mock_urlopen:
            for bad_url in ('https://evil.example/steal', '//evil.example/steal', 'file:///etc/passwd'):
                with self.assertRaises(URLError):
                    _open_galaxy_download_url(gi, bad_url)
            mock_urlopen.assert_not_called()

    def test_display_raw_returns_413_when_dataset_exceeds_limit(self):
        ds = {'history_id': 'sec-hist', 'download_url': '/api/datasets/big/display'}
        fake_dl = Mock()
        fake_dl.read.return_value = b'A' * 11
        with patch('data.views.MAX_DATASET_DISPLAY_BYTES', 10), \
             patch('bioblend.galaxy.datasets.DatasetClient.show_dataset', return_value=ds), \
             patch('data.views.urlopen', return_value=fake_dl):
            resp = self.client.get(reverse('display_raw', kwargs={'file_id': 'big1'}))
        self.assertEqual(resp.status_code, 413)

    def test_measure_managed_galaxy_dataset_fails_closed_on_download_error(self):
        from urllib.error import URLError
        from data.views import measure_managed_galaxy_dataset

        gi = Mock(base_url='http://fake-galaxy.example.org', key='secret-key')
        gi.datasets.show_dataset.return_value = {
            'history_id': 'sec-hist',
            'download_url': '/api/datasets/d1/display',
        }
        with patch('data.views._open_galaxy_download_url', side_effect=URLError('down')):
            with self.assertRaises(ValueError):
                measure_managed_galaxy_dataset(gi, self.server, 'd1')





