from unittest.mock import Mock, patch

from django.contrib.auth.models import User
from django.core.management import call_command
from django.test import TestCase
from django.urls import reverse

from galaxy.models import GalaxyUser, Server
from tools.forms import ToolForm
from tools.models import Citation, Tool, ToolFlag


class ToolFormNumericBoundsTest(TestCase):
    """
    Prod: windowsSize=-13 only got refused by Galaxy, with a 400 once the run
    was submitted, which surfaced as a 500. Parameters as Galaxy describes
    them, from show_tool(io_details=True).
    """
    PARAMS = [
        {'name': 'windowsSize', 'type': 'integer', 'min': 1, 'max': None,
         'value': '3', 'label': 'Window'},
        {'name': 'iterations', 'type': 'integer', 'min': 0, 'max': 1000,
         'value': '0', 'label': 'Iterations'},
        {'name': 'cutoff', 'type': 'float', 'min': 0.0, 'max': 1.0,
         'value': '0.8', 'label': 'Cutoff'},
        {'name': 'ep', 'type': 'float', 'min': None, 'max': None,
         'value': '0.123', 'label': 'Offset'},
    ]

    def _form(self, **values):
        fields = {'windowsSize': '1', 'iterations': '2', 'cutoff': '3',
                  'ep': '4'}
        data = {fields[name]: value for name, value in values.items()}
        return ToolForm(tool_params=self.PARAMS, data=data,
                        fields_ids_mapping={}, n=0)

    def test_values_outside_the_bounds_are_field_errors(self):
        for name, value in (('windowsSize', '-13'), ('iterations', '1001'),
                            ('cutoff', '1.5'), ('cutoff', '-0.1')):
            form = self._form(**{name: value})
            self.assertFalse(form.is_valid(), (name, value))

    def test_the_bounds_themselves_are_accepted(self):
        form = self._form(windowsSize='1', iterations='1000', cutoff='1')
        self.assertTrue(form.is_valid(), form.errors)

    def test_float_without_bounds_only_has_to_be_a_number(self):
        self.assertTrue(self._form(ep='-99.5').is_valid())
        for value in ('abc', '0,5', 'nan', 'inf'):
            self.assertFalse(self._form(ep=value).is_valid(), value)

    def test_float_reaches_galaxy_as_typed(self):
        form = self._form(cutoff='0.50')
        self.assertTrue(form.is_valid(), form.errors)
        self.assertEqual(form.cleaned_data['3'], '0.50')

    def test_empty_values_stay_allowed(self):
        self.assertTrue(self._form().is_valid())

    def test_integer_bounds_reach_the_browser(self):
        html = str(self._form()['2'])
        self.assertIn('min="0"', html)
        self.assertIn('max="1000"', html)


class ToolCanRunOnDataTest(TestCase):
    """
    Pure boundary-logic tests for Tool.can_run_on_data(), built on an
    unsaved Tool instance so no DB write / Galaxy API call is triggered
    (Tool.save() fetches tool JSON from a live Galaxy server).
    """

    def make_tool(self, **limits):
        return Tool(**limits)

    def test_no_limits_always_allowed(self):
        tool = self.make_tool()
        self.assertTrue(tool.can_run_on_data(nseq=100000, length=100000, nboot=1000, seqaa=False))

    def test_max_nbseq_enforced(self):
        tool = self.make_tool(max_nbseq=10)
        self.assertTrue(tool.can_run_on_data(nseq=10, length=1, nboot=0, seqaa=False))
        self.assertFalse(tool.can_run_on_data(nseq=11, length=1, nboot=0, seqaa=False))

    def test_max_nbseq_scaled_for_amino_acids(self):
        tool = self.make_tool(max_nbseq=10, aa_scale_factor=2)
        self.assertTrue(tool.can_run_on_data(nseq=5, length=1, nboot=0, seqaa=True))
        self.assertFalse(tool.can_run_on_data(nseq=6, length=1, nboot=0, seqaa=True))

    def test_max_boot_enforced(self):
        tool = self.make_tool(max_boot=100)
        self.assertTrue(tool.can_run_on_data(nseq=1, length=1, nboot=100, seqaa=False))
        self.assertFalse(tool.can_run_on_data(nseq=1, length=1, nboot=101, seqaa=False))

    def test_max_length_x_nbseq_enforced(self):
        tool = self.make_tool(max_length_x_nbseq=100)
        self.assertTrue(tool.can_run_on_data(nseq=10, length=10, nboot=0, seqaa=False))
        self.assertFalse(tool.can_run_on_data(nseq=10, length=11, nboot=0, seqaa=False))

    def test_max_length_x_nbseq_scaled_for_amino_acids(self):
        tool = self.make_tool(max_length_x_nbseq=100, aa_scale_factor=2)
        self.assertTrue(tool.can_run_on_data(nseq=10, length=5, nboot=0, seqaa=True))
        self.assertFalse(tool.can_run_on_data(nseq=10, length=6, nboot=0, seqaa=True))

    def test_boot_count_is_not_bounded_by_sequence_size_limits(self):
        """
        Regression guard for the simplified 3-field model: nboot is no
        longer combined with nseq/length in any check (the old
        max_nbseqsquaredxboot/max_lengthxnbseqsquaredxboot fields are
        gone) - a huge bootstrap replicate count on otherwise-small data
        is only ever rejected by max_boot itself, never by the size
        limits.
        """
        tool = self.make_tool(max_nbseq=10, max_length_x_nbseq=100)
        self.assertTrue(tool.can_run_on_data(nseq=5, length=5, nboot=1000000, seqaa=False))

    def test_string_representation(self):
        tool = self.make_tool(name="PhyML", version="3.1")
        self.assertEqual(str(tool), "PhyML - 3.1")


class ToolRejectionReasonTest(TestCase):
    """
    Tool.rejection_reason() is what can_run_on_data() is now built on
    top of (see tools/models.py's own docstring) - it names which
    specific limit was exceeded, with concrete numbers, instead of just
    returning a bare bool. This is what the 3 submission views (tools/
    views.py, workflows/views/generic.py, workflows/views/wkadvanced.py)
    now fold into their rejection messages, so the user sees exactly
    what criterion was over the limit instead of a generic "too large".
    """

    def make_tool(self, **limits):
        return Tool(**limits)

    def test_none_when_allowed(self):
        tool = self.make_tool(max_nbseq=10, max_boot=100, max_length_x_nbseq=100)
        self.assertIsNone(
            tool.rejection_reason(nseq=10, length=5, nboot=100, seqaa=False))

    def test_names_max_nbseq_with_actual_and_allowed_counts(self):
        tool = self.make_tool(max_nbseq=10)
        reason = tool.rejection_reason(nseq=11, length=1, nboot=0, seqaa=False)
        self.assertIn("too many sequences", reason)
        self.assertIn("11 given", reason)
        self.assertIn("10 allowed", reason)

    def test_names_max_nbseq_scaled_for_amino_acids(self):
        tool = self.make_tool(max_nbseq=10, aa_scale_factor=2)
        reason = tool.rejection_reason(nseq=6, length=1, nboot=0, seqaa=True)
        self.assertIn("too many sequences", reason)
        self.assertIn("6 given", reason)
        self.assertIn("5 allowed", reason)
        self.assertIn("protein", reason)

    def test_names_max_boot(self):
        tool = self.make_tool(max_boot=100)
        reason = tool.rejection_reason(nseq=1, length=1, nboot=101, seqaa=False)
        self.assertIn("too many bootstrap replicates", reason)
        self.assertIn("101 given", reason)
        self.assertIn("100 allowed", reason)

    def test_names_max_length_x_nbseq(self):
        tool = self.make_tool(max_length_x_nbseq=100)
        reason = tool.rejection_reason(nseq=10, length=11, nboot=0, seqaa=False)
        self.assertIn("sequence length x number of sequences too large", reason)
        self.assertIn("110 given", reason)
        self.assertIn("100 allowed", reason)

    def test_only_the_first_exceeded_limit_is_reported(self):
        """
        can_run_on_data()'s own field order (max_nbseq, then max_boot,
        then max_length_x_nbseq) is preserved - a request that violates
        more than one limit at once only gets told about the first one,
        same short-circuiting order as before this change.
        """
        tool = self.make_tool(max_nbseq=1, max_boot=1)
        reason = tool.rejection_reason(nseq=10, length=1, nboot=10, seqaa=False)
        self.assertIn("too many sequences", reason)
        self.assertNotIn("bootstrap", reason)

    def test_can_run_on_data_stays_a_plain_bool(self):
        tool = self.make_tool(max_nbseq=10)
        self.assertIs(tool.can_run_on_data(nseq=5, length=1, nboot=0, seqaa=False), True)
        self.assertIs(tool.can_run_on_data(nseq=11, length=1, nboot=0, seqaa=False), False)


class ToolListViewGroupingTest(TestCase):
    """
    Regression test for templates/tools/tool_list.html's
    {% regroup tool_list|dictsort:"first_flag.verbose_name" by
    first_flag %}: it used to read toolflag_set.first.verbose_name
    directly, relying on dictsort auto-calling .first(). Django 3.1
    hardened dictsort's variable resolver to never call methods (to
    stop sort keys from triggering side-effecting methods), so that
    stopped working - dictsort silently returned "" and the tools
    page rendered as if there were zero tools, for any tool that
    actually has a flag (i.e. always, in real data). Only caught by
    testing against real (restored production) data; Tool.save() and
    Server.save() both make live Galaxy HTTP calls, which is why this
    uses bulk_create() to build fixtures without touching either.
    """

    def setUp(self):
        server = Server(name="Test Galaxy", url="http://example.invalid",
                        current=True)
        Server.objects.bulk_create([server])
        self.server = Server.objects.get(url="http://example.invalid")

        tool = Tool(galaxy_server=self.server, id_galaxy="test_tool",
                    name="PhyML", version="3.1", description="")
        Tool.objects.bulk_create([tool])
        self.tool = Tool.objects.get(id_galaxy="test_tool")

        flag = ToolFlag(name="tree", verbose_name="Tree Inference", rank=0)
        ToolFlag.objects.bulk_create([flag])
        self.flag = ToolFlag.objects.get(name="tree")
        self.tool.toolflag_set.add(self.flag)

    def test_tool_and_its_group_appear_on_the_page(self):
        response = self.client.get(reverse('tools'))
        self.assertEqual(response.status_code, 200)
        self.assertContains(response, self.tool.name)
        self.assertContains(response, self.flag.verbose_name)


class AddGalaxyKeyCommandTest(TestCase):
    """
    Regression test: addgalaxykey used to build a new GalaxyUser row with a
    plain GalaxyUser(...).save() every run. Re-running it for a user/server
    pair that already has one - e.g. docker-compose's init service running
    again on an existing DB - crashed with "duplicate key value violates
    unique constraint
    galaxy_galaxyuser_user_id_galaxy_server_id_53f2ea9d_uniq" instead of
    refreshing the key. Only caught by actually redeploying against a
    server that already had one imported.
    """

    def setUp(self):
        self.user = User.objects.create_user('admin')
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)

    def test_rerunning_for_the_same_user_and_server_updates_not_duplicates(self):
        call_command('addgalaxykey', user='admin',
                     galaxyurl=self.server.url, galaxykey='key1')
        self.assertEqual(GalaxyUser.objects.count(), 1)
        self.assertEqual(GalaxyUser.objects.get().api_key, 'key1')

        # Simulate re-running the same setup step later (e.g. a redeployed
        # Galaxy with a freshly generated admin key).
        call_command('addgalaxykey', user='admin',
                     galaxyurl=self.server.url, galaxykey='key2')
        self.assertEqual(GalaxyUser.objects.count(), 1)
        self.assertEqual(GalaxyUser.objects.get().api_key, 'key2')


class ImportToolsCitationsTest(TestCase):
    """
    Regression test: Tool.import_tools() used to blindly append every
    citation it fetched to a tool's Citation set, rather than replacing
    them. docker/init.sh always calls importtools with --force on every
    container start, which takes the "(re-)fetch citations" branch every
    time regardless of whether the tool already existed - so real
    production tools ended up with 25-75 duplicate rows of the same 1-3
    actual citations after enough redeploys, visible as repeated
    references on the history detail page. Only caught by inspecting the
    real production database, not by any existing test.
    """

    TOOL_ID = 'toolshed.example.org/repos/x/y/mytool/1.0'

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        # Every real tool in production already exists with its metadata
        # populated (it was created once, long ago) - importtools --force
        # is run against already-existing tools on every redeploy from
        # then on, which is the actual scenario that duplicated citations.
        # Tool.clean() (called by save()) unconditionally fetches
        # tool_json - even here, not just on creation.
        with patch('tools.models.requests.get', side_effect=self._fake_get):
            self.tool = Tool.objects.create(
                galaxy_server=self.server, id_galaxy=self.TOOL_ID,
                name='MyTool', description='A tool', version='1.0')

    def _fake_get(self, url, **kwargs):
        if url.endswith('/citations'):
            return Mock(status_code=200, json=lambda: [
                {'content': '@article{a,title={Citation A}}'},
                {'content': '@article{b,title={Citation B}}'},
            ])
        # tool_json (fetch_tool_json / import_tool_io) - minimal but valid.
        return Mock(status_code=200, json=lambda: {
            'id': self.TOOL_ID, 'name': 'MyTool', 'version': '1.0',
            'inputs': [], 'outputs': [],
        })

    def test_force_reimport_replaces_citations_not_appends(self):
        with patch('tools.models.requests.get', side_effect=self._fake_get):
            Tool.import_tools(self.server, tools=[self.TOOL_ID], force=True)
            self.assertEqual(self.tool.citation_set.count(), 2)

            # Simulate a later redeploy re-running importtools --force
            # against the same already-imported tool.
            Tool.import_tools(self.server, tools=[self.TOOL_ID], force=True)

        self.assertEqual(Tool.objects.count(), 1)
        self.assertEqual(self.tool.citation_set.count(), 2)


class CitationLatexArtifactsTest(TestCase):
    """
    Regression test: bibtexparser extracts a BibTeX field's raw text with
    no LaTeX interpretation at all by default, so two real tool citations
    both showed up with literal LaTeX artifacts on the deployed history/
    citations page, only caught by a user actually viewing it live:

    - The Newick Utilities citation uses $\\less$/$\\greater$ - a real, if
      unusual, LaTeX-escaped way to wrap a small-caps tag some
      bibliography tools use to protect a word's capitalization from
      BibTeX's automatic title-casing ("Unix" as
      U$\\less$scp$\\greater$nix$\\less$/scp$\\greater$, meaning
      U<scp>nix</scp>).
    - The PhyML citation (Guindon et al.) has accented author names in
      standard LaTeX escape form ("St{\\'{e}}phane", "Jean-Fran{\\c{c}}ois")
      and brace-protected capitalization ("{PhyML}").

    Also a regression guard on ordering: resolving $\\less$/$\\greater$ has
    to happen on the *raw* BibTeX text before parsing, not on already-
    parsed field values - convert_to_unicode's own LaTeX interpretation
    reads \\l (inside \\less) as the real LaTeX command for "ł" and mangles
    $\\less$ into $łess$ first if given the chance (verified directly
    against bibtexparser 1.4.4).
    """

    @staticmethod
    def _fake_tool_json(id_galaxy, name, version):
        return Mock(status_code=200, json=lambda: {
            'id': id_galaxy, 'name': name, 'version': version,
            'inputs': [], 'outputs': [],
        })

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        # Tool.save() -> clean() fetches tool_json for real (a live HTTP
        # call, not mockable away by mocking galaxy.models alone - see
        # ImportToolsCitationsTest above) - without this mock these
        # Tool.objects.create() calls try to actually resolve
        # fake-galaxy.example.org and fail in CI with no network access.
        newick_id = 'toolshed.example.org/repos/x/y/newick_utils/1.0'
        with patch('tools.models.requests.get',
                   return_value=self._fake_tool_json(
                       newick_id, 'Newick Utilities', '1.0')):
            newick_tool = Tool.objects.create(
                galaxy_server=server, id_galaxy=newick_id,
                name='Newick Utilities', description='A tool', version='1.0')
        self.newick_citation = Citation.objects.create(
            tool=newick_tool,
            reference=(
                '@article{junier2010,'
                'author={Thomas Junier and Evgeny M. Zdobnov},'
                'title={The Newick utilities: high-throughput '
                'phylogenetic tree processing in the '
                'U$\\less$scp$\\greater$nix$\\less$/scp$\\greater$ shell},'
                'journal={Bioinformatics},'
                'year={2010},'
                'volume={26},'
                'pages={1669--1670},'
                'doi={10.1093/bioinformatics/btq243}'
                '}'
            ))
        phyml_id = 'toolshed.example.org/repos/x/y/phyml/3.0'
        with patch('tools.models.requests.get',
                   return_value=self._fake_tool_json(
                       phyml_id, 'PhyML', '3.0')):
            phyml_tool = Tool.objects.create(
                galaxy_server=server, id_galaxy=phyml_id,
                name='PhyML', description='A tool', version='3.0')
        self.phyml_citation = Citation.objects.create(
            tool=phyml_tool,
            reference=(
                '@article{guindon2010,'
                'author={St{\\\'{e}}phane Guindon and '
                'Jean-Fran{\\c{c}}ois Dufayard},'
                'title={New Algorithms and Methods to Estimate '
                'Maximum-Likelihood Phylogenies: Assessing the '
                'Performance of {PhyML} 3.0},'
                'journal={Systematic Biology},'
                'year={2010},'
                'volume={59},'
                'pages={307--321}'
                '}'
            ))

    def test_format_resolves_newick_scp_tags(self):
        [html] = self.newick_citation.format()
        self.assertIn('Unix shell', html)
        self.assertNotIn('$\\less$', html)
        self.assertNotIn('<scp>', html)

    def test_txt_resolves_newick_scp_tags(self):
        text = self.newick_citation.txt()
        self.assertIn('Unix shell', text)
        self.assertNotIn('$\\less$', text)
        self.assertNotIn('<scp>', text)

    def test_format_resolves_phyml_accents_and_braces(self):
        [html] = self.phyml_citation.format()
        self.assertIn('Stéphane Guindon', html)
        self.assertIn('Jean-François Dufayard', html)
        self.assertIn('Performance of PhyML 3.0', html)
        self.assertNotIn('{PhyML}', html)
        self.assertNotIn("{\\'{e}}", html)

    def test_txt_resolves_phyml_accents_and_braces(self):
        text = self.phyml_citation.txt()
        self.assertIn('Stéphane Guindon', text)
        self.assertIn('Jean-François Dufayard', text)
        self.assertIn('Performance of PhyML 3.0', text)
        self.assertNotIn('{PhyML}', text)


class CitationMalformedBibtexTest(TestCase):
    """
    Regression test: a real citation hit live with an unquoted, non-
    standard month value ("month = june,") - bibtexparser v1 raised
    UndefinedString and 500'd HistoryDetailView. bibtexparser v2 tolerates
    the bare month token and parses the entry cleanly, while genuinely
    unparseable BibTeX (in library.failed_blocks or raising an exception)
    must still degrade to [] / "" without crashing.
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        tool_id = 'toolshed.example.org/repos/x/y/badmonth/1.0'
        with patch('tools.models.requests.get',
                   return_value=Mock(status_code=200, json=lambda: {
                       'id': tool_id, 'name': 'BadMonth', 'version': '1.0',
                       'inputs': [], 'outputs': [],
                   })):
            self.tool = Tool.objects.create(
                galaxy_server=server, id_galaxy=tool_id,
                name='BadMonth', description='A tool', version='1.0')
        self.bare_month_citation = Citation.objects.create(
            tool=self.tool,
            reference=(
                '@article{test2020,'
                'author={Doe, John},'
                'title={A Test Paper},'
                'journal={Journal of Testing},'
                'year={2020},'
                'month=june,'
                'volume={1},'
                'pages={1-2},'
                'doi={10.1/test}'
                '}'
            ))
        self.broken_citation = Citation.objects.create(
            tool=self.tool,
            reference='@article{broken_unclosed, author={Doe')

    def test_bare_month_parses_without_raising(self):
        [html] = self.bare_month_citation.format()
        self.assertIn('A Test Paper', html)
        self.assertIn('A Test Paper', self.bare_month_citation.txt())

    def test_format_degrades_to_empty_list_instead_of_raising(self):
        self.assertEqual(self.broken_citation.format(), [])

    def test_txt_degrades_to_empty_string_instead_of_raising(self):
        self.assertEqual(self.broken_citation.txt(), "")

    def test_tool_citations_property_does_not_raise(self):
        # The actual path workspace.views.HistoryDetailView goes through
        # (Tool.citations -> Citation.format() for every citation).
        citations = self.tool.citations
        self.assertEqual(len(citations), 1)
        self.assertIn('A Test Paper', citations[0])


class GetToolNameViewTest(TestCase):
    """
    Regression test: get_tool_name (used by AJAX from the history
    provenance panel - templates/workspace/include/
    history_contents_provenance_ajax.html) used to call
    gi.tools.get_tools(tool_id=...). bioblend's get_tools() still accepts
    that kwarg in its signature, but its implementation now just raises
    "ValueError: The tool_id parameter has been removed, use the
    show_tool() method..." - every request to this endpoint 500'd (hit
    live viewing a real history's provenance panel; not covered by any
    existing test). Fixed by calling show_tool() instead, which returns
    a single dict rather than a list.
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

    def test_returns_tool_name_without_crashing(self):
        with patch('bioblend.galaxy.tools.ToolClient.show_tool',
                   return_value={'id': 'mytool', 'name': 'MyTool'}):
            response = self.client.post(
                '/tools/tool/galaxy_id/', {'tool_id': 'mytool'})
        self.assertEqual(response.status_code, 200)
        self.assertIn(b'MyTool', response.content)

    def test_resolves_a_known_tool_locally_without_calling_galaxy(self):
        """
        Regression test: this used to always call gi.tools.show_tool(),
        even though NGPhylogeny only ever submits its own preconfigured/
        imported workflows - the tool that produced any given dataset is
        almost always already mirrored locally (Tool). Now polled every
        10s per tool group by the history detail page's step chain/table
        (see CLAUDE.md), so an unnecessary Galaxy call here directly adds
        to a real production incident's root cause (pod restarts from
        Galaxy-call load) - checks the local DB first and skips Galaxy
        entirely when it's already known there.
        """
        with patch('tools.models.requests.get',
                   return_value=Mock(status_code=200, json=lambda: {
                       'id': 'mytool', 'name': 'ignored', 'version': '1.0',
                       'inputs': [], 'outputs': [],
                   })):
            Tool.objects.create(
                galaxy_server=self.server, id_galaxy='mytool',
                name='Local MyTool', description='A tool', version='1.0')

        with patch('bioblend.galaxy.tools.ToolClient.show_tool') as show_tool:
            response = self.client.post(
                '/tools/tool/galaxy_id/', {'tool_id': 'mytool'})
        show_tool.assert_not_called()
        self.assertEqual(response.status_code, 200)
        self.assertIn(b'Local MyTool', response.content)


class ToolBioToolsAndInfoModalTest(TestCase):
    """
    Tests for tools.biotools candidate/cache lookup and the /tools/
    information modal JSON endpoint (tools.views.tool_info_json).
    """

    def setUp(self):
        from django.core.cache import cache
        cache.clear()
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        user = User.objects.create_user('admin_bt')
        GalaxyUser.objects.create(
            user=user, galaxy_server=self.server, api_key='fakekey',
            anonymous=True)
        with patch('tools.models.requests.get',
                   return_value=Mock(status_code=200, json=lambda: {
                       'id': 'toolshed.pasteur.fr/repos/fmareuil/phyml/phyml/3.3_1',
                       'name': 'PhyML', 'version': '3.3_1',
                       'description': 'Phylogenetic tree inference',
                       'tool_shed_repository': {
                           'tool_shed': 'toolshed.pasteur.fr',
                           'changeset_revision': 'fefc49ea02f0',
                       },
                       'inputs': [
                           {'name': 'input_align', 'type': 'data',
                            'extensions': ['phylip'], 'edam': {'edam_formats': ['format_1997']}},
                       ],
                       'outputs': [
                           {'name': 'output_tree', 'format': 'nhx', 'edam_format': 'format_1910'},
                       ],
                   })):
            self.tool = Tool.objects.create(
                galaxy_server=self.server,
                id_galaxy='toolshed.pasteur.fr/repos/fmareuil/phyml/phyml/3.3_1',
                name='PhyML',
                description='Phylogenetic tree inference',
                version='3.3_1',
                visible=True,
                max_nbseq=150,
                max_boot=100,
                aa_scale_factor=2,
            )
        flag = ToolFlag.objects.create(name='tree', verbose_name='Tree Inference', rank=0)
        flag.tool.add(self.tool)

    def test_biotools_candidates_prioritize_xrefs_and_strip_shaman_suffix(self):
        from tools.biotools import biotools_candidates, extract_galaxy_biotools_xrefs
        xrefs = extract_galaxy_biotools_xrefs({
            'xrefs': [{'reftype': 'bio.tools', 'value': 'pybdei'}, {'type': 'other', 'value': 'x'}]
        })
        self.assertEqual(xrefs, ['pybdei'])
        cands = biotools_candidates(
            'alienTrimmer',
            'toolshed.pasteur.fr/repos/fmareuil/shaman_tools/alienTrimmer_shaman/2.0',
            galaxy_xrefs=['explicit_id'],
        )
        self.assertEqual(cands[0], 'explicit_id')
        self.assertIn('alientrimmer', cands)
        self.assertNotIn('shaman_tools', cands)
        # TNT collides with an unrelated Bioconductor TnT visualization package
        self.assertEqual(
            biotools_candidates('TNT', 'toolshed.pasteur.fr/repos/dcorreia/tnt/tnt/1.5.0a_1'),
            [],
        )

    def test_tool_info_json_returns_local_and_biotools_metadata_and_caches(self):
        biotools_resp = Mock(status_code=200, json=lambda: {
            'biotoolsID': 'phyml',
            'name': 'PhyML',
            'description': 'Maximum likelihood phylogenies.',
            'homepage': 'https://www.atgc-montpellier.fr/phyml/',
            'license': 'GPL-2.0',
            'maturity': 'Mature',
            'topic': [{'term': 'Phylogenetics', 'uri': 'http://edamontology.org/topic_3293'}],
            'function': [{'operation': [{'term': 'Phylogenetic tree generation', 'uri': 'http://edamontology.org/operation_0323'}]}],
            'documentation': [{'url': 'https://www.atgc-montpellier.fr/phyml/usersguide.php', 'type': ['User manual']}],
        })
        with patch('bioblend.galaxy.tools.ToolClient.show_tool',
                   return_value={'xrefs': [{'reftype': 'bio.tools', 'value': 'phyml'}]}), \
             patch('tools.biotools.requests.get', return_value=biotools_resp) as bt_get:
            resp = self.client.get(reverse('tool_info', kwargs={'pk': self.tool.pk}))
            self.assertEqual(resp.status_code, 200)
            payload = resp.json()
            self.assertEqual(payload['name'], 'PhyML')
            self.assertEqual(payload['version'], '3.3_1')
            self.assertEqual(payload['id_galaxy'], self.tool.id_galaxy)
            self.assertEqual(payload['toolshed'], 'toolshed.pasteur.fr')
            self.assertEqual(payload['toolshed_revision'], 'fefc49ea02f0')
            self.assertEqual(payload['categories'], ['Tree Inference'])
            self.assertEqual(payload['limits']['max_nbseq'], 150)
            self.assertEqual(payload['limits']['max_boot'], 100)
            self.assertEqual(payload['limits']['aa_scale_factor'], 2)
            self.assertEqual(payload['biotools']['id'], 'phyml')
            self.assertEqual(payload['biotools']['url'], 'https://bio.tools/phyml')
            self.assertEqual(payload['biotools']['license'], 'GPL-2.0')
            self.assertEqual(payload['biotools']['topics'][0]['term'], 'Phylogenetics')
            self.assertEqual(bt_get.call_count, 1)

            # Second request serves bio.tools from Django cache without re-fetching
            resp2 = self.client.get(reverse('tool_info', kwargs={'pk': self.tool.pk}))
            self.assertEqual(resp2.status_code, 200)
            self.assertEqual(bt_get.call_count, 1)

    def test_tool_info_json_degrades_cleanly_when_galaxy_and_biotools_fail(self):
        import requests as req
        with patch('bioblend.galaxy.tools.ToolClient.show_tool', side_effect=RuntimeError('down')), \
             patch('tools.biotools.requests.get', side_effect=req.exceptions.Timeout('timeout')):
            resp = self.client.get(reverse('tool_info', kwargs={'pk': self.tool.pk}))
        self.assertEqual(resp.status_code, 200)
        payload = resp.json()
        self.assertEqual(payload['name'], 'PhyML')
        self.assertIsNone(payload['biotools'])

    def test_tool_list_renders_modal_button_instead_of_detail_page_link(self):
        resp = self.client.get(reverse('tools'))
        self.assertEqual(resp.status_code, 200)
        html = resp.content.decode()
        self.assertIn('id="toolInfoModal"', html)
        self.assertIn('data-info-url="%s"' % reverse('tool_info', kwargs={'pk': self.tool.pk}), html)


class ToolFormTemplateXSSHardeningTest(TestCase):
    """
    Security regression test for F-01: templates/tools/tool_form.html must
    construct session-file <option> elements via .val()/.text() rather than
    concatenating dataset names into raw HTML strings.
    """

    def test_tool_form_template_builds_galaxyfile_options_safely(self):
        from django.template.loader import get_template
        source = get_template('tools/tool_form.html').template.source
        self.assertNotIn("compatible_inputs[i].name+\"</option>\"", source)
        self.assertNotIn("compatible_inputs[i].id+\"'\"", source)
        self.assertIn(".text(item && item.name != null ? String(item.name) : '')", source)


class ToolSecurityHardeningTest(TestCase):
    """
    Security regression tests for F-07 & F-09:
    - ToolForm instances never share mutable mapping dicts across requests
    - Citation.format() escapes raw HTML from BibTeX fields and adds noopener
    - Hidden tools (visible=False) return 404 on tool_form
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        user = User.objects.create_user('sec-tool-admin')
        GalaxyUser.objects.create(
            user=user, galaxy_server=self.server, api_key='fakekey',
            anonymous=True)

    def test_tool_form_instances_do_not_share_mutable_state(self):
        params_a = [{'name': 'alpha', 'type': 'text', 'value': '1', 'label': 'Alpha'}]
        params_b = [{'name': 'beta', 'type': 'text', 'value': '2', 'label': 'Beta'}]
        f1 = ToolForm(tool_params=params_a)
        f2 = ToolForm(tool_params=params_b)
        self.assertIsNot(f1.fields_ids_mapping, f2.fields_ids_mapping)
        self.assertIsNot(f1.fields_ext_mapping, f2.fields_ext_mapping)
        self.assertEqual(list(f1.fields_ids_mapping.values()), ['alpha'])
        self.assertEqual(list(f2.fields_ids_mapping.values()), ['beta'])

    def test_citation_format_escapes_html_and_adds_noopener(self):
        with patch('tools.models.requests.get',
                   return_value=Mock(status_code=200, json=lambda: {
                       'id': 'xss_tool', 'name': 'XSS', 'version': '1.0',
                       'inputs': [], 'outputs': [],
                   })):
            tool = Tool.objects.create(
                galaxy_server=self.server, id_galaxy='xss_tool',
                name='XSS', description='d', version='1.0')
        cit = Citation.objects.create(
            tool=tool,
            reference=(
                '@article{x2026,'
                'author={Alice <script>alert(1)</script>},'
                'title={Title <img src=x onerror=alert(1)>},'
                'journal={J},'
                'year={2026},'
                'doi={10.1000/abc" onclick="alert(1)}'
                '}'
            ))
        [html] = cit.format()
        self.assertNotIn('<script>', html)
        self.assertNotIn('<img', html)
        self.assertNotIn('onclick=', html)
        self.assertIn('rel="noopener noreferrer"', html)

    def test_hidden_tool_returns_404_on_tool_form(self):
        with patch('tools.models.requests.get',
                   return_value=Mock(status_code=200, json=lambda: {
                       'id': 'hidden_tool', 'name': 'Hidden', 'version': '1.0',
                       'inputs': [], 'outputs': [],
                   })):
            hidden = Tool.objects.create(
                galaxy_server=self.server, id_galaxy='hidden_tool',
                name='Hidden', description='d', version='1.0', visible=False)
        resp = self.client.get(reverse('tool_form', kwargs={'pk': hidden.pk}))
        self.assertEqual(resp.status_code, 404)

    def test_get_tool_name_requires_post_and_validates_tool_id(self):
        url = reverse('get_tool_name')
        self.assertEqual(self.client.get(url).status_code, 405)

        with patch('bioblend.galaxy.tools.ToolClient.show_tool') as mock_show:
            for bad_id in ('../histories', 'a/../../etc', 'tool?key=1', 'tool#frag'):
                resp = self.client.post(url, {'tool_id': bad_id})
                self.assertEqual(resp.status_code, 400, bad_id)
            mock_show.assert_not_called()

            mock_show.return_value = {'name': 'MAFFT'}
            good_id = 'toolshed.g2.bx.psu.edu/repos/devteam/mafft/rbc_mafft/7.221.3'
            ok = self.client.post(url, {'tool_id': good_id})
            self.assertEqual(ok.status_code, 200)
            self.assertEqual(ok.json()['name'], 'MAFFT')

