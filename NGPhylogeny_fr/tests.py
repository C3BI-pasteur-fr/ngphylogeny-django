from unittest.mock import patch

from django import forms
from django.template.loader import render_to_string
from django.test import RequestFactory, TestCase, override_settings
from django.urls import reverse

from NGPhylogeny_fr.context_processors import git_commit


class GitCommitContextProcessorTest(TestCase):
    """
    NGPhylogeny_fr.context_processors.git_commit - exposes
    settings.NGPHYLO_GIT_COMMIT (baked into a plain GIT_COMMIT file at
    Docker build time, see Dockerfile/settings/base.py's own comments
    on this) to every template, for the footer's version link.
    """

    @override_settings(NGPHYLO_GIT_COMMIT='')
    def test_empty_commit_gives_no_short_sha_or_url(self):
        self.assertEqual(git_commit(None), {
            'git_commit_short': '', 'git_commit_url': ''})

    @override_settings(
        NGPHYLO_GIT_COMMIT='9b81d5aabc1234567890abcdef1234567890abcd')
    def test_real_commit_is_truncated_and_linked_to_the_real_github_repo(self):
        result = git_commit(None)
        self.assertEqual(result['git_commit_short'], '9b81d5a')
        self.assertEqual(
            result['git_commit_url'],
            'https://github.com/C3BI-pasteur-fr/ngphylogeny-django/'
            'commit/9b81d5aabc1234567890abcdef1234567890abcd')

    @override_settings(NGPHYLO_GIT_COMMIT='')
    def test_home_page_shows_no_version_line_when_commit_is_empty(self):
        response = self.client.get('/')
        self.assertNotContains(response, 'version <a href=')

    @override_settings(
        NGPHYLO_GIT_COMMIT='9b81d5aabc1234567890abcdef1234567890abcd')
    def test_home_page_shows_the_version_link_when_commit_is_set(self):
        response = self.client.get('/')
        self.assertContains(
            response,
            'https://github.com/C3BI-pasteur-fr/ngphylogeny-django/'
            'commit/9b81d5aabc1234567890abcdef1234567890abcd')
        self.assertContains(response, '9b81d5a')


class UploadSizeLimitTest(TestCase):
    LIMIT = 51 * 1024 * 1024

    def _post(self, content_length):
        return self.client.post(
            reverse('home'), data='', content_type='application/octet-stream',
            CONTENT_LENGTH=content_length)

    def test_oversized_request_is_refused_before_its_body_is_read(self):
        with patch('django.middleware.csrf.CsrfViewMiddleware.process_view') \
                as csrf:
            response = self._post(self.LIMIT + 1)
        csrf.assert_not_called()
        self.assertEqual(response.status_code, 413)
        self.assertTemplateUsed(response, '413.html')
        self.assertContains(response, '50 MB', status_code=413)

    def test_a_file_of_exactly_the_cap_gets_through(self):
        self.assertNotEqual(self._post(self.LIMIT).status_code, 413)

    def test_unparseable_content_length_is_left_alone(self):
        self.assertNotEqual(self._post('abc').status_code, 413)

    def test_browser_check_uses_the_option_the_plugin_actually_reads(self):
        request = RequestFactory().get('/')
        html = render_to_string(
            'workflows/workflows_form.html', {'form': forms.Form()},
            request=request)
        self.assertIn('maxSize: 50', html)
        self.assertNotIn('fileMaxSize', html)

    def test_forms_without_the_plugin_check_the_size_in_the_browser(self):
        request = RequestFactory().get('/')
        for template, context in (
                ('tools/tool_form.html', {'toolform': forms.Form()}),
                ('workflows/workflows_adv_singlepage_form.html', {}),
                ('workflows/workflows_maker_form.html', {})):
            html = render_to_string(template, context, request=request)
            self.assertIn('total > 50 * 1024 * 1024', html, template)


class StreamingUploadAndSecurityHeadersTest(TestCase):
    """
    Security regression tests for F-05, F-08, F-11:
    - MaxSizeUploadHandler raises UploadTooLargeError for streamed bodies past the cap
    - UploadSizeLimitMiddleware.process_exception converts UploadTooLargeError to 413
    - SecurityHeadersMiddleware attaches baseline CSP without clobbering stricter CSP
    - settings/prod.py fails closed on missing/weak/dev SECRET_KEY and restricts ALLOWED_HOSTS
    """

    @override_settings(NGPHYLO_MAX_UPLOAD_MB=0, UPLOAD_FORM_OVERHEAD_MB=0)
    def test_max_size_upload_handler_raises_when_chunks_exceed_cap(self):
        from NGPhylogeny_fr.uploadhandlers import MaxSizeUploadHandler, UploadTooLargeError
        handler = MaxSizeUploadHandler()
        with self.assertRaises(UploadTooLargeError):
            handler.receive_data_chunk(b'x', 0)

    def test_upload_size_middleware_converts_upload_too_large_error_to_413(self):
        from NGPhylogeny_fr.middleware import UploadSizeLimitMiddleware
        from NGPhylogeny_fr.uploadhandlers import UploadTooLargeError
        mw = UploadSizeLimitMiddleware(lambda req: None)
        req = RequestFactory().post('/')
        resp = mw.process_exception(req, UploadTooLargeError('too big'))
        self.assertEqual(resp.status_code, 413)

    def test_security_headers_middleware_sets_csp_without_overwriting_stricter_policy(self):
        from django.http import HttpResponse
        from NGPhylogeny_fr.middleware import SecurityHeadersMiddleware

        req = RequestFactory().get('/')
        mw_default = SecurityHeadersMiddleware(lambda r: HttpResponse('ok'))
        resp = mw_default(req)
        self.assertIn('Content-Security-Policy', resp)
        self.assertIn("object-src 'none'", resp['Content-Security-Policy'])
        self.assertIn('https://fonts.googleapis.com', resp['Content-Security-Policy'])
        self.assertIn('https://fonts.gstatic.com', resp['Content-Security-Policy'])
        self.assertIn('https://itol.embl.de', resp['Content-Security-Policy'])

        def stricter_view(r):
            res = HttpResponse('raw')
            res['Content-Security-Policy'] = "default-src 'none'; sandbox"
            return res

        mw_strict = SecurityHeadersMiddleware(stricter_view)
        resp_strict = mw_strict(req)
        self.assertEqual(
            resp_strict['Content-Security-Policy'],
            "default-src 'none'; sandbox")

    def test_prod_settings_fail_closed_and_restrict_allowed_hosts(self):
        import importlib
        import os
        import sys
        from django.core.exceptions import ImproperlyConfigured

        prod_mod = 'NGPhylogeny_fr.settings.prod'
        prev = sys.modules.pop(prod_mod, None)
        try:
            with patch.dict(os.environ, {'NGPHYLO_SECRET_KEY': ''}, clear=False):
                with self.assertRaises(ImproperlyConfigured):
                    importlib.import_module(prod_mod)

            sys.modules.pop(prod_mod, None)
            strong_key = 's' * 48
            env = {
                'NGPHYLO_SECRET_KEY': strong_key,
                'NGPHYLO_HTTPS_HOST': 'ngphylogeny.fr',
                'NGPHYLO_ALLOWED_HOSTS': '',
                'NGPHYLO_POD_IP': '10.0.0.42',
            }
            with patch.dict(os.environ, env, clear=False):
                mod = importlib.import_module(prod_mod)
            self.assertEqual(mod.SECRET_KEY, strong_key)
            self.assertNotIn('*', mod.ALLOWED_HOSTS)
            self.assertIn('ngphylogeny.fr', mod.ALLOWED_HOSTS)
            self.assertIn('10.0.0.42', mod.ALLOWED_HOSTS)
            self.assertGreater(mod.SECURE_HSTS_SECONDS, 0)
        finally:
            sys.modules.pop(prod_mod, None)
            if prev is not None:
                sys.modules[prod_mod] = prev
