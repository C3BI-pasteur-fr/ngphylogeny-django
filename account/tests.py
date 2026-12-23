from datetime import datetime, timezone as dt_timezone
from unittest.mock import Mock, patch

from django.contrib.auth.models import User
from django.contrib.auth.tokens import default_token_generator
import time

from django.core import mail, signing
from django.test import TestCase, override_settings
from django.urls import reverse
from django.utils.encoding import force_bytes
from django.utils.http import urlsafe_base64_encode

from galaxy.models import Server
from workflows.models import Workflow
from workspace.models import WorkspaceHistory
from utils.antispam import FORM_STARTED_SALT, HONEYPOT_FIELD
from utils.powcaptcha import pow_proof_for_form
from .forms import AccountCreationForm
from .models import UserProfile
from .views import AccountCreateView


class AccountCreationFormTest(TestCase):
    """
    Unit tests for AccountCreationForm's own added behavior (the email
    field/uniqueness check). Most of these only check one specific
    field's errors, not the form's validity as a whole - the old
    django-simple-captcha field had no established way to satisfy in a
    test, so historically nothing here could get is_valid() to actually
    return True; see test_a_fully_valid_submission_passes_as_a_whole
    below for why that's no longer the case now that the captcha is
    utils.powcaptcha's proof-of-work field, which a test can genuinely
    solve (utils.powcaptcha.pow_proof_for_form).
    """

    def _data(self, **overrides):
        data = {
            'username': 'newuser',
            'email': 'fresh@example.org',
            'password1': 'a-genuinely-strong-pass9',
            'password2': 'a-genuinely-strong-pass9',
        }
        data.update(overrides)
        return data

    def test_rejects_an_already_used_email(self):
        User.objects.create_user(
            username='existing', email='taken@example.org', password='x')
        form = AccountCreationForm(data=self._data(email='taken@example.org'))
        form.is_valid()
        self.assertIn('email', form.errors)
        self.assertIn('already exists', form.errors['email'][0])

    def test_a_fresh_email_passes_its_own_check(self):
        form = AccountCreationForm(data=self._data())
        form.is_valid()
        self.assertNotIn('email', form.errors)

    def test_mismatched_passwords_still_rejected_same_as_base_form(self):
        # Confirms subclassing UserCreationForm didn't lose its own
        # validation (password confirmation, AUTH_PASSWORD_VALIDATORS).
        form = AccountCreationForm(
            data=self._data(password2='a-different-pass9'))
        form.is_valid()
        self.assertIn('password2', form.errors)

    def test_rejects_username_shorter_than_minimum(self):
        for short_name in ('a', 'ab', 'abc'):
            form = AccountCreationForm(data=self._data(username=short_name))
            form.is_valid()
            self.assertIn('username', form.errors, short_name)

    def test_accepts_username_at_minimum_length(self):
        form = AccountCreationForm(
            data=self._data(username='a' * AccountCreationForm.MIN_USERNAME_LENGTH))
        form.is_valid()
        self.assertNotIn('username', form.errors)

    def test_a_fully_valid_submission_passes_as_a_whole(self):
        # Unlike the old django-simple-captcha field, a proof-of-work
        # challenge can genuinely be solved in a test (that's the whole
        # point of it being plain hashlib server-side) - this is real
        # end-to-end coverage of is_valid() actually returning True, not
        # just individual fields' errors.
        unbound = AccountCreationForm()
        data = self._data()
        data.update(pow_proof_for_form(unbound))
        data[HONEYPOT_FIELD] = ''
        data['form_started'] = signing.dumps(
            time.time() - 10, salt=FORM_STARTED_SALT)
        form = AccountCreationForm(data=data)
        self.assertTrue(form.is_valid(), form.errors)


class AccountCreateViewTest(TestCase):
    """
    AccountCreateView: redirects an already-authenticated visitor away
    (no reason to sign up again), and its form_valid() logs a freshly
    created account straight in and sends it to the existing /account
    page - see AccountCreateView's own docstring for why no separate
    onboarding step is needed.

    Account creation is disabled by default (settings.
    NGPHYLO_ACCOUNT_CREATION_ENABLED, see AccountCreationDisabledTest
    below) - the two tests that go through dispatch() via a real
    request override that setting back to True, so this coverage of
    the underlying, still-intact feature doesn't rot while it's off by
    default.
    """

    @override_settings(NGPHYLO_ACCOUNT_CREATION_ENABLED=True)
    def test_get_renders_the_signup_form(self):
        response = self.client.get(reverse('create_account'))
        self.assertEqual(response.status_code, 200)
        self.assertContains(response, 'id_username')
        self.assertContains(
            response, 'minlength="%d"' % AccountCreationForm.MIN_USERNAME_LENGTH)
        self.assertContains(response, 'id_email')

    @override_settings(NGPHYLO_ACCOUNT_CREATION_ENABLED=True)
    def test_already_authenticated_users_are_redirected_to_account(self):
        User.objects.create_user(username='bob', password='pw123456789')
        self.client.login(username='bob', password='pw123456789')
        response = self.client.get(reverse('create_account'))
        self.assertRedirects(
            response, reverse('account'), fetch_redirect_response=False)

    def test_form_valid_logs_the_new_account_in_and_redirects(self):
        view = AccountCreateView()
        request = self.client.get('/').wsgi_request
        view.request = request
        saved = User.objects.create_user(
            username='newbie', email='newbie@example.org',
            password='pw123456789')
        form = Mock()
        form.save.return_value = saved
        form.looks_like_spam.return_value = False

        response = view.form_valid(form)

        self.assertEqual(request.user, saved)
        self.assertEqual(response.status_code, 302)
        self.assertEqual(response.url, reverse('account'))

    def test_a_real_signup_creates_user_profile_with_created_date(self):
        saved = User.objects.create_user(
            username='carol', email='carol@example.org',
            password='pw123456789')
        view = AccountCreateView()
        request = self.client.get('/').wsgi_request
        view.request = request
        form = Mock()
        form.save.return_value = saved
        form.looks_like_spam.return_value = False
        view.form_valid(form)

        profile = UserProfile.objects.get(user=saved)
        self.assertIsNotNone(profile.created_date)

    def test_account_page_shows_creation_date_and_backfills_from_date_joined(self):
        joined = datetime(2024, 3, 15, 10, 30, tzinfo=dt_timezone.utc)
        user = User.objects.create_user(
            username='legacyuser', email='legacy@example.org',
            password='pw123456789', date_joined=joined)
        self.client.login(username='legacyuser', password='pw123456789')

        response = self.client.get(reverse('account'))

        self.assertEqual(response.status_code, 200)
        profile = UserProfile.objects.get(user=user)
        self.assertEqual(profile.created_date, joined)
        self.assertContains(response, 'Account created on 2024-03-15')


class AccountCreationDisabledTest(TestCase):
    """
    Account creation is off by default (settings.
    NGPHYLO_ACCOUNT_CREATION_ENABLED, default False - see
    NGPhylogeny_fr/settings/base.py) for now - see AccountCreateView's
    own docstring. Same "quick disable" shape
    as BLAST's own temporary disable (see CLAUDE.md), just settings-
    driven so a deployment can turn it on via the
    ACCOUNT_CREATION_ENABLED GitLab CI/CD variable - the feature itself
    (AccountCreationForm, the URL, form_valid()) is untouched, only
    dispatch() is gated, so this asserts the gate itself, not a removal.
    """

    def test_get_returns_503_with_the_disabled_page(self):
        response = self.client.get(reverse('create_account'))
        self.assertEqual(response.status_code, 503)
        self.assertContains(
            response, 'temporarily unavailable', status_code=503)

    def test_post_does_not_create_an_account_while_disabled(self):
        response = self.client.post(reverse('create_account'), {
            'username': 'shouldnotexist',
            'email': 'nope@example.org',
            'password1': 'a-genuinely-strong-pass9',
            'password2': 'a-genuinely-strong-pass9',
        })
        self.assertEqual(response.status_code, 503)
        self.assertFalse(
            User.objects.filter(username='shouldnotexist').exists())

    def test_login_page_requests_no_missing_stylesheet(self):
        self.assertNotContains(self.client.get(reverse('login')), 'login.css')

    def test_login_page_no_longer_links_to_signup(self):
        response = self.client.get(reverse('login'))
        self.assertNotContains(response, reverse('create_account'))

    @override_settings(NGPHYLO_ACCOUNT_CREATION_ENABLED=True)
    def test_login_page_links_to_signup_once_enabled(self):
        # Regression test: this link used to be a manually-maintained
        # commented-out block in the template, updated by hand and only
        # if someone remembered to - AccountLoginView.get_context_data()
        # now feeds the real setting in, so the link tracks it
        # automatically. Also a regression guard for a real bug hit
        # live: the original comment spanned multiple lines using a
        # bare {# ... #} tag, which Django's template lexer does NOT
        # treat as a multi-line comment (its regex doesn't match across
        # newlines) - the "commented-out" text rendered as plain,
        # visible text on the page instead of being hidden at all.
        response = self.client.get(reverse('login'))
        self.assertContains(response, reverse('create_account'))
        self.assertNotContains(response, 'NGPHYLO_ACCOUNT_CREATION_ENABLED')


class PasswordResetGateTest(TestCase):
    """
    The password-reset flow (AccountPasswordResetView/-Done/-Confirm/
    -Complete) is gated off together with account creation
    (AccountCreationGateMixin, shared with AccountCreateView) - off by
    default, same 503 "temporarily unavailable" page.
    """

    def _confirm_url(self):
        # A syntactically real uidb64/token pair - doesn't need to
        # correspond to an actual user for this test, since the gate
        # itself should already 503 before the view ever looks at it.
        return reverse('password_reset_confirm', kwargs={
            'uidb64': 'MQ', 'token': 'set-password'})

    def test_all_four_views_503_by_default(self):
        for url in [reverse('password_reset'), reverse('password_reset_done'),
                    self._confirm_url(), reverse('password_reset_complete')]:
            response = self.client.get(url)
            self.assertEqual(response.status_code, 503, url)

    @override_settings(NGPHYLO_ACCOUNT_CREATION_ENABLED=True)
    def test_all_four_views_reachable_once_enabled(self):
        for url in [reverse('password_reset'), reverse('password_reset_done'),
                    self._confirm_url(), reverse('password_reset_complete')]:
            response = self.client.get(url)
            self.assertNotEqual(response.status_code, 503, url)


@override_settings(NGPHYLO_ACCOUNT_CREATION_ENABLED=True)
class PasswordResetFlowTest(TestCase):
    """
    End-to-end coverage of the real reset flow (request -> emailed link
    -> new password actually takes effect), enabled for this class
    since the gate itself already has its own dedicated test above.
    """

    def setUp(self):
        self.user = User.objects.create_user(
            username='dave', email='dave@example.org',
            password='old-genuinely-strong9')

    def test_requesting_a_reset_emails_a_working_link(self):
        import re
        from utils.powcaptcha import make_pow_proof
        payload = {'email': 'dave@example.org'}
        payload.update(make_pow_proof(difficulty=1))
        response = self.client.post(reverse('password_reset'), payload)
        self.assertRedirects(response, reverse('password_reset_done'))
        self.assertEqual(len(mail.outbox), 1)
        self.assertIn('dave@example.org', mail.outbox[0].to)
        uidb64 = urlsafe_base64_encode(force_bytes(self.user.pk))
        match = re.search(
            r'/account/reset/%s/([A-Za-z0-9_-]+-[A-Za-z0-9]+)/' % re.escape(uidb64),
            mail.outbox[0].body,
        )
        self.assertIsNotNone(match, mail.outbox[0].body)
        self.assertTrue(
            default_token_generator.check_token(self.user, match.group(1)))

    def test_unknown_email_does_not_error_or_reveal_anything(self):
        # Standard Django behavior, still worth pinning down given this
        # is a custom-wired-up flow, not the stock urlconf - a
        # nonexistent email must look identical to a real one from the
        # outside (same redirect, no email actually sent).
        from utils.powcaptcha import make_pow_proof
        payload = {'email': 'nobody@example.org'}
        payload.update(make_pow_proof(difficulty=1))
        response = self.client.post(reverse('password_reset'), payload)
        self.assertRedirects(response, reverse('password_reset_done'))
        self.assertEqual(len(mail.outbox), 0)

    def test_following_the_real_link_and_setting_a_new_password_works(self):
        uidb64 = urlsafe_base64_encode(force_bytes(self.user.pk))
        token = default_token_generator.make_token(self.user)

        # PasswordResetConfirmView redirects a GET on the real token URL
        # to the same view with a session-stashed placeholder token
        # (django.contrib.auth's own anti-token-in-referer-header
        # mechanism) - following it is what a real browser does too.
        confirm_url = reverse(
            'password_reset_confirm', kwargs={'uidb64': uidb64, 'token': token})
        response = self.client.get(confirm_url, follow=True)
        self.assertEqual(response.status_code, 200)
        self.assertContains(response, 'name="new_password1"')

        response = self.client.post(response.request['PATH_INFO'], {
            'new_password1': 'a-brand-new-strong-pass9',
            'new_password2': 'a-brand-new-strong-pass9',
        })
        self.assertRedirects(response, reverse('password_reset_complete'))

        self.user.refresh_from_db()
        self.assertTrue(self.user.check_password('a-brand-new-strong-pass9'))

    def test_an_invalid_token_does_not_change_the_password(self):
        uidb64 = urlsafe_base64_encode(force_bytes(self.user.pk))
        confirm_url = reverse('password_reset_confirm', kwargs={
            'uidb64': uidb64, 'token': 'not-a-real-token'})

        response = self.client.get(confirm_url, follow=True)

        self.assertContains(response, 'invalid')
        self.assertTrue(self.user.check_password('old-genuinely-strong9'))


class AccountDeleteViewTest(TestCase):
    """
    Self-service account deletion (AccountDeleteView, GET/POST
    /account/delete). Per an explicit decision with the user: deleting
    the account also deletes every WorkspaceHistory row it owns (same
    effect as workspace.views.DeleteAllHistories's own "Delete all
    histories" button), but each such row survives as a real database
    row - deleted=True and detached (user=None), not hard-deleted -
    specifically so workspace.reports's usage counts (which explicitly
    count deleted=True rows too - "a usage report, not a what's-still-
    retained report") stay accurate even after the account that ran
    them is gone. Only the account itself (auth.User, cascading to its
    UserProfile) is a real, hard delete.
    """

    def setUp(self):
        with patch('galaxy.models.requests.get',
                   return_value=Mock(status_code=200,
                                      json=lambda: {'version_major': '25.1'})):
            self.server = Server.objects.create(
                url='http://fake-galaxy.example.org', current=True)
        self.user = User.objects.create_user(
            username='alice', password='secretpass')
        self.workflow = Workflow.objects.create(
            galaxy_server=self.server, id_galaxy='wf-alice',
            name='FastME OneClick', category='duplicated',
            description='FastME OneClick', slug='wf-alice-copy')
        # WorkspaceHistory.save() always calls rename(), which would
        # try a real outbound HTTP call for a user-owned row - patched
        # out here the same way this codebase's other WorkspaceHistory
        # fixtures already do (see workspace/tests.py).
        with patch('workspace.models.WorkspaceHistory.rename'):
            self.history_with_workflow = WorkspaceHistory.objects.create(
                history='h1', name='Run 1', email='', monitored=True,
                finished=True, deleted=False, source_ip='127.0.0.1',
                workflow_category='OneClick', workflow_steps='',
                galaxy_server=self.server, user=self.user,
                workflow=self.workflow)
            self.history_without_workflow = WorkspaceHistory.objects.create(
                history='h2', name='Run 2', email='', monitored=True,
                finished=True, deleted=False, source_ip='127.0.0.1',
                workflow_category='Tool', workflow_steps='MAFFT',
                galaxy_server=self.server, user=self.user)

    def test_anonymous_is_redirected_to_login(self):
        response = self.client.get(reverse('delete_account'))
        self.assertEqual(response.status_code, 302)
        self.assertIn('/account/login', response.url)

    def test_get_renders_a_confirmation_page_without_deleting_anything(self):
        self.client.login(username='alice', password='secretpass')
        response = self.client.get(reverse('delete_account'))
        self.assertEqual(response.status_code, 200)
        self.assertTrue(User.objects.filter(username='alice').exists())

    def test_posting_no_leaves_the_account_untouched(self):
        self.client.login(username='alice', password='secretpass')
        response = self.client.post(reverse('delete_account'), {'no': ''})
        self.assertRedirects(response, reverse('account'))
        self.assertTrue(User.objects.filter(username='alice').exists())

    @patch('account.views.deletegalaxyworkflow.delay')
    @patch('account.views.deletegalaxyhistory.delay')
    def test_posting_yes_deletes_the_account_and_its_analyses(
            self, mock_delete_history, mock_delete_workflow):
        self.client.login(username='alice', password='secretpass')

        response = self.client.post(
            reverse('delete_account'), {'yes': '', 'password': 'secretpass'})

        self.assertRedirects(response, reverse('home'))
        self.assertFalse(User.objects.filter(username='alice').exists())
        self.assertFalse(UserProfile.objects.filter(user=self.user).exists())
        mock_delete_history.assert_any_call('h1')
        mock_delete_history.assert_any_call('h2')
        mock_delete_workflow.assert_called_once_with('wf-alice')

    @patch('account.views.deletegalaxyworkflow.delay')
    @patch('account.views.deletegalaxyhistory.delay')
    def test_posting_yes_without_valid_password_does_not_delete_account(
            self, mock_delete_history, mock_delete_workflow):
        self.client.login(username='alice', password='secretpass')

        for bad_pw in ('', 'wrongpass'):
            resp = self.client.post(
                reverse('delete_account'), {'yes': '', 'password': bad_pw})
            self.assertEqual(resp.status_code, 200)
            self.assertContains(resp, 'current password')
            self.assertTrue(User.objects.filter(username='alice').exists())

        mock_delete_history.assert_not_called()
        mock_delete_workflow.assert_not_called()

    @patch('account.views.deletegalaxyworkflow.delay')
    @patch('account.views.deletegalaxyhistory.delay')
    def test_histories_survive_deleted_and_detached_not_hard_deleted(
            self, mock_delete_history, mock_delete_workflow):
        # The actual point of this whole design: workspace.reports's
        # usage counts must still see these rows after the account is
        # gone - a hard CASCADE delete (the FK's own default behavior,
        # unless explicitly detached first) would silently erase them.
        with patch('workspace.models.WorkspaceHistory.rename'):
            WorkspaceHistory.objects.create(
                history='h-old-deleted', name='Already deleted', email='',
                monitored=True, finished=True, deleted=True,
                source_ip='127.0.0.1', workflow_category='Tool',
                workflow_steps='MAFFT', galaxy_server=self.server,
                user=self.user)
        self.client.login(username='alice', password='secretpass')

        self.client.post(
            reverse('delete_account'), {'yes': '', 'password': 'secretpass'})

        h1 = WorkspaceHistory.objects.get(history='h1')
        h2 = WorkspaceHistory.objects.get(history='h2')
        h_old = WorkspaceHistory.objects.get(history='h-old-deleted')
        self.assertTrue(h1.deleted)
        self.assertTrue(h2.deleted)
        self.assertTrue(h_old.deleted)
        self.assertIsNone(h1.user)
        self.assertIsNone(h2.user)
        self.assertIsNone(h_old.user)
        self.workflow.refresh_from_db()
        self.assertTrue(self.workflow.deleted)

    @patch('account.views.deletegalaxyworkflow.delay')
    @patch('account.views.deletegalaxyhistory.delay')
    def test_session_is_logged_out_after_deletion(
            self, mock_delete_history, mock_delete_workflow):
        self.client.login(username='alice', password='secretpass')

        self.client.post(
            reverse('delete_account'), {'yes': '', 'password': 'secretpass'})
        response = self.client.get(reverse('account'))

        self.assertEqual(response.status_code, 302)
        self.assertIn('/account/login', response.url)

    @patch('account.views.deletegalaxyworkflow.delay')
    @patch('account.views.deletegalaxyhistory.delay')
    def test_confirmation_message_shows_on_the_redirect_target(
            self, mock_delete_history, mock_delete_workflow):
        # Regression test for a real bug hit live: this view's own
        # success message used to only actually render on the handful
        # of pages (templates/account/user_info.html and two others)
        # that had their own ad-hoc "show messages" block - home.html
        # (this view's own redirect target) never had one, so the
        # message sat queued (django.contrib.messages defaults to
        # cookie-based storage, unaffected by the logout()/session
        # change this view also does) until it happened to land on one
        # of those few pages later - reported as a stale "account
        # deleted" message showing up on the account page right after
        # an unrelated, brand new sign-up. templates/base.html now
        # renders (and thereby consumes) messages on every page, so the
        # very next page load - here, follow=True's own GET / - must
        # show it immediately instead.
        self.client.login(username='alice', password='secretpass')

        response = self.client.post(
            reverse('delete_account'), {'yes': '', 'password': 'secretpass'},
            follow=True)

        self.assertContains(
            response, 'Your account and its analyses have been deleted')


class AccountCreationAntiSpamTest(TestCase):
    """
    The same honeypot/form-age layers as the contact form (utils/
    antispam.py), but a flagged sign-up gets a visible error instead of
    being dropped silently - see AccountCreateView.form_valid().
    """

    @staticmethod
    def _data(**overrides):
        data = {
            'username': 'newbie', 'email': 'newbie@example.org',
            'password1': 'pw123456789x', 'password2': 'pw123456789x',
            HONEYPOT_FIELD: '',
            'form_started': signing.dumps(
                time.time() - 60, salt=FORM_STARTED_SALT),
        }
        data.update(overrides)
        return data

    def test_normal_timing_and_empty_honeypot_is_not_spam(self):
        form = AccountCreationForm(data=self._data())
        form.is_valid()
        self.assertNotIn('form_started', form.errors)
        self.assertFalse(form.looks_like_spam())

    def test_filled_honeypot_is_spam(self):
        form = AccountCreationForm(
            data=self._data(**{HONEYPOT_FIELD: 'http://spam.example'}))
        form.is_valid()
        self.assertTrue(form.looks_like_spam())

    def test_too_fast_submission_is_spam(self):
        instant = signing.dumps(time.time(), salt=FORM_STARTED_SALT)
        form = AccountCreationForm(data=self._data(form_started=instant))
        form.is_valid()
        self.assertTrue(form.looks_like_spam())

    def test_flagged_signup_creates_no_account_and_shows_an_error(self):
        view = AccountCreateView()
        view.request = self.client.get('/').wsgi_request
        form = Mock()
        form.looks_like_spam.return_value = True
        with patch.object(AccountCreateView, 'form_invalid',
                          return_value=Mock(status_code=200)) as invalid:
            view.form_valid(form)

        invalid.assert_called_once_with(form)
        form.add_error.assert_called_once()
        self.assertEqual(User.objects.filter(username='newbie').count(), 0)


class LogoutPostTest(TestCase):
    """
    Django 5.0+ removed GET support on LogoutView (returns 405). The
    navbar logout control in templates/base.html must submit via POST
    and actually log the user out.
    """

    def test_navbar_renders_post_logout_form_and_logs_out(self):
        User.objects.create_user('alice', password='secretpass')
        self.client.login(username='alice', password='secretpass')

        home = self.client.get('/')
        self.assertEqual(home.status_code, 200)
        body = home.content.decode()
        self.assertIn('<form method="post" action="/account/logout"', body)
        self.assertNotIn('<a href="/account/logout">', body)

        resp = self.client.post(reverse('logout'))
        self.assertEqual(resp.status_code, 302)
        self.assertEqual(resp.url, '/')
        self.assertNotIn('_auth_user_id', self.client.session)


class LoginAndPasswordResetSecurityTest(TestCase):
    def setUp(self):
        from django.core.cache import cache
        cache.clear()
        self.user = User.objects.create_user(
            username='secuser', email='sec@example.org',
            password='a-strong-password-9')

    def test_login_requires_valid_pow(self):
        resp = self.client.post(reverse('login'), {
            'username': 'secuser',
            'password': 'a-strong-password-9',
        })
        self.assertEqual(resp.status_code, 200)
        self.assertNotIn('_auth_user_id', self.client.session)

    def test_failed_login_consumes_pow_token_preventing_replay(self):
        from utils.powcaptcha import make_pow_proof
        proof = make_pow_proof(difficulty=1)
        bad = self.client.post(reverse('login'), dict(
            proof, username='secuser', password='wrong-password'))
        self.assertEqual(bad.status_code, 200)
        self.assertNotIn('_auth_user_id', self.client.session)

        # Replaying the exact same proof with the right password must fail
        replay = self.client.post(reverse('login'), dict(
            proof, username='secuser', password='a-strong-password-9'))
        self.assertEqual(replay.status_code, 200)
        self.assertNotIn('_auth_user_id', self.client.session)
        self.assertContains(replay, 'already been used')

    @override_settings(NGPHYLO_LOGIN_MAX_FAILURES=2)
    def test_login_locks_out_after_max_failures(self):
        from utils.powcaptcha import make_pow_proof
        for _ in range(2):
            self.client.post(reverse('login'), dict(
                make_pow_proof(difficulty=1),
                username='secuser', password='wrong-password'))

        locked = self.client.post(reverse('login'), dict(
            make_pow_proof(difficulty=1),
            username='secuser', password='a-strong-password-9'))
        self.assertEqual(locked.status_code, 200)
        self.assertNotIn('_auth_user_id', self.client.session)
        self.assertContains(locked, 'Too many failed login attempts')

    def test_valid_login_with_pow_succeeds(self):
        from utils.powcaptcha import make_pow_proof
        resp = self.client.post(reverse('login'), dict(
            make_pow_proof(difficulty=1),
            username='secuser', password='a-strong-password-9'))
        self.assertEqual(resp.status_code, 302)
        self.assertIn('_auth_user_id', self.client.session)

    @override_settings(NGPHYLO_ACCOUNT_CREATION_ENABLED=True,
                       NGPHYLO_PASSWORD_RESET_MAX_PER_WINDOW=1)
    def test_password_reset_requires_pow_and_rate_limits(self):
        from utils.powcaptcha import make_pow_proof
        no_pow = self.client.post(reverse('password_reset'), {
            'email': 'sec@example.org',
        })
        self.assertEqual(no_pow.status_code, 200)
        self.assertEqual(len(mail.outbox), 0)

        first = self.client.post(reverse('password_reset'), dict(
            make_pow_proof(difficulty=1), email='sec@example.org'))
        self.assertRedirects(first, reverse('password_reset_done'))
        self.assertEqual(len(mail.outbox), 1)

        second = self.client.post(reverse('password_reset'), dict(
            make_pow_proof(difficulty=1), email='sec@example.org'))
        self.assertEqual(second.status_code, 200)
        self.assertContains(second, 'Too many password reset requests')
        self.assertEqual(len(mail.outbox), 1)

