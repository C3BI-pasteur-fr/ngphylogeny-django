import time
from unittest.mock import Mock, patch

from django import forms
from django.core import signing
from django.core.cache import cache
from django.test import RequestFactory, TestCase, override_settings

from utils.powcaptcha import (
    CHALLENGE_MAX_AGE_SECONDS, CHALLENGE_SALT, NONCE_FIELD, SOLVE_CONCURRENCY,
    TOKEN_FIELD, PowCaptchaFormMixin, make_challenge, make_pow_proof,
    pow_proof_for_form, render_pow_widget, solve_challenge, verify_pow_data)
from utils.ratelimit import (
    check_fetcher_rate_limit, check_login_rate_limit, check_rate_limit,
    clear_login_failures, record_login_failure)


class _Form(PowCaptchaFormMixin, forms.Form):
    """A minimal form with nothing but the mixin's own fields, for
    testing the mixin in isolation from either real form it's mixed
    into (surveys.forms.FeedbackForm, account.forms.AccountCreationForm)."""


class _FormWithEmail(PowCaptchaFormMixin, forms.Form):
    email = forms.EmailField()


class MakeChallengeTest(TestCase):

    def test_returns_a_salt_matching_the_signed_token(self):
        salt, difficulty, token = make_challenge(difficulty=4)
        decoded = signing.loads(token, salt=CHALLENGE_SALT)
        self.assertEqual(decoded, {'salt': salt, 'difficulty': 4})

    def test_defaults_to_the_configured_difficulty(self):
        with self.settings(NGPHYLO_POW_CAPTCHA_DIFFICULTY=7):
            _, difficulty, _ = make_challenge()
        self.assertEqual(difficulty, 7)

    def test_two_challenges_get_different_salts(self):
        salt1, _, _ = make_challenge()
        salt2, _, _ = make_challenge()
        self.assertNotEqual(salt1, salt2)


class SolveChallengeTest(TestCase):

    def test_solution_actually_satisfies_the_difficulty(self):
        salt, difficulty, _ = make_challenge(difficulty=4)
        nonce = solve_challenge(salt, difficulty)
        import hashlib
        digest = hashlib.sha256(('%s%s' % (salt, nonce)).encode()).hexdigest()
        self.assertTrue(digest.startswith('0' * difficulty))


class PowCaptchaFormMixinTest(TestCase):
    """
    utils.powcaptcha.PowCaptchaFormMixin, exercised directly through a
    minimal form rather than through surveys.forms.FeedbackForm/
    account.forms.AccountCreationForm (both covered by their own
    app's tests) - this is the one place the mixin's own behavior is
    tested in isolation.
    """

    def test_unbound_form_exposes_a_solvable_challenge(self):
        form = _Form()
        token = form.initial[TOKEN_FIELD]
        self.assertTrue(token)
        attrs = form.fields[TOKEN_FIELD].widget.attrs
        self.assertIn('data-pow-salt', attrs)
        self.assertIn('data-pow-difficulty', attrs)
        decoded = signing.loads(token, salt=CHALLENGE_SALT)
        self.assertEqual(decoded['salt'], attrs['data-pow-salt'])
        self.assertEqual(decoded['difficulty'], attrs['data-pow-difficulty'])

    def test_a_correct_solution_validates(self):
        unbound = _Form()
        proof = pow_proof_for_form(unbound)
        form = _Form(data=proof)
        self.assertTrue(form.is_valid(), form.errors)

    def test_a_wrong_nonce_fails_validation(self):
        unbound = _Form()
        proof = pow_proof_for_form(unbound)
        proof[NONCE_FIELD] = str(int(proof[NONCE_FIELD]) + 1)
        form = _Form(data=proof)
        self.assertFalse(form.is_valid())
        self.assertIn(NONCE_FIELD, form.errors)

    def test_a_missing_nonce_fails_validation_with_a_distinct_message(self):
        unbound = _Form()
        token = unbound.initial[TOKEN_FIELD]
        form = _Form(data={TOKEN_FIELD: token, NONCE_FIELD: ''})
        self.assertFalse(form.is_valid())
        self.assertIn('wait', form.errors[NONCE_FIELD][0])

    def test_a_tampered_token_fails_with_a_reload_message(self):
        unbound = _Form()
        token = unbound.initial[TOKEN_FIELD] + 'x'
        form = _Form(data={TOKEN_FIELD: token, NONCE_FIELD: '0'})
        self.assertFalse(form.is_valid())
        self.assertIn('reload', form.errors[TOKEN_FIELD][0])
        # The nonce field shouldn't also raise its own, redundant error
        # once the token itself is already invalid.
        self.assertNotIn(NONCE_FIELD, form.errors)

    def test_an_expired_token_fails_validation(self):
        # signing.dumps() stamps its own creation time, so the clock
        # has to be backdated past CHALLENGE_MAX_AGE_SECONDS.
        with patch('django.core.signing.time.time',
                   return_value=time.time() - (CHALLENGE_MAX_AGE_SECONDS + 60)):
            salt, difficulty, token = make_challenge(difficulty=2)
        nonce = solve_challenge(salt, difficulty)
        form = _Form(data={TOKEN_FIELD: token, NONCE_FIELD: str(nonce)})
        self.assertFalse(form.is_valid())
        self.assertIn('reload', form.errors[TOKEN_FIELD][0])

    def test_a_bound_redisplay_after_unrelated_error_keeps_solved_nonce_valid(self):
        # When another field fails validation, the solved token is NOT consumed
        # yet, so fixing the typo and resubmitting succeeds without re-solving.
        cache.clear()
        unbound = _FormWithEmail()
        proof = pow_proof_for_form(unbound)
        bad = _FormWithEmail(data=dict(proof, email='not-an-email'))
        self.assertFalse(bad.is_valid())
        self.assertIn('email', bad.errors)
        self.assertNotIn(TOKEN_FIELD, bad.errors)

        fixed = _FormWithEmail(data=dict(proof, email='ok@example.org'))
        self.assertTrue(fixed.is_valid(), fixed.errors)

    def test_a_consumed_token_cannot_be_replayed(self):
        cache.clear()
        unbound = _Form()
        proof = pow_proof_for_form(unbound)
        first = _Form(data=proof)
        self.assertTrue(first.is_valid(), first.errors)

        replay = _Form(data=proof)
        self.assertFalse(replay.is_valid())
        self.assertIn(TOKEN_FIELD, replay.errors)
        self.assertIn('already been used', replay.errors[TOKEN_FIELD][0])

        # Redisplaying after a PoW error issues a fresh challenge so the
        # browser re-verifies automatically.
        html = replay.pow_layout_html()
        self.assertNotIn('var freshToken = "";', html)

    def test_standalone_verify_pow_data_and_widget(self):
        cache.clear()
        widget = render_pow_widget(id_prefix='wkadv')
        self.assertIn('wkadv_pow_token', widget)
        self.assertIn('wkadv_pow_nonce', widget)
        self.assertIn('hp_check', widget)

        proof = make_pow_proof(difficulty=2)
        ok, err = verify_pow_data(proof, consume=True)
        self.assertTrue(ok, err)

        ok2, err2 = verify_pow_data(proof, consume=True)
        self.assertFalse(ok2)
        self.assertIn('already been used', err2)

        proof_hp = make_pow_proof(difficulty=2)
        proof_hp['hp_check'] = 'http://spam.example'
        ok3, _ = verify_pow_data(proof_hp, consume=True)
        self.assertFalse(ok3)


class RateLimitTest(TestCase):

    def setUp(self):
        cache.clear()
        self.rf = RequestFactory()

    def test_check_rate_limit_blocks_after_cap(self):
        ok1, _, _ = check_rate_limit('test', 'k1', 2, 60)
        ok2, _, _ = check_rate_limit('test', 'k1', 2, 60)
        ok3, _, retry = check_rate_limit('test', 'k1', 2, 60)
        self.assertTrue(ok1)
        self.assertTrue(ok2)
        self.assertFalse(ok3)
        self.assertGreater(retry, 0)

    @override_settings(NGPHYLO_LOGIN_MAX_FAILURES=2,
                       NGPHYLO_LOGIN_MAX_FAILURES_PER_IP=10)
    def test_login_rate_limit_locks_and_clears(self):
        req = self.rf.post('/account/login', REMOTE_ADDR='1.2.3.4')
        self.assertTrue(check_login_rate_limit(req, 'alice')[0])
        record_login_failure(req, 'alice')
        record_login_failure(req, 'alice')
        self.assertFalse(check_login_rate_limit(req, 'alice')[0])
        # Different username from same IP still allowed until per-IP cap
        self.assertTrue(check_login_rate_limit(req, 'bob')[0])
        clear_login_failures(req, 'alice')
        self.assertTrue(check_login_rate_limit(req, 'alice')[0])

    @override_settings(NGPHYLO_FETCHER_RATE_LIMIT_PER_MIN=2)
    def test_fetcher_rate_limit(self):
        req = self.rf.get('/data/fetch/accession', REMOTE_ADDR='5.6.7.8')
        self.assertTrue(check_fetcher_rate_limit(req)[0])
        self.assertTrue(check_fetcher_rate_limit(req)[0])
        ok, retry = check_fetcher_rate_limit(req)
        self.assertFalse(ok)
        self.assertGreater(retry, 0)

    def test_layout_html_embeds_the_configured_concurrency(self):
        form = _Form()
        html = form.pow_layout_html()
        self.assertIn('var concurrency = %d;' % SOLVE_CONCURRENCY, html)
        self.assertIn('id_pow_token', html)
        self.assertIn('id_pow_nonce', html)


class BiofileAlphabetAndRegexTest(TestCase):
    """
    Guards utils/biofile.py after removing Biopython's deprecated
    Bio.Alphabet (replaced by Bio.Data.IUPACData) and fixing the
    mid-pattern (?i) regex rejected by Python 3.11+.
    """

    def test_check_nt_and_check_aa(self):
        from utils import biofile
        self.assertTrue(biofile.check_nt('ACGTNacgt'))
        self.assertTrue(biofile.check_nt('ACGUN'))
        self.assertFalse(biofile.check_nt('MKTLLIFG'))
        self.assertTrue(biofile.check_aa('MKTLLIFG'))
        self.assertFalse(biofile.check_aa('MKT123!'))

    def test_translate_forward_and_reverse(self):
        from utils import biofile
        self.assertEqual(biofile.translate('ATGGCC', 1), 'MA')
        self.assertEqual(biofile.translate('GGCCAT', -1), 'MA')

    def test_newick_clean_strips_bl_ord_id_case_insensitively(self):
        from utils import biofile
        cleaned = biofile.newick_clean('gnl|bl_ord_id|42 seq1 [Homo sapiens]')
        self.assertNotIn('bl_ord_id', cleaned.lower())
        self.assertIn('seq1', cleaned)
        self.assertIn('Homo_sapiens', cleaned)


class ClientIpParsingTest(TestCase):
    """
    Security regression tests for F-03: get_client_ip() must pick the
    right-hand proxy hop (not the spoofable leftmost X-Forwarded-For value),
    validate with ipaddress.ip_address(), and support IPv6 addresses.
    """

    def setUp(self):
        self.rf = RequestFactory()

    @override_settings(NGPHYLO_TRUSTED_PROXY_COUNT=1)
    def test_spoofed_leftmost_xff_is_ignored_in_favor_of_rightmost_hop(self):
        from utils.ip import get_client_ip
        req = self.rf.get(
            '/',
            HTTP_X_FORWARDED_FOR='1.2.3.4, 203.0.113.55',
            REMOTE_ADDR='10.0.0.1',
        )
        self.assertEqual(get_client_ip(req), '203.0.113.55')

    @override_settings(NGPHYLO_TRUSTED_PROXY_COUNT=2)
    def test_two_trusted_proxies_selects_second_from_right(self):
        from utils.ip import get_client_ip
        req = self.rf.get(
            '/',
            HTTP_X_FORWARDED_FOR='1.1.1.1, 198.51.100.7, 10.20.30.40',
            REMOTE_ADDR='10.0.0.1',
        )
        self.assertEqual(get_client_ip(req), '198.51.100.7')

    @override_settings(NGPHYLO_TRUSTED_PROXY_COUNT=0)
    def test_zero_trusted_proxies_ignores_xff_entirely(self):
        from utils.ip import get_client_ip
        req = self.rf.get(
            '/',
            HTTP_X_FORWARDED_FOR='203.0.113.55',
            REMOTE_ADDR='198.51.100.9',
        )
        self.assertEqual(get_client_ip(req), '198.51.100.9')

    @override_settings(NGPHYLO_TRUSTED_PROXY_COUNT=1)
    def test_malformed_xff_falls_back_to_remote_addr(self):
        from utils.ip import get_client_ip
        req = self.rf.get(
            '/',
            HTTP_X_FORWARDED_FOR='not-an-ip-at-all',
            REMOTE_ADDR='198.51.100.12',
        )
        self.assertEqual(get_client_ip(req), '198.51.100.12')

    @override_settings(NGPHYLO_TRUSTED_PROXY_COUNT=1)
    def test_ipv6_address_is_normalized_and_preserved(self):
        from utils.ip import get_client_ip
        req = self.rf.get(
            '/',
            HTTP_X_FORWARDED_FOR='2001:0db8:0000:0000:0000:0000:0000:0001',
            REMOTE_ADDR='10.0.0.1',
        )
        self.assertEqual(get_client_ip(req), '2001:db8::1')


class BuildRedisUrlTest(TestCase):
    """
    Security regression test for F-08/F-10: _build_redis_url() injects
    REDIS_PASSWORD safely and supports isolated cache DB indices.
    """

    def test_injects_password_and_switches_db(self):
        from NGPhylogeny_fr.settings.base import _build_redis_url
        self.assertEqual(
            _build_redis_url('redis://redis:6379/0', password='s3cr@t/pw', db_override=1),
            'redis://:s3cr%40t%2Fpw@redis:6379/1',
        )
        self.assertEqual(
            _build_redis_url('redis://redis:6379/0', password='', db_override=1),
            'redis://redis:6379/1',
        )
