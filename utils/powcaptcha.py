"""
Self-hosted proof-of-work CAPTCHA - a replacement for django-simple-captcha's
distorted-letter image (see CLAUDE.md's "Contact form anti-spam layers": "the
exactly kind of challenge automated solvers handle routinely"). Instead of
asking a human to read an image, the browser has to do real CPU work (brute-
force search a SHA-256 preimage) before the form can be submitted at all.

No external service, no API key, no new Python dependency: `django.core.signing`
issues and verifies a signed, expiring challenge, plain `hashlib` checks the
proof, Django's shared cache records consumed tokens so each solved proof is
strictly single-use (no replay within its validity window), and a small
vendor-free vanilla-JS snippet (native `crypto.subtle.digest`) solves it in the
browser.

Honest limitation, same one every client-side PoW captcha has (ALTCHA
included): a targeted attacker who re-implements the hash loop natively
solves it far faster than a browser can. What this defends against is
mass, naive scripted spam/abuse by giving every submission a real, non-zero
CPU cost; combine with utils.ratelimit for per-IP rate and concurrency limits.

Difficulty was calibrated in headless Chrome (native `crypto.subtle.digest`,
16 concurrent in-flight hashes): difficulty 5 (20 bits, ~1e6 expected attempts)
solves in well under a second up to a few seconds across repeated trials.
"""
import hashlib
import secrets

from django.conf import settings
from django.core import signing
from django.core.cache import cache, caches
from django.core.exceptions import ValidationError
from django.forms import CharField, HiddenInput
from django.utils.html import format_html

from utils.antispam import HONEYPOT_CSS_CLASS, HONEYPOT_FIELD

CHALLENGE_SALT = 'utils.powcaptcha.challenge'
# Long enough for scientists preparing FASTA data / tool parameters on an open
# form tab without getting timed out; single-use cache consumption below ensures
# a longer validity window does not permit token replay.
CHALLENGE_MAX_AGE_SECONDS = 2 * 60 * 60

USED_TOKEN_CACHE_PREFIX = 'pow_used:'

TOKEN_FIELD = 'pow_token'
NONCE_FIELD = 'pow_nonce'

# How many concurrent in-flight crypto.subtle.digest() calls the browser
# keeps outstanding while searching.
SOLVE_CONCURRENCY = 16


def _difficulty():
    return getattr(settings, 'NGPHYLO_POW_CAPTCHA_DIFFICULTY', 5)


def _digest_hex(salt, number):
    return hashlib.sha256(('%s%s' % (salt, number)).encode('utf-8')).hexdigest()


def _used_token_key(token):
    return USED_TOKEN_CACHE_PREFIX + hashlib.sha256(
        str(token).encode('utf-8')).hexdigest()


def _pow_cache():
    return caches['security'] if 'security' in settings.CACHES else cache


def is_token_used(token):
    if not token:
        return False
    return bool(_pow_cache().get(_used_token_key(token)))


def consume_token(token):
    """
    Atomically mark a solved challenge token as consumed for its full
    validity window. Returns True on first use, False if already consumed
    (including under concurrent replay races).
    """
    if not token:
        return False
    return bool(_pow_cache().add(_used_token_key(token), 1, CHALLENGE_MAX_AGE_SECONDS))


def make_challenge(difficulty=None):
    """Returns (salt, difficulty, signed_token) for a fresh challenge."""
    if difficulty is None:
        difficulty = _difficulty()
    salt = secrets.token_hex(16)
    token = signing.dumps({'salt': salt, 'difficulty': difficulty},
                           salt=CHALLENGE_SALT)
    return salt, difficulty, token


def solve_challenge(salt, difficulty):
    """
    A plain-Python reference solver - what the browser's inline script
    does with crypto.subtle.digest(), done here with hashlib instead.
    Used by tests that need a genuinely valid nonce to submit, and as a
    sanity check that server and client agree on the same hash.
    """
    number = 0
    while not _digest_hex(salt, number).startswith('0' * difficulty):
        number += 1
    return number


def make_pow_proof(difficulty=None):
    """
    Test helper: mints and solves a fresh challenge and returns the
    {pow_token: ..., pow_nonce: ...} dict ready to merge into POST data.
    """
    salt, diff, token = make_challenge(difficulty=difficulty)
    nonce = solve_challenge(salt, diff)
    return {TOKEN_FIELD: token, NONCE_FIELD: str(nonce)}


def pow_proof_for_form(form):
    """
    Test helper: given a freshly-instantiated (unbound) form that mixes
    in PowCaptchaFormMixin, solves its challenge and returns the
    {pow_token: ..., pow_nonce: ...} dict to merge into POST data for a
    submission that should pass validation.
    """
    token = form.initial[TOKEN_FIELD]
    attrs = form.fields[TOKEN_FIELD].widget.attrs
    nonce = solve_challenge(attrs['data-pow-salt'], attrs['data-pow-difficulty'])
    return {TOKEN_FIELD: token, NONCE_FIELD: str(nonce)}


def verify_pow_data(data, consume=True, check_honeypot=True):
    """
    Standalone verifier for views that don't route through a single Django
    Form subclass (e.g. multi-form Advanced/Maker workflow submissions,
    A La Carte builder, single-tool execution).

    Returns (ok: bool, error_message: str).
    """
    if check_honeypot and data.get(HONEYPOT_FIELD):
        return False, "We couldn't verify this submission. Please try again."

    token = (data.get(TOKEN_FIELD) or '').strip()
    nonce = (data.get(NONCE_FIELD) or '').strip()
    try:
        challenge = signing.loads(
            token, salt=CHALLENGE_SALT, max_age=CHALLENGE_MAX_AGE_SECONDS)
    except signing.BadSignature:
        return (
            False,
            "Your browser verification expired - please reload the page "
            "and try again.",
        )

    if is_token_used(token):
        return (
            False,
            "This browser verification has already been used - please "
            "reload the page and try again.",
        )

    if not nonce:
        return (
            False,
            "Please wait for the browser verification to finish "
            "(or enable JavaScript) before submitting.",
        )

    if not _digest_hex(challenge['salt'], nonce).startswith(
            '0' * challenge['difficulty']):
        return (
            False,
            "Browser verification failed - please reload the page "
            "and try again.",
        )

    if consume and not consume_token(token):
        return (
            False,
            "This browser verification has already been used - please "
            "reload the page and try again.",
        )

    return True, ''


def _solver_html(token_id, nonce_id, fresh_token='', fresh_salt='',
                 fresh_difficulty=''):
    """
    Renders the status banner and vanilla-JS SHA-256 solver snippet.
    If fresh_token is provided (e.g. a bound form redisplayed after a PoW
    error), the script replaces the stale token/nonce before solving.
    """
    return format_html('''
<div class="pow-captcha-status" id="{token_id}-status">Verifying your browser&hellip;</div>
<script>
(function() {{
    function runPow() {{
    var tokenInput = document.getElementById("{token_id}");
    var nonceInput = document.getElementById("{nonce_id}");
    var statusEl = document.getElementById("{token_id}-status");
    if (!tokenInput || !nonceInput || !statusEl) {{ return; }}
    var freshToken = "{fresh_token}";
    if (freshToken) {{
        tokenInput.value = freshToken;
        tokenInput.setAttribute("data-pow-salt", "{fresh_salt}");
        tokenInput.setAttribute("data-pow-difficulty", "{fresh_difficulty}");
        nonceInput.value = "";
    }}
    var form = tokenInput.closest("form");
    function markReady() {{
        statusEl.textContent = "Verified.";
        statusEl.className = "pow-captcha-status pow-captcha-status-ok";
        if (form) {{
            form.setAttribute("data-pow-ready", "1");
            try {{
                form.dispatchEvent(new CustomEvent("pow:verified", {{ bubbles: true }}));
            }} catch (e) {{}}
        }}
    }}
    // Already solved (e.g. the form was redisplayed after an unrelated
    // validation error) - nothing to do.
    if (nonceInput.value) {{
        markReady();
        return;
    }}
    var submitBtns = form ? Array.prototype.slice.call(
        form.querySelectorAll('button[type="submit"], input[type="submit"]')
    ) : [];
    var disabledByPow = [];
    for (var b = 0; b < submitBtns.length; b++) {{
        if (!submitBtns[b].disabled) {{
            submitBtns[b].disabled = true;
            disabledByPow.push(submitBtns[b]);
        }}
    }}
    if (!window.crypto || !window.crypto.subtle) {{
        statusEl.textContent =
            "Your browser does not support the verification this form needs - please use a modern browser.";
        statusEl.className = "pow-captcha-status pow-captcha-status-error";
        return;
    }}
    var salt = tokenInput.getAttribute("data-pow-salt");
    var difficulty = parseInt(tokenInput.getAttribute("data-pow-difficulty"), 10);
    if (!salt || isNaN(difficulty)) {{
        statusEl.textContent = "Could not verify your browser - please reload the page.";
        statusEl.className = "pow-captcha-status pow-captcha-status-error";
        return;
    }}
    var prefix = new Array(difficulty + 1).join("0");
    var concurrency = {concurrency};
    // Hard ceiling only meant to catch something fundamentally broken rather
    // than ever hang the tab indefinitely.
    var maxAttempts = 50000000;
    function sha256Hex(s) {{
        return crypto.subtle.digest("SHA-256", new TextEncoder().encode(s)).then(function(buf) {{
            return Array.prototype.map.call(new Uint8Array(buf), function(b) {{
                return b.toString(16).padStart(2, "0");
            }}).join("");
        }});
    }}
    function solveFrom(nonce) {{
        var batch = [];
        for (var i = 0; i < concurrency; i++) {{ batch.push(nonce + i); }}
        return Promise.all(batch.map(function(n) {{ return sha256Hex(salt + n); }})).then(function(hashes) {{
            for (var i = 0; i < hashes.length; i++) {{
                if (hashes[i].indexOf(prefix) === 0) {{ return batch[i]; }}
            }}
            if (nonce > maxAttempts) {{ return null; }}
            return solveFrom(nonce + concurrency);
        }});
    }}
    solveFrom(0).then(function(solution) {{
        if (solution === null) {{
            statusEl.textContent = "Could not verify your browser - please reload the page.";
            statusEl.className = "pow-captcha-status pow-captcha-status-error";
            return;
        }}
        nonceInput.value = String(solution);
        for (var i = 0; i < disabledByPow.length; i++) {{
            disabledByPow[i].disabled = false;
        }}
        markReady();
    }});
    }}
    if (document.readyState === "loading") {{
        document.addEventListener("DOMContentLoaded", runPow);
    }} else {{
        runPow();
    }}
}})();
</script>
''',
        token_id=token_id,
        nonce_id=nonce_id,
        fresh_token=fresh_token,
        fresh_salt=fresh_salt,
        fresh_difficulty=fresh_difficulty,
        concurrency=SOLVE_CONCURRENCY,
    )


def render_pow_widget(id_prefix='id', include_honeypot=True):
    """
    Renders a self-contained PoW widget (hidden token/nonce inputs, optional
    CSS-hidden honeypot, status banner, and solver script) for templates whose
    forms are not backed by a single PowCaptchaFormMixin Form subclass.
    """
    salt, difficulty, token = make_challenge()
    token_id = '%s_%s' % (id_prefix, TOKEN_FIELD)
    nonce_id = '%s_%s' % (id_prefix, NONCE_FIELD)
    hp_html = ''
    if include_honeypot:
        hp_html = format_html(
            '<div class="{cls}"><input type="text" name="{name}" '
            'autocomplete="off" tabindex="-1" value=""/></div>',
            cls=HONEYPOT_CSS_CLASS,
            name=HONEYPOT_FIELD,
        )
    inputs_html = format_html(
        '{hp}'
        '<input type="hidden" name="{token_name}" id="{token_id}" '
        'value="{token}" data-pow-salt="{salt}" data-pow-difficulty="{diff}"/>'
        '<input type="hidden" name="{nonce_name}" id="{nonce_id}" value=""/>',
        hp=hp_html,
        token_name=TOKEN_FIELD,
        token_id=token_id,
        token=token,
        salt=salt,
        diff=difficulty,
        nonce_name=NONCE_FIELD,
        nonce_id=nonce_id,
    )
    return format_html('{inputs}{solver}',
                       inputs=inputs_html,
                       solver=_solver_html(token_id, nonce_id))


class PowCaptchaFormMixin:
    """
    Adds the hidden token/nonce fields and their validation to a form -
    same shape as utils.antispam.AntiSpamFormMixin (which this is meant
    to be combined with, not replace): must come before the form's own
    base class in the MRO so its __init__ runs and its clean_* hooks are
    found.
    """

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.fields[TOKEN_FIELD] = CharField(widget=HiddenInput)
        self.fields[NONCE_FIELD] = CharField(
            required=False, max_length=24, widget=HiddenInput)
        if not self.is_bound:
            salt, difficulty, token = make_challenge()
            self.initial[TOKEN_FIELD] = token
            # Not secret - only the signed token above is what verification
            # actually trusts. Exposed here purely so the inline script
            # below knows what to solve.
            self.fields[TOKEN_FIELD].widget.attrs.update({
                'data-pow-salt': salt,
                'data-pow-difficulty': difficulty,
            })

    def pow_layout_html(self):
        """
        A crispy-forms HTML() (or raw template) snippet: the visible
        "verifying" indicator plus the solver script, parameterized with
        this field's own auto id so it finds the right inputs without
        assuming only one form per page.

        If a bound form failed PoW validation (expired, tampered, or already
        used), embeds a fresh challenge so the browser automatically
        re-verifies on redisplay instead of showing a stale "Verified." state.
        """
        token_id = self[TOKEN_FIELD].auto_id
        nonce_id = self[NONCE_FIELD].auto_id
        fresh_token = ''
        fresh_salt = ''
        fresh_difficulty = ''
        if self.is_bound and (
                TOKEN_FIELD in self.errors
                or NONCE_FIELD in self.errors
                or is_token_used(self.data.get(TOKEN_FIELD, ''))):
            fresh_salt, fresh_difficulty, fresh_token = make_challenge()
        return _solver_html(
            token_id,
            nonce_id,
            fresh_token=fresh_token,
            fresh_salt=fresh_salt,
            fresh_difficulty=fresh_difficulty,
        )

    def clean_pow_token(self):
        token = self.cleaned_data.get(TOKEN_FIELD, '')
        try:
            self._pow_challenge = signing.loads(
                token, salt=CHALLENGE_SALT, max_age=CHALLENGE_MAX_AGE_SECONDS)
        except signing.BadSignature:
            raise ValidationError(
                "Your browser verification expired - please reload the "
                "page and try again.")
        if is_token_used(token):
            self._pow_challenge = None
            raise ValidationError(
                "This browser verification has already been used - please "
                "reload the page and try again.")
        return token

    def clean_pow_nonce(self):
        nonce = self.cleaned_data.get(NONCE_FIELD, '')
        challenge = getattr(self, '_pow_challenge', None)
        if challenge is None:
            # clean_pow_token() already raised for this - no need for a
            # second, redundant error.
            return nonce
        if not nonce:
            raise ValidationError(
                "Please wait for the browser verification to finish "
                "(or enable JavaScript) before submitting.")
        if not _digest_hex(challenge['salt'], nonce) \
                .startswith('0' * challenge['difficulty']):
            raise ValidationError(
                "Browser verification failed - please reload the page "
                "and try again.")
        return nonce

    def clean(self):
        cleaned_data = super().clean()
        # Only consume the solved token once the entire form is valid:
        # if an unrelated field had an error, the user can fix it and
        # resubmit with the already-solved proof without waiting again.
        if not self.errors and getattr(self, '_pow_challenge', None) is not None:
            token = cleaned_data.get(TOKEN_FIELD, '')
            if not consume_token(token):
                self.add_error(
                    TOKEN_FIELD,
                    "This browser verification has already been used - please "
                    "reload the page and try again.",
                )
        return cleaned_data
