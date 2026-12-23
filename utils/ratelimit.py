"""
Lightweight, cache-backed per-IP rate limiting and active-job concurrency
caps for NGPhylogeny.fr.

Uses Django's configured shared cache (DatabaseCache in settings/base.py,
shared across all uWSGI workers and pods) plus WorkspaceHistory.source_ip
for active-job concurrency - zero extra dependencies and zero DB migrations.
"""
import hashlib
import time

from django.conf import settings
from django.core.cache import cache, caches

from utils.ip import get_client_ip

RATE_LIMIT_CACHE_PREFIX = 'rl:'


def _rl_cache():
    return caches['security'] if 'security' in settings.CACHES else cache


def client_ip(request):
    raw = get_client_ip(request) if request is not None else ''
    return (raw or 'unknown').strip()


def _bucket(window_seconds, now=None):
    if now is None:
        now = time.time()
    bucket = int(now // window_seconds)
    retry_after = max(1, int((bucket + 1) * window_seconds - now))
    return bucket, retry_after


def _cache_key(scope, key, bucket):
    digest = hashlib.sha256(str(key).encode('utf-8')).hexdigest()[:32]
    return '%s%s:%s:%d' % (RATE_LIMIT_CACHE_PREFIX, scope, digest, bucket)


def _increment_counter(ck, timeout):
    c = _rl_cache()
    if c.add(ck, 1, timeout):
        return 1
    try:
        return c.incr(ck)
    except ValueError:
        c.set(ck, 1, timeout)
        return 1


def check_rate_limit(scope, key, limit, window_seconds, increment=True):
    """
    Fixed-window rate limit check.
    Returns (allowed: bool, current_count: int, retry_after_seconds: int).
    """
    if not getattr(settings, 'NGPHYLO_RATE_LIMITS_ENABLED', True) or limit <= 0:
        return True, 0, 0
    bucket, retry_after = _bucket(window_seconds)
    ck = _cache_key(scope, key, bucket)
    count = int(_rl_cache().get(ck) or 0)
    if count >= limit:
        return False, count, retry_after
    if increment:
        count = _increment_counter(ck, window_seconds + 5)
    return True, count, retry_after


def record_rate_limit_hit(scope, key, window_seconds):
    if not getattr(settings, 'NGPHYLO_RATE_LIMITS_ENABLED', True):
        return 0
    bucket, _ = _bucket(window_seconds)
    ck = _cache_key(scope, key, bucket)
    return _increment_counter(ck, window_seconds + 5)


def reset_rate_limit(scope, key, window_seconds):
    bucket, _ = _bucket(window_seconds)
    _rl_cache().delete(_cache_key(scope, key, bucket))


# --- Login brute-force protection -------------------------------------------

def _login_window():
    return getattr(settings, 'NGPHYLO_LOGIN_RATE_WINDOW_SECONDS', 15 * 60)


def check_login_rate_limit(request, username=''):
    ip = client_ip(request)
    window = _login_window()
    max_per_ip = getattr(settings, 'NGPHYLO_LOGIN_MAX_FAILURES_PER_IP', 20)
    ok_ip, _, retry_ip = check_rate_limit(
        'login_ip', ip, max_per_ip, window, increment=False)
    if not ok_ip:
        return False, retry_ip
    uname = (username or '').strip().lower()
    if uname:
        max_per_pair = getattr(settings, 'NGPHYLO_LOGIN_MAX_FAILURES', 10)
        ok_pair, _, retry_pair = check_rate_limit(
            'login_pair', '%s|%s' % (ip, uname), max_per_pair, window,
            increment=False)
        if not ok_pair:
            return False, retry_pair
    return True, 0


def record_login_failure(request, username=''):
    ip = client_ip(request)
    window = _login_window()
    record_rate_limit_hit('login_ip', ip, window)
    uname = (username or '').strip().lower()
    if uname:
        record_rate_limit_hit('login_pair', '%s|%s' % (ip, uname), window)


def clear_login_failures(request, username=''):
    ip = client_ip(request)
    window = _login_window()
    uname = (username or '').strip().lower()
    if uname:
        reset_rate_limit('login_pair', '%s|%s' % (ip, uname), window)


# --- Password reset rate limit ----------------------------------------------

def check_password_reset_rate_limit(request):
    ip = client_ip(request)
    limit = getattr(settings, 'NGPHYLO_PASSWORD_RESET_MAX_PER_WINDOW', 5)
    window = getattr(settings, 'NGPHYLO_PASSWORD_RESET_WINDOW_SECONDS', 15 * 60)
    ok, _, retry_after = check_rate_limit(
        'pw_reset', ip, limit, window, increment=True)
    return ok, retry_after


# --- Compute submission quota (workflows, tools, BLAST) ---------------------

def check_submission_quota(request):
    """
    Enforces per-IP active-job concurrency and hourly submission rate caps.
    Staff/superusers are exempt. Returns (allowed: bool, error_message: str).
    """
    if not getattr(settings, 'NGPHYLO_RATE_LIMITS_ENABLED', True):
        return True, ''
    user = getattr(request, 'user', None)
    if user is not None and getattr(user, 'is_authenticated', False) and (
            getattr(user, 'is_staff', False) or getattr(user, 'is_superuser', False)):
        return True, ''

    ip = client_ip(request)
    max_concurrent = getattr(
        settings, 'NGPHYLO_MAX_CONCURRENT_JOBS_PER_IP', 10)
    if max_concurrent > 0 and ip and ip != 'unknown':
        from workspace.models import WorkspaceHistory
        active_count = WorkspaceHistory.objects.filter(
            source_ip=ip, monitored=True, finished=False, deleted=False,
        ).count()
        if active_count >= max_concurrent:
            return (
                False,
                "You currently have %d analyses running (limit: %d concurrent "
                "analyses per IP). Please wait for a running job to finish "
                "before submitting another." % (active_count, max_concurrent),
            )

    max_per_hour = getattr(settings, 'NGPHYLO_MAX_SUBMISSIONS_PER_HOUR', 30)
    ok, _, retry_after = check_rate_limit(
        'submit_hour', ip, max_per_hour, 3600, increment=False)
    if not ok:
        mins = max(1, (retry_after + 59) // 60)
        return (
            False,
            "Submission rate limit reached (max %d analyses per hour). "
            "Please try again in about %d minute(s)." % (max_per_hour, mins),
        )
    return True, ''


def record_submission(request):
    user = getattr(request, 'user', None)
    if user is not None and getattr(user, 'is_authenticated', False) and (
            getattr(user, 'is_staff', False) or getattr(user, 'is_superuser', False)):
        return
    record_rate_limit_hit('submit_hour', client_ip(request), 3600)


# --- External sequence fetcher AJAX endpoints -------------------------------

def check_fetcher_rate_limit(request):
    ip = client_ip(request)
    limit = getattr(settings, 'NGPHYLO_FETCHER_RATE_LIMIT_PER_MIN', 60)
    ok, _, retry_after = check_rate_limit(
        'seqfetch', ip, limit, 60, increment=True)
    return ok, retry_after
