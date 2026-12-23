import os

from django.core.exceptions import ImproperlyConfigured

from .base import *  # noqa: F401,F403
from .base import _DEV_INSECURE_SECRET_KEY

DEBUG = False

# Fail closed in production if NGPHYLO_SECRET_KEY is missing, weak, or left
# at the public dev fallback committed in settings/base.py.
_env_secret = (os.environ.get('NGPHYLO_SECRET_KEY') or '').strip()
if (not _env_secret
        or _env_secret == _DEV_INSECURE_SECRET_KEY
        or len(_env_secret) < 32):
    raise ImproperlyConfigured(
        "NGPHYLO_SECRET_KEY must be set to a strong random value (>=32 chars) "
        "when running with NGPhylogeny_fr.settings.prod."
    )
SECRET_KEY = _env_secret

# Set when deployed behind a TLS-terminating reverse proxy (e.g. Caddy /
# Kubernetes Ingress) - see SECURE_PROXY_SSL_HEADER in base.py.
NGPHYLO_HTTPS_HOST = (os.environ.get('NGPHYLO_HTTPS_HOST') or '').strip()

# Restrict ALLOWED_HOSTS in production to prevent Host header injection
# (e.g. password-reset link poisoning and forged build_absolute_uri() links).
_allowed_hosts = [
    h.strip() for h in os.environ.get('NGPHYLO_ALLOWED_HOSTS', '').split(',')
    if h.strip()
]
if NGPHYLO_HTTPS_HOST and NGPHYLO_HTTPS_HOST not in _allowed_hosts:
    _allowed_hosts.append(NGPHYLO_HTTPS_HOST)
_pod_ip = (os.environ.get('NGPHYLO_POD_IP') or '').strip()
if _pod_ip and _pod_ip not in _allowed_hosts:
    _allowed_hosts.append(_pod_ip)
ALLOWED_HOSTS = _allowed_hosts or ['localhost', '127.0.0.1']

if NGPHYLO_HTTPS_HOST:
    CSRF_TRUSTED_ORIGINS = ['https://' + NGPHYLO_HTTPS_HOST]
    SESSION_COOKIE_SECURE = True
    CSRF_COOKIE_SECURE = True
    SECURE_HSTS_SECONDS = int(
        os.environ.get('NGPHYLO_HSTS_SECONDS') or '31536000')
    SECURE_HSTS_INCLUDE_SUBDOMAINS = False
