import ipaddress

from django.conf import settings


def _normalize_ip(raw):
    text = (raw or '').strip()
    if not text:
        return ''
    try:
        return str(ipaddress.ip_address(text))
    except ValueError:
        return ''


def get_client_ip(request):
    """
    Returns the client IP address for the given HttpRequest.

    Behind reverse proxies (e.g. Kubernetes NGINX Ingress), proxies append
    the true peer IP to the right-hand side of X-Forwarded-For. Reading the
    leftmost element would allow trivial spoofing by sending a forged
    X-Forwarded-For header. Instead, walk NGPHYLO_TRUSTED_PROXY_COUNT hops
    from the right (set to 0 when not behind a trusted proxy) and validate
    the result with ipaddress.ip_address().
    """
    if request is None:
        return ''
    trusted_proxies = getattr(settings, 'NGPHYLO_TRUSTED_PROXY_COUNT', 1)
    x_forwarded_for = request.META.get('HTTP_X_FORWARDED_FOR')
    if trusted_proxies and trusted_proxies > 0 and x_forwarded_for:
        parts = [p.strip() for p in x_forwarded_for.split(',') if p.strip()]
        if parts:
            idx = max(0, len(parts) - int(trusted_proxies))
            candidate = _normalize_ip(parts[idx])
            if candidate:
                return candidate
    return _normalize_ip(request.META.get('REMOTE_ADDR'))
