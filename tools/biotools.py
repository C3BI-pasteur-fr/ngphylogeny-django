"""
Best-effort lookup of bio.tools metadata for a Galaxy Tool.

Used by tools.views.tool_info_json (the /tools/ info modal) to enrich
local Tool metadata (name, version, Galaxy identifier, ToolShed info,
citations) with bio.tools fields (homepage, license, EDAM topics and
operations, documentation links, full description).

Every lookup is cached in Django's cache (both hits and misses) so
repeated opens of a tool's info modal don't hit bio.tools again, and
any network/HTTP error degrades cleanly to None.
"""
import logging
import re

import requests
from django.core.cache import cache

logger = logging.getLogger(__name__)

BIOTOOLS_API_URL = 'https://bio.tools/api/tool/%s/?format=json'
BIOTOOLS_WEB_URL = 'https://bio.tools/%s'
BIOTOOLS_TIMEOUT_SECONDS = 4
BIOTOOLS_CACHE_TTL = 60 * 60 * 24  # 24 hours
_CACHE_MISS_SENTINEL = {'_not_found': True}

# Slugs that collide with an unrelated bio.tools entry (e.g. "tnt" on
# bio.tools is the Bioconductor TnT JS visualization wrapper, not Goloboff's
# parsimony tool TNT, which has no bio.tools entry). Only skipped for
# heuristic candidates - an explicit Galaxy bio.tools xref still wins.
BIOTOOLS_EXCLUDED_HEURISTIC_SLUGS = frozenset({'tnt'})


def extract_galaxy_biotools_xrefs(tool_json):
    """Return any explicit bio.tools identifiers from a Galaxy show_tool dict."""
    if not isinstance(tool_json, dict):
        return []
    xrefs = []
    for xref in tool_json.get('xrefs') or []:
        if not isinstance(xref, dict):
            continue
        ref_type = (xref.get('reftype') or xref.get('type') or '').lower()
        value = (xref.get('value') or '').strip()
        if ref_type == 'bio.tools' and value:
            xrefs.append(value)
    return xrefs


def biotools_candidates(name, id_galaxy, galaxy_xrefs=None):
    """
    Build an ordered, deduplicated list of candidate bio.tools slugs.

    Explicit Galaxy xrefs come first; next come the tool_id and repository
    segments from a ToolShed id_galaxy (e.g.
    toolshed.../repos/owner/repo/tool_id/version), followed by normalized
    forms of the display name.
    """
    raw_candidates = list(galaxy_xrefs or [])
    parts = (id_galaxy or '').split('/')
    if len(parts) >= 5 and parts[1] == 'repos':
        repo, tool_id = parts[3], parts[4]
        for seg in (tool_id, re.sub(r'_shaman$', '', tool_id), repo):
            if seg and seg != 'shaman_tools':
                raw_candidates.append(seg)

    clean_name = (name or '').strip()
    if clean_name:
        slug = re.sub(r'[^a-z0-9]+', '-', clean_name.lower()).strip('-')
        raw_candidates.extend([
            clean_name.lower().replace(' ', '_'),
            slug,
            slug.replace('-', ''),
        ])

    explicit_xrefs = {x.strip().lower() for x in (galaxy_xrefs or []) if x and x.strip()}
    seen = set()
    candidates = []
    for cand in raw_candidates:
        norm = cand.strip().lower()
        if not norm or not re.match(r'^[a-z0-9._-]+$', norm) or norm in seen:
            continue
        if norm in BIOTOOLS_EXCLUDED_HEURISTIC_SLUGS and norm not in explicit_xrefs:
            continue
        seen.add(norm)
        candidates.append(norm)
    return candidates


def _parse_biotools_payload(data):
    biotools_id = data.get('biotoolsID') or ''
    if not biotools_id:
        return None

    topics = []
    seen_topics = set()
    for t in data.get('topic') or []:
        term = (t.get('term') or '').strip()
        if term and term not in seen_topics:
            seen_topics.add(term)
            topics.append({'term': term, 'uri': t.get('uri') or ''})

    operations = []
    seen_ops = set()
    for fn in data.get('function') or []:
        for op in fn.get('operation') or []:
            term = (op.get('term') or '').strip()
            if term and term not in seen_ops:
                seen_ops.add(term)
                operations.append({'term': term, 'uri': op.get('uri') or ''})

    documentation = []
    seen_docs = set()
    for doc in data.get('documentation') or []:
        url = (doc.get('url') or '').strip()
        if url and url not in seen_docs:
            seen_docs.add(url)
            doc_types = doc.get('type') or []
            label = ', '.join(doc_types) if isinstance(doc_types, list) and doc_types else 'Documentation'
            documentation.append({'url': url, 'label': label})

    return {
        'id': biotools_id,
        'url': BIOTOOLS_WEB_URL % biotools_id,
        'name': data.get('name') or biotools_id,
        'description': (data.get('description') or '').strip(),
        'homepage': (data.get('homepage') or '').strip(),
        'license': (data.get('license') or '').strip(),
        'maturity': (data.get('maturity') or '').strip(),
        'topics': topics,
        'operations': operations,
        'documentation': documentation,
    }


def fetch_biotools_info(tool, galaxy_xrefs=None):
    """
    Fetch and cache bio.tools metadata for a Tool instance, or None if no
    matching bio.tools entry exists or bio.tools is unreachable.
    """
    cache_key = 'tools:biotools:v2:%s' % tool.id_galaxy
    cached = cache.get(cache_key)
    if cached is not None:
        return None if cached == _CACHE_MISS_SENTINEL else cached

    candidates = biotools_candidates(tool.name, tool.id_galaxy, galaxy_xrefs=galaxy_xrefs)
    result = None
    had_network_error = False

    for slug in candidates:
        try:
            resp = requests.get(
                BIOTOOLS_API_URL % slug,
                timeout=BIOTOOLS_TIMEOUT_SECONDS,
                headers={'Accept': 'application/json'},
            )
        except requests.exceptions.RequestException as exc:
            logger.warning("bio.tools lookup failed for %s (%s): %s", tool.name, slug, exc)
            had_network_error = True
            break

        if resp.status_code == 200:
            try:
                parsed = _parse_biotools_payload(resp.json())
            except ValueError:
                parsed = None
            if parsed:
                result = parsed
                break
        elif resp.status_code != 404:
            had_network_error = True
            break

    # Cache hits for 24h; cache clean 404 misses too so we don't re-probe
    # tools that aren't in bio.tools, but don't cache transient network errors.
    if result is not None:
        cache.set(cache_key, result, BIOTOOLS_CACHE_TTL)
    elif not had_network_error:
        cache.set(cache_key, _CACHE_MISS_SENTINEL, BIOTOOLS_CACHE_TTL)

    return result
