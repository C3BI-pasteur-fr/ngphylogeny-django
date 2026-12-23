import json
import re
import time
import requests

from django.core.cache import cache

from utils.biofile import sanitize_fasta_id

ACCESSION_RE = re.compile(r'^[A-Za-z0-9][A-Za-z0-9._-]{1,40}$')
UNIPROT_RE = re.compile(
    r'^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$'
    r'|^[A-Z0-9]{1,6}_[A-Z0-9]{3,5}$',
    re.IGNORECASE,
)
ORTHODB_GROUP_RE = re.compile(r'^\d+at\d+$')

REQUEST_TIMEOUT = 8
FETCH_DEADLINE_SECONDS = 12
MAX_RESPONSE_BYTES = 5 * 1024 * 1024
CACHE_TTL = 60 * 60  # 1 hour
MAX_ACCESSIONS = 20
MAX_ORTHODB_SEQS = 150
USER_AGENT = 'NGPhylogeny.fr/1.0 (https://ngphylogeny.fr)'


def _http_get(url, params=None, timeout=REQUEST_TIMEOUT):
    resp = requests.get(
        url,
        params=params,
        timeout=timeout,
        headers={'User-Agent': USER_AGENT},
        stream=True,
    )
    chunks = []
    total = 0
    try:
        for chunk in resp.iter_content(chunk_size=65536):
            if not chunk:
                continue
            total += len(chunk)
            if total > MAX_RESPONSE_BYTES:
                raise requests.RequestException("Upstream response exceeded size limit.")
            chunks.append(chunk)
        resp._content = b''.join(chunks)
    finally:
        resp.close()
    return resp


def _fetch_uniprot_fasta(acc):
    resp = _http_get(f'https://rest.uniprot.org/uniprotkb/{acc}.fasta')
    if resp.status_code == 200 and resp.text.lstrip().startswith('>'):
        return resp.text.strip()
    return None


def _fetch_ncbi_fasta(acc):
    for db in ('nuccore', 'protein'):
        resp = _http_get(
            'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',
            params={'db': db, 'id': acc, 'rettype': 'fasta', 'retmode': 'text'},
        )
        if resp.status_code == 200 and resp.text.lstrip().startswith('>'):
            return resp.text.strip()
    return None


def fetch_single_accession(acc):
    """Fetch a single accession from UniProt or NCBI E-utilities (cached)."""
    acc = (acc or '').strip()
    if not ACCESSION_RE.match(acc):
        return None
    cache_key = f'seqfetch:acc:v1:{acc}'
    cached = cache.get(cache_key)
    if cached is not None:
        return cached or None

    fasta = None
    try:
        if UNIPROT_RE.match(acc):
            fasta = _fetch_uniprot_fasta(acc) or _fetch_ncbi_fasta(acc)
        else:
            fasta = _fetch_ncbi_fasta(acc) or _fetch_uniprot_fasta(acc)
    except requests.RequestException:
        return None

    cache.set(cache_key, fasta or '', CACHE_TTL)
    return fasta


def fetch_accessions(raw_query, max_items=MAX_ACCESSIONS):
    """Parse a comma/space/newline list of accessions and return combined FASTA."""
    tokens = [t.strip() for t in re.split(r'[\s,;]+', raw_query or '') if t.strip()]
    # Deduplicate preserving order
    seen = set()
    unique = []
    for tok in tokens:
        if tok not in seen:
            seen.add(tok)
            unique.append(tok)

    truncated = len(unique) > max_items
    unique = unique[:max_items]

    fastas = []
    fetched = []
    not_found = []
    deadline = time.monotonic() + FETCH_DEADLINE_SECONDS
    for acc in unique:
        if not ACCESSION_RE.match(acc):
            not_found.append(acc)
            continue
        if time.monotonic() > deadline:
            truncated = True
            not_found.append(acc)
            continue
        res = fetch_single_accession(acc)
        if res:
            fastas.append(res)
            fetched.append(acc)
        else:
            not_found.append(acc)

    return {
        'fasta': '\n'.join(fastas) + ('\n' if fastas else ''),
        'fetched': fetched,
        'not_found': not_found,
        'truncated': truncated,
    }


def _resolve_taxonomy_level(level_text):
    """Resolve a taxonomy name (e.g. 'Primates') or numeric taxid to a taxid string."""
    level_text = (level_text or '').strip()
    if not level_text:
        return None, ''
    if level_text.isdigit():
        return level_text, level_text

    cache_key = f'seqfetch:tax:v1:{level_text.lower()}'
    cached = cache.get(cache_key)
    if cached is not None:
        return cached

    taxid = None
    label = level_text
    try:
        resp = _http_get(
            'https://data.orthodb.org/current/taxonomy',
            params={'query': level_text},
        )
        if resp.status_code == 200:
            payload = resp.json()
            data = payload.get('data') or payload
            if isinstance(data, list) and data:
                first = data[0]
                if isinstance(first, dict) and first.get('id'):
                    taxid = str(first['id'])
                    label = first.get('name') or label
            elif isinstance(data, dict) and data.get('id'):
                taxid = str(data['id'])
                label = data.get('name') or label
    except (requests.RequestException, ValueError):
        pass

    if not taxid:
        try:
            resp = _http_get(
                'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',
                params={'db': 'taxonomy', 'term': f'{level_text}[Scientific Name]', 'retmode': 'json'},
            )
            if resp.status_code == 200:
                ids = (resp.json().get('esearchresult') or {}).get('idlist') or []
                if ids:
                    taxid = str(ids[0])
        except (requests.RequestException, ValueError):
            pass

    if taxid:
        cache.set(cache_key, (taxid, label), CACHE_TTL)
    return taxid, label


def search_orthodb_groups(query, level='', limit=12):
    """Search OrthoDB orthologous groups by gene/protein name and optional taxonomy level."""
    query = (query or '').strip()
    if not query:
        return {'groups': [], 'resolved_level': '', 'error': 'Please enter a gene or protein name.'}

    taxid, level_label = _resolve_taxonomy_level(level)
    if level.strip() and not taxid:
        return {
            'groups': [],
            'resolved_level': '',
            'error': f'Could not resolve taxonomy level "{level.strip()}". Try a scientific name (e.g. Primates, Vertebrata) or NCBI TaxID.',
        }

    params = {'query': query, 'limit': min(max(int(limit), 1), 25)}
    if taxid:
        params['level'] = taxid

    cache_key = f'seqfetch:odbsearch:v1:{query.lower()}:{taxid or ""}:{params["limit"]}'
    cached = cache.get(cache_key)
    if cached is not None:
        return cached

    try:
        resp = _http_get('https://data.orthodb.org/current/search', params=params)
        if resp.status_code != 200:
            return {'groups': [], 'resolved_level': level_label, 'error': f'OrthoDB returned HTTP {resp.status_code}.'}
        payload = resp.json()
    except (requests.RequestException, ValueError) as exc:
        return {'groups': [], 'resolved_level': level_label, 'error': f'Could not query OrthoDB: {exc}'}

    groups = []
    bigdata = payload.get('bigdata') or []
    if isinstance(bigdata, list) and bigdata:
        for item in bigdata[:params['limit']]:
            if not isinstance(item, dict) or not item.get('id'):
                continue
            prof = item.get('phyletic_profile') or {}
            groups.append({
                'id': str(item['id']),
                'name': item.get('name') or str(item['id']),
                'level_name': item.get('level_name') or level_label or '',
                'species_count': prof.get('species_count') or item.get('species_count'),
                'gene_count': prof.get('gene_count') or item.get('gene_count'),
            })
    else:
        deadline = time.monotonic() + FETCH_DEADLINE_SECONDS
        for gid in (payload.get('data') or [])[:params['limit']]:
            gid_str = str(gid)
            if not ORTHODB_GROUP_RE.match(gid_str):
                continue
            ginfo = {'id': gid_str, 'name': gid_str, 'level_name': level_label or '', 'species_count': None, 'gene_count': None}
            if time.monotonic() <= deadline:
                try:
                    gr = _http_get('https://data.orthodb.org/current/group', params={'id': gid_str}, timeout=5)
                    if gr.status_code == 200:
                        gd = (gr.json().get('data') or {})
                        if isinstance(gd, dict):
                            ginfo['name'] = gd.get('name') or gid_str
                            ginfo['level_name'] = gd.get('level_name') or ginfo['level_name']
                            prof = gd.get('phyletic_profile') or {}
                            ginfo['species_count'] = prof.get('species_count')
                            ginfo['gene_count'] = prof.get('gene_count')
                except (requests.RequestException, ValueError):
                    pass
            groups.append(ginfo)

    result = {'groups': groups, 'resolved_level': level_label or '', 'error': ''}
    cache.set(cache_key, result, CACHE_TTL)
    return result


def parse_orthodb_fasta(raw_fasta, one_per_species=True, max_seqs=60):
    """
    Parse OrthoDB FASTA output, optionally keeping one sequence per species
    and producing clean Newick-safe headers (Species_name_geneId).
    """
    max_seqs = min(max(int(max_seqs), 1), MAX_ORTHODB_SEQS)
    records = []
    cur_header = None
    cur_lines = []
    for line in (raw_fasta or '').splitlines():
        if line.startswith('>'):
            if cur_header is not None:
                records.append((cur_header, ''.join(cur_lines)))
            cur_header = line[1:].strip()
            cur_lines = []
        elif cur_header is not None:
            stripped = line.strip()
            if stripped:
                cur_lines.append(stripped)
    if cur_header is not None:
        records.append((cur_header, ''.join(cur_lines)))

    total_in_group = len(records)
    seen_species = set()
    seen_ids = set()
    out_chunks = []

    for header, seq in records:
        if not seq:
            continue
        parts = header.split(None, 1)
        gene_id = parts[0] if parts else 'seq'
        rest = parts[1] if len(parts) > 1 else ''
        species_key = gene_id.split('_')[0] if '_' in gene_id else gene_id
        org_name = ''
        if rest.startswith('{'):
            try:
                meta = json.loads(rest)
                if isinstance(meta, dict):
                    org_name = meta.get('organism_name') or ''
                    if meta.get('organism_taxid'):
                        species_key = str(meta['organism_taxid'])
            except ValueError:
                pass
        if one_per_species and species_key in seen_species:
            continue
        seen_species.add(species_key)

        base_name = f'{org_name}_{gene_id}' if org_name else gene_id
        clean_id = sanitize_fasta_id(base_name)
        if clean_id in seen_ids:
            suffix = 2
            while f'{clean_id}_{suffix}' in seen_ids:
                suffix += 1
            clean_id = f'{clean_id}_{suffix}'
        seen_ids.add(clean_id)

        # Wrap sequence at 60 chars
        wrapped = '\n'.join(seq[i:i + 60] for i in range(0, len(seq), 60))
        out_chunks.append(f'>{clean_id}\n{wrapped}')
        if len(out_chunks) >= max_seqs:
            break

    return {
        'fasta': '\n'.join(out_chunks) + ('\n' if out_chunks else ''),
        'count': len(out_chunks),
        'total_in_group': total_in_group,
        'truncated': total_in_group > len(out_chunks),
    }


def fetch_orthodb_fasta(group_id, one_per_species=True, max_seqs=60):
    """Fetch FASTA sequences for a specific OrthoDB orthologous group."""
    group_id = (group_id or '').strip()
    if not ORTHODB_GROUP_RE.match(group_id):
        return {'fasta': '', 'count': 0, 'total_in_group': 0, 'truncated': False, 'error': 'Invalid OrthoDB group ID.'}

    cache_key = f'seqfetch:odbfasta:v1:{group_id}'
    raw_fasta = cache.get(cache_key)
    if raw_fasta is None:
        try:
            resp = _http_get('https://data.orthodb.org/current/fasta', params={'id': group_id}, timeout=20)
            if resp.status_code != 200:
                return {
                    'fasta': '', 'count': 0, 'total_in_group': 0, 'truncated': False,
                    'error': f'OrthoDB returned HTTP {resp.status_code} (it rate-limits to 1 req/s — try again in a moment).',
                }
            raw_fasta = resp.text
            cache.set(cache_key, raw_fasta, CACHE_TTL)
        except requests.RequestException as exc:
            return {'fasta': '', 'count': 0, 'total_in_group': 0, 'truncated': False, 'error': f'Could not fetch FASTA from OrthoDB: {exc}'}

    res = parse_orthodb_fasta(raw_fasta, one_per_species=one_per_species, max_seqs=max_seqs)
    res['error'] = ''
    return res
