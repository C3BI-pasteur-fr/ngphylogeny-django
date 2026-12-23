# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

NGPhylogeny.fr is a Django front-end for phylogenetics analysis. **It does no
bioinformatics computation itself** — it's an orchestration/UI layer that
drives a separate **Galaxy server** (via the `bioblend` API client) to run
the actual tools (alignment, tree building, bootstrapping, BLAST, etc.). Any
change to a workflow, tool run, or job-status feature usually means tracing
through both this Django app *and* what it's asking the Galaxy server to do
— there's no local execution to fall back on for understanding behavior.

## Commands

Stack: Python 3.13, Django 6.1, Celery 5 + Redis.

```bash
# Install deps (setuptools needed when building uwsgi from sdist on Python 3.12+)
pip install setuptools
pip install -r requirements.txt

# Local dev DB: sqlite unless NGPHYLO_DATABASE_HOST is set (see settings/local.py)
python manage.py makemigrations   # migrations are NOT committed to git - see below
python manage.py migrate
python manage.py createcachetable
python manage.py runserver

# Tests (a tests.py per app, plus utils/ and NGPhylogeny_fr/)
python manage.py test
python manage.py test data.tests.StaticPagesSmokeTest.test_pages_return_200   # single test

# Lint (matches CI exactly - narrow on purpose, this is a legacy codebase)
flake8 --select=E9,F63,F7,F82 --exclude=migrations .

# DJANGO_SETTINGS_MODULE defaults to NGPhylogeny_fr.settings.local (see manage.py);
# production (wsgi.py) uses NGPhylogeny_fr.settings.prod instead.
```

GitLab CI (`.gitlab-ci.yml`) runs exactly `flake8` then
`makemigrations && migrate && check && test` on `python:3.13-bookworm`,
then `build` and the deploy jobs (see "Kubernetes deployment" below).
Keep CI's apt commands on separate lines: in an `&&` chain, a failing
`apt-get update` doesn't fail the job, which is how it failed unnoticed
back when the image was on EOL Debian buster.

### One-time / operational management commands

These aren't used in normal dev loops but are how the app gets linked to a
Galaxy server and populated with tools/workflows (see `docker/init.sh` for
the full bootstrap sequence used in Docker):

```bash
python manage.py creategalaxyserver --url=http://url_galaxy:port --activate
python manage.py addgalaxykey --user <username> --galaxyurl <url> --galaxykey <key>
python manage.py importtools --galaxyurl=<url> --query="phylogeny" --flags=toolflags.txt --inputfields=toolfields.txt
python manage.py import_links --linkfile=toollinks.txt
python manage.py importworkflows --galaxyurl=<url> --wfnamefile=wfnames.txt
```

## Architecture

### Migrations are not committed

`.gitignore` excludes `*/migrations/0*.py` (only `migrations/__init__.py` is
tracked). `docker/init.sh` runs `makemigrations` fresh on every container
start (see "Docker" below). Don't expect `git log` on a migrations
directory to tell you anything, and always run `makemigrations` before
`migrate` in a fresh checkout.

### App responsibilities

- **`galaxy`** — `Server` (a configured Galaxy instance; `current=True` marks
  the one actually used — enforced as a singleton in `Server.save()`) and
  `GalaxyUser` (per-Django-user Galaxy API key, with an `anonymous=True` flag
  marking the shared key used for anonymous visitors). `galaxylib.py` wraps
  `bioblend.galaxy.GalaxyInstance`, adding Django-cache-backed GET caching
  (tool and workflow definitions only - see `is_cacheable_url`)
  and a `GalaxyInstanceAnonymous` variant that authenticates via a Galaxy
  session cookie instead of an API key (for anonymous users).
- **`tools`** — mirrors Galaxy's tool definitions locally (`Tool`,
  `ToolInputData`/`ToolOutputData` with EDAM format info, `Citation`,
  `ToolFlag`). `Tool.import_tool_io()` fetches live JSON from the Galaxy API
  to populate these on import. `Tool.can_run_on_data()` enforces
  per-tool size limits (max sequences, bootstrap replicates, etc.) before a
  job is allowed to run.
- **`workflows`** — `Workflow` mirrors a Galaxy workflow. The interesting
  piece is `WorkflowGalaxyFactory` (in `models.py`): given an ordered list of
  `Tool`s, it auto-chains them into Galaxy workflow JSON by matching
  EDAM input/output formats step-to-step, inserting a Galaxy
  `ChangeDatatypeAction` when formats don't quite match. Three submission
  UIs share this machinery: `views/wkoneclick.py` (preconfigured),
  `views/wkadvanced.py` (parametrized), `views/wkmaker.py` (build-your-own,
  drives `WorkflowGalaxyFactory` directly).
- **`workspace`** — `WorkspaceHistory` represents one Galaxy "history" (a
  job run): status, ownership, monitoring state. Celery tasks
  (`workspace/tasks.py`) poll Galaxy for job status and email the user on
  completion.
- **`blast`** — a parallel, mostly self-contained BLAST subsystem (own
  models, Celery tasks, pseudo-MSA construction in `msa.py`) supporting
  either the public NCBI API or an internal Pasteur Galaxy BLAST server
  (`settings.BLASTS` in `settings/base.py` configures both).
- **`data`** — `ExampleFile` plus generic file display/download/upload
  views shared across the other apps.
- **`account`**, **`surveys`** — thin (`account` has no models; it's
  login/API-key management. `surveys` is the feedback form).

### Async: Celery

Queues: `default`, `ncbi_blast`, `monitor` (routed via `CELERY_TASK_ROUTES`
in `settings/base.py`). Periodic jobs (old-history cleanup, BLAST run
monitoring, etc.) are declared in `CELERY_BEAT_SCHEDULE` in that same file —
**not** as `@periodic_task` decorators on the task functions (that API was
removed in Celery 5; the task functions are plain `@shared_task`). All
`CELERY_*` settings are read via
`app.config_from_object('django.conf:settings', namespace='CELERY')` in
`NGPhylogeny_fr/celery.py`, so a setting only takes effect if it has the
`CELERY_` prefix and the correct post-namespace name (e.g.
`CELERY_TASK_DEFAULT_QUEUE`, not `CELERY_DEFAULT_QUEUE`).

### Settings split

`NGPhylogeny_fr/settings/{base,local,prod}.py`. `DATABASES` lives in
`base.py` (env-var-based: `NGPHYLO_DATABASE_*` if `NGPHYLO_DATABASE_HOST` is
set, sqlite fallback otherwise) so both `local.py` and `prod.py` inherit the
same logic via `from .base import *`. `local.py` (the default — see
`manage.py`) additionally sets `DEBUG=True`; `prod.py` (used by `wsgi.py`)
sets `DEBUG=False`. Custom error templates (`templates/500.html` etc.) only
ever render when `DEBUG=False` — Django always shows the interactive
traceback otherwise, regardless of what templates exist, so reproducing a
production-looking error page locally means running with
`DJANGO_SETTINGS_MODULE=NGPhylogeny_fr.settings.prod`, not `.local`.

### `dictsort` doesn't call methods

Django 3.1 hardened `dictsort`/`dictsortreversed` to stop auto-calling
methods in a lookup chain (`"foo.bar.baz"` where an intermediate step is a
method, e.g. a related-manager's `.first()`) — unlike normal template
variable resolution, which still auto-calls. A filter argument like
`dictsort:"toolflag_set.first.verbose_name"` will now silently resolve to
`""` instead of raising, so a `{% regroup %}`/`{% for %}` over it just
renders as empty — no error, no page-load failure, easy to miss entirely
unless the list actually has data (`tools/views.py`'s `ToolListView` hit
this rendering as a permanently-empty tools page; see git history for the
fix — precompute the value as a plain attribute in the view instead of
relying on dictsort to call anything).

### Code paths only a real Galaxy run exercises

A full local Galaxy setup (any current version — verified against Galaxy
25.1, tools/workflows from `NGPhylogeny_fr_galaxytools` installed via its
`tool_conf.xml` + conda auto-install) surfaced three more Python 2→3 bugs
that `manage.py check`/`test` and synthetic bioblend calls never touch,
because they only trigger when a real workflow actually runs end to end:
- `requires_system_checks = True` (a bare bool) in `creategalaxyserver`,
  `addgalaxykey`, `importtools`, `importworkflows` — Django 4.x requires a
  list/tuple or the `'__all__'` sentinel here, not a bool. These commands
  are how a Galaxy server gets linked to the app at all (see the commands
  above), so this broke silently through every earlier phase.
- `Tool.import_tools()`'s citation text used to round-trip through
  `.encode('iso-8859-1').decode('utf8')` — a Python 2-era fix for a
  `requests`/`json` mojibake quirk that doesn't exist under Python 3
  (`requests.json()` already returns correctly-decoded text). Re-applying
  it crashed on any citation with a character outside Latin-1 (en dashes,
  curly quotes — both common in real citations), blocking most tool
  imports.
- `utils/biofile.py`'s `valid_fasta()` passed an uploaded file's binary
  handle straight to `Bio.SeqIO.parse()`. Biopython's `SimpleFastaParser`
  detects EOF by comparing a line to `""` (str), which never matches
  `b""` (bytes) under Python 3 — so parsing any real uploaded fasta file
  crashed with `IndexError` at the true end of the file, every time. Only
  worked in Python 2, where `bytes == str`. Fixed by reading the upload
  fully upfront and parsing through a text `io.StringIO` regardless of
  whether the source yields bytes or str.

With all three fixed, a real "PhyML" oneclick workflow submitted through
the actual UI ran for real against the local Galaxy: upload succeeds,
MAFFT/seqtype-detection/BMGE/PhyML execute as real (conda-installed)
Galaxy jobs. If you're touching upload/import/tool-linking code, don't
trust `manage.py test` alone — these paths need an actual Galaxy to run
against.

### Dependency notes

- **Upgraded to Python 3.13 / Django 6.1.3 / Biopython 1.88 / `bibtexparser`
  2.1.0 / `django-crispy-forms` 2.7 + `crispy-bootstrap5` 2026.9 /
  `bioblend` 1.9.0 / `celery[redis]` 5.7.0** and **Bootstrap 5.3.9 +
  Bootstrap Icons 1.13.2** on 2026-12-02 (see sections at the end of this
  file). The old `biopython==1.70` / `Bio.Alphabet` / Python 3.8 ceiling
  and all Bootstrap 3 / third-party JS/CSS CDNs are gone.
- `django-crispy-forms>=2.0` uses the separate `crispy-bootstrap5`
  package (`INSTALLED_APPS` + `CRISPY_ALLOWED_TEMPLATE_PACKS = "bootstrap5"`).
- `uwsgi==2.0.31` needs `setuptools` installed before `pip install -r
  requirements.txt` when building its sdist on Python 3.12+.
- Renamed `requirement.txt` → `requirements.txt` (2026-12-02) so GitHub's
  dependency graph / Dependabot tracks our actual Python dependencies
  instead of leaving stale alerts frozen against the unrecognized singular
  filename.

### Docker

`docker compose up -d` runs five services from one lean `Dockerfile` (`db`
postgres, `redis`, `web`, `celery-worker`, `celery-beat` — no
nginx/uwsgi/compiled-redis bundled into the image, unlike the pre-2026
deployment). A one-shot `init` service (`docker/init.sh`) runs migrations,
seeds the admin user, and — only if `NGPHYLO_GALAXY_URL`/`NGPHYLO_GALAXY_KEY`
are set — links a Galaxy server and imports its tools/workflows, before
`web`/`celery-*` start (`depends_on: init: condition:
service_completed_successfully`); see that script for the exact command
sequence if reproducing it outside Docker. Verified end to end against a
from-scratch `docker compose up` — see README.md for deploy steps and the
Galaxy-linking env vars.

Two dockerignore gotchas worth knowing if this ever breaks again: unlike
`.gitignore`, a bare pattern in `.dockerignore` (`*.pyc`) only matches at the
build context *root*, not at any depth — nested files need the `**/` prefix
(`**/*.pyc`). And migrations/__init__.py must stay in the build context (only
the generated `0*.py` files are excluded, matching `.gitignore`) — excluding
the whole `*/migrations` directory silently breaks `makemigrations`'
auto-detection for every app that hasn't got a migration yet.

`docker-compose.standalone.yml` is a separate, self-contained alternative
(not an overlay — don't combine the two with `-f`) that also brings up a
Galaxy server itself, for testing entirely from scratch with no pre-existing
Galaxy needed. It requires `NGPhylogeny_fr_galaxytools` cloned as a sibling
directory (`../NGPhylogeny_fr_galaxytools`, override via `GALAXYTOOLS_DIR`)
and chains, via `depends_on` conditions, straight through: Postgres/Galaxy
come up → `galaxy-build-images` (a `docker:27-cli` sidecar with the host
Docker socket mounted, reaching into Galaxy's own container to build the
PhyML-SMS/Noisy combined images by reusing that repo's own
`docker/build-combined-images.sh`) and `galaxy-import-workflows`
(`docker/import_base_workflows.py` in this repo, using bioblend — already a
dependency here — to import the 4 base `.ga` workflows) → this repo's own
`init`. See README.md's "Standalone" section for usage.

### `NGPHYLO_SETTINGS_MODULE` vs `DJANGO_SETTINGS_MODULE` in a prod override

A production override (`docker-compose.prod.yml`, server-side only — see
IFB_CLOUD.md) needs to set `DJANGO_SETTINGS_MODULE` directly, **not**
`NGPHYLO_SETTINGS_MODULE`. The base `docker-compose.yml`'s
`DJANGO_SETTINGS_MODULE: "${NGPHYLO_SETTINGS_MODULE:-NGPhylogeny_fr.settings.local}"`
looks like it's meant to be overridden by setting `NGPHYLO_SETTINGS_MODULE`
in a second `-f` file's `environment:` block — it isn't. That `${...}`
substitution is resolved from the **host's** shell/`.env` at
`docker compose` config-parse time, before any file's `environment:` map
is merged; an override file setting `NGPHYLO_SETTINGS_MODULE` there just
adds an unused env var under that name to the container, while
`DJANGO_SETTINGS_MODULE` itself silently stays whatever the base file's
substitution resolved to (`local` — dev settings, `DEBUG=True` — unless
the host/`.env` happens to also define `NGPHYLO_SETTINGS_MODULE`, which
it won't by default). This ran the real IFB Cloud deployment in `DEBUG=True`
for its entire lifetime, undetected, until it broke something that only
manifests under `settings.prod` (`NGPHYLO_HTTPS_HOST` doesn't even exist
as a setting under `settings.local`, so anything reading it — e.g.
`workspace/emails.py`'s job-completion email link — silently fell back to
a wrong default host instead of raising). Fix in the override: set
`DJANGO_SETTINGS_MODULE: NGPhylogeny_fr.settings.prod` directly.

### `collectstatic` needs a volume shared between `init` and `web`

`docker/init.sh` runs `collectstatic` inside the one-shot `init`
container — but `init` and `web` are separate containers from the same
image, each with their own independent, ephemeral filesystem. Without a
shared volume for `STATIC_ROOT` (`/home/ngphylo/static` — see
`ngphylo-static`/`ngphylo-standalone-static` in `docker-compose.yml`/
`docker-compose.standalone.yml`), the files `init` collects vanish when
it exits, and `web` starts with nothing there. Under `DEBUG=True`
(`settings.local`, the default), this is invisible - Django's dev server
serves static files directly from each app's own `static/` source
directory and never touches `STATIC_ROOT` at all. It only 404s everything
under `STATIC_URL` once `DEBUG=False` (`settings.prod`) actually takes
effect and whitenoise starts serving from `STATIC_ROOT` instead - which is
exactly how this went unnoticed for so long, compounding with the
`DJANGO_SETTINGS_MODULE` bug above (a deployment that never actually ran
`settings.prod` never hit this either).

### Workflow duplicates and the Celery cleanup jobs

Every real OneClick/A La Carte run gives its own Galaxy-side copy of the
workflow it launches (`Workflow.duplicate()` in `workflows/models.py`) —
same name as the base workflow (e.g. `"FastME OneClick"`), fresh Galaxy id,
tracked locally as its own `category='duplicated'` row. Over time, real
usage means Galaxy's `/api/workflows/` list accumulates many entries
sharing the exact same name as the one true base workflow.
`importworkflows` matches by name (`re.search('oneclick', wfname, ...)`),
so it has to explicitly skip any Galaxy id it already knows about under any
category — otherwise it tries to collapse every same-named entry into the
single `category='base'` row via `slug=slugify(wfname)`, and crashes with
`duplicate key value violates unique constraint
"workflows_workflow_id_galaxy_key"` the moment one of those ids already
belongs to an existing `'duplicated'` row. Only surfaced by redeploying
against a real Galaxy that had accumulated enough real workflow runs — see
`ImportWorkflowsCommandTest.test_ignores_per_run_duplicates_sharing_the_same_name`
in `workflows/tests.py`.

The two Celery-beat cleanup jobs that delete old data
(`workspace.tasks.deleteoldgalaxyhistory`, `workflows.tasks.deleteoldgalaxyworkflows`
— `CELERY_BEAT_SCHEDULE` in `settings/base.py`, daily at 2am) call
`deletegalaxyworkflow()`/`deletegalaxyhistory()`, which each swallow their
own Galaxy API exceptions and just log a warning. Both cleanup tasks now
check the actual return value and only mark their Django rows deleted (or
hard-delete them) when the Galaxy-side delete really succeeded — a row that
fails is left `deleted=False` and retried on the next run. This used to be
unconditional: a transient Galaxy failure at exactly 2am made a row look
"cleaned up" in Django forever, since every future run only looks at
`deleted=False` rows, while the actual data could still be sitting on
Galaxy with nothing left to ever notice or retry it. See
`workspace/tests.py`/`workflows/tests.py` for the regression tests. Also
worth remembering: `Workflow.date`'s field default and both tasks' cutoffs
use `django.utils.timezone.now()`, not `datetime.now()` — `USE_TZ=True` is
on, and the naive version is exactly what throws `RuntimeWarning:
DateTimeField Workflow.date received a naive datetime while time zone
support is active` (harmless only by coincidence here, since
`TIME_ZONE='UTC'` matches the container's system clock).

`deleteoldgalaxyworkflows()` used to only delete a duplicated workflow if
it had **zero** associated `WorkspaceHistory` (i.e. created, e.g. the user
opened a submission form, but never actually run), on a 1-day cutoff -
anything that was actually run stayed in Galaxy forever unless its own
specific linked history happened to independently satisfy
`deleteoldgalaxyhistory`'s much narrower conditions (`finished=True`,
14-day cutoff, `workflow` FK actually set) at cleanup time. A real
production dump (`galaxy.pasteur.fr`, years of usage) turned up 832,000+
`category='duplicated'` rows never touched by either task - see
`scripts/cleanup_old_galaxy_workflows.sh` for the one-off bash/curl-based
cleanup this backlog needed (batches through Galaxy's own
`/api/workflows`, oldest-first, since the Django-tracked rows alone don't
reflect what's actually accumulated in Galaxy over that many years).
`deleteoldgalaxyworkflows()` now deletes any non-base workflow past a
7-day cutoff regardless of whether it was ever run - deleting a
workflow's Galaxy *definition* doesn't touch its history's actual data
(datasets/job outputs live in the History, not the Workflow), so there's
no need to wait for that history's own 14-day retention window. This
safely overlaps with `deleteoldgalaxyhistory`'s own per-history workflow
cleanup regardless of which of the two Celery tasks happens to run first
in a given 2am cycle: `w.delete()` here `SET_NULL`s any
`WorkspaceHistory.workflow` FK pointing to it, so `deleteoldgalaxyhistory`
correctly sees `workflow=None` and skips re-deleting anything already
gone if it runs second; if it runs first instead, it already marks the
row `deleted=True` itself, so this task's own `deleted=False` filter
skips it in turn.

**24h staleness cutoff for regular workflow/tool runs**
(`workspace.tasks.WORKFLOW_RUN_STALE_AFTER`) - the same class of gap
`blast.tasks.checkblastruns()`'s own `PASTEUR_RUN_STALE_AFTER` already
covers for BLAST, just never ported over to `updateworkspacestatus()`: a
`WorkspaceHistory` used to stay `finished=False` forever if its Galaxy
jobs got stuck (a hung cluster node, a tool that never returns) -
`launchmonitorworkspaces` just keeps polling it every minute, and
`deleteoldgalaxyhistory` only ever looks at `finished=True` rows (see
above), so nothing ever cleaned it up either. Reference point is
`WorkspaceHistory.created_date`, same choice as `BlastRun.date` for
BLAST.

Once a history's still running/queued past that cutoff,
`cancel_stale_jobs()` calls bioblend's `gi.jobs.get_jobs(history_id=...)`
(one call, not filtered per-state server-side, to keep this endpoint's
own Galaxy load down - see the step-chain section below for why that
matters here) and `cancel_job()` on whatever it finds still
new/queued/running. `cancel_job()` is explicitly a *per-job* operation -
it deletes that job's own not-yet-materialized output dataset, but
every other, already-completed dataset in the same history (earlier
steps that finished fine) is untouched and stays downloadable - a
deliberate choice (confirmed with the user before implementing): a
stuck step shouldn't cost the user results they already have. The
newly-error'd datasets are picked up by `deleteoldgalaxyhistory`'s
normal 14-day cleanup from there, same as any other finished-with-error
history - no separate cleanup path needed.

The still-running/queued dataset *states* are forced to `'error'`
directly in the fetched `history_content` (not inferred by re-fetching
to see how Galaxy itself now represents a cancelled job's dataset) right
before the existing finished/error-detection loop runs - that loop then
naturally computes `finished=True`/`error=True` and fires the existing
job-completion email path unchanged, with no duplicated logic.

Test coverage: `workspace.tests.UpdateWorkspaceStatusStaleRunTest` -
goes through `galaxy_connection()` for real (this is a Celery task, not
a view - `request.galaxy`/`connection_galaxy` don't apply), same
`Server` + anonymous `GalaxyUser` DB fixture pattern established
elsewhere this session, with `HistoryClient.show_history`/
`JobsClient.get_jobs`/`JobsClient.cancel_job` patched directly. Confirms
only the actually-stuck job gets cancelled (not an already-`ok` one in
the same history), the already-`ok` dataset's own state is left alone,
and a history that hasn't hit the cutoff yet is left running untouched.

**`workspace.views.running_jobs_view` (`/workspace/running`, URL name
`running_jobs`) is a live, admin/staff-only page listing everything
currently running** - both `WorkspaceHistory` rows (`monitored=True`,
`finished=False`, `deleted=False`) and `BlastRun` rows (`status` still
`PENDING`/`RUNNING`, `deleted=False`), merged into one list and sorted
oldest-first, so a run approaching or past one of the two staleness
cutoffs above (`WORKFLOW_RUN_STALE_AFTER`/`PASTEUR_RUN_STALE_AFTER`)
surfaces at the top instead of being buried under newer ones. Per row:
name (linking to the history/BLAST detail page), type (`workflow_category`
mapped through `workspace.reports.CATEGORY_LABELS` - the same mapping
the daily report already uses - or, for BLAST, the server+program+status),
created date, runtime (just `now - created_date`, rendered via Python's
own `timedelta.__str__`, no extra dependency), and steps done/running -
counted from `history_content` for workflows (a dataset's own `state`),
or a fixed 0/1 for BLAST (it's not a multi-step pipeline the same way).
Deliberately **not cached** (unlike `daily_report_view`'s 15-minute
cache) - the whole point of this page is a live, up-to-the-moment
picture, not a stale snapshot of what was running a quarter-hour ago.
`history_content_json` is defensively filtered to dict-shaped entries
only, same reasoning as `WorkspaceHistoryObjectMixin.get_context_data`'s
own note on this (a genuinely malformed one shouldn't crash a page that
reads it).

The dataset-table look (card container, color-coded status pills,
line-art SVG icon buttons, fixed action-slot alignment - see the
step-chain section below) moved from being inline in
`history_contents_provenance_ajax.html`'s own `{% block stylesheet %}`
into `assets/css/custom.css` (global, loaded on every page via
`base.html`) once this page needed the exact same look for an unrelated
table, rather than duplicating that CSS a second time - `@keyframes
workflow-step-pulse` moved with it, since `.status-pill-running`'s own
animation depends on it regardless of which page it's used from.

Test coverage: `workspace.tests.RunningJobsViewTest` - same
access-control pattern as `DailyReportViewTest` (anonymous/non-staff
redirected to admin login; a staff user sees the page), plus content
checks that a finished or deleted `WorkspaceHistory`/`BlastRun` never
shows up, that mixed workflow+BLAST rows sort oldest-first together,
and that the done/total step count is correct for a partially-completed
run.

### Graphical step-chain on the history detail page

`templates/workspace/include/history_contents_provenance_ajax.html`
(included by `workspace/history.html`, the `HistoryDetailView` template)
shows a horizontal chain of colored boxes above the existing dataset
table - one box per tool step, green/blue/gray/red for
finished/running/pending/error. Feasible cheaply because the data was
already there: `object.history_content` (kept up to date by
`updateworkspacestatus`, which `WorkspaceHistoryObjectMixin.get_object()`
queues for a run still in progress) already carries each Galaxy dataset's real-time
`state`, and `WorkflowGalaxyFactory` chains tools by matching EDAM
formats step-to-step, so these workflows are strictly linear (no
branches) - a straight left-to-right chain is an accurate
representation, not a simplification. Real Galaxy workflow invocations
too (`gi.workflows.invoke_workflow()`, `workflows/views/generic.py`/
`wkadvanced.py`), not tool-by-tool orchestration - which is what makes
"pending" steps visible at all: Galaxy creates every step's output
dataset (state `new`) up front on invocation, not just the one
currently running, so a not-yet-reached step already exists in
`history_content` before it starts.

Built as an entirely separate JS pass from the table's own tool-name
resolution (same `get_dataset_tool`/`get_tool_name` AJAX endpoints,
called again independently rather than sharing the table's DOM/AJAX
calls) - deliberately not refactored to share one round of calls,
so this addition can't regress the existing (working, somewhat fragile)
table-grouping JS. One real difference from the table: the table sorts
newest-first (`dictsortreversed:"hid"`) to show recent activity at the
top; the chain sorts oldest-first (`dictsort:"hid"`) since a
left-to-right sequence of boxes reads naturally as progress through the
pipeline. Colors reuse `templates/workspace/job_completion_email.html`'s
existing `.status-ok`/`.status-error` palette for consistency.

No test goes through `HistoryDetailView` itself - `galaxy.decorator.
connection_galaxy` (the decorator gating that view) has no mocking
pattern anywhere in this codebase to build a real request/response test
on, and building one from scratch was out of scope for what's
fundamentally a template/JS change. `workspace.tests.
HistoryStepChainTemplateTest` instead renders `workspace/history.html`
directly via `render_to_string()` with a fake object - same approach
`DailyReportTest` already uses to test `render_report_html()` without
going through its own view.

**Partial refresh instead of a full `location.reload()` every 10s.** The
step chain + table (everything that actually changes as a run
progresses) now lives in its own template,
`templates/workspace/include/history_contents_refreshable.html`, `{%
include %}`d once into `history_contents_provenance_ajax.html` inside
`<div id="history-refreshable-region">`. `workspace.views.
HistoryContentRefreshView` (`GET /workspace/history/<id>/refresh`, urls.py
name `history_content_refresh`) renders just that fragment; client-side,
`refresh()` calls jQuery's `$('#history-refreshable-region').load(url)`
on the same 10s timer that used to call `location.reload()`. `.load()`
specifically executes `<script>` tags in the fetched HTML (unlike a
plain `$.get()` swapped in via `.html()`, which doesn't reliably run
embedded scripts) - so the fragment's own scripts (step-chain building,
table tool-name grouping, tooltip init, the "stop polling once finished"
check) re-run on every poll exactly as they do on first load, with no
separate client-side re-init path to maintain. `window.historyRefreshTimer`
is a global (not a local `var`) specifically so the refreshable
fragment's own finished-check can `clearInterval()` it from inside
`.load()`-injected script, on every reload, not just the first.

Splitting out the fragment means anything whose *filling* script only
ever runs once at the outer page's `$(document).ready` - table state,
the step chain - has to actually re-run on every poll, not just render
once and sit there stale; everything that needs that moved into the
fragment. The `#pub-container` citations list is the opposite split:
the `<ul id="pub-container">` element itself stays in the outer shell
(it isn't duplicated between the live/staging containers the way
`#workflow-step-chain`/`#myTable` are, so nothing about the staging
swap needs it to move), but its `get_dataset_citations` AJAX *call* was
moved into the fragment anyway - it used to fire once, from the outer
shell's own `$(document).ready`, which meant a page loaded during the
"please wait" state (before any tool had actually run yet) never
fetched citations again once the run produced some, even after
switching to the real step-chain/table view. Now it's part of the
fragment's own per-poll script (a plain, unscoped `$('#pub-container')`
- safe regardless of staging, precisely because that element is never
duplicated), so it picks up new citations on the very next poll instead
of never.

**Background-build the refreshed fragment instead of reloading it
straight into the visible region.** A plain `.load()` into
`#history-refreshable-region` on every poll (the version above) still
had a visible flaw: `.load()` blanks the target immediately, and the
fragment's own tool-name resolution is several sequential/parallel AJAX
round trips (`get_dataset_tool` per dataset, `get_tool_name` per tool
group, for both the step chain and the table independently - see
above) that can visibly take a moment, so the whole region flashed empty
and slowly rebuilt on every single tick. Fixed by adding a second,
permanently-hidden container, `#history-refreshable-staging`
(`display:none`, sits right next to `#history-refreshable-region` in the
outer shell), and having `refresh()` `.load()` into *that* instead, with
a `?staging=1` query param (`HistoryContentRefreshView.get_context_data()`
reads it into a `staging` context flag). The fragment template computes
`var $root = ...#history-refreshable-staging or #history-refreshable-region...`
right from that flag, and scopes every single selector inside it through
`$root.find(...)` instead of a bare `$('#id')` - necessary because, for
however long a staged build takes, `#workflow-step-chain`/`#myTable`/a
dataset's own id exist twice in the live document at once (the old,
still-visible copy, and the new one quietly being built) - `$root.find
('#id')` stays correct even then: jQuery's `getElementById`-based fast
path for id selectors only kicks in when the search context is the
`document` itself, so scoping to a plain element context (`$root` here)
falls through to a real, properly-scoped `querySelectorAll` search
instead (checked directly in Sizzle's own source, not assumed). Once
*both* the step chain and the table report fully resolved - via two new
`$.Deferred()`s, `window.__historyStepChainReady`/`__historyTableReady`,
only now resolved after the per-group/per-dataset tool-*name* calls
finish too, not just the earlier tool-*id* wave the old code already
waited on - a final `{% if staging %}`-only script moves the staged
content over wholesale (`$('#history-refreshable-region').empty()
.append($root.contents())`) and clears `window.historyRefreshInFlight`.
That flag (plus a 30s watchdog `setTimeout` as a fallback, in case an
AJAX failure ever left a deferred permanently unresolved) is what
`refresh()` checks before starting the next tick, so an overlapping
build can never start mid-swap. The very first render (direct `{%
include %}`, no query param, `staging` unset/`False`) skips all of this
by construction: `$root` resolves straight to `#history-refreshable-region`
and the swap script isn't even in the rendered output, so there's no risk
of it ever running against an untouched, empty `#history-refreshable-staging`
and wiping the just-rendered live page.

**The "please wait, analysis initializing" state was unified into the
same fragment/shell instead of staying a second, separate template.**
`templates/workspace/include/history_wait.html` used to be shown by
`workspace/history.html` in place of `history_contents_provenance_ajax.html`
whenever a history had fewer than 2 datasets yet (a run just starting) -
its own copy of the name/email inputs (differently styled, plus a Url
field the real view no longer has at all - see the panel-restyle work
above), a full `location.reload()` every 10s (none of the staged-
background-refresh work above applied to it), and its own copy of the
"This page is will be refreshed in N sec." banner. All of that drifting
out of sync with the real view was the actual bug being fixed here, not
just the individual symptoms - so rather than patch `history_wait.html`
to separately re-implement the same panel styling/staged-refresh a
second time, it's deleted outright and that state is now just a branch
inside `history_contents_refreshable.html` itself: `{% if
object.history_content and object.history_content|dictsortreversed:
"hid"|length > 1 %}` picks between the step-chain/table markup (unchanged)
and a plain "please wait" message + spinner, with `history.html` now
unconditionally including `history_contents_provenance_ajax.html`
(previously also `{% if %}`-gated on the same dataset-count check).
Both `__historyStepChainReady`/`__historyTableReady` resolve immediately
in the wait branch (nothing async happens there) so a staging swap never
waits on them. The info-refresh banner itself - in both the old
`history_wait.html` and the real view - is gone entirely, not just moved:
it described the old full-page-reload behavior and was never updated for
the background-staged refresh, which doesn't visibly reload anything for
a banner to announce.

**This feature's 10s-polling frequency against Galaxy caused a real
production incident: the pod itself got killed and restarted (observed:
5 restarts, exit code 137/SIGKILL), not just one endpoint erroring.**
First surfaced as a `bioblend.ConnectionError` (a `galaxy.pasteur.fr`
502, "Proxy Error... Error reading from remote server") logged as an
unhandled Django 500 from `workspace.views.get_dataset_toolprovenance` -
but an unhandled exception in one Django view can't crash/restart a pod
by itself (Django's exception middleware catches it, logs a 500, keeps
serving other requests) - so that traceback was a symptom of the same
underlying Galaxy outage, not the actual crash mechanism. The real
mechanism: `GalaxyUser.get_galaxy_instance` (`galaxy/models.py`)
constructed its bioblend `GalaxyInstance` with bioblend's own default,
`timeout=None` (wait forever) - and the k8s deployment's `web` container
runs uwsgi with only `--processes 4 --threads 2` (manifest.yaml, 8
request-handling slots total) plus a 120s `--harakiri`. The step chain/
table polls Galaxy-backed AJAX endpoints (`get_dataset_toolprovenance`
once per dataset, `get_tool_name` once per tool group, from *both* the
step chain and table scripts independently - see above) every 10s, for
every open history page - at that call volume, once `galaxy.pasteur.fr`
started degrading, enough of those 8 slots ended up stuck waiting
(indefinitely, since nothing bounded them) on a slow/unresponsive Galaxy
that new requests - *including the liveness probe's own plain GET
/status* - couldn't get a free slot in time. `failureThreshold: 3` failed
probes later (manifest.yaml, `periodSeconds: 10`, default 1s probe
timeout), Kubernetes decided the container was unhealthy and killed it -
which just repeated on restart, since the same polling resumed against a
Galaxy that hadn't actually recovered yet.

Fixed with two changes together, since neither alone is sufficient:
- **`GalaxyUser.GALAXY_REQUEST_TIMEOUT = 30`**, set as a plain attribute
  on the constructed `GalaxyInstance` after the fact (bioblend's own
  `GalaxyInstance.__init__`, unlike the lower-level `GalaxyClient` it
  wraps, doesn't actually accept/forward a `timeout` kwarg at all in the
  installed version - verified directly, not assumed - so it has to be
  set as `gi.timeout = ...` post-construction; `make_get_request`/
  `make_post_request` just read `self.timeout` off the instance on every
  call, so this takes effect immediately). Bounds how long any single
  Galaxy call can occupy one of the 8 worker slots, well under uwsgi's
  own 120s harakiri, so a stalled/degraded Galaxy frees workers back up
  quickly instead of the pool draining to zero.
- **The three endpoints' exception handling was broadened from just
  `except ConnectionError` to `except (ConnectionError,
  requests.exceptions.RequestException)`.** Verified directly (not
  assumed) that this distinction matters: bioblend's own retry loop
  (`bioblend.galaxy.client.Client._get`) only catches
  `requests.exceptions.ConnectionError` itself (converting it to
  bioblend's own `ConnectionError` after `max_get_attempts` - 1 by
  default, matching the observed traceback's "0 attempts left") - a
  plain `requests.exceptions.ReadTimeout` (the likely shape of a slow/
  overloaded-but-still-connected Galaxy, and exactly what the new
  `timeout=30` above is meant to turn a stuck call into) is a
  `requests.exceptions.Timeout` subclass, *not* a `ConnectionError`
  subclass, and would otherwise propagate straight through both
  bioblend's retry logic and a narrower `except ConnectionError` alike.
  All three (`get_dataset_toolprovenance`/`get_dataset_citations`,
  `get_tool_name`) return a clean non-2xx JSON response on either
  exception type instead of an unhandled Django 500 - not itself what
  prevented the pod restarts (see above), but still worth fixing on its
  own merits: `get_dataset_citations` loops calling
  `show_dataset_provenance` once per dataset in the *whole* history
  within a single request, so it's even more exposed than the other two,
  and now `continue`s past just the one bad dataset instead of failing
  the whole citations fetch. The client side already degrades gracefully
  from a failed request without any changes needed: the step-chain/
  table's own `$.when.apply($, deferreds).then(success, fail)`/
  `.always()` handling (see above) already resolves
  `__historyStepChainReady`/`__historyTableReady` either way, so a poll
  that hits this just leaves that one box/cell with its placeholder text.

`galaxy.tests.GalaxyUserGetGalaxyInstanceTest` covers the timeout fix
directly (a plain model property, no `connection_galaxy` decorator
involved) - the existing `Server.save()`-makes-a-real-HTTP-call-on-create
wrinkle (see "Restoring historical..."/elsewhere) has an established
mocking pattern already (`patch('galaxy.models.requests.get', ...)`),
used here too. At the time this was written there was no regression
test for the broadened exception handling itself - reaching that
specific path means driving a *decorated*
(`galaxy.decorator.connection_galaxy`) view through Django's test
client with a mocked bioblend call - verified instead by inspection
(including live-checking bioblend's actual exception hierarchy/retry
behavior in a real Python shell, not guessed) and the existing suite/
flake8 staying green. That pattern turned out to already exist, though
(`tools.tests.GetToolNameViewTest`, predating this session's work) and
got reused for real by the load-reduction work below
(`workspace.tests.HistoryContentRefreshViewTest`) - a real
`Server`/anonymous `GalaxyUser` DB fixture, then `self.client.get(...)`
with the specific bioblend client method patched
(`bioblend.galaxy.histories.HistoryClient.show_dataset_provenance` etc.)
rather than mocking HTTP directly.

**Further cut the Galaxy call volume behind this feature - the actual
root cause of the incident above, not just its two symptoms (the 500s,
the pod restarts) - since step chain/table/citations were each
independently re-deriving the exact same dataset->tool_id/tool_id->name
mappings every 10s poll.** Before this: roughly `3N + 2K` Galaxy calls
per poll (N datasets, K distinct tools) - `get_dataset_toolprovenance`
once per dataset from *both* the step chain and the table, `get_tool_name`
once per tool group from *both* of those too, and `get_dataset_citations`
re-deriving the same per-dataset provenance a third time on top. Two
changes, both in `workspace/views.py`:
- **`resolve_dataset_tools(gi, galaxy_server, history_id, dataset_ids)`**
  - the one piece that still needs a real Galaxy call (bioblend has no
  bulk provenance-by-dataset-ids API) - now called *once* per poll, by
  `HistoryContentRefreshView.get_context_data()`, instead of by three
  separate call sites. Tool *names*, though, are resolved from this
  app's own `Tool` model (mirrors every tool NGPhylogeny actually runs -
  see "App responsibilities") before ever calling Galaxy's `show_tool` -
  since NGPhylogeny only ever submits its own preconfigured/imported
  workflows, the tool that produced any given dataset is almost always
  already known locally, cutting the `K` term to near zero in the
  common case (a DB lookup, not a Galaxy call, and one that doesn't
  depend on Galaxy being reachable at all). `tools.views.get_tool_name`
  itself got the same local-first lookup for consistency, even though
  nothing polls it anymore post-refactor (kept as a still-valid,
  standalone endpoint rather than deleted, in case anything else ever
  wants a one-off tool-name lookup).
- **`build_citations(dataset_tool_ids)`** - reuses the same resolved
  mapping instead of `get_dataset_citations` re-fetching provenance for
  every dataset a third time.

Both are computed once, server-side, and passed into
`history_contents_refreshable.html`'s context as plain dicts/a list
(`dataset_tool_ids`/`tool_names`/`citations`) - the step chain, the
table, and the citations list (`#pub-container`) all just read from
them directly now (embedded as JS objects/an array via `escapejs`, same
escaping discipline as `historySteps` already used), with **no client-
side AJAX calls left in this fragment at all**. This also simplified
the staging-swap mechanics: `__historyStepChainReady`/`__historyTableReady`
still exist (the staging-swap script - see above - still waits on them),
but now resolve synchronously since there's no more async tool-name
resolution to wait for. Net Galaxy load per poll: `N` calls (down from
`3N + 2K`) - and even those only run once at all, not from two
independent client scripts. `get_dataset_toolprovenance`/`get_tool_name`/
`get_dataset_citations` (the original standalone AJAX endpoints) are
kept, untouched otherwise, in case anything else ever calls them - just
no longer polled by this page.

Test coverage: `workspace.tests.ResolveDatasetToolsTest` unit-tests
`resolve_dataset_tools`/`build_citations` directly against a mocked
`gi` (local-tool-preferred, Galaxy fallback, a failed dataset left out
rather than raising); `workspace.tests.HistoryContentRefreshViewTest`
goes through the real decorated view end to end (see the test-pattern
note above) and asserts the rendered fragment contains zero occurrences
of `get_dataset_tool`/`get_tool_name`/`get_dataset_citations` - the
actual thing this change set out to prove, not just that the helper
function works in isolation.

**Real bug from the change above: `dataset_tool_ids`/`tool_names`/
`citations` were only ever computed by `HistoryContentRefreshView.
get_context_data()` - `HistoryDetailView` (the very first render, before
any poll) never set them at all**, so its own inclusion of
`history_contents_refreshable.html` rendered the Tool column and
citations list permanently unresolved. Harmless for a still-running
history (the first poll, 10s later, backfills it) but permanent for an
*already-finished* one: `object.finished` being true clears the
client's own polling timer before it ever fires once (see
`history_contents_provenance_ajax.html`'s `{% if object.finished %}`),
so `/refresh` is never called at all. Caught live on a real completed
`deploy-dev` run (`workspace/history/<id>`) - fetched the actual page
(publicly viewable, no auth needed for an anonymous-session history)
and read the embedded `datasetToolIds`/`toolNames` JS literals directly
out of the raw HTML (this only works because they're rendered server-
side as literal JS source, not fetched at runtime - the same property
that made this change possible in the first place) to confirm both were
empty `{}` despite 13 real, fully-`ok` datasets - not a hunch, verified
against the real deployed data. **Not** a dataset-collection issue
(checked first, since `show_history(contents=True)` mixes datasets and
collections with no code anywhere handling the latter's different shape
- ruled out because the affected row was confirmed to be a plain
dataset).

Fixed by moving the whole computation up into
`WorkspaceHistoryObjectMixin.get_context_data()` - both `HistoryDetailView`
and `HistoryContentRefreshView` inherit `(WorkspaceHistoryObjectMixin,
DetailView)` in that MRO order, so defining it once on the mixin (calling
`super().get_context_data()` to still reach `DetailView`'s own) reaches
both automatically; `HistoryContentRefreshView`'s own override shrinks to
just adding `staging` on top. Regression test:
`workspace.tests.HistoryContentRefreshViewTest.
test_history_detail_view_also_resolves_tool_names_on_first_load` - marks
the fixture history `finished=True` and hits `history_detail` (not
`history_content_refresh`) directly, exactly reproducing the real
failure mode.

**A second, compounding bug found while diagnosing the above: the
table's own grouping script collapses every row into one whenever
nothing resolves, not just leaving each with a blank Tool label.** Its
loop variable `id_tool` starts at `''`, and an unresolved dataset's own
cell also stays at its default `data=''` (nothing overwrites it - there
was nothing to set). A bare `id_tool == toolId` comparison then matches
`'' == ''` starting from the very first row, so every such row gets
folded into "the same tool" and `$(el).remove()`d except the first -
this is *worse* than just a blank label, it makes most of the table
vanish outright. This exact scenario (`dataset_tool_ids` completely
empty) is precisely what the `HistoryDetailView` bug above produced on
a real finished run, so both bugs compounded on the same real page.
Fixed with an explicit `toolId !== ''` guard alongside the equality
check, so an unresolved row is never treated as matching anything -
including another unresolved row - and keeps its own place in the table
with just a blank Tool cell, the intended degraded state. This is
defense in depth independent of the fix above: an individual dataset's
provenance call can still transiently fail on its own (see
`resolve_dataset_tools`'s own `continue`-on-failure), so a partially-
empty `dataset_tool_ids` is a real, expected case this has to handle
correctly regardless.

**Dataset table redesign**: `#myTable` (in `history_contents_refreshable.html`)
moved from a plain Bootstrap-striped table with bare glyphicon buttons to
a card container (`.history-table-card`), color-coded status pills
reusing the step-chain's own finished/running/pending/error palette
(`.status-pill-*`), and line-art SVG icon buttons (`.icon-btn`, inline
SVGs - not glyphicons, not emoji) instead of a row of identical small
buttons. `table-layout: fixed` with an explicit `<colgroup>` (Tool 15%,
Step 6%, File name 44%, Status 13%, Actions 22%) replaces the previous
`style="width: ..."` guesses on two of five `<th>`s. Iterated as an
Artifact mockup built from a real production history's actual rendered
data (fetched directly via `curl` - real tool names/groupings, not
invented ones) before touching the template, per the session's usual
"propose visually first" pattern for UI changes.

**Fixed action-slot alignment**: every row now shows the same action
icons in the same column position, whether or not that row actually has
each one - previously a variable-length list of only-the-applicable
buttons meant e.g. Download could be the 3rd icon in one row and the 2nd
in the next, depending on what else that row had. Canonical order:
session toggle, parameters, stdout/messages, download, display, a
*shared* tree-viewer/MSAViewer slot (never both on the same row, since a
dataset is never simultaneously a tree output and a fasta alignment),
then iTOL. A row missing a given action gets an invisible `.action-slot`
(same width as `.icon-btn`, or `.action-slot.wide` matching the 36px
`.itol-badge`) there instead of the next real button sliding left into
that column.

**Two real buttons the approved mockup didn't show, restored in the
actual implementation**: the mockup (being a quick visual proposal, not
a full behavior spec) dropped the "Show stdout" button entirely and
never depicted the `error`-state row's "Show messages" button at all -
implementing it directly from the mockup would have been a silent
functional regression, not just a restyle. Both are back: stdout uses a
plain chevron SVG in the shared 3rd slot; an `error` row uses that exact
same slot for "Show messages" instead (a row is never both `ok` and
`error`), styled `.icon-btn.danger` (red, reusing the status pill's own
error color) rather than `.warn` (amber - already used for iTOL, a
different, unrelated meaning) to keep the color coding consistent with
what "error" already means everywhere else on this page.

**The real app's own `static/images/ptree.svg` (used by the old "Viewer"
button) was deliberately not reused for the new tree-viewer icon.** It's
a solid white-filled mark meant for a colored button background: this
redesign's icon buttons are the opposite (light tinted background,
`currentColor`-stroked icon), so the white fill would simply be
invisible on them. Kept the inline cladogram SVG from the mockup instead
(a real branching-tree diagram, `stroke="currentColor"`, adapts to the
button's own color automatically) - already verified visually via the
Artifact preview before implementing, not a first attempt here.

Test coverage: `workspace.tests.HistoryTableRedesignTest` (an `ok` row
gets a `status-pill-ok`/"Done" pill and none of the old glyphicon
classes; a plain dataset with no special extension still gets its
trailing empty action slots so alignment holds; an `error` row gets a
`status-pill-error` pill and the `.icon-btn.danger` "Show messages"
button) - rendered directly via `render_to_string`, the same
no-view-mock pattern as this section's other template tests.

**The Actions column's initial percentage width (22%) clipped the last
icon(s) - iTOL first, being rightmost - on real deployments.** Caught
live (`curl`-fetched the actual page and confirmed the button really
was present in the server-rendered HTML - a CSS layout bug, not a
missing-button one) once real data was viewed at real page widths.
`table-layout: fixed` locks a percentage column to exactly that share of
the table's width regardless of content, and 7 icon slots (up to 36px
each, the `.itol-badge`) need roughly 270px+ - on any page width where
22% comes out narrower than that, the overflow got clipped by
`.history-table-card`'s own `overflow: hidden` (needed for the rounded
corners). Fixed by giving Actions (and Tool/Step/Status) fixed pixel
widths in the `<colgroup>` (140px/50px/-/90px/280px) instead of
percentages, and leaving File name's own `<col>` with no explicit width
at all - in `table-layout: fixed`, a column with no specified width
takes whatever's left after the fixed-width columns are subtracted, so
Actions is now guaranteed enough room regardless of table width, at the
cost of File name shrinking (it already truncates with an ellipsis + a
tooltip) on narrow pages instead.

### Daily workflow-usage report

`workspace.tasks.send_daily_report` (`CELERY_BEAT_SCHEDULE`, 8am UTC) emails
an HTML report — 7-day daily breakdown plus all-time totals, both by
category and, for OneClick, by which of the 4 tools — with matplotlib
charts embedded as base64 PNG `<img>` data URIs (not JS/SVG-based: email
clients generally don't execute JS, so this is the reliable approach). All
the data gathering/chart/HTML rendering lives in `workspace/reports.py`;
the task itself just calls `render_report_html()` and emails it — see that
module's docstrings for the full breakdown logic. No-ops (just logs) if
`NGPHYLO_REPORT_RECIPIENTS` isn't set, so it's safe to leave enabled
everywhere; see README.md's "Email" section for the env vars, and note
that plain job-completion emails need the same SMTP config and were never
actually wired into either `docker-compose.yml`'s or
`docker-compose.standalone.yml`'s env passthrough before this — check
`NGPHYLO_EMAIL_HOST` etc. are actually set on any deployment where email
(this report or otherwise) is expected to work.

One thing worth knowing if you touch the category breakdown:
`WorkspaceHistory.workflow_category` is **not** a clean one-to-one mapping
to "how the user submitted this" — see "Workflow duplicates and the Celery
cleanup jobs" above for why `'duplicated'` covers both the ordinary
Advanced-form path and an actual rerun. `reports.py`'s `CATEGORY_LABELS`
relabels it for display (`'duplicated'` → `"Advanced"`) but doesn't change
what's actually being counted.

**"BLAST" is a 5th category, merged in from a different app/table
entirely** — `blast.BlastRun` (see "App responsibilities") has no
`WorkspaceHistory` row and no `workflow_category`, so it's not a real
value of that field. `gather_last_7_days()`/`gather_all_time()` each
separately query `BlastRun` (grouped by `date`/counted overall) and merge
the result into the same `by_day_category`/`by_category` dicts under a
synthetic `'blast'` key, alongside `CATEGORY_LABELS['blast'] = 'BLAST'`/
`CATEGORY_COLORS['blast']`. Both BLAST servers (NCBI and Pasteur) are
lumped into this one category, same as how OneClick/Advanced/A La Carte
are each already a single category regardless of which specific tool
ran. Every category-consuming function downstream (the daily/all-time
charts, `category_columns`/`per_category`/`alltime_category_table` in
the template) is already fully generic over whatever keys are in
`CATEGORY_LABELS`, so this needed no template changes at all — only
`reports.py`'s two `gather_*` functions and the label/color dicts. Counts
`deleted=True` `BlastRun` rows too, same "usage report, not a
what's-still-retained report" reasoning as `WorkspaceHistory` (see this
section's first paragraph). Alongside this, `BlastRun.date`'s field
default (`blast/models.py`) and `deleteoldblastruns()`'s cutoff
(`blast/tasks.py`) were switched from naive `datetime.now()` to
`django.utils.timezone.now()` — same bug class as `Workflow.date` above,
just not yet fixed for the `blast` app specifically, and would have
made the new day-bucketed BLAST query's day boundaries unreliable.

**All-time BLAST query-length histogram** — a 6th chart, in the "Since
the beginning" card, unrelated to the category breakdown above (it's
not bucketed by day or category at all). `gather_blast_query_lengths()`
returns every non-`NULL` `BlastRun.query_length` (all-time, `deleted=True`
included, same reasoning throughout this section);
`render_blast_query_length_histogram()` renders it via `ax.hist(...)`,
capped at one bin per distinct value so a handful of searches doesn't
get smeared across 30 mostly-empty bins. Rows with `query_length` still
`NULL` are excluded from the histogram entirely (not counted as
zero-length) - see `BlastRun.query_length`'s own note above for why a
row can still be `NULL`. `CID_BLAST_LENGTH_HISTOGRAM`/
`blast_length_chart`/`blast_length_count` follow the exact same
cid-name/context-key/images-dict wiring as every other chart in this
module - the shared `CHART_CONTEXT_KEYS` swap (cid: for email,
data: URI for the web page) and `send_daily_report()`'s generic
`for cid, png_bytes in images.items()` attachment loop needed no changes
at all to pick this one up.

**Restoring historical `workspace_workspacehistory` data** (e.g. into a
fresh deployment like `ngphylogenyfr-dev`, so the report reflects real
usage instead of just a handful of test submissions) only needs that one
table from a production dump — `reports.py` reads `created_date`,
`workflow_category`, `workflow_steps`, and `workflow__name` (the last via
a LEFT JOIN through the `workflow` FK, used only as a display fallback
and gracefully `None` if it doesn't resolve). It deliberately does **not**
need `workflows_workflow` restored alongside it (a real production dump
can have 800,000+ rows there from years of per-run duplicates — see
"Workflow duplicates" above — reimporting it would undo any cleanup done
on the target Galaxy for no report benefit) or `auth_user` (the report
doesn't group by user). Restore by extracting just that table's `COPY`
block from the dump (`grep -n "^COPY workspace_workspacehistory "
dump.sql` to find it, then the matching `\.` terminator), with three
columns rewritten before import:
- `workflow_id` / `user_id` → `\N` (both nullable - drops the FK
  references to data deliberately not being restored).
- `id` → dropped from the `COPY` column list entirely, letting Postgres
  assign fresh ids via the table's own sequence - avoids any collision
  with rows already created by real usage/testing on the target
  deployment (a production dump's ids can be arbitrarily large/small) and
  needs no manual sequence resync afterward.
- `galaxy_server_id` is **not** nullable, so it can't just be dropped -
  wrap the `COPY` in `BEGIN; ALTER TABLE workspace_workspacehistory
  DISABLE TRIGGER ALL; COPY ...; UPDATE workspace_workspacehistory SET
  galaxy_server_id = (SELECT id FROM galaxy_server WHERE url LIKE
  '%<real galaxy host>%') WHERE galaxy_server_id = <dump's original
  value>; ALTER TABLE workspace_workspacehistory ENABLE TRIGGER ALL;
  COMMIT;` - Django's FK constraints aren't `DEFERRABLE`, so temporarily
  disabling the table's FK-enforcement triggers is the only way to let
  the value briefly not resolve to a real row while the fixup `UPDATE`
  runs in the same transaction.

**Both restore scripts (`prepare_legacy_dump_import.sh`/
`prepare_ifbcloud_delta_import.sh`, both untracked) now also restore
`blast_blastrun`/`blast_blastsubject`, alongside
`workspace_workspacehistory` as before**, so the "BLAST" category (see
above) can reflect real pre-existing historical volume too, not just
usage since the restore. `blast_blastrun`/`blast_blastsubject` needed
a different id/FK strategy than `workspace_workspacehistory` - verified
directly against a real `manage.py migrate`-generated schema (a
throwaway Postgres via `docker run postgres:15`), not assumed from the
old dump's own (not necessarily current) DDL:
- `blast_blastrun.id` is a `uuid` with **no DB-level default** (Django
  assigns it client-side via `uuid.uuid4()` on save, not a Postgres
  sequence/`gen_random_uuid()`) and the row has no FK to anything - so
  its original id is restored completely as-is rather than
  dropped-and-reassigned, which is also collision-safe (uuid). One
  consequence: unlike `workspace_workspacehistory` (fresh
  sequence-assigned id every run), re-running `prepare_legacy_dump_import.sh`'s
  *output* a second time against the same target fails outright on a
  primary key violation (transaction rolled back cleanly, verified) -
  this is a one-shot historical import, not meant to be re-run, whereas
  the IFB Cloud script's delta approach naturally dedupes by the same
  preserved `id` directly (simpler than `workspace_workspacehistory`'s
  `history`-column indirection, needed there only because its own id
  *is* reassigned).
- `blast_blastsubject.id` *is* a real Postgres identity column with
  nothing else referencing it, so it's dropped/reassigned - same
  reasoning as `workspace_workspacehistory.id`. Its `blastrun_id` is
  kept as-is (referencing the preserved `blast_blastrun` ids above).
  Every restored `blast_blastrun` row has `deleted` forced to `true`,
  same reasoning as `workspace_workspacehistory`'s rows: so
  `blast.tasks.deleteoldblastruns()`'s daily cleanup (`deleted=false`
  filter) never tries to call Galaxy's real delete-history API against
  years-old, near-certainly-defunct Pasteur BLAST histories.
- The `blast_blastrun`<->`blast_blastsubject` FK is `DEFERRABLE INITIALLY
  DEFERRED` on the real deployed schema (also verified directly, not
  assumed) - unlike `workspace_workspacehistory`'s FKs, which aren't -
  so no trigger-disabling is needed for these two tables, just COPYing
  `blast_blastrun` before `blast_blastsubject` in the same transaction.
- The IFB Cloud delta script now takes a 4th argument, a separate
  tracking file for already-imported `blast_blastrun` ids (distinct
  from the existing history-id tracking file - different table, different
  natural key) - `touch` it once before the first run, same as the
  existing tracking file. A `blast_blastsubject` row is only ever
  imported alongside a `blast_blastrun` row that's new in that same
  run, so it needs no tracking file of its own.

Both extended scripts were verified end to end against a real Postgres
(not just read over) - real sample rows from `ngphylo_dump.sql`,
migrated with the actual `manage.py migrate` schema, imported, and
queried back; the delta script was also run through three rounds
(initial import, an unchanged re-run producing zero new rows, and a
real incremental delta) to confirm dedup and the tracking-file updates
behave correctly. One thing that surfaced during that verification, true
of the original script too and not something either script guards
against: the tracking file(s) are updated as soon as the SQL is
*written*, regardless of whether it was actually successfully applied
to the target Postgres - if a generated import fails partway (transaction
rolled back), its ids are still recorded as "imported," and the next
delta will skip them. Rerunning after a failed apply needs the affected
line(s) manually removed from the relevant tracking file first.

**`prepare_legacy_dump_import.sh` writes two separate output files, not
one** (`<dump> <workspacehistory_output.sql> <blast_output.sql>`) - each
wrapped in its own `BEGIN`/`COMMIT`, so either can be applied without the
other (e.g. restoring only the BLAST history into a deployment that
already has its workflow history, or vice versa). `prepare_ifbcloud_delta_import.sh`
still writes one combined output - not split, since it wasn't asked for
there, but the same approach would apply if it ever is.

### Kubernetes deployment (GitLab CI)

A third deployment path, alongside `docker-compose.yml` (local/dev) and
the IFB Cloud VM setup (`IFB_CLOUD.md`, untracked — see below): `.gitlab-ci.yml`'s
`build`/`deploy-dev`/`deploy-prod` stages build the same `Dockerfile` image,
push it to this project's own GitLab container registry, and `kubectl
apply` `manifest_datastores.yaml` (Postgres + Redis, each their own
Deployment+PVC/none) then `manifest.yaml` (a one-shot `Job` for
`docker/init.sh`, then `web`/`celery-worker`/`celery-beat` Deployments +
Service + Ingress) to a Kubernetes cluster. Structure mirrors
[drmab-web](https://github.com/evolbioinfo/drmab-web)'s own
`.gitlab-ci.yml`/`manifest.yaml`/`manifest_mysql.yaml` closely (same
`docker:dind` build job, same env-var-templated-via-`envsubst` deploy
jobs, same `kubectl patch ... labels: {date: ...}` forced-rollout trick),
adapted for this app's shape.

**Galaxy is external, not deployed by this** — per an explicit decision:
`NGPHYLO_GALAXY_URL`/`NGPHYLO_GALAXY_KEY` point at the Pasteur Galaxy
server, the same way drmab-web's own `GALAXYURL`/`GALAXYKEY` point at a
Galaxy instance it doesn't run either. Deploying Galaxy itself into
Kubernetes (its current job-execution model is privileged Docker-in-
Docker — see `NGPhylogeny_fr_galaxytools`'s CLAUDE.md — which doesn't
translate directly to Kubernetes without re-architecting around Galaxy's
own Kubernetes job runner or the official Galaxy Helm chart) was
deliberately out of scope here.

**`deploy-dev`'s cluster access is real and confirmed working end to end**
(since 2026-09): namespace `ngphylogenyfr-dev`, GitLab Environment
`k8sdev-ngphylogenyfr-dev`, domain `ngphylogenyfr.dev.pasteur.cloud`,
Deploy Token + kubectl context wired into a runner — a real OneClick
workflow has been submitted and completed successfully against it. **See
"Getting `deploy-dev` from green pipeline to actually working" below for
everything that took to get there** — none of it was a manifest/pipeline
authoring mistake caught by review, all of it only surfaced by actually
running a real deploy against a real cluster. **`deploy-prod`'s real
values**: namespace `ngphylogenyfr-prod`, GitLab Environment
`k8sprod-02-ngphylogenyfr`, public URL `ngphylogeny.fr` (external
ingress class - was briefly `ngphylogeny.pasteur.cloud`/`internal`
before the real production domain was confirmed and wired in), set via
`.gitlab-ci.yml`'s `deploy-prod` block's `PUBLIC_URL`/`INGRESS_CLASS`
variables (consumed by `manifest.yaml`'s `${PUBLIC_URL}`/
`${INGRESS_CLASS}` - the app's own `NGPHYLO_HTTPS_HOST` env var and the
Ingress `host`/`ingress.class` all derive from the same two variables,
not set independently). Expect to hit the same class of
first-real-deploy issues documented below the first time `deploy-prod`
is actually triggered against this domain, the same way `deploy-dev`
did. `deploy-dev` triggers on every push to `dev` (renamed from
`upgrade` on 2026-09-28 - see "Branch rename: `upgrade` -> `dev`, and
deploy-prod moved to `master`" below); `deploy-prod` runs off `master`
(this repo's actual GitLab default branch) but still requires a manual
trigger from the pipeline page even then, on purpose — nothing rolls
out to production automatically.

**`deploy-prod`'s TLS is via cert-manager, patched in separately from
the shared `manifest.yaml`.** First attempt was a pre-existing
Pasteur-wide `wildcard-pasteur-tls` secret an operator suggested
(`*.pasteur.fr` wildcard) - didn't work, since `ngphylogeny.fr` isn't a
`pasteur.fr` subdomain at all (a separate domain registration, not
covered by that wildcard's SAN list). A manual `certbot`/DNS-01 attempt
was also started (independent of the cluster entirely - would have
needed a `_acme-challenge.ngphylogeny.fr` TXT record and a recurring
manual renewal, since nothing would auto-renew it) but abandoned once
the operator confirmed cert-manager is already installed cluster-wide
with a `ClusterIssuer` - the standard, auto-renewing path. **The
`ClusterIssuer`'s real name is `letsencrypt`**, not `letsencrypt-prod` -
that first guess (a plausible-looking name, not actually confirmed)
went in first and failed with `clusterissuer.cert-manager.io
"letsencrypt-prod" not found`, caught via `kubectl describe
certificaterequest` (the `Certificate`/`CertificateRequest` objects
were created fine - `ClusterIssuer` resolution happens one step later,
inside the `CertificateRequest`'s own `IssuerNotFound` condition, so no
`Order`/`Challenge` objects ever got created at all while this was
wrong). Confirming the real name needed the operator - `ClusterIssuer`
is cluster-scoped, and the deploying user's own kubectl access got
`Forbidden` (not `NotFound`) on both `list` and `get` for it, so it was
never independently checkable from this project's own access level.
Since `manifest.yaml` is shared with `deploy-dev` through plain
`envsubst` (no conditionals), the `cert-manager.io/cluster-issuer`
annotation and `tls:` block aren't in `manifest.yaml` itself - baking
them in unconditionally would've also applied to dev's Ingress (with an
empty `secretName` there, untested, and dev's `internal` ingress class
may already handle TLS some other way outside this Ingress object
entirely). Instead, the `.deploy` script's own `kubectl patch ingress`
step (right after the deployment-rollout patches) applies both, gated
on `INGRESS_TLS_SECRET_NAME` being set - only `deploy-prod`'s own
`variables:` block sets `INGRESS_CLUSTER_ISSUER`/
`INGRESS_TLS_SECRET_NAME`, so the patch is a no-op for dev. `secretName`
(`ngphylogeny-fr-tls`) doesn't need to exist beforehand - cert-manager's
ingress-shim watches for the annotation and creates/populates/renews
that Secret itself once the annotation lands.

**Getting `deploy-dev` from green pipeline to actually working** took
several rounds of real-cluster-only issues, worth knowing about before
repeating this for prod:
- **RBAC**: the GitLab runner's ServiceAccount
  (`system:serviceaccount:gitlab-runner:default`) has no write access to
  a namespace by default — `kubectl delete/create/apply` all fail with
  `Forbidden`. `k8s-rbac-gitlab-runner.yaml` (checked into this repo, not
  applied by the pipeline itself — the runner's SA can't grant itself
  more access) is the `Role`/`RoleBinding` a cluster admin needs to apply
  once per namespace, granting CRUD on Secrets/Deployments/Jobs/Services/
  Ingresses/PVCs/Pods.
- **Runner selection**: this project has multiple runners (some `k8s`-
  tagged, presumably others not), but the `.deploy` job currently sets no
  `tags:` at all — it relies on whichever runner(s) accept untagged jobs
  actually being the right one for the cluster this repo targets. If a
  redeploy ever lands on the wrong runner, this looks identical to a
  missing RBAC grant (same generic `gitlab-runner:default` identity in
  the resulting `Forbidden` error either way) — check the job's actual
  runner on its GitLab page, and this project's registered runners under
  Settings → CI/CD → Runners, before assuming it's RBAC again.
- **The global `before_script` breaks the deploy job**: `pip install -r
  requirement.txt` runs by default for every job, but `.deploy`'s image
  is kubectl/yum-based with no Python at all — needs its own empty
  `before_script: []` override (same fix `build` already needed for its
  own reasons).
- **Migrations vs. a *persistent* database**: `makemigrations`-fresh-
  every-start (see "Migrations are not committed" above) only produces a
  correct schema the *first* time it runs against a given database.
  `ngphylogenyfr-dev`'s Postgres is a PVC-backed Deployment, not wiped
  between deploys — its `django_migrations` table already has
  `<app>.0001_initial` recorded as applied from the very first `init`
  run. On every later redeploy, `makemigrations` regenerates a migration
  file with the *same* name (Django numbers from scratch since there's no
  history file to build on) but whatever the *current* `models.py` says,
  and `migrate` matches purely by app+name — sees that name already
  applied, and silently no-ops the real `ALTER TABLE`, even though the
  regenerated file's actual operations changed. Any field change (e.g.
  `Citation.reference` going from `CharField(1000)` to `TextField` this
  session) needs a manual `ALTER TABLE ... ALTER COLUMN ... TYPE ...`
  run directly against the live Postgres pod to actually take effect —
  `migrate`'s own success/failure tells you nothing about whether it did.
  This will recur for every future model change deployed here; the
  durable fix (committing migration files to git, so `migrate` can apply
  real incremental changes) was discussed and deliberately deferred in
  favor of handling drift manually case by case.

**Static files are baked into the image at build time**
(`Dockerfile`'s `RUN python manage.py collectstatic --noinput`), not
shared via a volume between the init step and `web` the way
`docker-compose.yml`'s `ngphylo-static` volume does — Kubernetes' one-shot
init `Job` and the `web` Deployment are separate pods with no shared
filesystem by default, and provisioning a PVC just to share static assets
between them would be needless complexity when baking them into the image
works everywhere (docker-compose included — `docker/init.sh` still runs
its own `collectstatic` too, redundant but harmless there).

**Both Secrets (`ngphylogeny-credentials` in `manifest.yaml`,
`postgres-credentials` in `manifest_datastores.yaml`) are `stringData`
templated via `envsubst` from masked/protected GitLab CI/CD variables**
(`POSTGRES_PASSWORD`, `DJANGO_SECRET_KEY`, `ADMIN_PASSWORD`, `GALAXY_KEY`,
`EMAIL_HOST_PASSWORD` — see `.gitlab-ci.yml`'s `.deploy` comment for the
full list), not committed placeholder base64 values — unlike drmab-web's
`mysql-credentials`, which does check in a placeholder to decode/replace
later. Went straight to the more secure form here since this pipeline
already had a real cluster to target the moment it was written, rather
than leaving a live secret-rotation step for later. Same reasoning as
`NGPHYLO_GALAXY_KEY` going through a Secret at all in the first place
(unlike drmab-web's plain-`envsubst`'d `GALAXYKEY`) — no reason to leave
an API key or the DB/Django secrets less protected than they need to be.

**The init Job's `GALAXY_WORKFLOW_IDS` CI/CD variable (plain, optional)
should be set to the 4 known galaxy.pasteur.fr base-workflow ids**:
`dbfbd382d833a474` (FastME/OneClick), `38633fa4b21726f3`
(FastTree/OneClick), `ade26f416efc9a5d` (PhyML/OneClick),
`501a69be666867c4` (PhyML-SMS/OneClick) — the same 4 original workflows
(created 2018-04-17), re-encoded after galaxy.pasteur.fr's `id_secret`
changed during the 2026-11-17 outage (previous ids were
`0c0a83400cbba3e9`, `7e182aa7ef0fb860`, `617de6dd70aae83a`,
`6f4b7c17419da3e5` — see the recovery section at the end of this file).
Passed as `NGPHYLO_GALAXY_WORKFLOW_IDS` to `docker/init.sh`,
which uses `importworkflows --wfids=...` (fetches those specific ids
directly, one GET per id) instead of `--wfnamefile=wfnames.txt` (lists
and filters Galaxy's whole workflow collection by name) whenever this
variable is set — see `tools/management/commands/importworkflows.py`.
Left unset, `docker/init.sh` falls back to the name-based listing
behavior unchanged, which is what `docker-compose.yml`/
`docker-compose.standalone.yml` still use (a different, freshly-created
Galaxy instance on each of those has no such stable pre-known ids).

**Maintenance mode**: the `web` Deployment's (only - not `init`/
`celery-worker`/`celery-beat`) `NGPHYLO_MAINTENANCE_MODE` env var, driven
by the `MAINTENANCE` GitLab CI/CD variable ("true" to enable, anything
else/unset to leave it off), makes `NGPhylogeny_fr.middleware.
MaintenanceModeMiddleware` serve `templates/maintenance.html` (503) for
every request instead of routing normally - a previously-dead, hardcoded-
stale-date template that used to be wired in via a commented-out catch-
all URL pattern (`re_path(r'.*', ...)`, now removed) rather than a
setting. The message is deliberately generic ("currently under
maintenance... we'll be back shortly") rather than naming a specific
reason/date, since it's meant to be reusable every time this gets flipped
on, not rewritten per-incident. Takes effect on the next deploy, same as
every other CI/CD variable here - re-run/retry the deploy job to flip it
either way, changing the GitLab variable alone doesn't touch an
already-running pod.

The message stays generic, and anything incident-specific goes through an
optional setting instead: `NGPHYLO_MAINTENANCE_ALTERNATE_URL` (the
`MAINTENANCE_ALTERNATE_URL` GitLab variable, `web` only) adds a box on the
page linking to a temporary instance, and nothing when empty. Added on
2026-11-17 while galaxy.pasteur.fr was down: a standalone NGPhylogeny +
Galaxy (`docker-compose.standalone.yml`) was brought up on an IFB Cloud VM
as a temporary production instance and prod pointed at it.

**Pasteur BLAST activation**: `settings.BLASTS['pasteur']['activated']`
(gates the Pasteur Galaxy BLAST server option throughout `blast/models.py`
- 6 separate checks) is env-var driven the same way, via
`NGPHYLO_PASTEUR_BLAST_ENABLED`/the `PASTEUR_BLAST_ENABLED` CI/CD
variable, set on both `web` and `celery-worker` (`launch_pasteur_blast`/
`checkblastruns` in `blast/tasks.py` read it too, not just the form).
Off by default, matching the hardcoded `False` it replaced. **Mutually
exclusive with `BLASTS['ncbi']['activated']`, not independently
toggleable** - enabling Pasteur deactivates NCBI's public server option
(previously unconditionally `True`), and vice versa: prefer Pasteur's own
controlled Galaxy BLAST server exclusively once it's available, rather
than also still offering NCBI's shared, rate-limited public
infrastructure. Both read the same `_PASTEUR_BLAST_ENABLED` module-level
variable in `settings/base.py` (Python dict literals can't
cross-reference each other's values directly).

**`launch_pasteur_blast()` had its own Python 2->3
`NamedTemporaryFile()` binary-mode bug** (`blast/tasks.py`), only
surfaced once Pasteur BLAST activation above actually let a real
submission reach it: `tmp_file.write(sequence)` wrote the (plain `str`)
query sequence into a `NamedTemporaryFile()`, which defaults to binary
mode - `TypeError: a bytes-like object is required, not 'str'`. Same bug
class as `workflows.tests.ProcessFileToUploadTest`'s
`process_file_to_upload()` fix. Fixed with
`tempfile.NamedTemporaryFile(mode='w')`; regression test
`blast.tests.LaunchPasteurBlastTest`.

**`checkblastruns()` had a real race with `launch_pasteur_blast()`,
only surfaced once a real Pasteur submission actually raced its own
1-minute Celery-beat check**: `launch_pasteur_blast()` saves the run as
`PENDING` right after creating its Galaxy history, then only sets
`history_fileid` afterwards, once the (network-bound) file upload + tool
run calls finish. If `checkblastruns()` polls in that window, it calls
`galaxycon.histories.show_dataset(b.history, '')` - the empty dataset id
turns the URL into Galaxy's history *contents list* endpoint instead of a
single dataset, returning a `list`, not a `dict`: `AttributeError: 'list'
object has no attribute 'get'`. Worse, the whole per-run loop used to
share one `try/except`, so this (or any other single run's failure)
silently aborted checking of every other pending/running Pasteur run in
that same pass too. Fixed by excluding `history_fileid=''` from the
polled queryset (that run is picked up again once it's set) and giving
each run its own `try/except` so one failure can't starve the rest;
regression tests `blast.tests.CheckBlastRunsTest`.

**`checkblastruns()` had no timeout at all on the actual Galaxy-side
blast computation**, only surfaced by a real Pasteur run against `nt`
that sat showing `Running` for over an hour with `message` empty and no
way to tell a genuinely slow search apart from one stuck on Galaxy's/the
cluster's side. This is a different phase than `launch_ncbi_blast`'s/
`launch_pasteur_blast`'s own `soft_time_limit`/`time_limit` (both only
bound *submitting* the job - the actual computation runs async on Galaxy
afterwards, polled here). `PASTEUR_RUN_STALE_AFTER` (`blast/tasks.py`,
currently 3 hours, same "generous enough for a real search, bounded
enough to recover" guess as the submission timeouts) is checked against
`BlastRun.date` at the top of each run's own per-run `try` (see the
`checkblastruns()` race fix above for why each run already has one) -
past the cutoff, `show_dataset` is skipped entirely (no point asking
Galaxy about a run already being abandoned), the run is marked `ERROR`
with a clear message, and its Galaxy history is queued for deletion
(`deletegalaxyhistory.delay(...)`, not called directly - same "don't
block this pass on one more Galaxy call" reasoning as the submission
timeout's own cleanup). Regression test:
`blast.tests.CheckBlastRunsTest.test_gives_up_on_runs_stuck_past_the_staleness_cutoff`.

**`deleteoldblastruns()` (the daily 2am, 14-day-cutoff cleanup) now
queues `deletegalaxyhistory` instead of calling it directly** - same
"don't block this batch on one Galaxy call" reasoning as the two
timeouts above, previously not applied here even though this is the
oldest of the three cleanup paths. It also **clears `query_seq`/`tree`**
on every run it cleans up, to free space on rows old enough to be
deleted anyway - confirmed safe for the daily report
(`workspace/reports.py` only ever reads `BlastRun`'s `date`/`deleted`/
`id`/`query_length`, never `query_seq`/`tree`). The redundant `e.save()`
right after `e.soft_delete()` (which already calls `self.save()`
internally) was also dropped. Regression tests:
`blast.tests.DeleteOldBlastRunsTest`.

**New field `BlastRun.query_length`** (`PositiveIntegerField(null=True,
blank=True)`) exists specifically so the sequence length survives
`deleteoldblastruns()` clearing `query_seq` - set at submission time
(`launch_ncbi_blast`/`launch_pasteur_blast`, right alongside `query_seq`,
before anything else - including the alphabet check - can short-circuit
the run into `ERROR`) and re-derived defensively at cleanup time for any
row where it's still `NULL` (predates the field, or some other path
never set it), right before `query_seq` is cleared. A row already
cleaned up *before* this field existed has no way to recover its length
- `query_seq` is already gone by then - and stays `NULL` permanently;
nothing to be done about that historical gap. `null=True` since existing
rows aren't backfilled (migrations aren't data-migrated in this
project). Needs a manual `ALTER TABLE` on any already-deployed Postgres,
same "migrate alone won't apply this" reasoning as `history`/
`history_fileid` above - verified against the real migration's own
generated SQL (`manage.py sqlmigrate blast 0003`), not guessed (Django's
`PositiveIntegerField` also emits a `CHECK` constraint):
```sql
ALTER TABLE blast_blastrun ADD COLUMN query_length integer NULL CHECK (query_length >= 0);
UPDATE blast_blastrun SET query_length = LENGTH(query_seq)
  WHERE query_length IS NULL AND query_seq IS NOT NULL AND query_seq <> '';
```
The `UPDATE` only recovers length for rows whose `query_seq` hasn't
already been cleared by a previous cleanup run - same unavoidable gap as
above for anything already cleaned up. Regression tests:
`blast.tests.LaunchNcbiBlastTest`/`LaunchPasteurBlastTest`/
`DeleteOldBlastRunsTest`.

**Pasteur's wrapper tool ids changed** (`settings.BLASTS['pasteur']['progs']`,
`toolshed.pasteur.fr/repos/fmareuil/ncbi_blast_plus/...` ->
`toolshed.g2.bx.psu.edu/repos/devteam/ncbi_blast_plus/.../2.14.1+galaxy2`),
independently of anything in this session - see git history for the
exact diff. This surfaced two real bugs, both about that literal `+` in
the new ids' version suffix, not the id change itself:
- **`blast/urls.py`'s `available_blasts_dbs`/`blast_example` routes
  404ed for every Pasteur program.** Both take the tool id as a path
  segment, inserted as-is (not `encodeURIComponent`-escaped) by
  `templates/blast/blast.html`'s JS - their `prog` regex (`[\w/\.]+`,
  `\w` = letters/digits/`_`) didn't allow `+`. Symptom: the BLAST
  database dropdown came back empty and the example-sequence button did
  nothing, for every Pasteur program (NCBI's own progs are plain words
  like `blastn` - never hit this). Fixed by widening the regex to
  `[\w/.+-]+` (`-` added too, pre-emptively - not currently in any id
  here, but a very plausible one in a toolshed owner/repo name).
  Regression tests: `blast.tests.BlastAjaxEndpointsTest`.
- **The `blastx` entry's id had a typo**: `toolshedtoolshed.g2.bx.psu.edu/...`
  (duplicated prefix) - Galaxy wouldn't recognize that tool id at all,
  breaking `blastx` submissions on Pasteur specifically. Not caught by
  any test (nothing exercises the actual tool id strings against a real
  Galaxy) - found by inspection when the other two bugs above were being
  diagnosed.
- Separately, `blast/tests.py` hardcoded the *old* blastn wrapper id as
  a literal string - broke this test file's own Pasteur-path tests the
  moment the real id changed, unrelated to either bug above. Now derived
  from `settings.BLASTS['pasteur']['progs']` by looking up the `'blastn'`
  type (`_pasteur_blastn_prog()`), so it can't go stale the same way
  again.

**`BlastRun.history`/`history_fileid` were `CharField(max_length=20)` -
too narrow for this Galaxy server's real encoded ids.** Once the two
bugs above were fixed, a real Pasteur submission ran for real on Galaxy
(job genuinely executing) but crashed saving that fact back:
`django.db.utils.DataError: value too long for type character
varying(20)` on `history_fileid` in `launch_pasteur_blast()`'s final
`b.save()` - the run was left showing `PENDING` in NGPhylogeny
indefinitely while actually running/finishing on Galaxy. Bumped both to
`max_length=250`, matching `workflows.Workflow.id_galaxy`'s existing
convention for the same kind of value (an opaque Galaxy-provided encoded
id) elsewhere in this codebase. `workspace.WorkspaceHistory.history` has
the exact same `max_length=20` shape and hasn't hit this yet - only
because OneClick/Advanced history ids have happened to fit so far - and
would need the same fix if it ever doesn't.

Can't be caught by `manage.py test`: CI's test DB is sqlite (no
`NGPHYLO_DATABASE_HOST` set - see `.gitlab-ci.yml`'s `test` job), which
doesn't enforce `CharField` `max_length` at the DB layer the way
Postgres does; `blast.tests.LaunchPasteurBlastTest`'s regression test
checks the field's `max_length` directly instead of reproducing the
crash. **And per "Migrations vs. a persistent database" above, this
needs the same manual fixup on any already-deployed Postgres**:
`makemigrations`+`migrate` regenerating a same-named `0001_initial` a
second time silently no-ops the real `ALTER TABLE` on a database that
already has that migration recorded as applied - run this by hand
against the live Postgres pod for any deployment that already has BLAST
data:
```sql
ALTER TABLE blast_blastrun ALTER COLUMN history TYPE varchar(250);
ALTER TABLE blast_blastrun ALTER COLUMN history_fileid TYPE varchar(250);
```

**`BlastRun.BLASTSERVERS` labeled NCBI runs as "Pasteur" too**
(`(NCBI, 'Pasteur')` instead of `(NCBI, 'NCBI')`) - found while building
`workspace.views.running_jobs_view` (its own `dict(BlastRun.BLASTSERVERS)`
lookup would have silently inherited this). No DB/migration impact -
`choices=` is display-only, the stored `server` value itself
('pasteur'/'ncbi') was never wrong. Fixing it also exposed a second,
previously-inert bug right next to it: `BlastRun.server_str()` compared
`self.status` (a `RUNSTATUS` code, e.g. `'P'`/`'R'`) against
`BLASTSERVERS` codes (`'pasteur'`/`'ncbi'`) - two code spaces that can
never match, so it always fell through to returning `'Error'`
regardless of the actual server. Nothing currently calls `server_str()`,
so this had zero live impact, but it was broken and sitting right next
to the fix - corrected alongside rather than left broken. Regression
tests: `blast.tests.BlastRunServerStrTest` (both server values return
their real label, not `'Error'`, on a plain unsaved instance);
`workspace.tests.RunningJobsViewTest` now also asserts an NCBI run
actually shows `"NCBI BLAST"` on the running-jobs page.

**BLAST completion email now reuses the workflow job-completion email's
branded HTML template**, rather than the hand-built plain-text
`send_mail()` call it used before. `workspace/emails.py`'s MIME/logo
wiring was split out into `build_branded_html_email(subject, plain_text,
html, recipient)`, and its `site_url()` helper (https if
`NGPHYLO_HTTPS_HOST` is set, http otherwise) was made non-private
(`site_url`, not `_site_url`) since it's now used across apps - both
shared by the new `blast/emails.py`
(`build_blast_completion_email()`/`send_blast_completion_email()`), which
`blast/tasks.py`'s three notification sites (`launch_ncbi_blast`,
`launch_pasteur_blast`'s counterpart in `checkblastruns`) now call
instead of building `send_mail()` messages by hand. Both notification
types render the *same* `templates/workspace/job_completion_email.html`
file directly (not a copy) - `success_message`/`error_message` context
variables are the only notification-specific text, so the two stay
visually identical rather than drifting apart over time. See
`blast.tests.BlastCompletionEmailTest`, which mirrors
`workspace.tests.JobCompletionEmailTest`'s coverage of the same shared
machinery.

**`launch_pasteur_blast()` got the same 10-minute
`soft_time_limit`/`time_limit` as `launch_ncbi_blast`**, plus cleanup of
any Galaxy history it already created before timing out. Unlike NCBI,
the actual blast computation runs asynchronously on Galaxy once
submitted and is separately monitored (still with no timeout of its
own) by `checkblastruns()` - a hang inside `launch_pasteur_blast` itself
is most likely in the (network-bound) `create_history`/`upload_file`/
`run_tool` calls that submit the job in the first place. On
`SoftTimeLimitExceeded`, if `b.history` was already set (the Galaxy
history got created before the timeout fired), `deletegalaxyhistory` is
queued (`.delay()`, not called directly - this task already blew its
own time budget) to clean it up rather than leaving an orphaned history
nothing will ever reference again; previously an orphaned history like
this would just sit until `deleteoldblastruns()`'s 14-day cutoff.
Regression test: `blast.tests.LaunchPasteurBlastTest
.test_timeout_marks_error_and_cleans_up_galaxy_history`.

**Deleting a BLAST run (`DeleteBlastRunView`) crashed with
`TemplateDoesNotExist: blast/blastrun_confirm_delete.html`** - a real
Django 4.x breaking change, not something introduced by this project's
own rewrite. `BaseDeleteView.post()` was rewritten to go through
`FormMixin` (`get_form()`/`form_valid()`/`form_invalid()`) and no longer
calls `self.delete()` at all (the class docstring's own
`DeleteViewCustomDeleteWarning`, visible in the worker/web log right
before the crash, says exactly this). The view's `get()` used to forward
to `self.post()` to skip `DeleteView`'s confirmation page (this view
never had one) - but `get_form_kwargs()` only binds
`request.POST`/`request.FILES` onto the form when `self.request.method`
is actually `'POST'`, which it still isn't when `post()` is called by
hand from inside a GET request. The resulting unbound form is always
invalid, so it fell through to `form_invalid()`'s default: render the
confirmation template - which was never created because this view never
wanted one. **A real POST request had a second, more severe, silent bug
for the same reason**: `BaseDeleteView.form_valid()` calls
`self.object.delete()` directly - Django's real hard delete - so the
custom `delete()` override (meant to soft-delete via
`BlastRun.soft_delete()`) was already dead code on the POST path too,
just without a visible crash. Fixed by dropping the `delete()` override
entirely and handling both `get()`/`post()` directly with the same
soft-delete-and-redirect logic, bypassing `FormMixin`'s form machinery
altogether - this view never validated an actual form. Regression tests:
`blast.tests.DeleteBlastRunViewTest` (both confirmed to fail - one by
crashing, one by hard-deleting the row - against the pre-fix code).

**BLAST analysis was briefly, temporarily disabled** (code-level, not
via a CI/CD variable) right after real usage surfaced two open issues:
`launch_ncbi_blast`'s NCBI client could hang indefinitely with no
timeout (`blast/tasks.py`, now bounded to 10 minutes via
`soft_time_limit`/`time_limit`), and the Pasteur BLAST server option had
never actually been activated at all (now env-var driven, see above).
`BlastView.dispatch()` (`blast/views.py`) served
`templates/blast/blast_disabled.html` (503) instead of the real form,
and the "Blast Analysis" menu link was commented out in
`templates/base.html`. Both are reverted now that the underlying issues
are fixed - `templates/blast/blast_disabled.html` is left in the repo,
unreferenced, in case a future incident needs the same quick disable
again (`git log` for `blast/views.py`/`templates/base.html` has the
exact diff to reapply).

**`/status` is deliberately exempt from maintenance mode** - both
`readinessProbe` and `livenessProbe` on the `web` Deployment point at it,
not `/`. First real use of `MAINTENANCE=true` (2026-09-15, `deploy-dev`)
took the site *fully* down rather than showing the maintenance page: the
middleware's 503 on every path included whatever the probes hit, and
Kubernetes reads a failing `httpGet` probe as "the container is broken",
not "intentionally in maintenance" - repeated liveness failures
restarted the pod endlessly, and the Service ended up with zero ready
endpoints (the client-visible symptom was an infrastructure-level "no
available server", not even an app-level error). Immediate recovery was
`kubectl set env deployment/ngphylogeny-web -n <namespace>
NGPHYLO_MAINTENANCE_MODE=False` (patches the running Deployment directly,
faster than waiting on a pipeline run) plus flipping the `MAINTENANCE`
CI/CD variable back so the next deploy didn't reintroduce it. If any
future page/endpoint also needs to stay reachable during maintenance,
add it to `MaintenanceModeMiddleware.EXEMPT_PATHS`, not just to whatever
the probes happen to check.

**Every container (`init` Job, `web`, `celery-worker`, `celery-beat`) sets
`DJANGO_SETTINGS_MODULE` explicitly** to `NGPhylogeny_fr.settings.prod` in
its own `env:` list (no anchor/YAML-reuse across them — anchors don't
survive across `---`-separated documents in the same file, only within
one; `kubectl apply --dry-run` catching an unresolvable anchor reference is
exactly how this was found while writing these manifests). This is the
same variable-name trap documented in "`NGPHYLO_SETTINGS_MODULE` vs
`DJANGO_SETTINGS_MODULE`" above for the IFB Cloud deployment — getting it
wrong doesn't error, it just silently serves `DEBUG=True`.

### Two long-standing history/upload bugs only a real submission surfaced

Getting the very first real OneClick workflow to actually complete
against `deploy-dev` (see above) surfaced two bugs that predate this
session's Python 2→3 rewrite entirely — neither one is Kubernetes-
specific, both apply to every deployment, they were just never exercised
by a genuinely fresh session hitting these exact code paths before:

- **`workspace/views.py`'s `get_or_create_history()` returned the wrong
  type on a session's first history.** `create_history()` returns the
  full `WorkspaceHistory` model instance (other callers, e.g.
  `tools/views.py`, need it for its FKs/`wf_category`/`wf_steps`) — a
  return-type change from commit `488070129` (2018!) that
  `get_or_create_history()` never picked up, despite its own docstring
  saying `:return: history_id`. `data/views.py`'s `UploadMixin` (which
  `WorkflowOneClickListView` inherits `form_valid` from unmodified, so
  this is OneClick's actual paste/upload step) passes that straight into
  bioblend's `paste_content`/`upload_file` as `history_id`, which then
  crashed trying to JSON-encode it: `TypeError: Object of type
  WorkspaceHistory is not JSON serializable`. Only fires on a session's
  *first* history (later requests reuse the correct string id already
  cached in `request.session['last_history']`), which is exactly what a
  brand-new namespace's very first real submission guarantees and normal
  repeated testing in the same browser session almost never does. Fixed
  by unwrapping `.history` in `get_or_create_history()`.
- **`data/views.py`'s `UploadView.form_valid()` called `super().form_valid()`
  with no arguments** — Django's `FormMixin.form_valid(self, form)` has
  always required `form`; this specific call has been missing it since
  commit `e97ad0bc` (2018-03-14), predating even the bug above. The
  Galaxy upload itself (`self.upload_content()`/`self.upload_file()`)
  already succeeds by the time this runs, so the practical effect was
  always a 500 error page immediately *after* a technically-successful
  submission rather than a clean redirect to the history page — easy to
  mistake for a harmless glitch since the user's actual data/analysis
  still went through, which is the likely reason this went unnoticed for
  8 years. Fixed by passing `form` through.

### `upgrade` vs the old `master` branch

**Historical section - `upgrade` was later renamed `dev` and `master`
was later repointed to this rewrite's own history (see "Branch rename:
`upgrade` -> `dev`, and deploy-prod moved to `master`" near the end of
this file). The comparison below is kept as-is since it accurately
describes real work done at the time, but "upgrade" and "the old
master" should be read as their state as of this section being
written, not the current branch layout.**

`upgrade` (this branch) is a from-scratch Python 2→3 / Django 1.11→4.2 /
Docker-Compose rewrite done independently of `master`, which stalled on the
old Python 2 stack. They share history up to a merge-base years back, so
`master` isn't something to merge in wholesale — but it still holds a
handful of genuine bugfixes made against the real production instance that
predate the rewrite and were worth cross-checking for. That comparison
turned up:

- **Raw (non-bioblend) Galaxy HTTP calls need the `x-api-key` header added
  by hand.** `bioblend>=1.4.0` moved auth from `?key=` query params to an
  `x-api-key` header automatically for anything routed through it — but
  `data/views.py`'s `download_file`/`tree_visualization`/`export_to_itol`
  build and fetch URLs directly via `urllib.request.urlopen()`, bypassing
  bioblend entirely, so they never picked that up. Whether this is a hard
  requirement depends on the target Galaxy's `require_login`/dataset
  permission settings: tested against the local dev Galaxy image
  (`require_login` unset → permissive), these endpoints return `200` even
  fully anonymous, so the header isn't *load-bearing* there — but sending
  an invalid key does get a hard `401` (Galaxy checks it if present, it
  just doesn't require one), and `gi.key` here is always a real stored key
  (never `None`/garbage — `GalaxyUser.get_galaxy_instance()` raises rather
  than hand back an instance with no key), so there's no regression risk in
  adding it. Fixed to keep this consistent with every other Galaxy call in
  the app and to not depend on the target Galaxy being configured
  permissively.
- **`Tool.import_tools()` re-fetched and re-saved every `Citation` row on
  every `importtools` run**, even for tools that already existed — no dedup
  on that table, so re-running the command (which happens on every
  container restart via `docker/init.sh`) duplicated citations
  indefinitely. Fixed by only fetching/saving citations when a tool is
  newly created or force-reimported — same idempotency class as the
  `importworkflows`/`addgalaxykey` fixes below.
- **Deliberately NOT ported: `master`'s `importworkflows` matching regex
  change** (`'oneclick'` → `'/oneclick'`, slash-prefixed) and its plain
  get-or-create dedup. `upgrade`'s own `importworkflows`/`addgalaxykey`
  already use `update_or_create` (galaxy re-imports its bundled workflows
  with a fresh `id_galaxy` on every restart — `master`'s `id_galaxy`-keyed
  existence check doesn't actually solve that duplication, `upgrade`'s
  `galaxy_server`+`slug`-keyed one does). Adopting the slash-prefixed regex
  would also be a breaking change against any already-deployed instance
  whose imported workflows are named `"<Tool> OneClick"` (space) rather
  than `"<Tool>/OneClick"` (slash) — check the actual imported workflow
  names on the target Galaxy before ever changing this regex.
- Everything else `master`-only (`startup.sh`/old `Dockerfile`/old
  `.dockerignore` changes, the `addgalaxykey.py` get-or-create dedup, a
  couple of dependabot bumps) was superseded by this branch's own
  independent fixes, or made moot by the docker-compose rewrite.

### Contact form now also emails staff, not just the DB row

`surveys.views.FeedbackCreateView.form_valid()` (previously the plain,
unmodified `CreateView.form_valid()` — no hook existed here at all)
now also sends a plain-text notification to
`settings.NGPHYLO_CONTACT_FORM_RECIPIENTS` (comma-separated, envsubst'd
from the `CONTACT_FORM_RECIPIENTS` GitLab CI/CD variable — see
`.gitlab-ci.yml`'s `.deploy` comment and `manifest.yaml`) *in addition to*
saving the `Feedback` row — the DB save was and remains the primary,
unconditional effect. Left unset (the default), `surveys/emails.py`'s
`send_feedback_notification_email()` no-ops before building anything,
same "safe to leave enabled everywhere" convention as
`NGPHYLO_REPORT_RECIPIENTS`/`send_daily_report` (see "Daily
workflow-usage report" above) — this setting is genuinely independent
of that one (a separate GitLab variable, a separate recipient list),
just following the same shape.

Deliberately plain text via a bare `EmailMessage`, not
`workspace/emails.py`'s branded `build_branded_html_email()` template
(unlike every other notification in this codebase — job completion,
BLAST completion): those exist to look good to an *end user* clicking
through to their results; this is an internal operational notice to
staff, carrying the submitter's own message verbatim, with `reply_to`
set to the submitter's email so a staff member can just hit reply
instead of copy-pasting their address out of the body — no logo/CID
MIME wiring needed for that.

Sending is wrapped in the exact same `try/except SMTPException` /
`except Exception` / `logging.warning` pattern already used by
`workspace.tasks.updateworkspacestatus` and `blast/tasks.py`'s own
completion-email sends — but for a different reason: those run inside a
Celery task, where a swallowed failure only affects that one async job.
This one runs inline in the submitter's own request/response cycle, so
without the same swallowing, an SMTP hiccup would turn an
already-successful submission (the `Feedback` row is saved *before* the
send is attempted, via `super().form_valid(form)`) into a 500 error page
for someone who just successfully contacted support.

`docker-compose.yml`/`docker-compose.standalone.yml` pass
`NGPHYLO_CONTACT_FORM_RECIPIENTS` through with the same
`${VAR:-}`-empty-default convention as every other optional email
setting; README.md's "Email" section and `manifest.yaml`'s three
container env blocks (`init`/`web`/`celery-worker`/`celery-beat` — added
to all four for consistency with `NGPHYLO_REPORT_RECIPIENTS`, even
though this send currently only ever happens on `web`, which is the one
that actually serves `FeedbackCreateView`) were updated to match.
Regression tests: `surveys.tests.FeedbackNotificationEmailTest` (email
content/recipients/no-op-when-unset, mirroring
`workspace.tests.JobCompletionEmailTest`'s style) and
`FeedbackCreateViewTest` (the view saves the row and calls the send
exactly once, and a raised `SMTPException` from the send doesn't
propagate — both driven through `form_valid()` directly with a mocked
form, not a real captcha-validated POST, since nothing in this codebase
has a pattern for bypassing django-simple-captcha in a test post; see
`data.tests.StaticPagesSmokeTest` for the existing real-render coverage
of that part of the form instead).

### Header Pasteur logo rendering full-size in Safari

`.pagehead-logo` (see "Can you add the white pasteur logo..." above) was
only constrained via CSS (`height: 44px; width: auto`) - no size hint
existed anywhere in the actual HTML. The source image
(`logo_institut_pasteur_white.png`) is 1793x661px; reported in Safari as
the logo rendering at roughly that native size, overwhelming the page -
Safari is known to be more visibly aggressive than Chrome/Firefox about
briefly (or, in some caching/load-ordering edge case) rendering an `img`
at its intrinsic size before/without the constraining stylesheet taking
effect, since nothing gave it an explicit box to reserve. Fixed by adding
real `width="119" height="44"` HTML attributes directly on the `<img>`
tag in `templates/base.html` (119 = the actual 1793:661 aspect ratio at
44px tall, computed via Pillow, not guessed) - HTML width/height
attributes are honored by every browser immediately, independent of
whether/when CSS has loaded, which is the standard fix for this class of
bug (also incidentally prevents layout shift). `.pagehead-logo` in
`assets/css/custom.css` additionally got `max-width: 160px; max-height:
44px;` as a belt-and-braces cap, in case anything else about the sizing
ever regresses again.

### Workflow list/form pages 500'd when Galaxy itself is unreachable

A real production incident: `galaxy.pasteur.fr` went into its own
maintenance mode (a plain 503 HTML page, not a Galaxy-shaped error) while
NGPhylogeny.fr was still up, and every workflow list/form page - OneClick
and Advanced both - 500'd instead of degrading gracefully. Real
traceback: `bioblend.ConnectionError: GET: error 503: ...Site
Maintenance...` raised straight out of `workflows/models.py`'s
`Workflow.fetch_details()` (`galaxyinstance.workflows.show_workflow(...)`),
via `workflows/views/generic.py`'s `WorkflowListView.workflow_list`
(a `cached_property` that calls `fetch_details()` once per base
workflow, completely uncaught) from a plain `GET /workflows/advanced/`.
Same uncaught call, same crash shape, in two more places reachable by
just browsing (not submitting anything): `WorkflowFormView.
get_context_data()` (the single-workflow OneClick page,
`workflow_oneclick_form`) and `WorkflowAdvancedFormView.
get_context_data()` (`workflows/views/wkadvanced.py`, the single-workflow
Advanced page, `workflows_advanced_fullsteps`). Since this app does no
computation of its own and only orchestrates Galaxy (see "What this is"),
a real Galaxy outage genuinely means these three pages can't be shown -
the fix isn't to route around Galaxy, just to fail predictably with a
clear message instead of Django's generic 500.

`workflows/views/generic.py` now defines `GALAXY_UNREACHABLE_EXCEPTIONS`
(since moved to `galaxy/outage.py`; `bioblend.galaxy.client.ConnectionError` + `requests.exceptions.
RequestException` - the same broadened pair already used throughout
`workspace/views.py`, see the "pod restart" section above for why
`ConnectionError` alone isn't enough - a `ReadTimeout` from
`GalaxyUser.GALAXY_REQUEST_TIMEOUT` is a `requests.exceptions.Timeout`
subclass, not a `ConnectionError` subclass) and
`galaxy_unavailable_response(request)`, which logs a warning and renders
the new `templates/workflows/galaxy_unavailable.html` (extends the
existing `error.html` shell - same pattern as `404.html`/`500.html` - with
a 503 status) instead. `WorkflowListView.get()` and `WorkflowFormView.
get()` (both in `generic.py`, covering OneClick+Advanced's list pages and
OneClick's single-workflow page) and `WorkflowAdvancedFormView.get()`
(`wkadvanced.py`, imports the same two names) each just wrap their
existing `super().get(...)`/`self.get_context_data(...)` call in a
`try/except GALAXY_UNREACHABLE_EXCEPTIONS` and delegate to the shared
helper - no other behavior changed.

**Deliberately not extended to every other Galaxy call site in this
app, a decision since superseded by `GalaxyUnavailableMiddleware` - see
"Worker pool saturation" below** (the workflow-maker form, rerun, the A La Carte POST path, actual
job submission) - those are either POST-triggered (a user actively
submitting work already expects some risk of failure, a materially
different situation from just browsing a list) or weren't part of the
reported/reproduced failure, and blanket-wrapping every Galaxy call
across the app was out of scope for this fix. `workflows_alacarte_build`
specifically wasn't touched because its own `GET` (the actual "A La
Carte" page load) doesn't call Galaxy at all - only building/submitting
a custom workflow on `POST` does.

Regression tests: `workflows.tests.GalaxyUnavailableTest` - real
`Server`/anonymous `GalaxyUser` DB fixture (the established
`connection_galaxy`-decorated-view test pattern, see the pod-restart
section above), `bioblend.galaxy.workflows.WorkflowClient.show_workflow`
patched to raise a real `ConnectionError` shaped like the actual incident
("Site Maintenance", `status_code=503`), asserting all four affected URLs
(`workflow_oneclick_list`, `workflows_advanced`, `workflow_oneclick_form`,
`workflows_advanced_fullsteps`) return `503` and render
`workflows/galaxy_unavailable.html` rather than raising.

### Permalink to "Workspace" (the previous-analyses list)

`request.session['histories']` (a plain list of Galaxy history ids -
`workspace.views.create_history`/`PreviousHistoryListView`) is the
*only* thing "Workspace" (`/workspace/histories`,
`previous_analyses.html`) is built from - clear cookies, switch
browsers/devices, or just come back much later, and the page shows
nothing, even though the underlying `WorkspaceHistory` rows (and their
Galaxy data, until the 14-day cleanup) are still there. Added a
permalink: `PreviousHistoryListView.get_context_data()` now also builds
`permalink_url` - `site_url(reverse('workspace_permalink', kwargs=
{'token': signing.dumps(history_ids, salt=PERMALINK_SALT)}))` - shown
on the page as a read-only, click-to-select input with a "Copy" button
(plain `document.execCommand('copy')`, matching this app's existing
jQuery-2.1.4/Bootstrap-3 stack rather than reaching for the newer
`navigator.clipboard` API). Built from `self.request.session['histories']`
*after* `get_queryset()` has already run (it prunes deleted/no-longer-
matching ids first - `BaseListView.get()` always calls `get_queryset()`
before `get_context_data()`), so the token never encodes a stale id
`get_queryset()` would just drop again anyway.

`workspace.views.WorkspacePermalinkView` (`GET
/workspace/permalink/<token>`, no `connection_galaxy` decorator needed -
it only touches the session, no Galaxy call) decodes the token with
`signing.loads(..., salt=PERMALINK_SALT)`, **merges** (set union, not
replace) the decoded ids into whatever's already in *that* browser's own
`request.session['histories']`, and redirects to `previous_analyses` -
so following a permalink in a browser that already has its own,
different analyses adds to that list instead of clobbering it. A
tampered/invalid token (`signing.BadSignature`) shows a plain error
message (`django.contrib.messages`, same `{% if "error" in message.tags
%}` block already established in `workflows/workflows_alacarte.html`,
now duplicated into `previous_analyses.html` too) and redirects back
rather than raising - it's user-shareable input, so it has to degrade
cleanly.

**Deliberately no encryption, no expiry, no server-side revocation, and
no new model/migration** - `django.core.signing` only guarantees the
token wasn't *tampered with*, not that it's secret, and that's fine
here: an individual history is already reachable the exact same way with
no ownership check at all -
`WorkspaceHistoryObjectMixin.get_object()` (`history_detail`,
`/workspace/history/<id>`) looks a history up by its Galaxy id with no
session/ownership gate whatsoever, so anyone who already knows (or
receives) one of these 16-character ids can open it directly. A
permalink bundling several of those same already-not-secret ids
together is not a new kind of exposure, just a convenient way to
restore or share the same list - so no expiry was added either (unlike,
say, a password-reset token): the whole point is that it should still
work long after a normal browser session would've expired, and a
permalink pointing at histories Galaxy has already cleaned up just
renders an empty/partial list once followed (`get_queryset()`'s own
`deleted=False` filter), no separate cleanup needed for the permalink
itself. Encoding the id list directly into a signed token (rather than a
new DB-backed model keyed by a random id) also means zero schema
changes - consistent with this project's general preference to avoid
new migrations when an existing mechanism (here, `SECRET_KEY`-backed
signing, already a Django built-in) does the job.

Regression tests: `workspace.tests.WorkspacePermalinkTest` - the
established `Server` + anonymous `GalaxyUser` DB fixture (`previous_analyses`
is `connection_galaxy`-decorated even though this feature itself never
calls Galaxy), covering: no permalink shown for an empty session; a
permalink is present and points at `/workspace/permalink/`; following it
with a **separate `django.test.Client`** (a genuinely different,
cookie-isolated session - the real scenario this exists for) restores
the right history list and renders that history's name; following it
when the current session already has a *different* history merges
rather than replaces; a garbage token redirects with the error message
instead of raising.

### Inline phylotree.js tree preview on the history detail page

As soon as a run produces a finished newick/nhx dataset - the same file
the dataset table's own `{% if file.extension in "nhx,nwk" %}` branch
shows the "Interactive Tree visualisation"/iTOL buttons for (see the
step-chain section above) - a small tree rendering now appears between
the workflow step chain and the dataset table, without waiting for a
full page reload. Reuses the exact same minimal `d3.layout.phylotree()`
pattern `templates/blast/result.html`'s own "Quick (and inaccurate)
tree" already established (a plain `<svg>`, no toolbar - unlike
`templates/treeviz/tree.html`'s full PRESTO-branded, toolbar-driven
viewer behind the "Interactive Tree visualisation" button, which stays
untouched): `phylotree.js-0.1.9` + `d3.v3.min.js`, both already vendored
under `assets/`, no new dependency added.

`WorkspaceHistoryObjectMixin.get_context_data()` (`workspace/views.py`)
picks the first dataset in `history_content` with `extension` in
`('nhx', 'nwk')` and `'ok'` in `state` - read straight off the
already-fetched `history_content`, no extra Galaxy call - and exposes
`tree_preview_dataset_id`/`tree_preview_url` (the latter a
`reverse('display_raw', ...)` URL for that one dataset's raw content).
Both are empty strings once there's no such dataset yet, same "always
present but empty" convention `dataset_tool_ids`/`tool_names` used
before this.

**The actual requirement - "should not be refreshed at every refresh
event" - takes real care given how this page already works.**
`history_contents_refreshable.html` (chain + table) is entirely
rebuilt/reloaded every 10s (see that section above) - a naive tree
preview living inside that same fragment would refetch the newick and
rebuild the whole d3 layout (losing any pan/zoom) on every single poll,
for a tree that never changes once it exists. Fixed by keeping the
*actual* rendered tree - `#tree-preview-wrapper` (holding `#tree-preview-
svg`) - entirely outside `#history-refreshable-region`/`#history-
refreshable-staging`, in the fixed outer shell
(`history_contents_provenance_ajax.html`, the one part of this page
never rebuilt by a poll): `window.maybeBuildTreePreview(datasetId, url)`
fetches+lays out the tree via `d3.layout.phylotree().svg(...)` **at most
once ever** per history (guarded by `window.treePreviewDatasetId`, only
set after a successful build - a failed fetch leaves it unset so a
later poll can still retry, rather than a transient Galaxy hiccup
permanently giving up on the preview for the rest of the session).

Positioning it correctly - "below the workflow preview, above the
table" - without rebuilding it is the other half of the problem, since
both the step chain and the table (and the space between them) live
inside the auto-rebuilt fragment. `history_contents_refreshable.html`
emits nothing but an empty `#tree-preview-anchor` placeholder div at
exactly that spot, regenerated fresh on every render like the rest of
that fragment; `window.placeTreePreviewIntoLiveRegion()` then
*reparents* the persistent `#tree-preview-wrapper` (a plain DOM move,
which - unlike innerHTML replacement - carries over its already-
rendered SVG and any d3-bound zoom/pan state untouched) into whatever
anchor is currently sitting in the **live** `#history-refreshable-region`
- never into the hidden staging container mid-build, which would
otherwise rip the visible tree out of the page for however long that
poll's staged build takes, then flash it back in on swap. Call sites,
matching this file's existing staged-vs-direct rendering split:
non-staged (the very first render, direct `{% include %}`) places it
immediately, since there's no staging step to race; a staged poll
defers the move to the exact same instant
`history_contents_refreshable.html`'s own swap script already moves the
rest of the freshly-built content into the live region
(`$('#history-refreshable-region').empty().append($root.contents())`) -
one atomic-looking update, not two. The fetch's own `.done()` callback
also calls the same placement function unconditionally (targeting the
live region directly, not `$root`), covering the case where the very
first fetch resolves after that poll's swap already happened.

Regression tests: `workspace.tests.TreePreviewTest` - reuses
`HistoryContentRefreshViewTest`'s own Server/GalaxyUser/local-Tool
fixture pattern, going through the real decorated
`history_content_refresh` view. Asserts `tree_preview_dataset_id`/
`tree_preview_url` are only wired into the rendered fragment once a
dataset is both `nhx`/`nwk` *and* `'ok'` (a still-`running` one doesn't
count), and that `#tree-preview-anchor` sits between
`#workflow-step-chain` and `#myTable` in the rendered HTML - the actual
ordering requirement, not just presence.

**Real bug on the first `deploy-dev` rollout of this feature: the tree
rendered genuinely empty.** Confirmed live (`curl`-fetched the actual
deployed page and its `treePreviewUrl` directly) that detection and
data fetching both worked correctly - `treePreviewDatasetId`/
`treePreviewUrl` were populated with the real dataset id, and that URL
returned a valid, real newick string - so the bug was specifically in
the client-side rendering, not the server-side wiring. Cause:
`#tree-preview-wrapper` started out `style="display:none"`, toggled via
jQuery's `.show()` once built. `maybeBuildTreePreview`'s very first
build (`d3.layout.phylotree()...layout()`) always runs while the
wrapper is still in that initial hidden state (placement into the
visible page only happens *after* building - see this section's own
description of the placement/build split above) - and phylotree.js's
`.layout()` measures the SVG via `getBBox()`/`getComputedTextLength()`
to size and place nodes/branch labels, both of which return zero (or
throw) for anything inside a `display:none` ancestor, since that
removes the element from the render tree entirely, not just from view
- unlike, say, `visibility:hidden` or an off-screen `position:absolute`,
which stay part of the render tree and remain genuinely measurable.
Fixed by hiding the wrapper with Bootstrap's own `.sr-only` class
instead (`position:absolute` + `clip`, never `display:none` - loaded on
every page already, via `base.html`'s Bootstrap 3 CDN link, so no new
dependency) and swapping `.show()` for `.removeClass('sr-only')`.
Regression test: `workspace.tests.TreePreviewTest.
test_wrapper_hidden_via_sr_only_not_display_none`.

**That `.sr-only` fix alone wasn't enough - the tree still rendered
empty on the next real report against the same URL, still with no
thrown exception anywhere.** Debugged directly against the live
deploy-dev page (not guessed): headless Chrome (`--headless=new
--dump-dom`, and separately driven live over the DevTools Protocol -
`websocket-client` in the `ngphylo-py38` env, `Runtime.evaluate`/
`Network.*` events) confirmed the newick fetch itself succeeded (a
direct `curl` to the embedded `treePreviewUrl` also returned a real,
well-formed newick string) and that `#tree-preview-wrapper` really did
get its `sr-only` class removed and get moved into the table's anchor
position - i.e. the fetch/placement machinery all worked - yet
`#tree-preview-svg` still had zero children: `.layout()` was still
being called *before* that removal/move, while the SVG sat inside
`.sr-only`'s 1x1px clip box. Oddly, replaying the exact same
fetch-then-layout sequence a few seconds later in that same live tab's
own console (once the initial page-load moment had passed) built the
tree correctly - and so did two separate offline reproductions of that
same "layout while still sr-only" sequence (one with a minimal
jQuery+d3+phylotree.js page, one loading this app's *entire* real
script/CSS list from the live deploy-dev static host) - neither could
reproduce the empty result outside that one specific real-page moment.
Rather than keep chasing what's likely a narrow, hard-to-isolate
browser layout-timing gap around phylotree.js's own measurement calls
during a real, busier page load, `renderPendingTreePreview()`
(`history_contents_provenance_ajax.html`) now (a) always reparents the
wrapper out of `.sr-only` and into the live anchor *before* ever calling
`.layout()` (previously still done after, despite the comment above
saying otherwise - that gap between comment and code was itself real
and is what let this second bug through), and (b) defensively verifies
`#tree-preview-svg` actually gained real children afterward, retrying
up to 5 times (plain `setTimeout`, not `requestAnimationFrame` - the
latter can be suspended indefinitely for a backgrounded/minimized tab,
which a retry meant to survive a real page's own load timing shouldn't
depend on) before giving up *for that poll* - `window.
treePreviewPendingNewick` is left set on a full give-up, so the next
10s poll's own `placeTreePreviewIntoLiveRegion()` call retries the
whole sequence again from a clean slate regardless. Existing tests
(`workspace.tests.TreePreviewTest`) still cover the server-rendered
side of this (dataset detection, ordering, `.sr-only` markup) unchanged
- the retry/verify logic itself is pure client-side JS with no Python
test harness in this codebase to drive it through a real browser (see
CLAUDE.md's own notes elsewhere on `connection_galaxy`-decorated views
having no such pattern); verified instead via the headless-Chrome
harnesses described above, run directly against this app's real
vendored static assets.

**Still not enough - the very next live report was "no panel at all",
not just an empty one.** Same debugging approach (headless Chrome,
`Runtime.evaluate`/`Network.*` over the DevTools Protocol against the
real deploy-dev URL): the fetch to `treePreviewUrl` had, on the real
page's own very first automatic attempt, resolved with a falsy/empty
body - confirmed live again by manually replaying the *exact same*
request a few seconds later in that same tab's console, which returned
the real 789-byte newick with no trouble at all. `maybeBuildTreePreview`
at the time keyed its "already handled this dataset" guard off having
merely *attempted* the fetch (`window.treePreviewDatasetId = datasetId`
was set unconditionally inside `.done()`, regardless of whether the body
was actually usable) - so that one bad attempt permanently blocked ever
retrying it again. On a *finished* history specifically (this exact
history's tree was already `'ok'`, meaning `object.finished` was almost
certainly true), `history_contents_refreshable.html`'s own `{% if
object.finished %}` block clears `window.historyRefreshTimer` on the
very first render - no poll ever fires again to retry from - so the
panel/heading themselves never even appeared, not just an empty tree.
Editing this comment block itself hit a real, separate gotcha: an
earlier draft literally wrote `{% if object.finished %}` inside a plain
JS `//` comment to explain this - Django's template lexer has no idea
it's inside a JS comment and tried to parse it as a real template tag,
raising `TemplateSyntaxError: Unclosed tag` and breaking the *entire*
page (caught by `manage.py test` before ever being pushed, not live) -
worth remembering for any future comment in this file that needs to
reference a `{% %}`/`{{ }}` construct by name: paraphrase it instead
("the object.finished conditional block"), never spell out the literal
tag syntax.

Fixed by decoupling both the "should we even try" guard and the retry
mechanism from page polling entirely: `maybeBuildTreePreview` now only
ever stops for good once `window.treePreviewRendered` is genuinely
true (set by `renderPendingTreePreview` only on real success - see
above), and on a falsy body or an outright AJAX failure it retries
*itself*, via its own `setTimeout` loop (a handful of attempts a couple
of seconds apart), entirely independently of `window.
historyRefreshTimer`/`refresh()` - so a finished history's one-shot
render still gets several independent chances to recover from a
one-off transient failure, not just the one. A later real poll (a
still-running history) can still short-circuit this early by
succeeding first, same as before. Verified end to end offline (headless
Chrome again, this app's real vendored static assets, `$.ajax`
temporarily replaced with a fake that returns an empty body twice then
the real newick on the third call, mirroring the actual observed
failure) - confirmed the tree renders correctly on that third,
self-triggered retry with no poll involved at all.

### Upgrading both tree-visualization surfaces to a modern phylotree.js

Both remaining consumers of the ancient, vendored `phylotree.js-0.1.9`
(2016-era bundled build) - the inline preview above and the full
"Interactive Tree visualisation" page (`templates/treeviz/tree.html`,
`data.views.tree_visualization`) - were moved to the actively-maintained
npm `phylotree` package (2.6.0, current at the time this was written).
It's the *same* upstream project (`veg/phylotree.js`), just years newer:
D3 v7 core, TypeScript, real tagged releases, none of the ad hoc bundled
concatenation the old vendored file had. `templates/blast/result.html`'s
own "Quick (and inaccurate) tree" was deliberately left on the old
0.1.9 version - out of scope for this change, and not worth touching
opportunistically.

**No build tooling exists in this project (no node, no webpack/esbuild),
so "upgrade the library" meant finding a genuinely CDN-servable browser
bundle, not just an npm package.** Confirmed directly (not assumed):
`phylotree`'s own `package.json` `unpkg`/`jsdelivr` fields point at
`dist/phylotree.js`, a real pre-built UMD bundle - vendored locally
under `assets/phylotree-2.6.0/` (`phylotree.js`, `phylotree.min.js`,
`phylotree.css`, and `phylotree-menus.css` - the last one is a separate
file the npm package ships under `src/render/styles/`, not bundled into
`dist/phylotree.css`, needed for the library's own built-in right-click
context menus to render at all).

**A real bug in that UMD bundle itself, found by actually reading the
unminified output, not assumed:** it declares both `underscore` and
`lodash` as external browser globals, but its own rollup build config
never gave them distinct global names - both defaulted to the
conventional `_`, and rollup only avoided a *local parameter name*
clash inside its own factory function by suffixing the second one to
`_$1`. That's purely an internal variable name; the bundle's actual UMD
header (verified in the unminified `dist/phylotree.js`) reads
`factory(global.phylotree = ..., global._, global._$1)` - i.e. it
genuinely expects a global literally named `_$1` for lodash, which
nothing ever defines on its own. Worked around with
`assets/phylotree-2.6.0/underscore-lodash-shim.js`: load underscore,
capture it (`window.__phylotreeUnderscore = window._`), load lodash
(which overwrites `window._`), then the shim swaps them into the two
slots the bundle actually reads
(`window._$1 = window._; window._ = window.__phylotreeUnderscore;`).
Verified this whole chain works in headless Chrome before writing it
into either template, both against a minimal page and against this
app's *entire* real script/CSS list served from a local instance - it
does.

**API differences from the old vendored version, also verified directly
rather than assumed from the (incomplete) upstream README/API docs:**
- Construction: `new window.phylotree.phylotree(newickString)` (the
  UMD global's own `phylotree` property is the class - confirmed by
  reading the bundle's own `exports.phylotree = Phylotree` line), not
  the old `d3.layout.phylotree()` factory function chain.
- Rendering targets a **container `<div>`**, not a d3 selection of an
  already-existing `<svg>` - `tree.render({container: "#id"|domNode,
  width, height, ...options})` builds the SVG internally. Critically,
  `render()` alone does **not** insert anything into the page - it
  returns a `TreeRender` object; the actual `<svg>` DOM node only comes
  from calling `.show()` on that object, which still has to be
  `appendChild`'d into the container by hand. This isn't documented
  anywhere in the README/API.md fetched during this work - found by
  reading `render()`'s own source and a helper call site
  (`select(rendered_tree.container).node().appendChild(rendered_tree.show())`)
  elsewhere in the bundle, then confirmed empirically (a
  `render()`-only call left the container empty; adding
  `.appendChild(display.show())` produced real content).
- Most option key *names* carried over unchanged from the old version
  (`align-tips`, `show-scale`, `selectable`, `collapsible`,
  `restricted-selectable`, `reroot`, `hide`, `brush`, `zoom`,
  `left-right-spacing`, etc.) - same project, same option vocabulary,
  confirmed by diffing the old vendored file's own internal defaults
  object against the new one's behavior, not by guessing from the name
  similarity alone.

**The inline preview** (`history_contents_provenance_ajax.html`)
follows the exact same build-once/retry/reparent architecture documented
above - only `renderPendingTreePreview`'s actual rendering call changed
(the old `d3.layout.phylotree().svg(d3.select(...))...layout()` become
`new phylotree.phylotree(newick).render({container: $container[0], ...})`
followed by `$container.append(display.show())`), and the retry-on-empty
check now looks for a real `<svg>` inside the container instead of
child nodes of the `<svg>` itself (since the container is a plain `<div>`
now - `#tree-preview-svg` in the markup, kept as-is despite no longer
literally being an `<svg>` tag, to avoid unrelated churn). Nothing about
upgrading the library explains *why* the earlier empty-container timing
bug happened in the first place, so the same defensive retry stayed.

**The full interactive viewer** (`templates/treeviz/tree.html`) is where
the real design decision was: rather than reverse-engineer every one of
the old PRESTO control panel's bespoke controls (phylogram/dendrogram
toggle, linear/radial/slanted layout, ladderizing sort buttons,
bootstrap/branch-length text toggles, tip alignment, manual zoom
buttons, a node-name search/highlight box - all hand-wired in the now-
deleted `assets/presto/load_tree.js` against the old library's API) one
by one against a different, only partially-documented modern API, the
whole bespoke panel was dropped in favor of the new library's own
built-in interaction system (right-click context menus, selection,
zoom/brush) - an explicit choice made with the user rather than
assumed. The page is now just a container `<div>` plus one `render()`
call with `selectable`/`collapsible`/`reroot`/`hide`/`brush`/`zoom`/
`show-scale` all enabled, and a one-line hint below the heading. The
"PRESTO" branding (a name for the old bespoke implementation
specifically) was dropped along with it, in favor of a plain
"Phylogenetic tree viewer" heading - keeping that name on a page that no
longer runs the actual PRESTO code would have been misleading. The
`assets/presto/` directory (d3 v3, `load_tree.js`, the old vendored
`phylotree.js`/`phylotree.css`, bundled font-awesome) is deleted
outright, not left around unreferenced - confirmed nothing else in the
codebase (`grep`'d templates and static references, not assumed) still
pointed at it once this page stopped using it.

**Verified directly, not assumed:** rendering (real SVG with the
correct node/branch counts, no exceptions) for both surfaces, in
headless Chrome, against this app's real vendored static assets served
from a local `docker compose -f docker-compose.standalone.yml -f
docker-compose.dev.yml` instance. This section originally also flagged
the built-in menu as "not verified" - a synthetic `contextmenu` event
never triggered it in headless Chrome - and guessed (wrongly) that this
was just a synthetic-event limitation, writing a "right-click a node"
hint into the page on that assumption. It's actually much simpler: the
menu is wired to a plain `"click"` handler in the library's own source
(`handle_node_click`, called from every node's circle/label click
listener - confirmed by reading it directly, not the incomplete docs),
never `"contextmenu"` at all - so the synthetic `contextmenu` dispatch
was testing an event the library never listens for in the first place,
and the real, live behavior (a real user right-clicking, expecting a
menu per that hint text, and getting the browser's own native menu
instead, since nothing here ever suppresses it) is exactly what got
reported live. Fixed by correcting the hint text to say "click", not
"right-click" - see the toolbar section below for where this surfaced
and how it was actually confirmed working (a real left-click, via
`elementFromPoint` + dispatched mouse events, does open
`.phylotree-context-menu` with real content).
No new Python-level tests were added for either template - both are
pure client-side rendering with no server-side logic change beyond
what `data.tests.TreeVisualizationTest`/`workspace.tests.TreePreviewTest`
already cover (context variables, markup positioning), which still
pass unchanged.

### A real toolbar was added back on top of the built-in UI, on both surfaces

The "lean on built-in UI" decision above still left both tree panels
with no *visible* controls at all - right-click-only discovery, plus
whatever the mouse/scroll gestures happen to be, isn't obviously
findable. A small toolbar was added back to both surfaces (built fresh
against phylotree.js 2.6's own real API, not a port of the old PRESTO
panel's code) rather than reintroducing the old bespoke controls
wholesale - the built-in interaction system (collapse, hide, reroot,
selection) is kept for everything not covered by an explicit button.

Both surfaces share the same shape: a small state object
(`treeOptions`/`window.treePreviewOptions`) plus a `showBranchLengths`
flag, and every control just flips one field and calls a shared rebuild
function - either a full `tree.render(treeOptions)` (layout/align-tips/
support-values - simplest and most reliable given phylotree.js 2.x
*does* expose live accessors for these, see below, but a fresh render is
still what the library's own internal reroot-handling code does
whenever anything changes, verified directly in the vendored bundle)
or, for the branch-length toggle specifically, `display.layout()` on
the *existing* render (keeps the current pan/zoom, since nothing about
that toggle needs a fresh tree). Buttons: a layout (linear/radial)
toggle, align-tips, show-support-values, show-branch-lengths, zoom in/
out, and reset-view (a full rebuild, which conveniently also clears the
zoom transform back to its initial state).

**Verified directly against the vendored bundle, not assumed from the
(incomplete) README/API docs, since the option-name-carried-over
assumption elsewhere in this section turned out right but this needed
checking too:**
- `radial(attr)`/`alignTips(attr)`/`internalNames(attr)` are real, live
  getter/setter methods on the `TreeRender` (`display`) object -
  `display.radial(true).layout()` (matching the *old* API's own
  `tree.radial(!tree.radial()).placenodes().update()` idiom almost
  exactly) re-lays-out in place without needing a fresh `render()` call
  at all. Used for the full-viewer toolbar's own toggles; the inline
  preview's toolbar still does a full rebuild for these three instead,
  for consistency with its own already-established
  `rebuildTreePreviewSvg()`/`treePreviewBranchLengthStyler` split rather
  than mixing two different update strategies in the smaller surface.
- Toggling "show support values" is `internalNames(true)` - internal
  node *names* are what a real newick file's own bootstrap/support
  values usually are, and this option is literally "show internal node
  names as labels" (confirmed by tracing `showInternalName()`'s own
  source, not the option's name alone) - there's no separate
  "bootstrap" boolean that does anything (present in the options
  defaults object but never read anywhere else in the bundle - checked
  directly, a dead/vestigial key in this version).
- There's no built-in option at all for showing branch-length *text*
  labels (only the "branches"/"scaling" options controlling whether
  branch length *proportionally sizes* the drawn geometry, which was
  already the default behavior regardless of this toolbar) - though the
  library does already show a native SVG `<title>` hover tooltip
  ("Length = ...") on every edge, found while tracing this, independent
  of anything added here. The toolbar's own visible text label is a
  small custom `style_edges` callback instead, using
  `this.phylotree.branch_length_accessor(edgeDatum.target)` - the
  library's own accessor (matching how it computes that hover tooltip
  value) - rather than reading the parsed newick's raw `attribute`
  field by hand.
- **A real bug in this library version's `refresh()`**, found by hitting
  it directly (a synthetic reproduction, not a docs warning): its
  edge-styling loop calls the configured `style_edges` callback via
  `edges.each(d => { this.edge_styler(select(this), d); })` - an *arrow*
  function, so `this` inside stays bound to the `TreeRender` instance
  (from `refresh()`'s own enclosing scope) instead of d3's usual
  per-element `this` rebinding for `.each()` callbacks, meaning
  `select(this)` selects the `TreeRender` object, not a DOM node -
  `element.selectAll(...)` inside the callback then throws
  `this.querySelectorAll is not a function`. `layout()`/`update()` call
  the *same* styler through a different, unaffected code path (a plain
  function, not an arrow function, at a different call site - checked
  directly) where `container` is already a proper d3 selection - so the
  branch-length toggle calls `display.layout()`, never `display.refresh()`,
  specifically to avoid this.

Verified end to end in headless Chrome (this app's real vendored static
assets): every toggle on both surfaces, in combination, including that
the inline preview's toolbar survives a simulated poll (the wrapper
gets reparented into a fresh anchor, same as `placeTreePreviewIntoLiveRegion`
already did before this) without losing its already-built tree. No new
Python tests - same reasoning as the section above, this is pure
client-side behavior with no server-side/context-variable change.

### Three real bugs found from actually using the toolbar work above

All three reported live, against a real tree on a real local instance -
none of them were caught by the harness-based verification the toolbar
work above relied on, since none of them are exceptions or missing
DOM nodes; they're all "the thing technically works, but behaves badly
in a way only a real user actually interacting with it would notice."

- **Text far too large relative to the tree in the small inline
  preview.** Confirmed directly (headless Chrome, a real container
  narrower than the SVG's own 800-unit logical width, matching a
  realistic preview panel): phylotree.js 2.x's "responsive" mode does
  scale the tree's *geometry* (nodes, branches) down to fit a smaller
  container via `viewBox` + CSS width, but does **not** scale the text
  down along with it - a node label's `getComputedStyle().fontSize`
  and rendered `getBoundingClientRect().height` both stayed at the
  raw, unscaled `"font-size"` option value (14, the library's own
  default) regardless of how much smaller the SVG was actually
  displayed. In the full-page viewer (plenty of room, no `responsive`
  scaling in play) this never showed up. Fixed by giving the inline
  preview's own `window.treePreviewOptions` a smaller
  `'font-size': 9` - the full viewer's `treeOptions` is untouched,
  since it isn't the "small" one.
- **Click-and-drag getting stuck in "some kind of selection mode."**
  Both `brush` (click-and-drag to rubber-band-select a clade) and
  `zoom` (click-and-drag to pan) were enabled together, on both
  surfaces - the library's own default for `brush` is `true`, which
  this toolbar work had (silently, via not overriding it) inherited.
  The two features bind to the exact same plain-drag gesture, and nothing
  about a brush selection offers a way to back out of it - which is
  exactly the "stuck" feeling reported live. Fixed by setting
  `brush: false` on both `treeOptions` and `window.treePreviewOptions`
  - a drag is now unambiguously "pan," a plain click is unambiguously
  "select/open this node's menu." Verified directly (headless Chrome,
  dispatched a real mousedown/mousemove/mouseup drag sequence): with
  `brush: false`, no `.tree-selection-brush` element exists at all, and
  the same drag correctly updates `display.currentZoomTransform` (a
  clean pan) instead.
- **Left-click on a node did nothing in the small preview, but worked
  in the full viewer - and right-click, which this page's own hint text
  suggested, just opened the browser's native menu.** The second half
  turned out to be a documentation bug in this codebase, not a library
  bug - see this section's own "Verified directly, not assumed"
  paragraph above for the fix (the menu is genuinely wired to plain
  `"click"`, never `"contextmenu"`, confirmed directly in the vendored
  source). The first half was never conclusively separated from the
  `brush`/`zoom` gesture conflict above - a drag-vs-click
  disambiguation problem (which the browser resolves by movement
  distance/timing) is a very plausible explanation for "clicking felt
  like it did nothing" on a small, densely-packed preview where a real
  mouse is more likely to move a pixel or two between mousedown and
  mouseup than on a large, spaced-out tree - and disabling `brush`
  removes the competing gesture entirely. Verified directly (headless
  Chrome, `elementFromPoint` at a node's real on-screen center plus a
  dispatched mousedown/mouseup/click sequence) that a left-click,
  post-fix, correctly opens `.phylotree-context-menu` with real content
  ("Collapse Subtree," a selection-toggle section, etc.) on the full
  viewer - this was, at the time, only actually checked on that one
  surface, not the inline preview too (see immediately below for why
  that gap mattered).

No new Python tests - all three are pure client-side interaction
behavior with no server-side/context-variable change, same reasoning as
the sections above.

### A fourth bug, found immediately after: left-click still did nothing on the inline preview specifically

Reported live right after the three fixes above shipped - the built-in
menu now genuinely opened on the full viewer (confirmed above) but
still silently did nothing on the inline preview, on the same real
tree. Root cause was a real bug in phylotree.js 2.6.0 itself, found by
reading `nodeDropdownMenu`'s own source line by line rather than
guessing: every other DOM lookup in that function correctly uses
`select(container)` (d3's own helper, which accepts a CSS selector
string, a raw DOM node, or an existing d3 selection interchangeably) -
except the one line that actually makes the menu visible, which instead
calls `document.querySelector(container)` directly:

```js
let tree_container = document.querySelector(container); // eslint-disable-line
let rect = tree_container.getBoundingClientRect();
menu_object.style("position", "absolute")....style("display", "block");
```

`document.querySelector()` only ever accepts a selector **string** -
the inline preview's own `rebuildTreePreviewSvg()` was passing
`container: $container[0]` (the actual `<div>` element, not a
selector), which the full viewer's `render({container: "#tree_container", ...})`
never did. Passed a raw DOM element, `document.querySelector()` throws
(the element coerces to the string `"[object HTMLDivElement]"`, not a
valid selector) - an uncaught exception inside a plain d3 `.on("click", ...)`
handler, with nothing higher up the call chain to catch it, silently
aborting `nodeDropdownMenu` on the line *before* `.style("display",
"block")` ever runs. The menu `<div>` itself still gets created earlier
in the same function (a different code path, using the tolerant
`select(container)`), which is exactly why it showed up as "the menu
element exists in the DOM but stays display:none forever" when this
was actually diagnosed (headless Chrome: dispatched a real click at a
node's `elementFromPoint` target, then inspected
`.phylotree-context-menu`'s own computed `display` and
`getBoundingClientRect()` directly, rather than assuming from the
click alone) - not "nothing happens at all" the way it reads from the
outside.

Fixed by passing `container: '#tree-preview-svg'` (a plain selector
string, matching the full viewer's own convention) instead of the raw
element - `#tree-preview-svg` is a unique id in the outer,
never-duplicated shell (see this file's earlier tree-preview sections
for why that's safe), so a string selector is unambiguous here.
Verified directly, the same way the bug itself was found: after the
fix, the same dispatched click makes `.phylotree-context-menu` compute
to `display: block` with a real, correctly-positioned `getBoundingClientRect()`,
on the inline preview specifically. The full toolbar regression (every
toggle, in combination, plus the poll-reparent survival check) was
re-run afterward too, to confirm this one-line change didn't disturb
anything else already verified.

### Copy selected tip names, and export the tree as SVG/PNG

Two more toolbar buttons, on both surfaces: "Copy selected tip names"
and "Export SVG"/"Export PNG". Selection itself is entirely the
library's own existing mechanism (a click on a node opens its menu -
"All terminal nodes"/"Incident branch"/"Path to root" under "Toggle
Selection" already call `display.modifySelection(...)` internally, from
the toolbar work above) - nothing new was built for *making* a
selection, only for *reading it back*.

- **Copy tip names** reads `display.getSelection()` (a real method,
  confirmed directly in the vendored bundle - returns every currently-
  selected node, leaf or internal) and expands any selected *internal*
  node to its own leaf descendants via `display.phylotree.
  selectAllDescendants(node, true, false)`, so selecting a clade's root
  from the menu and selecting its tips one by one both copy the same
  tip name list. Copies via `navigator.clipboard.writeText()`, with a
  fallback (and a fallback-on-*rejection*, not just on the API being
  entirely absent) to the same temporary-textarea-plus-`execCommand`
  approach the Workspace permalink button already uses elsewhere in
  this codebase, for consistency.
- **SVG/PNG export** clones the live `display.svg.node()`, sets explicit
  `width`/`height`/`viewBox` on the clone (needed for the inline
  preview specifically, which renders "responsive" - no fixed
  width/height attributes on the live SVG to begin with), and - the one
  non-obvious part - embeds `phylotree.css`'s own text inside a
  `<style>` element in the exported SVG. Without this, an exported file
  would come out unstyled (plain black shapes, no node colors) - a
  serialized SVG fragment doesn't carry the *page's* external
  stylesheet with it. Fetched once (same-origin, so no CORS concern in
  real use) and cached rather than hand-copied into these templates, so
  it can't drift out of sync with whatever's actually vendored. PNG
  export then rasterizes that exported SVG onto a `<canvas>` (2x scale
  for a sharper export) and calls `canvas.toBlob(..., 'image/png')` -
  the `<img>` used to draw onto the canvas is loaded from a base64
  `data:` URI, not a `URL.createObjectURL()` blob: URL, specifically to
  avoid a known class of browser bug where a blob: URL can leave the
  canvas "tainted" (blocking `toBlob()`) even for same-document,
  same-origin SVG content that a data: URI doesn't hit.

**A second real bug found while building this, more serious than the
branch-length-toggle-specific one already documented above:**
`display.modifySelection()` - the library's *own* selection mechanism,
called internally by the built-in menu's "All terminal nodes"/etc.
actions, i.e. the exact feature "copy tip names" depends on - also
calls the same buggy `refresh()` internally. Since this toolbar's own
`branchLengthStyler`/`treePreviewBranchLengthStyler` is registered via
`style_edges()` unconditionally (not just while the branch-length
toggle is on - the callback runs on every edge regardless, and checks
the toggle itself as its first real line of logic), simply *having*
that toggle installed was enough to make selecting anything via the
built-in menu throw and break, independent of whether branch lengths
were ever shown at all. Caught live, building this exact feature - not
by the earlier toolbar verification, since that never exercised
`modifySelection()` (only this toolbar's own `.layout()`-based toggle,
which was already known to avoid `refresh()`).

Fixing this took two attempts: the first guard checked
`typeof element.selectAll !== 'function'`, which still threw -
`select()` (d3's own selection constructor) always returns a full
Selection object with every method present, *regardless* of what it's
actually wrapping, so `element.selectAll` is a function either way; it
only throws **inside** `selectAll()`, once it tries to call
`querySelectorAll` on the underlying wrapped object. The working guard
instead checks the *wrapped node itself* -
`element.node() && typeof element.node().querySelectorAll ===
'function'` - which correctly distinguishes a real DOM-wrapping
selection from `refresh()`'s broken one (wrapping the `TreeRender`
instance). Applied to both `branchLengthStyler` (full viewer) and
`treePreviewBranchLengthStyler` (inline preview) identically. Verified
directly (headless Chrome): a real `display.modifySelection(tips)`
call, mirroring exactly what the built-in menu's "All terminal nodes"
action does, no longer throws, and `getSelection()` correctly reflects
the selection afterward - on both surfaces.

Verified end to end (headless Chrome, this app's real vendored static
assets, the real vendored `phylotree.css` content - not a stand-in
string - fetched once via `curl` and mocked into `$.get` since a
`file://` test page can't itself cross-origin-fetch it the way a real
same-origin deployment does): a real clade selection, its tip names
correctly extracted (including the internal-node-selection expansion
case), a captured SVG export blob containing both real tree markup and
the embedded CSS, and a captured PNG export blob with a real, non-trivial
size and no canvas-tainting error - on both surfaces, plus the full
existing toggle regression re-run afterward to confirm nothing else
regressed. **Not verified** (a real limitation of headless/synthetic-
click automation, not a known bug): whether `navigator.clipboard.
writeText()` itself actually places text on a real system clipboard -
`navigator.clipboard` is a read-only browser property that can't be
mocked by simple assignment, and a script-triggered synthetic click
doesn't carry the "real user gesture" credit the Clipboard API
requires, so the write silently no-ops in this exact test setup
regardless of whether the underlying code is correct. Worth a real
manual click to confirm.

### A third layout: "unrooted" (distinct from the existing "circular"/radial one)

The toolbar's layout control was a 2-way `is-radial` toggle
("Linear"/"Radial"). Requested: a third, genuinely different "unrooted"
layout - the name is a real source of confusion here, since an
equal-angle unrooted layout is itself sometimes informally called
"radial" too, easy to conflate with phylotree.js's own `is-radial`
option (a circular layout rooted at the center - a different algorithm
entirely). Confirmed directly against the vendored bundle (not assumed
from the name alone) that the library has a real, separate, working
third option for exactly this: `is-unrooted` / the `unrooted()`
accessor, genuinely read in several real layout-computation code paths
(`showInternalName`-adjacent direction logic, the core layout function,
etc.) - not a vestigial/unused option the way `bootstrap` turned out to
be earlier in this file. Verified empirically too: rendering the same
tree with `is-radial` vs `is-unrooted` produces different node
transform coordinates, not the same layout under two names.

The old "Linear"/"Radial" 2-button group became a 3-button
"Linear"/"Circular"/"Unrooted" group on both surfaces (renaming
"Radial" to "Circular" specifically to stop colliding with the new
"Unrooted" button's own informal "radial" nickname) - `is-radial` and
`is-unrooted` are never both true at once (nothing in the library
enforces that itself; `setLayout()`/`setTreePreviewLayout()` always set
both flags together, one true and one false, whichever button was
clicked). Same rebuild-from-scratch pattern as every other layout-
affecting toggle already in this toolbar. Also added proper `active`-
class tracking to the full viewer's layout buttons for the first time
(the inline preview's other toggle buttons already did this; the full
viewer's plain Linear/Radial pair never had it, since with only two
mutually exclusive states the default/non-default one was implied -
worth doing properly now that there are three).

Verified in headless Chrome (both surfaces): clicking each of the three
layout buttons in sequence correctly sets exactly one of
`is-radial`/`is-unrooted` and clears the other, moves the `active` CSS
class to the clicked button and off the other two, and the rest of the
existing toggle regression (align tips, support values, branch lengths,
zoom, reset, the inline preview's poll-reparent survival) still passes
unchanged afterward.

### A negative branch length breaks the new unrooted layout specifically

Reported live against a real tree with `Tant_cDNA:-0.00007` - a small
negative branch length, the kind of numerical-correction artifact some
phylogenetic methods leave near true zero (not a data error to reject,
just not physically meaningful as a length). In the unrooted layout
specifically, that one branch rendered roughly **800 SVG units long**,
against a tree where the next-longest real branch was ~230 units and
most branches were single digits - a real, large visual defect, not a
subtle one. Linear and circular layouts were unaffected - specific to
unrooted's own equal-angle direction-vector math.

Root cause, found by measuring actual rendered edge lengths and
`branch_length_accessor()`'s return value directly against the real
tree (not guessed): `branch_length_accessor` clamps a negative length to
exactly `0` - and it's that **zero**, not the negative sign itself, that
degenerates the unrooted layout's per-edge direction vector (confirmed
by testing a tiny *positive* epsilon in place of `0`, which did **not**
fix it, before finding what does). What actually fixes it: stripping
just the minus sign and keeping the branch's original magnitude
(`-0.00007` -> `0.00007`) - verified directly, both offline and against
the real live page (headless Chrome, clicking the real "Unrooted"
toolbar button and re-measuring: the tree's longest edge afterward was
~313 units, matching its real longest branch, with no ~800-unit
outlier).

Fixed by sanitizing the newick string itself, once, right where each
surface first receives it - `templates/treeviz/tree.html`'s `var
newick = "...".replace(/:-(?=[\d.])/g, ':')`, and the inline preview's
equivalent applied once when `window.treePreviewPendingNewick` is first
set (not repeated on every `rebuildTree()`/`rebuildTreePreviewSvg()`
call) - rather than relying on phylotree.js's own clamping, which by
the time it runs has already fed the broken zero into the layout math.
Applied unconditionally (not just when the unrooted layout is active) -
a negative branch length isn't meaningful in the *other* two layouts
either, even though they happen to tolerate it without visibly
breaking; sanitizing once regardless of which layout is currently
selected is simpler than trying to apply it only when needed.

No new Python tests - this is a pure client-side newick string
transform with no server-side/context-variable change, same reasoning
as this file's other tree-toolbar sections. Verified end to end
(headless Chrome): the full existing toggle regression (layout
switching between all three, align tips, support values, branch
lengths, zoom, reset) still passes unchanged with the sanitizing in
place, on both surfaces.

### Tip label font size +/- controls

Two more buttons, both surfaces: increase/decrease the tip label font
size (2px per click, clamped to [6, 40]). Straightforward-looking, but
the actual mechanism needed real investigation, not just passing a
bigger number to an obvious option:

- **The library's own `font_size()` accessor method is completely
  unreachable.** Confirmed directly (not guessed): the `TreeRender`
  constructor sets `this.font_size = this.options["font-size"]` - a
  plain instance property - which permanently shadows the same-named
  prototype method mixed in elsewhere in the bundle. `display.
  font_size(20)` throws `"display.font_size is not a function"`,
  because property lookup finds the instance's own number (14) long
  before it would ever reach the prototype's method.
- **Setting the `"font-size"` render option alone doesn't make an
  *increase* visible either.** Confirmed empirically: rendering with
  `"font-size": 24` still measured a computed tip-label font-size of
  14px. The actual rendered size
  (`this.shown_font_size`) is computed as `Math.min(this.font_size,
  this.scales[0])`, and under this library's default spacing mode
  ("fixed-step"), `this.scales[0]` is just `this.fixed_width[0]` -
  hardcoded to `14` in the constructor, entirely independent of the
  "font-size" option. A *decrease* (e.g. `"font-size": 8`) still worked
  fine on its own, since 8 is already below that same 14 cap either way
  - which is what made the bug easy to miss testing only in one
  direction.
- **The real lever is the library's own live `spacing_x()` accessor**
  (unaffected by the `font_size()` shadowing bug - nothing sets
  `this.spacing_x` as an instance property) - it maps directly onto
  `fixed_width[0]`, i.e. the same value that caps `shown_font_size`.
  Raising it past the desired font size unlocks that size. Its own
  built-in re-render (calling `this.placenodes()` when set) wasn't
  enough on its own to recompute `shown_font_size` either, confirmed by
  testing - only a full explicit `.layout()` call afterward actually
  did. `applyTipFontSize()` (full viewer) /
  the inline preview's equivalent block in `rebuildTreePreviewSvg()`
  both: set `treeOptions["font-size"]`, do the normal full rebuild, then
  call `display.spacing_x(fontSize, true)` + `display.layout()` only
  when the current `spacing_x()` is smaller than the new font size (a
  no-op skip on a pure decrease, since a bigger spacing_x left over from
  an earlier increase is harmless - `shown_font_size`'s own `Math.min`
  already caps it back down correctly via the smaller "font-size" value
  itself).
- Raising `spacing_x` also means more vertical space between sibling
  tips generally, not just a bigger font cap - an intentional,
  reasonable side effect (bigger text needs more room to avoid
  overlapping labels), not a workaround for something unwanted.

Verified end to end (headless Chrome, both surfaces): clicking increase
three times then decrease four times from the same starting point
produced the expected net-one-decrement font size at every step (14 ->
16 -> 20 -> 12 on the full viewer; 9 -> 11 -> 15 -> 7 on the inline
preview, matching its own smaller default), each time reading the
*actual computed* CSS font-size off a real rendered tip label, not just
trusting the option value was set. The full existing toggle regression
was re-run afterward on both surfaces too. No new Python tests - same
reasoning as this file's other tree-toolbar sections, pure client-side
behavior with no server-side/context-variable change.

### Width/height range sliders - and a real architectural finding they forced

Two `<input type="range">` controls, both surfaces, for the tree's own
`width`/`height` render options. Sounds like it should be as simple as
wiring two sliders to `treeOptions.width`/`.height` and rebuilding - it
wasn't, because of a real, significant finding about how this library
actually sizes a tree:

**Under phylotree.js 2.x's own *default* spacing mode
("left-right-spacing"/"top-bottom-spacing": "fixed-step"), the
"width"/"height" render options are completely ignored for layout
sizing.** Confirmed by reading `do_lr()`'s and the equivalent
top-bottom logic directly: under fixed-step, `this.size[0]` (leaf/
vertical extent) is computed as `this._extents[0][1] *
this.fixed_width[0]` and `this.size[1]` (depth/horizontal extent) as
`this.max_depth * this.fixed_width[1]` - both driven purely by the
tree's own shape (leaf count, depth) and `fixed_width`
(`spacing_x()`/`spacing_y()`, the same accessors the tip-font-size
feature above already uses), **never** by `this.width`/`this.height`.
Verified empirically too: doubling both `width`/`height` options and
rebuilding left the tree's own rendered extent (measured directly off
node transform coordinates) completely unchanged. Only the *other*
branch of that same logic - `"fit-to-size"` mode, which computes
`this.scales[0]`/`[1]` from `(this.size[0/1] - padding) /
extent[0/1]`, i.e. actually starting from the width/height option - ties
rendered size to those options at all.

Both `treeOptions`/`window.treePreviewOptions` were switched to
`"left-right-spacing": "fit-to-size", "top-bottom-spacing":
"fit-to-size"` for this reason - not something the width/height
sliders opt into per-use, a permanent mode change, since there's no
sane way to offer working sliders without it. Verified this doesn't
change the *rendered look* of a normally-sized tree in any of the three
layouts, only how its size responds to width/height.

**Genuinely nice side effect: this made the tip-font-size feature
simpler.** The `spacing_x()`-bumping workaround `applyTipFontSize()`
needed (see the section above) was specifically compensating for
fixed-step mode's `scales[0] = fixed_width[0]` cap - under
`fit-to-size`, `scales[0]` comes from the width/height option instead,
which for any reasonably-sized canvas is comfortably larger than a
normal tip font size. Confirmed empirically: `"font-size": 24` alone,
with no `spacing_x()` involvement at all, now measures as a real 24px
computed font-size. `applyTipFontSize()`/the inline preview's
equivalent were simplified accordingly - the workaround is gone
entirely, not just unused.

For the **inline preview specifically** (the one surface using
`responsive: true`), the width/height sliders behave a bit differently
from a literal "resize the picture" control: since CSS forces the
displayed width to 100% of its container regardless of the `width`
option, changing "Width" doesn't change the pixel width shown - it
changes the tree's internal aspect ratio (`viewBox="0 0 width
height"`), i.e. how tall the preview ends up once that fixed width is
applied via `height: auto`. "Height" has a more direct effect (visibly
taller/shorter, matching the ratio). Confirmed directly (headless
Chrome, an artificially narrowed container matching a realistic preview
column): the *displayed* width stayed capped at the container's own
width in every case, while displayed height scaled exactly with the
viewBox aspect ratio (e.g. 400x900 -> displayed 700x1575, matching
400:900 = 700:1575). Both sliders are still offered - "Width" is a real
tuning knob (how much horizontal vs. vertical room the layout algorithm
gets to work with), just not literally "how many pixels wide it looks."

Verified end to end (headless Chrome, both surfaces): the sliders
genuinely grow/shrink the tree's own rendered extent (measured directly
off node coordinates, not just the SVG's own declared size) - roughly
2x width option -> 2x rendered extent, consistent with `fit-to-size`'s
own scale computation - and the *entire* existing regression suite
(layout switching between all three, align tips, support values,
branch lengths, zoom, font size, selection/copy-tip-names, SVG/PNG
export, the inline preview's poll-reparent survival, and the negative-
branch-length unrooted-layout fix re-checked against the real live
page) was re-run after this mode switch and still passes unchanged -
this touches core layout sizing shared by every other feature in this
toolbar, so all of it needed re-confirming, not just the two new
sliders. No new Python tests - pure client-side behavior, same
reasoning as this file's other tree-toolbar sections.

### Width/height sliders should resize the tree, not the page

Immediate follow-up bug report: the height slider was growing the
*visible panel* on the page along with the tree, not just the tree's
own content - on the full viewer, `#tree_container` (non-responsive
mode) had no CSS height at all, so its box just grew to whatever
`svg.attr("height", ...)` set (see `set_size()`/`initialize_svg()`
above); on the inline preview (`responsive: true`), the svg's own style
is `width: 100%; height: auto`, so a taller `height` option widens the
`viewBox`'s aspect ratio, which - with width pinned to 100% of the
container - renders proportionally taller on the page too. Either way,
the container was sized *by* its content instead of the other way
around, so "scale the tree" and "grow the page" were the same thing.

Fixed by giving both containers a genuinely fixed CSS `height` plus
`overflow: auto` - `#tree_container { height: 800px; }` (matching
`treeOptions`'s own default `height: 800`, so the tree fits with no
scrollbar at its starting size) and `#tree-preview-wrapper .panel-body
{ height: 420px; }` (matching `window.treePreviewOptions`'s default
`height: 420`, same reasoning). Past that starting size, a slider still
genuinely grows the tree's own rendered extent exactly as before (see
the section above) - it just now overflows within a viewport of fixed
visible size, scrollable via the browser's native scrollbars, rather
than pushing the rest of the page down. This is a pure CSS containment
fix - no JS changed, the sliders' own handlers (`rebuildTree()`/
`rebuildTreePreviewSvg()`) are untouched.

Verified directly (headless Chrome, both surfaces, reading
`getBoundingClientRect()` on the container/panel-body before and after
driving each slider to its max): container height/width are bit-for-bit
identical before and after in every case, `scrollHeight`/`scrollWidth`
exceed `clientHeight`/`clientWidth` once a slider is pushed well past
its default (confirming the content is actually overflowing rather than
silently clipping), and shrinking a slider back down still leaves the
container at its original fixed size throughout. No new Python tests -
pure CSS, same reasoning as this file's other tree-toolbar sections.

### Tip font size +/- buttons replaced with a range control

Both surfaces' "Tip font size" +/-2px buttons (`font_size_increase`/
`font_size_decrease`, `tp_font_size_increase`/`tp_font_size_decrease`)
were swapped for a single `<input type="range">`
(`tree_font_size_range`, `tp_font_size_range`, both `min="6" max="40"
step="1"`, matching the buttons' own existing clamp range) - the same
control shape the width/height sliders already established on both
surfaces. `applyTipFontSize()`'s own body (full viewer) and the inline
preview's equivalent inline handler are unchanged - only how
`tipFontSize`/`window.treePreviewOptions['font-size']` gets set
changed, from `Math.min/max(current +/- 2, ...)` on a click to
`parseInt(this.value, 10)` on the range's own `'input'` event (same
"fires continuously while dragging" choice already used for the width/
height sliders, for the same immediate-feedback reason).

No behavior regression from the switch: `shown_font_size`'s own
`Math.min(this.font_size, this.scales[0])` cap (see the tip-font-size
section above) still applies exactly the same way regardless of how
`"font-size"` gets set - confirmed directly (headless Chrome, both
surfaces): dragging the slider to its max (40) on a tree/container
whose current `fit-to-size` `scales[0]` is smaller than 40 still caps
the *computed* rendered size at that smaller value, same as the old
+/- buttons would have if clicked enough times to reach the same
option value. The full existing toggle regression (layout switching,
align tips, support values, branch lengths, zoom, width/height sliders,
the panel-stays-fixed-size CSS above, selection/copy-tip-names, SVG/PNG
export, the inline preview's poll-reparent survival) was re-run
afterward on both surfaces and still passes unchanged. No new Python
tests - pure client-side control swap, same reasoning as this file's
other tree-toolbar sections.

### Width/height/font sliders weren't actually independent on the inline preview

Reported live: dragging the Width slider on the workspace/history
preview visibly changed the tree's height and font size too, not just
its horizontal extent - despite the width handler only ever touching
`window.treePreviewOptions.width`. The full viewer never had this bug
(confirmed directly, not assumed - see below); it was specific to the
inline preview's own `responsive: true` mode.

**Root cause: `responsive: true` renders via an svg `viewBox`, not real
width/height attributes, and viewBox-to-viewport scaling is isotropic
(the same factor on every axis) whenever the *displayed* size is
externally pinned - which it is here** (`style("width", "100%")
.style("height", "auto")`, see `initialize_svg()` in the vendored
bundle). With the container's physical width fixed, widening the
`viewBox` (i.e. raising the "width" option, which sets `viewBox="0 0
width height"`) necessarily shrinks the effective pixels-per-unit
factor - on *both* axes, since a viewBox has one scale, not two
independent ones - so the displayed height shrinks too, and with it
every element sized in svg user units, including tip label text.
Confirmed directly (headless Chrome, measuring real `getBoundingClientRect()`
values, not the svg's own internal viewBox numbers which don't reveal
this): doubling only the "width" option roughly halved the *displayed*
height of the same tree, with "height"/"font-size" never touched.
`getComputedStyle().fontSize` on a text element is *not* a reliable way
to check this, incidentally - it reports the authored/attribute value,
not the effective on-screen size after viewBox scaling, which is
exactly why this file's own earlier verification of the font-size
slider (see that section above) didn't already catch this - it happened
to only ever test font size in isolation, never alongside a width
change.

**Fixed by switching `window.treePreviewOptions.responsive` to `false`**
- matching `templates/treeviz/tree.html`'s own full viewer, which
renders with real `width`/`height` svg attributes and no viewBox at
all, and was never affected by this in the first place (confirmed
directly: an isolated width-only change against the vendored bundle in
non-responsive mode left the rendered vertical extent and `scales[0]`/
`shown_font_size` completely unchanged). With no viewBox, "width" and
"height" size their own axis independently by construction - a tree
wider or taller than the fixed-size panel (see the section above) now
genuinely overflows into that panel's own scrollbars instead of being
silently rescaled to fit, which is also exactly the "the tree can
potentially be larger than the viewport" behavior asked for alongside
this fix. `buildTreePreviewExportableSvg()` (SVG/PNG export) needed no
change - it already set `width`/`height`/`viewBox` explicitly on the
exported clone regardless of the live svg's own mode.

**A second, unrelated bug found while verifying this fix, pre-existing
and not introduced by it:** `tp_height_range`'s declared `value="420"`
was never actually reachable given its own `min="200" step="50"` (valid
steps are 200, 250, 300, ... - 420 isn't one of them) - the HTML range
input spec's value-sanitization algorithm silently snaps an
out-of-step value to the nearest valid one *whenever it's set*,
including the initial parse of the `value` attribute on page load, not
just on drag. So this slider's real starting value was always `400`,
one silent step away from the `420` both its own markup and
`window.treePreviewOptions`'s own default height claimed - invisible in
normal use (dragging from an already-snapped position never re-triggers
the mismatch), but exactly the kind of thing that surfaces as a
confusing "off by one step" once something (here, this fix's own
regression test, setting `.val(420)` programmatically to reset between
checks) tries to treat 420 as the slider's real value. Fixed by
widening its `step` to `10` (200, 210, 220, ... does include 420) -
the width slider and both surfaces' other range inputs were checked
too and don't have this misalignment.

Verified end to end (headless Chrome): width, height, and font-size
changes, applied one at a time, each leave the other two - and the
fixed-size panel from the section above - completely unaffected
(`getBoundingClientRect()` measurements before/after every change), and
a tree pushed well past its default size genuinely overflows
(`scrollHeight`/`scrollWidth` exceeding `clientHeight`/`clientWidth`)
rather than rescaling. The full existing toolbar regression (layout
switching, align tips, support values, branch lengths, zoom, the
poll-reparent survival check) was re-run afterward and still passes
unchanged. No new Python tests - pure client-side rendering-mode
change, same reasoning as this file's other tree-toolbar sections.

### Home page: download banner for the Firefox browser extension

A separate, external project
(`C3BI-pasteur-fr/ngphylogeny-browser-extension`) ships a Firefox
extension that lets a user paste sequences from any web page straight
into an NGPhylogeny One Click or BLAST form - this app has no code of
its own for it, only a place to point people at the release. Added a
promotional banner to the home page (`templates/home.html`, right after
the existing `{% include "include/phylogeny_analysis_list.html" %}`)
linking directly to the versioned GitHub release asset
(`.../releases/download/v0.2.0/....xpi`) - Firefox's own
`.xpi`-extension handling shows its native "Add extension?" install
prompt on navigating straight to that URL, no App-side download view or
storage needed.

Deliberately **not** added to `templates/include/phylogeny_analysis_list.html`
itself, even though the banner sits directly below that include's own
markup - that partial is also reused, unmodified, by
`templates/phylogeny_analysis_choices.html` (a separate "Phylogeny
Analysis" page reachable from elsewhere), and the ask was specifically
for the home page. Keeping the banner in `home.html`'s own `{% block
content %}` instead of inside the shared include means the other page
using that include doesn't pick up a banner nobody asked to put there.

Went through this session's usual "propose the UI change as a mockup
built from the page's real layout/colors before touching templates"
step first - two Artifact-canvas options (a fourth card slotted into
the existing One Click/Advanced/A la Carte row, vs. a separate banner
below that row) were built matching the real page's actual accent
color (`#1f77b4`), card gradient/border treatment, and
`"Helvetica Neue", Helvetica, Arial, sans-serif` font stack (all read
directly from `assets/css/home.css`/`custom.css`, not guessed). The
banner option was chosen - it reads as a distinct callout for a
one-off external tool rather than a fourth, visually-equal workflow
choice competing with the three core submission paths, and doesn't
force `phylo-analysis`'s existing 3-wide grid to become an uneven
4-wide one.

New CSS (`assets/css/home.css`): `.extension-banner` (a
left-accent-bordered callout, same `#1f77b4` accent and light-blue tint
as the mockup, not reusing `.phylo-analysis`'s own card styling since
this isn't one of those cards) plus a generic `.badge-new` pill (amber
`#e8871e`, matching the mockup's own "NEW" tag) - the closest existing
precedent in this codebase for a colored pill is the workspace history
page's `.status-pill-*`/`.itol-badge` set (see the step-chain/dataset-
table sections above), but those are state-specific (finished/running/
error) and not reusable here, so a small new class was added instead
of stretching an unrelated one.

No new Python tests - a static link + CSS addition on an already-
covered page (`data.tests.StaticPagesSmokeTest.test_pages_return_200`
already renders `home.html` end to end and continues to pass unchanged);
nothing here has server-side logic or a context variable to unit test,
same reasoning as this file's other pure-template/CSS sections.

### Documentation page: browser extension section, stale content removed

`templates/documentation.html` never mentioned the Firefox extension at
all. Added a "Browser Extension" section (with a `.badge-new` "New"
pill, matching the home page banner) - checked the extension's actual
local checkout (`../ngphylogeny_browser_extension`, a sibling repo) for
its real latest tag and README rather than guessing: the app's own
references to it were stuck on `v0.3.0`, but the real latest tag is
`v0.5.1`, with two real functionalities added since - fetch-by-accession
(NCBI/UniProt) and fetch-orthologs via OrthoDB - that the doc section
now describes alongside the original page-detection flow. Both
`templates/home.html`'s banner and the new doc section were bumped to
the real `v0.5.1` `.xpi` asset (`4d1996c9cfc44481a440-0.5.1.xpi`,
verified via the GitHub API directly, not assumed from the version
number alone - the hash prefix is fixed across releases, only the
version suffix changes).

`.badge-new` moved from `home.css` (home-page-only, loaded only via
that template's own `{% block stylesheet %}`) into `custom.css`
(loaded on every page via `base.html`) once the documentation page
needed the same pill - same "used from a second page -> move to the
global stylesheet" precedent as the dataset-table CSS move documented
elsewhere in this file, rather than duplicating the class or pulling in
all of `home.css` just for one rule.

Also removed, both stale relative to the actual current deployment:
- The "Example video" section - the referenced file was never deployed
  on the new prod.
- The old "Run NGPhylogeny.fr locally (Docker)" instructions, which
  still described the pre-docker-compose-rewrite two-image `docker run`
  workflow (`evolbioinfo/ngphylogeny`/`evolbioinfo/ngphylogeny-galaxy`,
  images that predate this branch's own Docker rewrite - see "Docker"
  above). Replaced with the actual current `docker compose up -d` /
  `docker-compose.standalone.yml` commands from README.md, plus a link
  to it for the rest of the configuration options.

Multi-line shell snippets in this section use raw `<pre>` HTML, not
triple-backtick fenced code blocks - `markdown2`'s configured `extras`
(`MARKDOWN_STYLES` in `settings/base.py`: `code-friendly`, `tables`)
don't include `fenced-code-blocks`, so a ``` block silently collapsed
into a single-line `<p><code>...</code></p>` with the newlines lost
instead of a real `<pre>` block - caught by actually rendering the page
and inspecting the output HTML, not assumed from the markdown source
alone.

Separately, found and removed several leftover debug `print()`
statements scattered across the codebase (`tools/models.py`,
`workspace/signals.py`, `workflows/models.py`, `utils/biofile.py`,
`workflows/views/wkadvanced.py`, `data/views.py`) while reading through
production logs for unrelated issues - raw, unstructured output (a
dataset dict, a full workflow JSON dumped twice, a bare mimetype
string) going straight to stdout in production with no diagnostic
structure, adding noise alongside real tracebacks. No behavior change;
removing them also stopped `python manage.py test` itself from printing
that same noise into its own output.

### Real production incident: `ngphylogeny-web` OOMKilled / CPU-starved probes

`kubectl describe pod` on a live `ngphylogeny-web` pod
(`ngphylogenyfr-prod`, 2026-09-23) showed `Last State: Terminated /
Reason: OOMKilled / Exit Code: 137` after ~16.5 minutes running, plus
repeated `Liveness`/`Readiness probe failed: context deadline exceeded
(Client.Timeout exceeded while awaiting headers)` events against the
trivial `/status` endpoint. Root cause, found by also pulling the
namespace's real `kubectl describe limitrange`/`describe quota` output:
the `web` container had **no explicit `cpu:` request/limit at all** -
every container in this namespace silently falls back to the
namespace's own `project-limit-range` default (`500m`/`500m`, request
== limit, no burst) - so all 4 uwsgi `--processes` (8 execution
contexts counting `--threads 2`) were sharing half a CPU core total,
independent of memory pressure. That alone plausibly explains the probe
timeouts (a trivial endpoint starved of CPU can still miss a 1s
default probe timeout); the resulting slow/backed-up request handling
under load is a plausible contributor to the OOM alongside it.

Fixed in `manifest.yaml`'s `web` Deployment:
- `resources`: memory `512Mi/1Gi` -> `1Gi/2Gi`; added explicit
  `cpu: 500m` request / `1000m` limit (previously unset, silently
  defaulting to the namespace's `500m`/`500m`). Sized by actually
  reading the namespace's real quota (`requests.cpu`/`limits.cpu` both
  `4` hard, `2500m` used at the time - 5 containers x the `500m`
  default) and leaving headroom even while the one-shot `init` Job
  (also no explicit `cpu:`, another transient `500m` default) runs
  alongside this Deployment during a deploy -
  `.gitlab-ci.yml`'s `.deploy` script applies the whole manifest in one
  `kubectl apply` and only *waits* for the Job afterward, not before,
  so it briefly coexists with the Deployments' own pods.
- `--processes`: `4` -> `8`. Doubling process count alone, on an
  unset/still-500m `cpu:`, would have made things *worse* - 8 processes
  squeezed into the same ceiling 4 had (worse per-process budget, not
  more capacity) - the `1000m` limit keeps the same ~125m/process ratio
  the old 4-process/500m default had, just explicit and doubled
  alongside the process count.
- `readinessProbe`/`livenessProbe` `timeoutSeconds`: unset (Kubernetes'
  own `1s` default) -> `3`. The actual observed failure was a literal
  timeout, not a wrong status code - `1s` is razor-thin for a
  Python/WSGI process under any real load, and this exact 1s default
  was already implicated once before in a related incident (see the
  step-chain "pod restart" section above).

Verified live end to end after redeploying: `kubectl get pod ... -o
jsonpath='{.spec.containers[0].args}{.spec.containers[0].resources}'`
confirmed the new config was actually running (`--processes 8`,
`limits: {cpu: 1, memory: 2Gi}`), zero OOM/probe-failure events since.

### Real production incident: Running Jobs and Daily Report pages slow - missing indexes

Both investigated the same way: reproduced the exact ORM-generated SQL
and ran `EXPLAIN ANALYZE` directly against the live production database
(read-only, via `kubectl exec` into the `postgres` pod) rather than
guessing from the code alone.

**`workspace.views.running_jobs_view`**: `WorkspaceHistory` has
**701,949 rows** in production; the view's own filter (`monitored=True,
finished=False, deleted=False`) matches only **9** of them, but with no
index on any of those three columns, Postgres had no choice but a full
sequential scan every time - measured at **~2.8s** for that one query
alone. Same story for `BlastRun`'s half of the same view
(`status__in=[PENDING, RUNNING], deleted=False`), on a much smaller
table so less costly in practice but equally unindexed. Fixed with a
**partial index** on each (`workspace.WorkspaceHistory.Meta.indexes`'
`wsph_running_jobs_idx`, `blast.BlastRun.Meta.indexes`'
`blastrun_running_idx`) - scoped to exactly the "still running"
condition each view filters on, so the index itself stays tiny
regardless of how large the underlying table grows, rather than
indexing every historical row. Confirmed live post-fix: the same query
dropped to **0.27ms**, now an `Index Scan`.

**`workspace/reports.py`'s daily-report queries** (`gather_last_7_days`,
`gather_period_totals`, `gather_all_time`) all touch
`WorkspaceHistory.created_date`, also with no index at all - each
measured **~3.7-4s** (**~14.4s total** across the three), full
sequential scans/external sorts, dominating the report's real
generation time far more than the matplotlib chart rendering this
module's own comment used to blame (that comment was accurate once,
just stale at 700K+ real rows). Two fixes:
- `WorkspaceHistory.created_date` got `db_index=True`.
- `gather_last_7_days()`'s filter was rewritten from
  `created_date__date__gte=start` to a plain `created_date__gte=<a
  real datetime>` range - the `__date` lookup compiles to
  `django_datetime_cast_date(created_date, UTC, UTC) >= ...` on
  Postgres, wrapping the column in a function call that made even a
  plain index on it unusable; a bare range comparison against the raw
  column is what actually lets the new index apply.

That index alone dropped `gather_period_totals()`'s own `ORDER BY
created_date LIMIT 1` lookup from **~3.7s to ~0.13ms** (`Index Only
Scan`, 0 heap fetches), but its `GROUP BY date_trunc('week',
created_date)` aggregation itself only dropped to **~1.3s** - a
full-table "since the beginning" aggregate genuinely has to visit
every row once, indexing only removes the *unnecessary* heap I/O, not
the inherent per-row work. `gather_all_time()` wasn't touched by the
`created_date` index at all (it groups by `workflow_category`/
`workflow_steps`/`workflow_id` instead, still a plain `Seq Scan`,
**~2.9-3.2s**) - fixed separately with a second, non-partial covering
index (`wsph_alltime_category_idx` on those three columns), turning it
into an `Index Only Scan` too, confirmed dropping to **~1.4s** for the
same "avoid the heap, not the row count" reason.

Given `gather_all_time()`/`gather_period_totals()` are inherently
full-table, all-time aggregates - and the table only grows - the
`workspace.reports.build_report_web_context()` 15-minute cache
(`REPORT_WEB_CACHE_TTL`) was **deliberately kept**, not removed even
after indexing: real measured floor for the whole report, post-fix, is
still ~5-6s of DB time plus ~3.2s of real matplotlib chart rendering
(6 charts, individually timed) - not something further indexing alone
can eliminate, and this table's row count trends upward, not down.

As with every other field-shape/index change in this project,
migrations aren't committed and regenerate fresh per deploy (see
"Migrations are not committed" above), so `migrate` alone silently
no-ops these on the already-migrated production database - each needed
the equivalent `CREATE INDEX CONCURRENTLY` run by hand directly against
the live Postgres. `ngphylogenyfr-dev` lacked all four until 2026-11-06, when
they were added the same way, with `launchmonitorworkspaces` taking 6-10s
there until then: a new database built by `init` gets them, one restored
or already migrated doesn't. To get the exact SQL, Django's own
`schema_editor(collect_sql=True)._model_indexes_sql(Model)` works here, since
the pods hold no migration files for `sqlmigrate` to read. Claude Code's own auto-mode classifier blocks
running DDL against a database directly (even read-only diagnostic
`EXPLAIN ANALYZE` queries were fine; the actual `CREATE INDEX`
executions were not) - the exact SQL was handed to the user to run
themselves, then verified afterward (both via `pg_indexes` and by
re-running `EXPLAIN ANALYZE` to confirm the new index scan and
timing) rather than assumed applied.

### RO-Crate export for a finished workspace history

Once a workflow run finishes, a new "Export RO-Crate" button on the
history detail page (`templates/workspace/include/
history_contents_provenance_ajax.html`, gated on `{% if object.finished
%}`, next to the existing citation links) downloads a citable,
machine-readable [RO-Crate](https://www.researchobject.org/ro-crate/)
record of the run: the workflow, every tool actually used (with
version and citation pulled from this app's own `Tool`/`Citation`
tables), and every input/output file - packaged as the conventional
`.crate.zip` (a zip containing just `ro-crate-metadata.json`, the shape
RO-Crate tooling like `ro-crate-py`/Describo expects to unzip and find
that file in).

`workspace/rocrate.py` builds the JSON-LD graph (pure function, no
Galaxy/DB calls of its own - takes an already-fetched `WorkspaceHistory`
plus the already-resolved `dataset_tool_ids`/`tool_names` from
`resolve_dataset_tools`, the same helper the step-chain/table/citations
already share); `workspace.views.export_rocrate`
(`GET /workspace/history/<id>/rocrate`) does the Galaxy-touching
orchestration and zips the result. Deliberately does **not** bundle any
dataset bytes - every `File` entity's `contentUrl` points at this app's
own existing `download_file` endpoint (itself proxying Galaxy), not
embedded content: this app does no storage of its own (see "What this
is" at the top of this file), and re-zipping a whole history's actual
files server-side on export would risk the same class of large-file/
memory/timeout issues already hit elsewhere in this codebase
(`utils/biofile.py`'s `valid_fasta()`, the uwsgi harakiri/large-upload
incidents above) for no real benefit - the data already has a stable,
working URL.

**Tested against a real, finished history run for real against
`galaxy.pasteur.fr`**, not just synthetic fixtures - `docker compose -f
docker-compose.yml -f docker-compose.dev.yml up -d --build`, using the
untracked `.env`'s real `NGPHYLO_GALAXY_URL=https://galaxy.pasteur.fr`
+ API key (`docker-compose.dev.yml` bind-mounts this checkout into
`web`/`celery-worker`/`celery-beat` so code edits take effect via
Django's own autoreload, no rebuild needed - see that file's own header
comment). Reused two already-finished `WorkspaceHistory` rows sitting
in the local dev DB from earlier real testing sessions rather than
submitting a new job - clicked the real button on the real rendered
page and downloaded the real zip.

**Validated with the actual reference tooling, not just eyeballed**:
`pip install rocrate roc-validator` (respectively `ro-crate-py`, the
reference Python implementation, and the community SHACL-based
`rocrate-validator` CLI). First pass, against the `ro-crate-1.1`
profile, failed - not on anything this module produced, but on a
genuinely dead `https://w3id.org/ro-crate/1.1/context` redirect on the
RO-Crate project's own infrastructure (confirmed directly via `curl` -
a real, live 404, not a sandbox/network issue, since the sibling `1.2`
URL resolves fine; `ro-crate-py`'s own default output has already moved
to 1.2 for the same reason). Moved `RO_CRATE_CONTEXT`/`CONFORMS_TO` to
RO-Crate **1.2**'s (working) URLs, which then surfaced four real,
spec-level gaps in this module's own output - all fixed, each confirmed
by re-validating again until it actually passed clean, not assumed
fixed from reading the spec alone:
- Root entity needs a `license` - no established NGPhylogeny.fr
  license/terms page exists to link to (checked - grepped every
  template for one) - CC-BY-4.0 used as a reasonable, permissive
  default, explicitly flagged in the code as a policy choice this
  module makes on the project's behalf, not confirmed maintainer
  policy.
- A per-file `resultOf` (pointing a `File` back at the tool that
  produced it) isn't real RO-Crate vocabulary - schema.org has no such
  property. The spec-correct direction is the reverse: one
  `CreateAction` *per tool step* (`#step-<tool_id>`), each listing just
  that step's own output files via `result` - alongside the existing
  single top-level `#action` describing the run as a whole.
- Every `SoftwareApplication` entity needs `url` and `version` -
  previously only set when this app's own `Tool` table happened to
  have them (nothing for Galaxy builtins like `upload1`, which are
  never imported into that table at all). Added real fallbacks: `url`
  from the tool id itself where it's already a toolshed path with the
  scheme stripped (`toolshed.pasteur.fr/repos/.../mafft/7.407_1` ->
  `https://...`), or that Galaxy server's own tool page otherwise;
  `version` from the tool id's own trailing segment when no local
  `Tool` record has one, `"unknown"` only as the last resort.
- The `#workflow` entity's `@type` needs `File` and
  `SoftwareSourceCode` alongside `ComputationalWorkflow` - the Workflow
  Run Crate profile's own convention that a workflow entity is
  simultaneously "a file", "source code", and "a computational
  workflow", even with no separately downloadable workflow file of its
  own here.
- Declaring `conformsTo` the more specific `process-run-crate-0.5`
  profile (in addition to base `ro-crate-1.2`) needed the referenced
  URIs to actually be defined as graph entities, not bare `@id`
  references - and needed to satisfy *two different* type expectations
  across the two profiles' own validator checks (`ro-crate-1.2` wants
  `Profile`, `process-run-crate-0.5` wants `CreativeWork`, checked
  directly by re-validating rather than assumed) - both types declared
  together on each.

**End state**: `ro-crate-1.2` passes clean, **65/65** required checks.
`process-run-crate-0.5` (the more specific profile whose
`CreateAction`/`ComputationalWorkflow` shape this module's output
actually follows) is **41/42** - the one holdout is a hard-coded SHACL
constraint in the installed `roc-validator` 0.11.4's own bundled copy
of that profile (`profiles/ro-crate/1.1/must/
1_file-descriptor_metadata.ttl`, `sh:hasValue <https://w3id.org/ro/
crate/1.1>` - found by reading that file directly, not guessed) that
requires the file descriptor's `conformsTo` to include the *exact* 1.1
URI regardless of the crate's actual content - i.e. this specific
installed validator's `process-run-crate-0.5` implementation hasn't
been updated for RO-Crate 1.2 yet. Deliberately not "fixed" by adding a
1.1 conformance claim to a crate that intentionally doesn't use 1.1's
(dead) context - that would be a false declaration made only to
satisfy one specific tool's stale check, not a real improvement.
Cross-checked separately by loading the crate with `ro-crate-py`
directly (loads cleanly, every entity dereferences correctly, `File`/
`SoftwareApplication` counts match) and by fetching one of the crate's
own referenced `contentUrl`s directly (a real tree-image SVG came back).

Test coverage: `workspace.tests.RoCrateMetadataTest` (pure
metadata-building unit tests - root entity shape, per-step
`CreateAction` linkage, tool `url`/`version` fallbacks including the
no-local-`Tool`-row case, the `#workflow` multi-type, the root
`license`) and `workspace.tests.ExportRoCrateViewTest` (full view/zip
integration test through the real `@connection_galaxy`-decorated view,
including a Galaxy-provenance-lookup-failure degradation case - the
crate should still download, just without any per-tool-step
information it couldn't resolve).

### Self-service user accounts: one shared Galaxy key, sign-up, deletion

A whole new self-service account layer was added on top of the
previously bare-bones `account`/`galaxy` apps: public sign-up, a
per-account analyses list, and self-service deletion - all built
around a single architectural change that had to come first.

**Every visitor - logged into an NGPhylogeny account or not - now
authenticates to Galaxy through the same single, shared API key**, not
a personal one per account. `galaxy.decorator.connection_galaxy` used
to `get_or_create()` a personal `GalaxyUser` row for an authenticated
`request.user` and redirect to set one up if it had no `api_key` - that
redirect target (`'galaxy_account'`) was itself a dead URL name that
had never existed in this project's URLconf (the real name is
`'account'`), so an authenticated user with no personal key actually
got an uncaught `NoReverseMatch` 500, not a clean redirect - never
caught because nothing exercised that path before real accounts
existed. `connection_galaxy` now always looks up the one
`GalaxyUser(anonymous=True)` row for the current Galaxy server,
regardless of who's logged in. `WorkspaceHistory.get_galaxy_user()`
(called by `rename()`, which `save()` now only calls when the name
changes) mirrors this: prefers a
personal `GalaxyUser` row if one happens to exist (backwards
compatible with any pre-existing one) *and has a real `api_key`* -
found live against the real local dev DB, which still had leftover
personal rows with a blank `api_key` from the old code path; without
the `api_key` check, `if gu:` treated that empty-key row as "found" and
crashed with `ValueError('API key must be set')` instead of ever
falling back to the shared key. Falls back to `None` (not the shared
key) for a session-only, not-logged-in history, preserving `rename()`'s
pre-existing no-op behavior for anonymous visitors exactly (the
previous version had no `else` branch here at all) - changing that as a
side effect broke a good chunk of this file's own existing test
fixtures, which create anonymous-session `WorkspaceHistory` rows
without mocking `rename()`'s real Galaxy call. That no-op only ever held
for such fixtures: real anonymous histories get the shared anonymous user
from `create_history()`, so they did rename - see "Cutting Galaxy load"
below.

**A real production incident from this exact change, caught live**: a
real user (`flemoine`) created a local account and submitted a
FastTree/OneClick workflow - it sat forever on "Analysis is being
initialized on the Galaxy server, please wait a few seconds" even
though the real Galaxy run had actually finished in ~3 seconds
(confirmed directly against `galaxy.pasteur.fr` - 13 datasets, all
`ok`, 6 jobs, all `ok`). Root cause: `celery-worker` had been running
for 33 hours, since *before* this session's `get_galaxy_user()` fix -
unlike the Django dev server (`web`, autoreloads via `StatReloader` on
file changes), Celery workers don't watch files and reload; they keep
running whatever code was loaded at process start until restarted.
`initializeworkspacejob` crashed outright with the *old*
`GalaxyUser.DoesNotExist` on `w.save()`, and `workspace.tasks.
updateworkspacestatus` silently caught the same exception every single
10s poll ("Problem with Galaxy server, will retry later"), so the
DB row's `history_content_json`/`finished` never updated even though
the underlying task ran fine on every *other* front. `docker compose
restart celery-worker celery-beat` (documented in `docker-compose.
dev.yml`'s own header comment, added as part of diagnosing this)
immediately resolved it. Worth remembering for any future local
Celery-task-side change: a code edit alone is not enough to test it
against the running dev stack.

**Account sign-up** (`account.views.AccountCreateView`,
`account/forms.py`'s `AccountCreationForm` - username/email/password +
django-simple-captcha) logs the new account straight in and sends it to
`/account`. **Self-service deletion**
(`account.views.AccountDeleteView`, a plain `get()`/`post()`-checks-
`"yes"` `View` - not Django's `DeleteView`, which has the same real
Django 4.x confirmation-page/`self.object.delete()` quirk already hit
and fixed once for BLAST, see "Deleting a BLAST run" below) deletes
every one of the account's own `WorkspaceHistory` rows too, per an
explicit decision with the user - same soft-delete-and-queue-Galaxy-
cleanup effect as the existing "Delete all histories" button. Each such
row is also **detached** (`user` set to `None`) *before* the `User` row
itself is deleted, not just marked `deleted=True` -
`WorkspaceHistory.user` is `on_delete=CASCADE`, so without this, Django
ORM's own cascade-delete emulation (real Postgres FK constraints here
are actually plain `NO ACTION`, confirmed directly via `pg_constraint`
- Django enforces "cascade" at the ORM level by issuing its own
`DELETE`s, not via a real DB-level cascade) would hard-delete those
rows outright, permanently erasing them from `workspace.reports`'s
usage counts (which explicitly count `deleted=True` rows too - "a
usage report, not a what's-still-retained report"). The account itself
(`auth.User`, and `UserProfile` via its own `OneToOneField` CASCADE) is
a real, hard delete - no PII kept around; only `total_users`/the
user-growth chart (see below) reflects one fewer account from that
point on, the normal shape of a "current number of accounts" metric,
not a loss of workflow-usage history.

**The Workspace page (session-based list) now also shows this
account's own histories**, merged with the classic session-id list -
`workspace.views.PreviousHistoryListView.get_queryset()` filters on
`history__in=session_ids OR user=request.user` (when authenticated)
instead of session-only, additive not a replacement. Its own permalink
(`get_context_data()`) is built from that same merged queryset now,
not just the session list, so a permalink generated while logged in
carries both halves - previously it silently dropped the account half
even though the page visibly showed it. The "Workspace" nav link in
`base.html` used to only get a real `href` when the session list had
at least one entry (plain muted, unclickable text otherwise) - removed
that gate entirely, since the page itself already handles an
empty/account-only case gracefully and the old gate just made the page
unreachable from the nav in exactly the case (a logged-in user, fresh
session) they'd most want to reach it.

**The permalink itself used to point at a hardcoded `ngphylogeny.fr`
host**, not whatever host the local instance was actually running on -
`site_url()` (`workspace/emails.py`) exists for contexts with *no
request at all* (a Celery task building an email/RO-Crate link) and
falls back to `os.environ.get('NGPHYLO_HOST', 'ngphylogeny.fr')` when
`NGPHYLO_HTTPS_HOST` isn't set - reused here even though this view
*does* have a real `request`. Fixed by switching to
`self.request.build_absolute_uri(...)`, which reflects the actual host
that was used to reach the page, no env var needed at all - reported
live on a local dev instance (`localhost:8000` links pointing at
`https://ngphylogeny.fr` instead).

**The Workspace and account history lists were reformatted to match
the Running Jobs page's own table look** (`.history-table-card`/
`.history-table`/`.status-pill`, all global via `assets/css/
custom.css`) instead of the old `<ul class="nav histories-nav
nav-pills">` layout - shared by both pages via one new partial,
`templates/workspace/include/history_list_table.html`. Columns: Name,
Source (a status-pill "Account" vs. "Session", reusing the badge that
used to be a separate `label label-primary` element), Type
(`WorkspaceHistory.type_label`, same `CATEGORY_LABELS` mapping
`running_jobs_view` already uses, exposed as a model property with a
*local* import of `workspace.reports` to avoid a circular import -
`reports.py` itself imports this module), Steps done
(`WorkspaceHistory.steps_done`/`steps_total`, parsed from
`history_content_json` the same tolerant way `running_jobs_view`
already does, cached per-instance via `@cached_property` on the raw
parsed list so both properties don't each re-parse the JSON), Created,
and Days remaining. The delete action is a line-art SVG icon button
now, matching the dataset-table redesign convention, not the old
`glyphicon-trash`.

**Real layout bug on the account page specifically, not the Workspace
page**: the account page's Name column was effectively invisible.
`templates/account/user_info.html` wrapped its content in a narrow
`col-md-8` (offset by an empty `col-md-2`) - roughly 616px of real
width at typical desktop sizes - while the table's *other* fixed-width
columns alone summed to 660px, a **negative** budget for the one
column (Name) deliberately left unconstrained to take "whatever's
left" under `table-layout: fixed` (same convention as the dataset
table - see "The Actions column's initial percentage width..." above
for the same class of bug hit once already). Confirmed directly via
real rendered-page measurements in headless Chrome (`--headless=new`,
DevTools Protocol), not guessed. Fixed by widening the container to
match the Workspace page's own (`col-md-offset-1`, no explicit width
class - a plain block box shifted right by Bootstrap's own offset
margin, not constrained to 8/12 of anything) and trimming the other
columns to their real content width (660px -> 550px). Verified at
992-1280px+ (359-367px for Name, no overflow) down to ~768px, where it
gracefully truncates with an ellipsis + hover tooltip (the existing
`.col-tool` CSS) rather than disappearing.

**"Days until deletion" is shown on both pages** -
`WorkspaceHistory.RETENTION_DAYS`/`days_until_deletion` (a `@property`
computing `max(0, RETENTION_DAYS - (now - created_date).days)`, so it
stays meaningful even for a still-running history) - see "Configurable
retention/staleness cutoffs" below for how the cutoff itself is now
configurable, not hardcoded.

**A "Users" section was added to the daily report page/email**
(`templates/workspace/_report_body.html`) - total registered account
count plus a *cumulative* growth chart (`workspace.reports.
gather_user_growth()`/`render_user_growth_chart()`, same weekly-
switching-to-monthly bucketing convention as `gather_period_totals()`,
sharing its `WEEKLY_TO_MONTHLY_SPAN_DAYS` threshold, but a running
total by `auth.User.date_joined` rather than a per-period bar count -
"evolution of the number of accounts" reads naturally as a growth
curve, not new-signups-per-period).

Test coverage: `account.tests` (form/view/deletion/gate tests -
`AccountCreationFormTest`, `AccountCreateViewTest`,
`AccountCreationDisabledTest`, `AccountDeleteViewTest`),
`galaxy.tests.ConnectionGalaxySharedKeyTest` (an authenticated user
with no personal `GalaxyUser` and an anonymous user both get the same
shared key; the old per-user `get_or_create()` behavior is confirmed
gone, not just made to not crash) and `galaxy.tests.
AccountPageOwnHistoriesTest` (moved here from a since-deleted
`galaxy.views.UpdateApiKey` - own-histories-only, deleted excluded,
empty state, profile auto-creation, and a dedicated
`test_saving_an_authenticated_users_history_falls_back_to_the_shared_key`/
`test_stale_personal_galaxyuser_with_no_api_key_is_ignored` pair
covering the exact two live bugs above), `workspace.tests.
PreviousHistoryListViewAccountMergeTest`/`WorkspaceHistoryDaysUntilDeletionTest`/
`WorkspaceHistoryTypeAndStepsTest`/`HistoryTableRedesignTest`.

### Configurable retention/staleness cutoffs

Every cleanup/staleness cutoff in this codebase used to be a bare
Python literal, only ever changeable by editing code. All five are now
env-var-driven (same shape as `NGPHYLO_MAINTENANCE_MODE`/
`NGPHYLO_PASTEUR_BLAST_ENABLED`: read once in `settings/base.py` at
process-start, not re-read per request - a deployment needs a restart
to pick up a changed value, same as those two), each independently
configurable via its own GitLab CI/CD variable:

| Setting | Default | Governs |
|---|---|---|
| `NGPHYLO_WORKSPACE_RETENTION_DAYS` | 14 (unchanged) | `WorkspaceHistory.RETENTION_DAYS` - `workspace.tasks.deleteoldgalaxyhistory`'s daily cleanup |
| `NGPHYLO_BLAST_RETENTION_DAYS` | **7** (was 14) | `BlastRun.RETENTION_DAYS` - `blast.tasks.deleteoldblastruns`'s daily cleanup |
| `NGPHYLO_WORKFLOW_RETENTION_DAYS` | **14** (was 7) | `Workflow.RETENTION_DAYS` - `workflows.tasks.deleteoldgalaxyworkflows`'s daily cleanup (a Galaxy workflow *definition*, not the history's own data) |
| `NGPHYLO_WORKFLOW_RUN_STALE_HOURS` | 24 (unchanged) | `workspace/tasks.py`'s `WORKFLOW_RUN_STALE_AFTER` |
| `NGPHYLO_PASTEUR_BLAST_STALE_HOURS` | 3 (unchanged) | `blast/tasks.py`'s `PASTEUR_RUN_STALE_AFTER` |

Two of these are real default changes, per an explicit decision with
the user: BLAST retention drops from 14 to 7 days; workflow-definition
retention rises from 7 to 14 (now matching workspace's own default,
though the two settings are independently configurable, not tied
together beyond sharing that default value).

`RETENTION_DAYS` lives as a class attribute on the owning model
(`WorkspaceHistory`/`BlastRun`/`Workflow`), read from `settings.
NGPHYLO_*_RETENTION_DAYS` at class-body (i.e. import) time - safe,
since Django only imports app models after settings are fully
configured (same pattern already established for `GalaxyUser.
GALAXY_REQUEST_TIMEOUT`). The two `*_STALE_HOURS` settings stay
module-level constants in their own `tasks.py` (no natural per-model
home for a Celery-task-only tuning knob). `int(os.environ.get(VAR) or
'<default>')` - deliberately not a plain `default=` on `.get()` -
matters here specifically because of the two different substitution
mechanisms in play: `docker-compose.yml` supplies a real default value
via its own `${VAR:-14}` shell syntax, but `manifest.yaml`'s
`${VAR}` is substituted by `envsubst` (no bash-style `:-` default
support at all) - an unset GitLab CI/CD variable there becomes a
genuinely empty string, and `int('')` raises `ValueError`.

Manifest wiring is deliberately not uniform across all four
containers - each variable is only set where it's actually read.
`NGPHYLO_WORKSPACE_RETENTION_DAYS` goes on both `web` (the "days left"
display) and `celery-worker` (the cleanup task); the other four only
on `celery-worker` - nothing web-facing reads `BlastRun`/`Workflow`
retention or either staleness cutoff yet, and all four owning tasks
route to queues (`default`/`monitor`) that single `celery-worker`
Deployment already consumes, so `celery-beat`/`init` never need any of
them.

### Account creation and password reset, gated off for now

Both public sign-up and the "forgot your password?" flow are gated off
by default - `account.views.AccountCreationGateMixin`, a shared
`dispatch()` override checking `settings.
NGPHYLO_ACCOUNT_CREATION_ENABLED` (env var / `ACCOUNT_CREATION_ENABLED`
GitLab CI/CD variable, same case-insensitive "true"-to-activate shape
as `NGPHYLO_MAINTENANCE_MODE`/`NGPHYLO_PASTEUR_BLAST_ENABLED`), off
unless explicitly turned on. Same "quick disable" shape already
established once for BLAST (see "BLAST analysis was briefly,
temporarily disabled" below), just settings-driven from the start
rather than a bare module constant, so it's a GitLab variable change
and a redeploy, not a code change, to turn either back on. Nothing
about either feature is removed when disabled -
`AccountCreationForm`/`PasswordResetForm`/the URLs/`form_valid()` all
still work exactly as before; only `dispatch()` on each gated view is
affected, rendering `templates/account/create_account_disabled.html`
(503) instead.

Password reset itself is built directly on `django.contrib.auth`'s own
`PasswordResetView`/`-Done`/`-Confirm`/`-Complete` (well-tested Django
internals, not reimplemented), wired up with this app's own templates/
URL names under `/account/`. Deliberately plain text for the reset
email itself (`templates/account/password_reset_email.html`), not
`workspace/emails.py`'s branded `build_branded_html_email()` (inline-
CID-image MIME wiring that every other outbound email in this codebase
uses) - that helper doesn't fit `PasswordResetForm.save()`'s own
email-sending path without overriding it, not worth that complexity
for a low-traffic, currently-disabled utility flow. `settings.
DEFAULT_FROM_EMAIL` was added (previously unset - Django's own default,
`webmaster@localhost`, would have leaked into the reset email's From
address) - reuses `NGPHYLO_REPORT_FROM_EMAIL`'s own default address
(`ngphylogeny@pasteur.fr`) rather than introducing a third from-address
setting. No `django.contrib.sites` app is installed, so `PasswordResetForm.
save()` falls back to `RequestSite(request)` for the emailed link's
domain - the real request host, same "don't hardcode a domain, use the
real request" reasoning as the permalink fix above, no extra
configuration needed for this to be correct.

The login page's "Create an account"/"Forgot your password?" links
read the same setting (`AccountLoginView`, a thin `LoginView` subclass
whose `get_context_data()` adds `account_creation_enabled` -
`LoginView` itself has no hook for this) so both appear/disappear
together automatically, rather than needing to be manually
commented/uncommented in the template per deployment.

**A real Django template gotcha, hit twice in the same session**:
`{# ... #}` is a *single-line-only* comment tag - the lexer's own regex
(`{#.*?#}`) has no `re.DOTALL`, so it does not match across a newline.
A multi-line `{# ... #}` block (first written to hide the "Create an
account" link while the feature was disabled) was never recognized as
a comment at all - the "commented-out" text, including the literal
tag syntax it referenced, rendered as plain visible text on the login
page instead of being hidden, reported live. Fixed there by switching
to a real `{% if account_creation_enabled %}...{% endif %}` (see
above) - and then hit *again*, independently, minutes later while
adding a shared `{% comment %}` explanation block to `base.html` for
the messages-framework fix below: that one used the correct
`{% comment %}...{% endcomment %}` tag (which does span multiple lines
correctly), but the comment's own *text* spelled out literal
`{% if messages %}` tag syntax to explain what changed - Django
tokenizes the *entire* template before `{% comment %}` gets a chance
to skip anything, so that literal tag text inside the comment was
parsed as a real, unmatched `{% if %}`, breaking the *entire* page with
`TemplateSyntaxError: Unclosed tag`. Caught by `manage.py test` before
ever being pushed, not live, this time - but both incidents point at
the same lesson (already written down once, apparently not
prominently enough): never spell out literal `{% %}`/`{{ }}` syntax
inside a template comment, whether `{# #}` or `{% comment %}` - always
paraphrase it in prose instead.

### `django.contrib.messages` consolidated into `base.html`

Reported live: right after creating a brand new account, the account
page immediately showed "Your account and its analyses have been
deleted" - a message from a completely unrelated, much earlier
`AccountDeleteView` test. Root cause: this project's `messages`
framework uses Django's own default storage
(`MESSAGE_STORAGE`/cookie-based `FallbackStorage`, never overridden
here), which persists client-side and is unaffected by `logout()`/
session changes - and a message is only actually consumed once a
template *iterates* over `messages` (`{% for message in messages %}`),
not merely added. Only three individual page templates ever did that
(`templates/account/user_info.html`, `templates/workspace/
previous_analyses.html`, `templates/workflows/workflows_alacarte.html`
- the latter two additionally filtered to `"error" in message.tags`
only, silently discarding-without-displaying anything else) - neither
`templates/home.html` nor the shared `base.html`/`base_site.html`
shell rendered messages at all. `AccountDeleteView.post()` redirects to
`home` after adding its own success message - which that page never
displayed - so the message sat queued in the visitor's own cookie
until, potentially much later, they happened to land on one of the
three pages that did render messages, which is exactly what surfaced
here as a stale, confusing message on an unrelated new sign-up.

Fixed by moving message rendering into `base.html` itself, right
inside the outer `.container` div (rendered on every page regardless
of which specific blocks a child template overrides, including
`workflows_alacarte.html`'s `xl-content`-only override, which sits in
a *different* container further down but still inherits this since
it's not wrapped in any overridable block at all) - one
Bootstrap-alert-styled block for every message, tag-mapped
(`error` -> `alert-danger`, anything else -> `alert-<tag>` or
`alert-info` if untagged) rather than the old error-tag-only filtering,
so an `INFO`-level message like this one is actually shown, not
silently swallowed. The three per-page ad-hoc blocks were removed
outright, not left duplicated alongside the new shared one.

Test coverage: `account.tests.AccountDeleteViewTest.
test_confirmation_message_shows_on_the_redirect_target` - posts a real
delete-account request with `follow=True` and asserts the success
message is already visible on the very next page (home), the actual
end-to-end shape of the reported bug, not just that the template
snippet renders in isolation.

### `Tool` input-size limits simplified from 5 fields to 3

`Tool.can_run_on_data()` (the per-tool size gate checked before any
upload/submission is allowed to run - see "App responsibilities" above)
used to have 5 configurable limit fields: `max_nbseq`, `max_boot`,
`max_lengthxnbseqsquared`, `max_nbseqsquaredxboot`,
`max_lengthxnbseqsquaredxboot`. Two findings drove collapsing this to
3 (`max_nbseq`, `max_boot`, `max_length_x_nbseq`):

- **Despite their names, none of the three "squared" fields ever
  squared anything.** `can_run_on_data()`'s actual arithmetic was
  always a plain linear product - `length*nseq`, `nseq*nboot`,
  `length*nseq*nboot` - never `nseq**2`. The field names implied a
  quadratic-in-taxa-count model that the code never implemented.
  `max_lengthxnbseqsquared` is renamed to `max_length_x_nbseq` for this
  reason regardless of the field-count simplification - the old name
  actively misled anyone trying to set a sensible value.
- **`max_nbseqsquaredxboot`/`max_lengthxnbseqsquaredxboot` were already
  dead code for every OneClick submission.** `workflows/views/
  generic.py`'s `WorkflowFormView.form_valid()` calls
  `can_run_on_data()` with a hardcoded `nboot=-1` for OneClick - since
  `nseq*(-1)` is negative, those two checks could never trigger a
  rejection there, regardless of configured value. They only ever
  mattered for Advanced/A La Carte submissions of bootstrap-capable
  tools (PhyML, PhyML-SMS, FastTree, MrBayes, TNT), and only in the
  narrow case of a request individually under both `max_boot` and
  `max_length_x_nbseq` but too expensive combined - a case with no
  documented production incident behind it anywhere in this file,
  unlike every other limit/cutoff still here.

Dropped entirely, not folded into anything else: `max_nbseq` (a pure
taxon-count cap independent of length, kept - it catches a
many-short-sequences case the `length*nseq` product can't) and the two
boot-combined fields above. `can_run_on_data()` is now just three
independent checks, each optionally scaled by `aa_scale_factor` for
protein input as before.

**Production data preservation - this is not a plain `RemoveField`/
`AddField` on the live database.** Same "migrations aren't committed,
`makemigrations`+`migrate` regenerates a same-named initial migration
and silently no-ops the real `ALTER TABLE` on an already-migrated
database" gotcha documented throughout this file (see "Migrations vs.
a persistent database"/every other field-shape change above) - except
here it matters more than usual, because production's `Tool` rows have
real, deliberately-configured `max_lengthxnbseqsquared` values per
tool that a naive drop-and-recreate would silently reset to `-1`
(unlimited) instead of carrying forward as the new field's value.
`makemigrations` itself generated a `RemoveField`+`AddField` pair (run
non-interactively, so it couldn't prompt "did you rename this field"),
which is fine for a fresh install (nothing to preserve) but wrong for
any already-populated Postgres. The correct manual fixup there is a
**rename**, not a drop-and-add, run by hand against the live Postgres
pod before/alongside a deploy of this change:
```sql
ALTER TABLE tools_tool RENAME COLUMN max_lengthxnbseqsquared TO max_length_x_nbseq;
ALTER TABLE tools_tool DROP COLUMN max_nbseqsquaredxboot;
ALTER TABLE tools_tool DROP COLUMN max_lengthxnbseqsquaredxboot;
```
(Both `max_nbseq`/`max_boot` are untouched at the DB level - their
migration entries are `AlterField` operations for `help_text` only,
which Django doesn't materialize as SQL at all.) No `CHECK` constraint
involved either way - unlike `BlastRun.query_length` elsewhere in this
file, these are plain `IntegerField`s, not `PositiveIntegerField`s.

Regression tests: `tools.tests.ToolCanRunOnDataTest.
test_max_length_x_nbseq_enforced`/
`test_max_length_x_nbseq_scaled_for_amino_acids` (mirroring the
existing `max_nbseq` boundary tests) and
`test_boot_count_is_not_bounded_by_sequence_size_limits` (a guard that
a huge bootstrap count on small data is only ever rejected by
`max_boot` itself now, never by a removed combined check).

### Branch rename: `upgrade` -> `dev`, and deploy-prod moved to `master`

The branch this whole rewrite lived on (`upgrade`, see "`upgrade` vs
the old `master` branch" above) is renamed to `dev` on GitLab, and
`.gitlab-ci.yml` retargeted: `deploy-dev` now triggers on push to
`dev` (was `upgrade`), `deploy-prod` now triggers on push to `master`
(this repo's actual GitLab default branch) instead of `upgrade` -
still manually-gated (`when: manual`), same deliberate "nothing rolls
out to production automatically" reasoning as before, just re-scoped
to the branch that now actually represents production-bound code.
`build`'s own rule was widened from just `upgrade` to `dev ||
master`, since a deploy off `master` now needs its own freshly built
image the same way `dev` already did - previously `deploy-prod` reused
whatever image `upgrade`'s own push had already built.

**GitHub (`origin`) had a real naming collision, not just a rename.**
`origin/dev` was a genuinely distinct, pre-rewrite legacy branch (last
touched years before this session, unrelated history to `upgrade`) -
confirmed directly (`git merge-base`/`git log`) before touching
anything, since a plain rename would have silently discarded it.
Per an explicit decision with the user, `origin/dev` was force-pushed
over with the renamed branch's content anyway (its old content is
gone from that ref, not preserved under another name) - GitLab is the
only remote any CI/CD in this project actually runs from
(`.gitlab-ci.yml` has no GitHub Actions equivalent), so this rename
only had operational meaning there; GitHub's copy was kept in sync
purely for the "push both remotes" convention already established
this session, not because anything reads it.

`master`'s own content is unaffected by any of this - it already
carried `upgrade`'s tree from the earlier "make upgrade branch the new
master" work (see "`upgrade` vs the old `master` branch" above); this
change is purely about which branch names the CI pipeline watches for
each deploy target, not about what code is on either branch.

### Orphaned Galaxy history when a `can_run_on_data()` rejection happens after `create_history()`

OneClick (`workflows/views/generic.py`) checks every tool in the
workflow against `Tool.can_run_on_data()` *before* ever calling
`create_history()`, so a rejection there is always clean - nothing was
ever created. Advanced and the single-tool form don't have that
luxury - both can create the `WorkspaceHistory`/Galaxy history for an
earlier input field before a *later* field's size check fails, and
both had a real gap where that already-created history was never
cleaned up on rejection, left to the normal 14-day retention cleanup
instead of being deleted immediately like every other rejection path
already does.

- **`workflows/views/wkadvanced.py`'s `WorkflowAdvancedFormView.post()`**
  creates `wksph` unconditionally before calling `analyze_forms()`
  (which is where `can_run_on_data()` actually runs, per-tool-form).
  Its `except WorkflowInvalidFormError` branch already called
  `delete_history(request, wksph.history)` - the sibling
  `except WorkflowInputFileFormatError` branch (the one
  `can_run_on_data()` rejections actually raise) did not, despite
  sitting right next to it. Fixed by adding the same call there.
  Regression test:
  `workflows.tests.WorkflowAdvancedSubmitCleanupTest.
  test_input_too_large_failure_calls_delete_history_correctly` -
  mirrors this class's existing two tests for the other cleanup call
  sites (see that class's own docstring for the real production
  incident, a different bug in this same area, that established this
  test pattern).
- **`tools/views.py`'s `tool_exec_view`** (the single-tool form /
  A La Carte path) can process multiple `data`-type input fields in
  one request (`inputs_data = set(tool_form.input_file_ids)`), each
  potentially calling `create_history()` on the first one that needs
  it. A `ValueError` from a later field's `can_run_on_data()` check
  (or any of this view's other `ValueError`s - too-few-sequences,
  disallowed format, no input given) is caught by a plain
  `except ValueError as ve: message = str(ve)` with no cleanup at
  all - unlike the generic `except Exception` branch further down,
  which already calls `delete_history()` correctly. Fixed by adding
  the same call, guarded on `wksph is not None` (it can still be
  `None` if the very first field processed is the one that fails).
  **No automated regression test** - `inputs_data` is iterated as a
  plain Python `set`, whose order isn't guaranteed deterministic
  across processes (no `PYTHONHASHSEED=0` pinning anywhere in this
  project's test setup), so a test asserting "field A is processed
  before field B" would be a coin flip rather than a real regression
  guard. Verified by code inspection instead, same reasoning already
  documented elsewhere in this file for other disproportionately
  fragile-to-test cases.

### `max_boot` was never actually enforced for PhyML/PhyML-SMS on the Advanced-workflow path

Real production incident, reported live: a PhyML-SMS Advanced-workflow
submission with 1000 bootstrap replicates ran on `ngphylogeny.fr`
despite `max_boot=300` being configured for that tool. Not a bug
introduced by this session's limit-simplification work - it predates
it entirely, just never surfaced until a real `max_boot` value was
actually set tight enough to matter (previously every tool defaulted
to `-1`/unlimited).

Root cause, confirmed by reading the real Galaxy tool wrappers directly
(`NGPhylogeny_fr_galaxytools/tools/{phyml,phyml-sms}/*.xml`), not
guessed: different tools expose their bootstrap on/off toggle under
different Galaxy parameter names/values - FastME/FastTree use
`bootstrap|do_bootstrap` == `'true'`, but PhyML uses
`bootstrap|support` == `'1'` and PhyML-SMS uses `bootstrap|support` ==
`'boot'` (a `<conditional>` with several non-bootstrap branches - SH-
like aLRT, aBayes, no support - sharing the same param name).
`tools/views.py`'s single-tool form already checked both conventions:
```python
if (fields.get(key,"") == 'bootstrap|do_bootstrap' and value == 'true' or
    fields.get(key,"") == 'bootstrap|support' and (value == 'boot' or value == '1')):
    boot = True
```
but `workflows/views/wkadvanced.py`'s `analyze_forms()` (the Advanced-
workflow submission path) only ever checked the first condition. For
PhyML/PhyML-SMS specifically, `boot` therefore stayed `False`
regardless of what the user actually selected, and the very next line,
`if not boot: nboot = 0`, silently zeroed out whatever replicate count
they'd entered before it ever reached `can_run_on_data()` - making the
`max_boot` check a permanent no-op for both tools on this one
submission path (OneClick isn't affected the same way - see the
existing `max_nbseq`/`max_boot` field simplification section above for
why OneClick's own bootstrap handling is a different, already-known
story: it hardcodes `nboot=-1`, never reads a real value at all).
Fixed by adding the same `bootstrap|support` branch to
`analyze_forms()`, matching `tools/views.py` exactly.

Regression tests: `workflows.tests.
WorkflowAdvancedBootstrapDetectionTest` - drives
`WorkflowAdvancedFormView.analyze_forms()` directly (a real `Tool` DB
fixture with `max_boot=300`, a mocked `tool_form` whose
`fields_ids_mapping`/`cleaned_data` reproduce the real PhyML-SMS/PhyML
param shape) - confirms both `'boot'` (PhyML-SMS) and `'1'` (PhyML)
correctly raise `WorkflowInputFileFormatError` naming the real replicate
count, and that a non-bootstrap `support` choice (`'sh'`) correctly
does *not* raise.

### `delete_history()` crashed on a session's very first (and only) history

Immediate follow-up production incident to the fix above: once the
`max_boot`/PhyML-SMS fix started genuinely rejecting an over-the-limit
submission - and, per the earlier orphaned-history fix, actually calling
`delete_history()` on the just-created history - a brand new session's
very first submission (rejected before it ever got a second history)
hit a second, unrelated crash inside `delete_history()` itself
(`workspace/views.py`): `request.session['histories'][-1]` on a now-
empty list, `IndexError: list index out of range`. Real traceback,
confirmed live: the rejection message itself was correct
("too many bootstrap replicates: 1000 given, 300 allowed"), followed by
this second exception raised while handling the first.

This bug is older than today's session - `delete_history()` itself
wasn't touched by any of today's changes - it just took today's two
fixes together (a real rejection actually firing, *and* that rejection
path actually calling cleanup) to reach a genuinely first-ever session
hitting it. Fixed by guarding the empty case: `request.session
['last_history']` is set to `None` (not indexed) once the removed
history was the last one left - `get_history()` already reads this key
via `.get()`, so `None` degrades cleanly, same as an anonymous visitor
who's never had a history at all.

Regression tests: `workspace.tests.DeleteHistoryEmptySessionTest` -
drives `delete_history()` directly (a real `Server`+anonymous
`GalaxyUser`+`WorkspaceHistory` DB fixture, `WorkspaceHistory`'s own
`pre_delete` signal - which queues a real Celery task via `.delay()` -
patched out, unrelated to what's being tested) - confirms deleting a
session's only history no longer raises and leaves `last_history` as
`None`, and that deleting one of several still correctly sets
`last_history` to whatever's left.

### Tree preview disappearing right around when a run finishes

Reported live: the inline tree preview (see "Inline phylotree.js tree
preview on the history detail page" above) would vanish partway
through the page's 10s auto-polling, specifically around when the
workflow finished - a manual reload always brought it back and it
stayed. No error anywhere, client or server.

Root cause: `#tree-preview-wrapper` lives permanently outside the
auto-refreshed region and gets *reparented* into the live region on
each poll via `placeTreePreviewIntoLiveRegion()`
(`$anchor.replaceWith($('#tree-preview-wrapper'))`). The staged-poll
swap script in `history_contents_refreshable.html` used to call that
function *after*
`$('#history-refreshable-region').empty().append($root.contents())`.
jQuery's `.empty()` doesn't just hide content - it recursively
destroys every descendant node still inside the target element, with
no way to distinguish "reparented in from outside" from "part of the
stale content actually being replaced". Once an earlier poll had
already placed the wrapper into the live region, it was sitting as a
genuine descendant of `#history-refreshable-region` at the exact
moment `.empty()` ran - so it was destroyed right along with the
stale content `.empty()` was meant to clear. The `placeTreePreviewIntoLiveRegion()`
call that followed then found `$('#tree-preview-wrapper')` matching
nothing, and `.replaceWith()` with an empty jQuery set just silently
removes the anchor with nothing put back - no exception anywhere.

This fires on the *second* staged poll after the tree is first built
and placed, regardless of finished state - but since the tree only
ever appears once a finished `nhx`/`nwk` dataset exists (usually near
the very end of a pipeline), that poll and "the run just finished"
typically land within one poll cycle of each other, which is why it
read as tied to finishing specifically. A manual reload "fixed" it
only because a finished history's fresh page load stops the polling
timer (`history_contents_provenance_ajax.html`'s own `$(document).ready`
block, `{% if object.finished %}`) before this destructive sequence
ever has a chance to run again.

Fixed by reordering the swap script: the wrapper is now moved into
*this render's own* fresh `#tree-preview-anchor` - still inside the
hidden `$root` staging container - **before** the live region gets
emptied, not after. `placeTreePreviewIntoLiveRegion()` is still called
unconditionally afterward too, unchanged, as the fallback for a build
that hasn't finished yet.

**Verified directly, not just reasoned through** - a minimal offline
reproduction (a bare HTML page, the exact vendored `jquery-2.1.4.min.js`
this app ships, simulating the two-poll sequence against the real
`placeTreePreviewIntoLiveRegion()`/swap logic) run through headless
Chrome: the old ordering reproduced the bug exactly (`survived=false`,
the live region left with no wrapper and no anchor); the fixed
ordering correctly left the wrapper in place (`survived=true`). No new
Python tests - pure client-side DOM-ordering behavior with no server-
side/context-variable change, same reasoning as this file's other
tree-preview sections; the existing `workspace.tests.TreePreviewTest`/
`HistoryContentRefreshViewTest` (markup positioning, staging context)
still pass unchanged.

### Contact form anti-spam layers

The contact form (`surveys.forms.FeedbackForm`) was receiving real
spam despite its captcha - `django-simple-captcha` runs with its default
settings here (5 random uppercase letters, a plain image), which is
exactly the kind of challenge automated solvers handle routinely. Rather
than swap in an external captcha service (Turnstile/hCaptcha/reCAPTCHA -
a new third-party dependency and API keys, still a sensible next step if
the layers below stop being enough), three cheap, IP-independent checks
were added on top of the existing captcha, each targeting a different
class of bot:

- **Honeypot** (`hp_check` field): rendered but hidden off-screen with
  CSS (`.antispam-hp` in `assets/css/custom.css` -
  `position: absolute; left: -10000px`, not `display: none`, since some
  bots skip `display: none` inputs). A real visitor never sees or
  touches it; anything that fills in every input it finds does. Not
  named `website`: browsers autofill fields named after standard profile
  tokens (`website`, `url`, ...) with the visitor's own saved details,
  which would silently trip the honeypot for a real person.
- **Signed form-age check** (`form_started` hidden field): the form
  stamps itself with `signing.dumps(time.time(), salt=FORM_STARTED_SALT)`
  when rendered. A submission arriving under `MIN_SUBMIT_SECONDS` (3s)
  after that is treated as a bot; one older than `MAX_FORM_AGE_SECONDS`
  (1h) or with a missing/tampered token fails validation outright (a
  visible "please reload" error), so an old token can't be replayed
  indefinitely.
- **Link cap** (`clean_comment()`): more than `MAX_LINKS` (2) `http(s)://`
  or `www.` occurrences in the message is a visible validation error -
  a legitimate question almost never needs more than that, and most
  spam payloads are link-heavy.

A honeypot or too-fast hit is **dropped silently**, not rejected with an
error: `FeedbackCreateView.form_valid()` checks `form.looks_like_spam()`
after the captcha has already passed and just redirects to the
thank-you page, with nothing saved and nothing emailed to staff (see
the notification section above) - so a bot gets no signal about which
check it tripped, and stops being a useful feedback source for tuning
its own behavior. The honeypot/timing checks only run after captcha
validation, not instead of it - a human who solves the captcha still
goes through the same path, and a bot that solves the captcha but also
trips a honeypot still gets silently dropped.

**Deliberately not added: per-IP rate limiting.** It's the obvious
next layer and was considered, but the real deployment sits behind the
Kubernetes ingress, so `request.META['REMOTE_ADDR']` is the proxy's own
address, not the visitor's - every real user would share one bucket,
meaning a single bot's burst could lock out everyone. Doing it properly
needs a trusted `X-Forwarded-For` parse (rightmost, ingress-appended
entry only - the leftmost is client-controlled), which in turn depends
on confirming the exact proxy chain in `manifest.yaml`'s ingress
setup. Left as a follow-up rather than guessed at. The existing `utils/ip.py`'s `get_client_ip()`
(used for `WorkspaceHistory.source_ip`) takes the *leftmost*
`X-Forwarded-For` entry, which a visitor fully controls - fine for a
logged-only field, not for anything security-relevant like a rate limit,
where a spoofed header would let one client rotate its apparent address
per request.

The three layers live in one shared module, `utils/antispam.py`
(`AntiSpamFormMixin` + `antispam_layout_fields()`), now mixed into both
`surveys.forms.FeedbackForm` and `account.forms.AccountCreationForm`
(the sign-up form had the same weak simple-captcha, and is a more
attractive spam target). Each form decides what a flagged submission
does for itself: the contact form drops it silently (see above); the
sign-up form shows a visible "couldn't verify this sign-up, please try
again" error instead. A silent drop there would redirect a real person
as if their account existed, then have them unable to log in - a
real risk with password-manager autofill, which can submit a form in
under the timing threshold. Retrying works once the form has been open
for a few seconds, since the token's age keeps growing.

Regression tests: `surveys.tests.FeedbackAntiSpamTest` (honeypot
filled -> spam; instant submission -> spam; normal timing -> not spam;
missing/tampered/expired `form_started` -> validation error, with the
expiry test backdating the signature's own clock via
`django.core.signing.time.time` - `signing.dumps()` stamps its own
creation time, so backdating only the payload would not actually
exercise `max_age`; too many links -> validation error, at-the-cap
allowed; a fresh unbound form renders a current token) and
`FeedbackSpamDropViewTest` (a spam submission is not saved, not
emailed, and still redirects to the thank-you page).

`account.tests.AccountCreationAntiSpamTest` covers the same layers for
sign-up (honeypot filled, too-fast submission, normal timing), and that
a flagged sign-up creates no account and goes back through
`form_invalid()` with an error rather than being dropped.

### django-simple-captcha replaced with a self-hosted proof-of-work captcha

The distorted-letter captcha on the contact form and account sign-up
(`captcha.fields.CaptchaField`, django-simple-captcha) is exactly "the
kind of challenge automated solvers handle routinely" this file already
flagged when the honeypot/timing/link-cap layers above were added -
asked directly, after looking at real production sign-ups, whether a
more complex *local* scheme was possible without an external service/
API key (Turnstile/hCaptcha/reCAPTCHA were the obvious alternative, and
explicitly declined for the same "no new third-party dependency"
reasoning as everywhere else in this file).

The initial plan was to vendor the real [ALTCHA](https://altcha.org)
widget - a genuinely self-hosted, MIT-licensed, proof-of-work captcha
with no API key, matching this project's existing JS-vendoring
convention (`assets/phylotree-2.6.0/` etc.). Two things found while
actually trying that ruled it out, not assumed from the README alone:
- The official `altcha` PyPI package requires **Python >=3.9** - this
  project is pinned to 3.8 (the `biopython==1.70` ceiling - see "Known
  dependency ceilings" above), so it can't be added as a dependency at
  all.
- Reading the actual `altcha-lib` reference source (not just docs,
  which 404'd or came back vague from a few different fetch attempts)
  showed the *current* wire protocol ("v2") is genuinely intricate -
  per-algorithm KDF-derived key prefixes, a nonce, canonical JSON
  signing - clearly still evolving, and not something worth hand-
  matching without the library for something security-adjacent. The
  *original* "v1" protocol (`algorithm`/`challenge`/`maxnumber`/`salt`/
  `signature`, `challenge = sha256_hex(salt + number)`, `signature =
  hmac_sha256_hex(challenge, hmacKey)`) is simple and still kept for
  backward compatibility in `altcha-lib`'s own source tree, but
  reverse-engineering which protocol version the current widget build
  actually speaks for an inline-embedded challenge (vs. one fetched from
  a URL) added more uncertainty than it was worth.

Built instead as `utils/powcaptcha.py`: the same idea (and literally
the same hash-based challenge ALTCHA's own "v1" protocol uses) end to
end in code this project owns - `django.core.signing` (already used for
the Workspace permalink and `utils/antispam.py`'s own form-age token)
issues and verifies a signed, 10-minute-expiring `{salt, difficulty}`
challenge; plain `hashlib.sha256` checks a submitted nonce solves it
(the hash of `salt + nonce` must have `difficulty` leading hex-zero
digits); a small vendor-free vanilla-JS snippet (native
`crypto.subtle.digest`, no vendored library at all) solves it in the
browser via 16 concurrent in-flight hash attempts per batch, written
directly into the crispy-forms layout via `PowCaptchaFormMixin.
pow_layout_html()` (`format_html`, not a template file - matches how
`AntiSpamFormMixin.antispam_layout_fields()` already injects its own
fields with no template changes needed in either form's `.html`).

**Difficulty was measured, not guessed.** Calibrating "how many leading
zero hex digits" against real browser throughput used this session's
established headless-Chrome/DevTools-Protocol technique (see the
`reference-headless-chrome-debugging` memory) - a local HTML harness
exercising the exact same batched-`crypto.subtle.digest` approach the
real client script uses, run for repeated trials at several difficulty/
concurrency combinations. Difficulty 5 (20 bits, ~1e6 expected
attempts) at concurrency 16 landed well under a second up to a few
seconds across trials - concurrency 32 didn't meaningfully help
(`crypto.subtle.digest`'s cost is the hashing itself, not per-call
promise overhead, so batching more calls doesn't parallelize across
cores the way it might for raw async I/O) - so difficulty 5/concurrency
16 is the shipped default (`NGPHYLO_POW_CAPTCHA_DIFFICULTY`, see
README.md), with a 50,000,000-attempt client-side ceiling purely as a
"something is fundamentally broken" circuit breaker, not a normal-case
concern, matching this project's general aversion to any truly
unbounded loop (see every `*_STALE_AFTER` cutoff elsewhere in this
file).

**Honestly documented limitation, in the module's own docstring**: a
targeted attacker who reimplements the same hash loop natively solves
it far faster than a browser running JS - true of ALTCHA itself, not a
gap introduced by rolling this by hand. What this defends against is
mass, naive scripted spam (the kind actually observed - see this
session's own look at `auth_user` for qq.com-domain throwaway
registrations), by giving every submission a real, non-zero CPU cost,
not a sophisticated individually-targeted one.

**Validation is a real form field, not a `looks_like_spam()`-style soft
signal** - unlike the honeypot/timing checks, which the docstring on
`AntiSpamFormMixin` explicitly keeps soft because a real person could
plausibly trip them (a fast password-manager autofill). A missing/wrong
proof-of-work solution can really only mean "JS didn't run" or "this
challenge already expired/was tampered with" - both get a visible
`ValidationError` (same two-case split as `AntiSpamFormMixin.
clean_form_started()`'s own expired-token message), and `clean_pow_nonce()`
skips raising its own redundant error when `clean_pow_token()` already
raised for the same submission. A form redisplayed after some other
field's error (not a pow failure) just keeps its already-solved
token/nonce pair, which still validates correctly without the browser
needing to solve anything twice - the inline script also skips re-
solving in that case (if the nonce input already has a value on page
load, treat it as already solved).

This incidentally made both forms' own test suites noticeably better,
not just equivalent: django-simple-captcha had **no established way to
satisfy it in a test** (see the old docstrings on
`surveys.tests.FeedbackCreateViewTest._saving_form`/
`account.tests.AccountCreationFormTest`, both now updated) - every
existing test before this could only check individual fields' errors or
a mocked form, never a real `form.is_valid() == True` end to end. A
plain-Python reference solver, `utils.powcaptcha.solve_challenge()`
(what the browser's inline script does with `crypto.subtle.digest()`,
done here with `hashlib` instead) plus a small test helper,
`pow_proof_for_form()`, now let `FeedbackAntiSpamTest`/
`AccountCreationFormTest` each add one real "a fully valid submission
passes as a whole" test - genuine coverage that didn't exist before,
not just a captcha-field swap.

`utils/tests.py` is new (this module has no natural owning Django app -
the existing convention for a shared `utils/` helper, e.g.
`utils/biofile.py`, has been to test it from the app that actually uses
it, but `powcaptcha.py` is substantial enough, and shared evenly enough
between two apps, to warrant its own direct tests) - covers
`make_challenge`/`solve_challenge` directly, and `PowCaptchaFormMixin`
through a minimal throwaway form: a correct solve validates, a wrong
nonce fails, a missing nonce fails with a distinct "please wait"
message (vs. a tampered/expired token's "please reload" message), a
redisplayed form's already-solved pair stays valid without re-solving,
and the rendered layout HTML embeds the configured concurrency.
`data.tests.StaticPagesSmokeTest.test_feedback_form_renders_exactly_one_pow_captcha_widget`
(renamed from its old captcha-specific name, same underlying regression
class it guards against - see that test's own docstring) now checks the
new fields instead. Verified end to end, not just via the Python-side
tests: a real `GET`+solve+`POST` through both actual views
(`FeedbackCreateView`, `AccountCreateView`) with the real
`crypto.subtle.digest` client logic's Python-side equivalent, confirmed
the Feedback row/User account actually get created.

`django-simple-captcha` is dropped entirely, not left installed
unused - confirmed by grep that `CaptchaField`/`captcha.urls`/the
`'captcha'` `INSTALLED_APPS` entry had no other reference anywhere in
the codebase before removing the package from `requirement.txt`,
`'captcha'` from `INSTALLED_APPS`, and the `captcha/` URL include from
`surveys/urls.py` (account's own `urls.py` never included it in the
first place). A production database that already has the old
`captcha_captchastore` table isn't touched by this - same "removing an
app from `INSTALLED_APPS` just orphans its table, harmlessly" situation
already documented elsewhere in this file for other migration-adjacent
changes, and this table never held anything worth preserving (short-
lived captcha challenge state, not user data).

### Django bumped 4.2.15 -> 4.2.30 - most of the 24 Dependabot alerts were stale

The push after the proof-of-work captcha work above surfaced GitHub's
"24 vulnerabilities" banner on `ngphylogeny-django` (the repo's real
current name - see "Branch rename" above for why `origin`'s push URL
still says `NGPhylogeny_fr_django`). Checked each of the 24 open alerts
(`gh api repos/.../dependabot/alerts --paginate`, not just the GitHub UI
count) against what's actually pinned here, not assumed from the alert
count alone - most turned out not to apply at all:
- 8 alerts (CVE-2019-12308/12781/14232/14233/14234/14235,
  CVE-2020-9402, CVE-2022-36359) list vulnerable ranges entirely within
  Django 1.11.x/2.1.x/2.2.x/3.0.x/4.0.x - version lines this project
  left behind in the Python 2->3 rewrite (see "`upgrade` vs the old
  `master` branch" above). GitHub's dependency graph still carries them
  because Dependabot alerts a *package name*, not a specific installed
  version's own CVE applicability at first glance - reading each
  advisory's actual `vulnerabilities[].vulnerable_version_range` array
  (not just its headline CVE id) is what actually separates real from
  stale here.
- 8 more (CVE-2026-6873/8404/15307/15830/48587/48588/53877/53878) list
  ranges only in Django 5.2.x/6.0.x/6.1.x - lines this project has never
  run (it's pinned to the 4.2 LTS line throughout).

5 were genuinely applicable to the pinned `4.2.15` - each advisory's own
range list includes a `< 4.2.x` entry past what was installed:
CVE-2025-64459 (critical - SQL injection via the `_connector` kwarg on
`QuerySet`/`Q`, fixed 4.2.26), CVE-2025-64458 (high - Windows-only DoS
in `HttpResponseRedirect`, fixed 4.2.26), CVE-2025-57833 (high - SQL
injection through column aliases, fixed 4.2.24), CVE-2025-48432
(medium - log injection, fixed 4.2.22), CVE-2024-45231 (medium - user
email enumeration via password reset, fixed 4.2.16 - this project's
own password-reset flow, see "Account creation and password reset,
gated off for now" above, is exactly the feature this one concerns,
even though it's currently gated off by default).

Bumped straight to `4.2.30` (PyPI's actual latest `4.2.x` release at
the time, confirmed not yanked and still declaring `requires_python
>=3.8` - checked directly via PyPI's JSON API, not assumed from the
version number alone) rather than stopping at `4.2.26` (the minimum
that clears the critical one) - no reason to leave 4 more patch
releases of accumulated fixes on the table for a same-line patch bump.
Verified with the full gate: `makemigrations`/`migrate`/`check` (no
changes, nothing broke), the full `manage.py test` suite (284 tests,
unchanged pass), and the narrow `flake8` select - all clean against the
new version, same as any other change in this file.

Two more alerts turned out real but out of scope for this bump
specifically - the vendored `assets/js/jquery-2.1.4.min.js` (CVE-2019-
11358 prototype pollution in `$.extend`, CVE-2015-9251 XSS via
`$.ajax`) and `biopython==1.70` (CVE-2025-68463, an XXE issue
specifically in `Bio.Entrez` - grepped the whole codebase and confirmed
`Entrez` is never imported anywhere here, so this one's open but not
actually reachable through this app's own code; bumping past it also
isn't a quick patch bump regardless, see "Known dependency ceilings"
above for why `Bio.Alphabet` usage blocks it). Left as-is for now -
flagged to the user, not silently fixed or silently ignored.

### Vendored jQuery bumped 2.1.4 -> 3.7.1, plus jquery-migrate for one real breakage

The two jQuery Dependabot alerts flagged alongside the Django ones above
(CVE-2015-9251, CVE-2019-11358) are real: `assets/js/jquery-2.1.4.min.js`
(loaded in `base.html`/`maintenance.html`, every page on the site) falls
inside both CVEs' affected ranges.

**Deliberately targeted 3.7.1, not the actual latest (4.0.0), per an
explicit choice with the user.** Both fix both CVEs (3.0.0 and 3.4.0
respectively), but jQuery 4.0 removes the back-compat shims 3.x still
keeps for 1.x/2.x-era APIs (`.bind()`/`.unbind()`/`.delegate()`/
`.undelegate()`/`.load()` as an event-binding shorthand, etc.) - a real
risk for a codebase this old, built with no bundler/linter to catch a
removed API statically, and loaded on every single page. 3.7.1 (the
latest 3.x) was the safer incremental step.

**Verified the actual downloaded file, not just trusted the version
number**: fetched the real `jquery-3.7.1.min.js` from both
`code.jquery.com` and `cdn.jsdelivr.net` independently and diffed them
byte-for-byte identical before vendoring either copy - same discipline
as verifying any other third-party asset pulled into this repo.

**A real breakage was found and fixed, not just a hypothetical risk.**
`assets/js/jquery.filer.min.js` (the file-upload widget on
`upload_form.html`/the OneClick/Advanced submission pages - see
`templates/upload_form.html`'s own `{% block stylesheet %}`) calls
`.size()` five times - and unlike `.bind()`/`.load()`, `.size()` was
genuinely *removed* in jQuery 3.0, not just deprecated-and-kept. Found
by grepping the vendored plugin for exactly this class of API
(`$.browser`, `.size()`, `$.isArray`, `.bind`/`.unbind`/`.delegate`/
`.load`), then confirmed empirically in headless Chrome against jQuery
3.7.1 directly (`typeof jQuery(document).size === "undefined"`) rather
than assumed from the jQuery 3.0 upgrade guide alone - every other API
that grep turned up (`.bind`/`.unbind`/`.load`) was confirmed still
present (`typeof === "function"`) the same way, so `.size()` really is
the one actual incompatibility, not a guess padded with extra fixes
for things that were never broken.

Fixed with jQuery's own officially-maintained compatibility shim,
**jquery-migrate 3.6.0** (the latest release in the 3.x line - the one
that restores jQuery-3.0-removed APIs under jQuery 3.x, as opposed to
migrate 4.x, which does the equivalent for sites moving *to* jQuery
4.0 and wouldn't help here) - vendored the same way, verified
byte-identical across `code.jquery.com` and `cdn.jsdelivr.net` before
use. Loaded in both `base.html` and `maintenance.html` immediately
after jQuery itself and before `ngphylo.js`/anything else - load order
matters, since a script between jQuery and migrate that calls a
removed API would still break. Confirmed directly in headless Chrome,
not assumed: with migrate loaded, `jQuery(document).size()` is a real
function again and returns the correct count.

No new Python tests - this is a pure vendored-static-asset swap with
no server-side/context-variable change, same reasoning as this file's
other pure-frontend sections (see the tree-toolbar work earlier in this
file). Verified instead the way those sections were: `manage.py test`
(284 tests, unchanged) + the narrow `flake8` select both stayed clean
(template changes only, no Python touched), plus real headless-Chrome
checks against the actual running dev server - home page, documentation,
the contact form, and the login page all load with zero console
errors/exceptions under the new jQuery+migrate pair; Bootstrap 3.3.7's
dropdown plugin (a real jQuery-plugin dependency already in this stack)
still opens/closes correctly; and the proof-of-work captcha's own
vanilla-JS solver (section above) still solves end-to-end on the real
contact form page, confirming the jQuery bump didn't collide with that
unrelated, non-jQuery script sharing the same page. **Not verified**:
`jquery.filer`'s own upload flow itself, since exercising it for real
needs a connected Galaxy server (`connection_galaxy`-decorated views -
see this file's own repeated notes elsewhere on why that's not mockable
in this codebase's test suite) - the `.size()` fix was confirmed at the
jQuery-API level directly, not by driving the whole upload UI through a
real file selection.

### A real OneClick submission against galaxy.pasteur.fr, and a second `DeleteView` bug found cleaning up after it

Asked to actually verify the jQuery bump above rather than stop at
static inspection, since the one surface it couldn't reach without a
connected Galaxy (`jquery.filer`'s real upload flow) was explicitly
called out as unverified. Linked a fresh local instance to the real
`galaxy.pasteur.fr` using `.env`'s own real API key (same `creategalaxyserver`/
`addgalaxykey`/`importtools`/`import_links`/`importworkflows --wfids=...`
sequence `docker/init.sh` runs, done by hand here), started a real
local Redis + Celery worker (neither installed/running on this machine
before this), and drove a real FastME OneClick submission through
headless Chrome end to end: pasted 5 real sequences into the actual
form, clicked the real submit button, and polled the resulting real
history page (`/workspace/history/<id>`) for ~280 seconds while
watching for JS exceptions.

**Result: a real Galaxy job ran to completion** (upload -> sequence-
type detection -> MAFFT -> FastME -> tree rendering, all 15 steps
`Done` in ~113s) **with zero JS exceptions** across roughly 15 polling
cycles of the single most jQuery-dependent page in the app (the 10s
auto-refresh `.load()`, step-chain building, table grouping, and the
phylotree.js tree preview, which rendered a real 58-element SVG) - the
strongest confirmation available in this codebase that the jQuery
3.7.1 + jquery-migrate bump above didn't break anything real,
`jquery.filer` included (confirmed separately, in the same session,
with a direct file-input test showing a correctly-rendered
`.jFiler-item` - "size: 38.0 Bytes" - see that section above).

**Cleaning up the resulting real test history afterward surfaced a
second, independent Django-4.x `DeleteView` bug - the same class
already fixed once for `blast.views.DeleteBlastRunView`, but never
ported to `workspace.views.WorkspaceDeleteView`.** Unlike BLAST's view
(which never had a real confirmation template, so both GET and POST
were broken), Workspace's own `workspacehistory_confirm_delete.html`
genuinely exists and GET already worked - only POST (that confirmation
page's own `<form method="post">`) was affected: Django 4.x's
`BaseDeleteView.post()` goes through `FormMixin.form_valid()`, which
calls `self.object.delete()` directly (Django's real hard delete),
never reaching `WorkspaceDeleteView`'s own overridden `delete()`
(intended to soft-delete and queue `deletegalaxyworkflow.delay()`/
`deletegalaxyhistory.delay()`). Caught live, not assumed: posting the
real delete confirmation hard-deleted the local `WorkspaceHistory` row
outright (confirmed directly against the raw sqlite file, not just the
ORM) and never queued the real Galaxy-side cleanup - permanently
orphaning that test history on `galaxy.pasteur.fr` until it was found
and purged by hand afterward (`workspace.tasks.deletegalaxyhistory()`,
called directly, not `.delay()`'d, for both this run's real history
and an earlier one orphaned the same way by a *different* bug hit
mid-session: submitting before a local Redis/Celery worker existed
left the view's own Celery-task queuing call raising
`OperationalError` after the real Galaxy-side history had already been
created). This endpoint has **no session/ownership gate at all**
(`WorkspaceHistoryObjectMixin.get_object()` looks up purely by Galaxy
history id - see "Permalink to Workspace" above for why that's an
already-accepted property of this app, not new), so this bug meant
*any* visitor who knew or guessed a history id could silently and
permanently orphan its real Galaxy-side data with a single POST.

Fixed exactly per Django's own suggested migration for this situation
(the very `DeleteViewCustomDeleteWarning` this view was silently
triggering on every request says as much): the soft-delete-and-queue-
cleanup logic moved from the dead `delete()` override into
`form_valid()`, which `BaseDeleteView.post()` actually calls. The GET/
confirmation-page behavior needed no change at all, since that part
was never broken.

Regression tests: `workspace.tests.WorkspaceDeleteViewTest` - a GET
renders the real confirmation template without deleting anything; a
POST with no linked `Workflow` soft-deletes and queues only
`deletegalaxyhistory.delay()`; a POST with a linked `Workflow` also
marks it `deleted` and queues `deletegalaxyworkflow.delay()`.
Confirmed these actually catch the bug, not just exercise the happy
path: temporarily reverted the `workspace/views.py` fix and re-ran
this test class - 2 of 3 failed with `WorkspaceHistory.DoesNotExist`
(the real hard-delete happening exactly where the fixed code's
`refresh_from_db()` expects a merely-soft-deleted row), then reverted
back to the fix and confirmed all three pass again, same discipline as
`blast.tests.DeleteBlastRunViewTest`'s own pre-fix verification.

### Footer now shows the running image's git commit, linked to GitHub

Asked where the currently-deployed version could be surfaced on the
page - the footer (already home to the maintainer-credit line) was the
obvious spot, same reasoning as that earlier addition. The real
decision was what "version" even means here: this project has no
version-number convention of its own (no tags, no `__version__`), and
a manually-maintained one would drift the moment someone forgot to
bump it - so the actual git commit the running image was built from,
not a hand-maintained string, chosen per an explicit decision with the
user.

**Can't read `.git` at runtime** - `.dockerignore` excludes it from the
build context entirely (keeps the context small, avoids leaking
history - a deliberate existing choice, not something to undo for
this). So the commit has to be baked in at build time instead:
`.gitlab-ci.yml`'s `build` job now passes `--build-arg
GIT_COMMIT="$CI_COMMIT_SHA"` to `docker build`, and the `Dockerfile`
writes that into a plain `GIT_COMMIT` file
(`ARG GIT_COMMIT=""` / `RUN echo "$GIT_COMMIT" > GIT_COMMIT`) - a flat
file rather than threading yet another `NGPHYLO_*` env var through
`docker-compose.yml`/`docker-compose.standalone.yml`/`manifest.yaml`,
since nothing besides this one read needs it. Deliberately placed
*after* `COPY . .` in the Dockerfile, not earlier - `COPY . .` already
busts the build cache on nearly every real commit, so writing the
commit there costs nothing extra; placing it before the apt-get/pip-
install layers would have forced those to rebuild on every single
commit too; confirmed by actually reasoning through which layers
`--build-arg` invalidates, not assumed.

`settings/base.py`'s `NGPHYLO_GIT_COMMIT` reads that file once at
import time (same "a file like this only changes by rebuilding the
image anyway" reasoning as every other process-start-only setting in
this file) and falls back to `''` via a plain `FileNotFoundError`
catch - true for every non-CI build (`docker compose build` locally,
or `manage.py runserver` outside Docker entirely, which is how this
was actually developed and tested). A new context processor,
`NGPhylogeny_fr.context_processors.git_commit`, exposes
`git_commit_short` (the real `git log`-style 7-character convention,
not the full 40) and `git_commit_url` (pointed at
`C3BI-pasteur-fr/ngphylogeny-django` - this repo's real current GitHub
name, not the old `NGPhylogeny_fr_django` one `origin`'s push URL
still redirects through, so clicking it doesn't cost visitors an extra
hop) to every template - the footer lives in `base.html`, rendered on
every page, so a context processor is the right shape here rather than
adding this to every view's own `get_context_data()`. The footer's own
`{% if git_commit_short %}` guard means an empty commit (any non-CI
build) simply shows no version line at all, never a link to nothing.

Verified directly, not just read through: temporarily wrote a real-
looking SHA into a local `GIT_COMMIT` file and confirmed the footer
rendered the correct truncated link before removing it again -
`manage.py runserver` picks up a `GIT_COMMIT` file exactly the same
way a built image would, with no Docker involved. No existing test file
is a natural home for either new module (`NGPhylogeny_fr.
context_processors`/`NGPhylogeny_fr` itself isn't a registered Django
app with its own `tests.py` convention yet) - added `NGPhylogeny_fr/
tests.py`, discovered by `manage.py test` the same way `utils/tests.py`
already is despite `utils/` not being an installed app either (Django's
test discovery walks the whole project tree, not just `INSTALLED_APPS`).
Covers the context processor function directly (empty vs. a real SHA)
and the real rendered home page both ways (`override_settings
(NGPHYLO_GIT_COMMIT=...)`, no Docker/file needed for this part since
settings are just read at request time via the context processor).

### Daily report web page: interactive Chart.js charts, email keeps static PNGs

Asked for "dynamic plots, with mouse hover, etc." on both the daily
report web page and the email. The two can't get the same answer:
**email clients don't run JS at all** - this file's own `workspace/
reports.py` module docstring already documented choosing matplotlib
PNGs over anything JS-based for exactly this reason, and that reasoning
hasn't changed. So this only touches the web page
(`workspace.views.daily_report_view`, `/workspace/report`) - the email
keeps rendering the same static matplotlib charts via `cid:` inline
attachments, completely unchanged, with one addition: a "View the
interactive report online" link at the top, since the web page is now
the only place the hover experience actually exists.

**Chart.js, not hand-built SVG, used to implement the dataviz skill's
method.** The skill's own component reference describes building chart
marks/tooltips/crosshairs by hand in plain SVG - for 7 chart types in
one pass that's a lot of bespoke interaction code to get right, and
Chart.js's own tooltip system already matches the skill's behavioral
spec closely out of the box: `mode: "index", intersect: false` is
exactly interaction.md's "the crosshair finds the X... one tooltip,
every series", and its default tooltip draws directly on the canvas via
the 2D API, not as DOM/innerHTML - so the skill's "labels are untrusted
data, use textContent" rule is satisfied by construction, not by care
taken per-chart. The skill's actual non-negotiables (validated color,
one axis, fixed hue order, hover-by-default, a legend for >=2 series)
are all still honored - just configured into Chart.js rather than drawn
by hand. Vendored `chart-4.5.1.umd.min.js` (latest at the time, MIT,
verified byte-identical across `cdn.jsdelivr.net` and `unpkg.com` before
use - same discipline as every other vendored JS file in this project).

**The existing matplotlib palette (`CATEGORY_COLORS` in reports.py)
fails the dataviz skill's own validator - checked, not assumed.**
Running `node scripts/validate_palette.js
"#4C72B0,#DD8452,#55A868,#C44E52,#937860" --mode light` (seaborn's
"deep" palette, this project's existing choice) hard-FAILs on chroma
floor and CVD separation - specifically `#937860` (BLAST, brown) and
`#C44E52` (Tool, red) sit only ΔE 2.2 apart under deuteranopia, below
the floor by a wide margin. Since this work was already building new
charts from scratch per the skill's own method, the new web charts use
the skill's validated default categorical palette instead (`#2a78d6
#eb6834 #1baf7a #eda100 #e87ba4` - slots 1-5, both the 5-category and
the separate 4-OneClick-tool legend reuse this same validated order,
each as its own chart's own independent legend) - confirmed passing via
the same validator script, both 5- and 4-color subsets, before writing
any chart code. The email's own matplotlib charts were deliberately
left on their existing (non-validated) palette - re-coloring the email
charts was out of scope for "I want dynamic plots" and would have been
a visual mismatch between what this file documents as validated and
what the email actually ships; worth a separate pass if the email's
palette is ever revisited on its own. This site has no dark mode
(checked directly - no `prefers-color-scheme`/`data-theme` anywhere in
`assets/css`/`templates`), so there's no second, dark-surface-validated
set to carry here either - light mode only, matching the rest of the
site.

**`workspace/reports.py` refactored so email and web stop duplicating
the same seven `gather_*` calls and the same table-building logic.**
`_gather_all()` is the one place every `gather_*` function is called;
`_build_common_context()` builds the tables/totals both
`daily_report_email.html` and `report_page.html` render identically
(unchanged output - this is a pure extraction, not a behavior change,
confirmed by the full existing email-side test suite passing unchanged).
`build_report_context()` (email) still renders the 7 matplotlib figures
exactly as before; the new `build_report_web_context()` (web) no longer
calls `build_report_context()`/renders any matplotlib figure at all -
it calls the new `build_report_web_chart_data()` instead, which returns
plain JSON-serializable `{labels, datasets}` dicts per chart (color
already picked from the validated palette above, server-side). This is
a genuine performance win on top of being the actual point of the
change: assembling a dict of numbers for the browser to chart is
cheaper than rendering 7 PNG figures, on the same 15-minute cache
(`REPORT_WEB_CACHE_TTL`) this page already had for exactly this "don't
redo slow work on every page view" reason.

**One real wrinkle Chart.js forced that matplotlib didn't need**: it
has no built-in histogram chart type, so the BLAST query-length
distribution (`render_blast_query_length_histogram`'s web counterpart)
needed its own bucketing - `_histogram_bins()`, a plain-Python
equal-width bucketer matching matplotlib's own `ax.hist` default
behavior (min..max split into N equal-width buckets), deliberately not
reaching for `numpy.histogram` even though numpy is already installed
(biopython's own build-time dependency, not a declared runtime
dependency of this app - see `requirement.txt`'s own comment on this) -
no reason to lean on that for one bucket count.

**Shared template, branched rendering, not two copies.**
`templates/workspace/_report_body.html` is still the single template
both `daily_report_email.html` and `report_page.html` include (tables,
headings, totals - all unchanged, all still identical between the two)
- only each of the 7 chart slots gained a `{% if chart_mode == 'web' %}`
branch: an `<img>` referencing the matplotlib PNG in email mode (as
before), an empty `<canvas id="...">` in web mode, filled in by a new
`templates/workspace/_report_charts_init.html` (Chart.js config per
chart, reading `chart_data_json` - a single `JSON.parse("{{
chart_data_json|escapejs }}")` call, the one place this touches
server-built data, matching this codebase's established escapejs-
embedding convention elsewhere e.g. the workspace history page's
`historySteps`) - included only by `report_page.html`, after
`_report_body.html`, so every canvas it looks for already exists. The
`daily_category_chart`/etc. context keys mean the same "is there data"
thing in both modes (truthy shows a chart, falsy shows the existing
empty-state message) - just a `cid:`/`data:` string in email mode vs. a
plain bool in web mode now that web no longer renders an image at all;
`{% if %}` doesn't care which.

**Verified for real, not just read over** - the dataviz skill's own
final step ("render it and look at it"): seeded a real sqlite DB with
400 synthetic `WorkspaceHistory` rows across categories/days, 60
`BlastRun` rows, 31 `User` signups, loaded the real page in headless
Chrome as a logged-in staff user, and confirmed zero JS console errors,
all 7 canvases present, Chart.js genuinely loaded. Screenshotted the
full page (two captures, scrolled) and eyeballed every chart - stacked
bars, the pie's bottom legend, the horizontal ranked bar, the histogram
bins, the filled line chart - for label collisions/overflow per the
skill's own checklist; none found. Confirmed hover is real, not just
styled to look interactive: computed an exact on-bar coordinate from
Chart.js's own internal bar geometry (a guessed coordinate initially
missed the bar and showed zero active elements - worth noting, since a
naive hover test can give a false negative), dispatched a real
`Input.dispatchMouseEvent` mousemove there, and confirmed Chart.js
registered an active element with `tooltip.opacity === 1`. Separately
confirmed the email side is genuinely untouched: `render_report_email()`
still returns all 7 PNG images, the HTML has zero real `<canvas>`
elements and no Chart.js script reference, and the new "view online"
link resolves via the existing `site_url()` helper
(`workspace/emails.py`) to `/workspace/report` (`reverse('daily_report')`).

Regression tests: `workspace.tests.DailyReportTest.
test_build_report_web_context_embeds_interactive_chart_data` (replaces
the old base64-data-URI test - asserts `chart_data_json` carries real
per-chart data and contains no `data:image/png;base64,` at all) and
`.test_build_report_web_context_is_cached` (rewritten to wrap/count
`_gather_all()` instead of the now-email-only `build_report_context()`,
since the web path no longer calls that at all).
`workspace.tests.DailyReportViewTest.test_staff_user_sees_the_report`
now asserts a real `<canvas>` id and the vendored Chart.js script path
are present, and that no base64 PNG data URI is.

### Real production race between `deleteoldgalaxyhistory` and `deleteoldgalaxyworkflows`

Asked to check that old-history/workflow cleanup was actually working
on the real Kubernetes prod cluster. First pass (`ngphylogenyfr-prod`,
2026-10-08) looked clean: zero `WorkspaceHistory`/`Workflow` rows past
their retention window still `deleted=false`. That used the *default*
retention (14 days) though - the user pointed out prod actually has
`NGPHYLO_WORKSPACE_RETENTION_DAYS`/`NGPHYLO_WORKFLOW_RETENTION_DAYS`
both set to **7**, confirmed directly (`kubectl exec ... env`) and via
`kubectl rollout history` back to revision 60 - not a value that had
just changed. Re-checked against the real 7-day window: 771 stale
`WorkspaceHistory` rows and 138 stale `Workflow` rows, both genuinely
overdue. First theory (these settings are read once at Django process
start - same convention as every other `*_DAYS`/`*_HOURS` setting in
this file - so a long-running worker could be enforcing a stale cached
value): plausible and partially true (today's pod had just restarted,
`0` rows older than 14 days remained, consistent with a worker that had
been enforcing 14 days until that restart) - a real Galaxy delete+purge
call against one sample row succeeded instantly with zero error, ruling
out any Galaxy-side cause.

**Scheduled a one-shot follow-up check for the next day via `CronCreate`
(`recurring: false`) to verify the backlog actually cleared** once a
real 2am-equivalent run happened under the freshly-loaded config -
session-only (no disk persistence), which is why resuming it the next
day needed the user to paste the original prompt back in (the session
had been idle overnight) rather than it firing on its own silently.

**It hadn't cleared - 524 of 771 history rows and, worse, more (158 vs
138) workflow rows than the day before.** That ruled out "just needed a
restart" as the full story. Checked `kubectl logs --since=24h` for both
tasks directly: `deleteoldgalaxyworkflows` and `deleteoldgalaxyhistory`
are **scheduled at the exact same time** (see `CELERY_BEAT_SCHEDULE`)
and genuinely run **concurrently**, confirmed live - both tasks'
"Start"/"received" log lines share the identical timestamp
(`00:00:00,03x`), on two different `ForkPoolWorker`s. 405 of 405
warnings in that single run were the same two symptoms:

- **399x `Workflow matching query does not exist`** -
  `deleteoldgalaxyhistory()`'s `if e.workflow is not None:` check is
  itself what raises: `deleteoldgalaxyworkflows()` calls `w.delete()`
  (a real hard delete, with Django's own `SET_NULL` emulation updating
  any `WorkspaceHistory.workflow_id` pointing to it) on the *same*
  `Workflow` row, concurrently, on the other worker process - but that
  `SET_NULL` UPDATE only ever touches the *database* row, never an
  already-fetched Python object sitting in `deleteoldgalaxyhistory()`'s
  own queryset iteration. Accessing `e.workflow` on that stale object
  re-queries by the now-stale `workflow_id` and finds nothing -
  `Workflow.DoesNotExist`, uncaught, falling into the generic `except
  Exception` and silently skipping that entire row, forever (it stays
  `deleted=False`, gets re-selected and re-fails the same way on every
  future run, for as long as both tasks keep racing on it).
- **6x `violates foreign key constraint
  ...workflow_id`** - the other half of the same race: when the timing
  lands *after* `e.workflow` was already resolved successfully but
  *before* this task's own final `e.save()`, that bare `save()`
  rewrites every field as loaded in memory - including the now-stale
  `workflow_id` - straight back into the row, which Postgres's own FK
  constraint rejects outright (confirmed earlier this same session,
  separately, that this constraint really is enforced at the DB level
  here, `NO ACTION` not `CASCADE` - see "Workflow duplicates and the
  Celery cleanup jobs" above).

Both bugs live in `workspace.tasks.deleteoldgalaxyhistory()` alone
(`workflows.tasks.deleteoldgalaxyworkflows()` only ever calls `w.delete()`,
never a partial field save, so it isn't exposed to the second failure
mode). Fixed with two independent changes, not a scheduling change
(staggering the two tasks' cron times would reduce how *often* this
race fires, but wouldn't fix either underlying defect, and nothing
guarantees two independently-scheduled tasks never overlap again in
the future anyway):
- `e.workflow` access wrapped in `try/except Workflow.DoesNotExist`,
  treated identically to `e.workflow` having been `None` to begin with
  - there's genuinely nothing left to delete on the workflow side
    either way.
- The final `e.save()` now passes `update_fields=['deleted',
  'history_content_json', 'history_info_json']` - restricting the
  `UPDATE` to only the fields this task actually changes means
  `workflow_id` is never part of it, regardless of what happened to it
  concurrently.

Regression tests: `workspace.tests.DeleteOldGalaxyHistoryTest.
test_concurrently_deleted_linked_workflow_does_not_block_the_history`
deletes the linked `Workflow` via a **raw SQL** `DELETE` rather than
`wf.delete()`/the ORM - deliberately, since the ORM's own `SET_NULL`
emulation would correctly null out `workflow_id` as part of that
delete, which wouldn't reproduce the bug at all (a freshly re-fetched
row would just see `workflow=None` already). The raw delete reproduces
the one thing that actually matters: a *stale in-memory* reference on
an object already fetched before the concurrent delete happened - the
same thing Django's `SET_NULL` can never retroactively fix.
`.test_does_not_rewrite_a_stale_workflow_id_on_the_final_save`
patches `WorkspaceHistory.save` directly and asserts the exact
`update_fields` set, since the end-DB-state alone (already covered by
the pre-existing success test) wouldn't itself catch a regression back
to a bare `save()`. Confirmed both tests actually catch the original
bug: reverted the `workspace/tasks.py` fix and re-ran this class - one
failed with the exact same `IntegrityError` message seen live in
production (caught by `TestCase`'s own FK-constraint teardown check,
sqlite enforces deferred FK checks the same way Postgres does here),
the other with the pre-fix (missing) `update_fields` - then reverted
back and confirmed all six pass.

**The code fix alone doesn't help until `deploy-prod` actually ships
it** - the running `ngphylogeny-celery-worker` pod is still the old
image. Rather than leave the real 524/158-row backlog sitting until
that redeploy happens, cleared it manually in the meantime: `kubectl
exec`'d into the live worker pod and called both task functions
directly (`python manage.py shell -c "..."`, not `.delay()` - a Celery
`.delay()` call would just hand them back to the same
`--concurrency=2` worker to run concurrently, reproducing the exact
race being worked around here) **strictly sequentially, waiting for
`deleteoldgalaxyworkflows()` to fully finish before starting
`deleteoldgalaxyhistory()`**. This works around the bug without needing
the code fix deployed yet, for a reason worth being precise about: the
bug is triggered by *concurrent* execution leaving a stale in-memory
reference on an already-fetched object in the *other* task - running
them one after another, each against a freshly-evaluated queryset
reading already-committed DB state, never creates that condition in
the first place, regardless of which code version is running. Confirmed
directly against the real DB afterward: both the stale-history and
stale-workflow counts (from the same two queries used throughout this
investigation) dropped to **0**. This doesn't make the code fix
unnecessary - the scheduled 00:00 UTC run will go back to running both
tasks concurrently again on every future night until the fixed image is
actually deployed.

### Worker pool saturation: a pod restart from ordinary class-sized traffic, then a Galaxy outage

Real production incident, 2026-11-06, diagnosed from the live pod's logs
(`kubectl logs` plus `--previous`, the `/status` probe rhythm, and
`WorkspaceHistory` rows for who was submitting). Reported as "problems due
to high traffic", which turned out to be two unrelated events 22 minutes
apart that looked like one, and traffic that wasn't actually high.

**The overload.** From 09:47 UTC, 63 `automaker` runs arrived from two
institutional networks, in a pattern that looks like classes. The number of
histories being polled went from ~8 to ~40, and `/workspace/history/<id>/refresh`
averaged ~9s instead of ~1s. Only about 100 requests a minute, but summing
each request's own duration gave ~13 of the 16 slots busy (8 processes x 2
threads), with peak minutes at ~950 of a possible 960 worker-seconds. That's
the number that mattered, not requests per second, and it's only visible by
adding up the `generated N bytes in M msecs` durations per minute. `/status`
waits for those same slots, so its normal 10s rhythm broke up from 10:01
(gaps up to 16s), even though each `/status` itself took under 0.5s once
it finally ran - the time was all queueing. Liveness `timeoutSeconds: 3`
x `failureThreshold: 3` then failed. The cluster's events had already
expired, so the failed probe itself was never observed directly: it's
inferred from that timing. **What's still unknown** is why `/refresh` got 9x
slower - a slower Galaxy under load or the pod's single CPU core; these logs
can't separate the two.

**The restart was worse than it needed to be.** The log shows `...brutally
killing workers...` / `binary reloading uWSGI...` at 10:12:11, then the
container's exit (137, reason `Error`, **not** `OOMKilled` - easy to misread
as a memory problem given the earlier incident) exactly 30s later. uWSGI's
default treats SIGTERM as a brutal *reload*, not a stop: it re-execs itself
in place, Kubernetes keeps waiting for an exit that never comes, then
SIGKILLs at the grace period's end. Two outages per restart, and every
rollout pays that same 30s wait. Fixed with `--die-on-term`.

**Relaxing the liveness probe** (`timeoutSeconds: 5`, `failureThreshold:
12`) was the deliberate alternative to adding a replica, since killing a
saturated-but-alive process drops every in-flight request and the same load
returns immediately. 12 x 10s lines up with uwsgi's 120s `--harakiri`: past
that, any genuinely stuck worker has already been replaced, so a still-
failing probe means something's really wrong. `readinessProbe` went to
`timeoutSeconds: 5`, `failureThreshold: 6` for a related reason: with one
replica, failing readiness empties the Service, so visitors get an ingress
error rather than a slow page, and the pool gets little relief from it. It stays
at 60s against liveness's 120s, so a pod that's really stuck stops receiving
traffic before it's restarted.

**Reducing the actual load.** `resolve_dataset_tools()` (see the step-chain
section's `N` calls per poll) now caches per history: the tool that produced
a dataset never changes once Galaxy reports it, so each dataset needs one
provenance call ever rather than one per 10s poll. Caching any non-empty
`tool_id`, not only finished datasets, is what actually helps a running
workflow: its pending steps' datasets already exist from the moment of
invocation (see the step-chain section). Unresolved or failed datasets aren't
cached, so they retry on the next poll exactly as before. One cache key per
history, not per dataset: Django's `DatabaseCache` default `MAX_ENTRIES` is
300, then it culls a third of the table lowest `cache_key` first - 40
histories x 11 datasets would have exceeded that on its own - and that
default was raised to 10000 regardless, because `history_...` sorts before
`https...`, so these keys would otherwise be evicted first by
other cache writes, under load, exactly when they matter.

**`galaxylib.get_request_cache` had been silently dead since the bioblend
bump.** It looked entries up by a URL containing `?key=...` but stored them
under `response.url`, which stopped containing the key once bioblend moved
auth to an `x-api-key` header. Confirmed on prod: 0 of 93 cache rows contained
`key=`. So nothing ever hit, and every web-side Galaxy GET paid a pointless DB
write. Correcting only the key would have been a regression, not a fix, since
that dead state is the only one this codebase has been verified against since
the bump: dataset/job state in web views would go up to 300s stale (only
Celery tasks set `nocache`), and worse, Galaxy's maintenance page (a 200) and
error responses would be cached, so the site would keep showing an outage for
5 minutes after Galaxy recovered. Caching is therefore default-deny
(`is_cacheable_url`: tool and workflow definitions only, never `/build`,
which depends on its history - nothing here calls `update_workflow`, so those
definitions don't change in place), and only valid JSON 200s are stored
(`is_cacheable_response`). The key is a hash of the request URL including the
API key, so it isn't readable in the cache table. Note `cached is not None`:
a `requests.Response` with an error status is falsy.

**`remove_file_from_session` 500'd with `KeyError: 'files'`** (15 times that
morning) whenever the session had no files: `request.session.files = {}` set
a plain attribute rather than the session key. Nested session mutations like
the `del fdict[file_id]` right after it do persist here, but only because
`connection_galaxy` assigns `request.session['galaxy_server']` on every
request, which marks the session modified.

**The Galaxy outage.** From 10:34, `galaxy.pasteur.fr` served its maintenance
page, and ~220 requests 500'd. `GalaxyUnavailableMiddleware`
(`NGPhylogeny_fr/middleware.py`) now handles this everywhere through
`process_exception`, rather than the per-view try/except of "Workflow
list/form pages 500'd when Galaxy itself is unreachable" - that section's
deliberate decision not to cover POST paths and data views is superseded,
since this incident showed they're where the errors actually land
(`/data/displayraw`, `POST /workflows/alacarte`, `/data/export_to_itol`). The
existing per-view handlers are left in place, harmless.

The real responses weren't the 503 that older section's tests modelled: the
proxy answered **200 with an HTML body** (146 errors, "invalid JSON") or a
**302** to the maintenance page on POST (77), so filtering on "is this a 5xx"
would have missed nearly all of it. `is_galaxy_outage()` instead excludes
only 4xx: a real answer from Galaxy (the 8 `403 Access denied` here, a stale
dataset id) still surfaces as a normal 500, rather than being misreported as
"try again in a few minutes" and vanishing from error logs. It's a judgment
call that a non-JSON 200 means an outage - nothing else in Galaxy's JSON API
is expected to produce one.

Regression tests: `workspace.tests.ResolveDatasetToolsTest` (a second poll
makes zero Galaxy calls; only a new dataset is fetched; a failed or
not-yet-assigned dataset retries; per-history isolation) and
`workflows.tests.GalaxyUnavailableTest` (the real 200/302 shapes, a
`ReadTimeout`, and a 403 still raising), `galaxy.tests.GalaxyGetRequestCacheTest`
and `data.tests.RemoveFileFromSessionTest`. Confirmed these catch the bugs by
disabling the fixes and re-running them - they fail, then pass again once
restored. `--die-on-term` and the probe values
have no test: they're only exercised by a real cluster.

### Cutting Galaxy load: a hidden PUT on every save, and backing off during outages

Follow-up to "Worker pool saturation" above, once the per-poll provenance
calls were cached: what's left of the polling chain, measured by running the
real task/views against a test database with bioblend's client methods
counted (not estimated from reading the code). One running history with a page
open cost **24 Galaxy calls a minute**: 2 GET + 2 PUT per cycle, every ~10s.
It's now about 2 a minute, or 1 with no page open.

**The PUT was the surprise.** `WorkspaceHistory.save()` called `rename()`
unconditionally, and `updateworkspacestatus` saves twice per cycle, so every
running history sent Galaxy two writes per cycle for a name that hadn't
changed. `get_galaxy_user()`'s docstring claimed this no-ops for anonymous
visitors because `self.user` would be `None` - it isn't: `create_history()`
assigns them the shared anonymous user (0 of 4,173 prod rows from one week
had a `NULL` `user_id`). So the comment had been wrong for as long as that
assignment existed, for every history, and it also fired a pointless PUT on
histories `deleteoldgalaxyhistory` had just purged. `save()` now only renames
when `name` differs from what was loaded (`_galaxy_name`, set in `__init__`
via `__dict__`, so a deferred field can't trigger a query mid-init); a new row
needs none, since `create_history()` names it after what Galaxy just created.

**Each cycle now reads contents only.** `show_history(id)` was fetched every
cycle but nothing depended on it: finish detection only reads contents, and
`history_info` is only read for the id, the name, and `create_time`/
`update_time` in `workspace/rocrate.py`. Before dropping it, the concern that
contents might not list every step was checked against real data rather than
assumed: `history_info_json` stores Galaxy's own `state_ids` (every dataset id
per state), so comparing it with the contents stored by the same cycle across
the 3,000 most recent prod runs gave 2,999 identical sets, 0 datasets missing
from `state_ids`, and one run with 3 ids only in `state_ids` - consistent with
it being fetched a moment after contents, while new datasets were appearing.
Unfinished runs' contents did show pending steps (`new`/`queued`). Metadata is
still fetched by `initializeworkspacejob` and once when a run finishes, for
`update_time`, *before* `finished` is saved so a failure there retries.
`update_time` from a mid-run row is now only as fresh as `initializeworkspacejob`,
which nothing reads until the run has finished.

**Page views no longer cause pointless monitoring.** `get_object()` queued
`updateworkspacestatus` for every history viewed, finished or not (and before
even checking the id exists), and the task made both Galaxy calls before
discovering that `w.monitored and not w.finished` meant it would discard the
result. The task now checks the database first, and `get_object()` only queues
for a run that's actually going. The re-fetch of `w` after the Galaxy call is
deliberately kept, rather than reusing a row loaded before it: the saves that
follow write every field, so a stale `w` would overwrite an email or name
changed during a call that can last up to `GALAXY_REQUEST_TIMEOUT`.
An unmonitored history (72 in 14 days - an upload with no run, a failed
submission) also kept its page polling forever, since `finished` could never
become true; both polling checks in the templates now stop for those as well.

**`LOCK_EXPIRE_SHORT` is 30s, not 9.** The lock is never released on purpose
(`#release_lock()` is commented out in the task), which makes it a per-history
rate limit: a page's own 10s polling only ever reads the database, so Galaxy
sees at most one check per 30s however many tabs are open. The visible cost is
that status can lag by up to about 50s: the 30s lock, up to 10s until a page
poll queues the next check, then up to 10s until a poll shows its result.

That cost mattered most at the very start of a run, measured live on dev
against the real Galaxy once it came back (bioblend's HTTP calls counted from
a throwaway process in the worker pod). The check right after submission finds
under 2 datasets and takes the lock, so two real runs sat on "please wait" for
about 50s while Galaxy already had their steps. `LOCK_EXPIRE_WAITING` (9s, the
old value) now replaces the lock while a history has fewer than 2 datasets,
the same threshold the template uses for that screen. The same live test
confirmed 0 PUTs, 0 calls when the lock is held, 0 calls for a finished
history, and one provenance call per dataset once, then 0 on later polls.
Rerunning with this fix on a slower PhyML-SMS run: steps visible after 22s
instead of about 50s, and a normal mid-run cycle was exactly 1 GET of the
contents. Catching that cycle meant pausing page polls for 33s first, since
a poll otherwise takes the free lock.

**Backing off during an outage** (`galaxy/outage.py`).
`GALAXY_UNREACHABLE_EXCEPTIONS`/`is_galaxy_outage` moved here from
`workflows/views/generic.py`, because `workspace/views.py` now needs them and
`generic.py` imports `workspace.views`. Two separate mechanisms:
- A 90s pause of *background* polling (`pause_galaxy_polling()`), set when a
  monitoring cycle hits an outage or a poll hits repeated ones: no monitoring
  tasks get queued and no uncached provenance is fetched. Anything a visitor
  explicitly asks for still goes through. Doing nothing here meant 2,008
  monitoring tasks in 82 minutes of this morning's maintenance window, all
  bound to fail, and on a Galaxy that's merely struggling rather than cleanly
  down, retrying at full rate is the worst possible behaviour.
  `checkblastruns` deliberately ignores this: BLAST can use a different Galaxy
  server (`settings.BLASTS`), so this pause says nothing about it.
- `resolve_dataset_tools` stops calling Galaxy for the rest of a poll after
  `MAX_CONSECUTIVE_GALAXY_FAILURES` (2) outage-shaped failures in a row: each
  can hold a request slot for 30s, so 11 datasets could take over 5 minutes,
  past uwsgi's 120s harakiri. Not on the first failure, and 4xx never counts:
  otherwise one dataset that permanently errors, sitting early in the list,
  would stop every dataset after it from ever resolving, and pause polling
  site-wide on every poll. Datasets already cached still resolve regardless.

Test coverage: `workspace.tests.GalaxyLoadTest`, which asserts exact bioblend
calls per cycle/page view rather than behaviour alone. Each of the five
changes was individually reverted to confirm a test fails. The two
`galaxy.tests.AccountPageOwnHistoriesTest` shared-key tests used row creation
to trigger `rename()`, so they now perform a real rename instead. See
`LOCK_EXPIRE_SHORT` above for what the live test on dev covered.

Candidates identified but not done: pausing polling in hidden tabs and slowing
it with run age; browser cache headers for finished datasets, and fewer repeat
`show_dataset` calls in `display_msa`/`display_raw` (3 calls + a download per
view); not duplicating the workflow per OneClick run (which needs a guard
first: `deleteoldgalaxyhistory` deletes a history's linked workflow, so without
one it would delete the *base* workflow from Galaxy); and caching A La Carte's
`/build` per tool to avoid a temporary history per build, if its result turns
out not to depend on the history.

### First checks on prod after that rollout, and an upload limit nobody knew about

Reading 6.5 hours of prod logs after the rollout above (2026-11-06, 16:25-23:03
UTC) found nothing broken by it: no restarts, `/refresh` back to a median of
167ms, and the first real completion emails sent with no SMTP error. The 28 503s
were the new outage page doing its job during short Galaxy maintenance windows.
It did turn up these:

**The 60s polling pause never skipped a beat.** The failures that set it land a
fraction of a second after a `launchmonitorworkspaces` beat, and `DatabaseCache`
truncates expiry to the second, so it had already expired by the next one, 60s
later. It only ever stopped the page-triggered checks in between.
`GALAXY_POLLING_PAUSE_SECONDS` is 90 now. Anything shorter than the 60s beat plus
a margin has the same problem, and `LocMemCache` wouldn't show it: the regression
test depends on `DatabaseCache`'s truncation.

**Tool forms ignored the bounds Galaxy publishes.** `show_tool(io_details=True)`
gives `min`/`max` for numeric parameters, but `ToolForm` dropped them, so
`windowsSize = -13` only got refused by Galaxy, as a 400 on `invoke_workflow`,
surfacing as a 500. The earlier `randstart` incident (see
`WorkflowAdvancedSubmitCleanupTest`) was the same gap. Integers now pass them to
`IntegerField`, so the browser enforces them too. Floats stay `CharField`s with a
validator, so Galaxy still receives exactly what was typed. All 71 numeric
parameters on prod's 26 tools have defaults within their bounds, checked before
turning this on, so a default can't block a form from a hidden conditional
branch.

**Rejecting a form deleted the user's own workflow.** `post()` only makes a copy
for base workflows. `automaker` and `duplicated` ones (wkmake, rerun) are used
as they are, so every `workflow.delete_from_galaxy(gi)` on a rejection path
deleted the original the visitor was about to correct: already true for a bad
input file, and validation would have made it routine. `discard_copy()` only
deletes a real copy.

**One large upload can evict the web pod.** `manifest.yaml` sets no
`ephemeral-storage` for `web`, so it inherits the namespace's 256Mi limit, and
Django spools uploads over 2.5MB to `/tmp`, on that same storage. A 225MB POST on
dev was enough: `Pod ephemeral local storage usage exceeds the total limit of
containers 256Mi`, at about 181MB sent, with a new pod ready within a minute. That
was an unintended result of a test, not a planned one, and uploads weren't capped
anywhere (`proxy-body-size: "0"` on the ingress). Prod has the same limit, and
the same test can't safely be repeated there.

Uploads are now capped at 50 MiB, a decision made with the user.
`UploadSizeLimitMiddleware` is what enforces it, allowing 1 MiB more for the rest
of the form, and the browser checks below just warn sooner. `proxy-body-size:
"51m"` is in `manifest.yaml` too, but dev's ingress ignores it: the annotation is
applied, yet a 225 MiB POST still reached Django. A leftover from assuming nginx,
as this cluster's error pages have pointed at HAProxy. Prod's ingress is a
different class and wasn't tested. jquery.filer's browser check had never worked: OneClick's `fileMaxSize: 5` isn't an
option the plugin reads (it's `maxSize`), which is how a 225MB POST reached a page
that looked limited to 5MB. The middleware checks `Content-Length`, before
anything reads the body. It sits ahead of `CsrfViewMiddleware` on purpose, since
reading `request.POST` is what spools the file. The Advanced, Workflow Maker and
single-tool forms have no jquery.filer, so `include/upload_size_check.html` does
the browser check there, adding up every file in the form since a tool can take
several. With JS off, any form gets `templates/413.html` instead.

Checked live on dev with a wrong CSRF token, so nothing reached Galaxy: 1 and 49
MiB reached Django (403), while 52, 60 and 225 MiB got a 413 within about 50ms,
having sent under 200KB, with `/tmp` left empty and no restart. curl reported a
stream error (exit 92) on one of those, so a browser with JS off might sometimes
show a connection error rather than the page while still mid-upload. Also live:
`-13` for `windowsSize` gets a field error on both the Advanced form and a
workflow built through A La Carte, which then survives, reloads and runs when
resubmitted. A real OneClick run started as normal.

The cap reduces the risk without removing it: `post()` spools a file to `/tmp`
and `process_file_to_upload()` copies it there again, so about three maximum-size
uploads at once could still reach 256Mi. Raising `ephemeral-storage` for `web` in
`manifest.yaml` would close that, within the namespace's quota. Not done yet.

**Large uploads failing with "CSRF token missing" on prod are still unexplained.**
Six POSTs between 17:19 and 17:24 got that 403, three of them after exactly 60s.
The one logged size was 225MB, with 2.6MB read after 30s. A body that can't be
read leaves Django with no token, hence the misleading error. Dev's internal
ingress took about 5MB/s without stalling, so it doesn't reproduce there, which
points at the external ingress or the visitor's connection, but neither is
confirmed.

Regression tests: `tools.tests.ToolFormNumericBoundsTest`,
`workflows.tests.WorkflowAdvancedSubmitCleanupTest`'s two rejected-form tests,
`workspace.tests.GalaxyLoadTest.test_pause_outlasts_the_next_monitoring_beat` and
`account.tests`' login stylesheet test (`css/login.css` never existed, and
`STATIC_URL` isn't in the template context). Each fix was removed in turn to
confirm a test fails.

### A standalone instance as temporary production while galaxy.pasteur.fr was down

On 2026-11-17 galaxy.pasteur.fr went down, and with it everything
NGPhylogeny.fr does (it runs nothing itself - see "What this is"). Prod was
put in maintenance mode, and `docker-compose.standalone.yml` (NGPhylogeny +
its own Galaxy) was brought up on an IFB Cloud VM as a temporary production
instance, at `https://cc-ifb-corecloud-vm344.in2p3.fr` (`134.158.249.89`).
The maintenance page links to it through `NGPHYLO_MAINTENANCE_ALTERNATE_URL`
(see "Maintenance mode" above). README.md's "Standalone as a temporary
production instance" has the overlay and steps.

**The standalone file is a test stack, not a production one, and the overlay
is what changes that.** As written it runs `settings.local` (`DEBUG=True`,
tracebacks shown to visitors), Django's `runserver`, the public
`admin`/`password` and fixed Galaxy keys as defaults, and publishes Django
and Galaxy on all interfaces. It also never passes `NGPHYLO_SECRET_KEY`, so
`settings/base.py`'s committed fallback key would be used. The overlay sets
`DJANGO_SETTINGS_MODULE` directly (the `NGPHYLO_SETTINGS_MODULE` trap - see
that section above), runs the same uwsgi options as `manifest.yaml`, binds
`web`/`galaxy` to localhost, and puts Caddy in front for TLS.

**Copied from prod, deliberately not:** email, retention and account
settings were read straight from the running prod pods into the VM's `.env`,
without passing through any log. Pasteur BLAST was turned off there, since
it runs on the very Galaxy that was down; BLAST goes to NCBI instead.
Accounts and histories were not copied: histories live in a Galaxy this
instance can't reach, so the two instances are separate and the maintenance
page says so.

**A fresh tool import resets every size limit to unlimited.** `importtools`
creates `Tool` rows with `max_nbseq`/`max_boot`/`max_length_x_nbseq` at `-1`.
Prod's values were copied by tool name (versions differ between prod's
toolshed tools and the standalone's local wrappers, names don't).

**The first VM had port 443 closed, the second didn't.** On `134.214.213.103`
Let's Encrypt failed with "Timeout during connect (likely firewall problem)"
while `ufw` was inactive and iptables accepted everything: the block was the
cloud's own security group, which can't be seen from inside the VM. Testing
the new VM from outside first (`nc -vz <ip> 443`) separated "refused"
(reachable, nothing listening yet - fine) from "timed out" (filtered).
Port 80 is filtered on the second VM; Caddy gets its certificate over 443
alone (TLS-ALPN-01), so only the http-to-https redirect is missing.

**`goalign 0.3.0` is no longer on bioconda, which broke most tools on a
fresh Galaxy** (fixed in `NGPhylogeny_fr_galaxytools`, commit `ec1f7a6`).
Eight wrappers pinned it (FastME, FastTree, BMGE, Gblocks, Clustal Omega,
MrBayes, TNT, Fasta to Phylip); PhyML pinned 0.3.1 and worked. With one
version missing, Galaxy can't build the tool's mulled container and falls
back to a versionless conda env (`__goalign@_uv_`). The conda bundled in
`quay.io/bgruening/galaxy:latest` creates that env empty: `conda create
--name __goalign@_uv_ 'goalign=*'` even *removed* goalign when it was
installed by hand first. Galaxy then treats the empty env as installed, so
every job of those tools failed with `goalign: command not found`, every
time. Reinstalling the env by hand doesn't help, since Galaxy recreates it
empty on the next job; pinning `0.3.1` does. Not explained: the same
FastME run succeeded on the first VM, with the same image and wrappers.

**Warm up tools one at a time.** The four OneClick workflows were first run
simultaneously, and their dependency installs ran concurrently too. That
isn't what broke goalign (above), but it made the failures look like a race
for a while. Runs were redone sequentially, and every single tool was run
once directly through the Galaxy API (`gi.tools.run_tool`, a separate
"warmup single tools" history) so the first real visitors don't wait
several minutes per tool for conda. All passed: the 4 OneClick workflows,
and Clustal Omega, MUSCLE, Gblocks, Noisy, trimAl, Fasta to Phylip, Booster
and MrBayes (15s to 2 minutes each once dependencies were in place). TNT
was skipped: no package or image exists for it (licence).

**The disk filled two days in, and what it left broken** (2026-11-19). The
VM's 774G disk was 100% full: Galaxy's internal Docker held 12,910 stopped
containers and 1,628 untagged images, because Galaxy rebuilt a tool's
mulled image on every job and never reused the ones it had built. Its
container resolver list only checks the `biocontainers` namespace for
already-built images. `docker-compose.standalone.yml` now mounts
`NGPhylogeny_fr_galaxytools/config/container_resolvers_conf.yml`, which
adds a `cached_mulled` entry for the `local` namespace - see that repo's
CLAUDE.md for the details, including the intermittent `command not found`
job failures the same rebuilds caused. The standalone file has no
`docker-prune` sidecar either, unlike the galaxytools compose file: the
VM prunes from a host cron every 30 minutes instead.

Freeing the disk didn't bring everything back. Two things stayed broken
and left analyses on "Analysis is being initialized on the Galaxy server"
for hours: the Celery worker container had crashed and Docker's restart
had failed on the full disk, yet `docker ps` still showed it `Up`; and
Slurm, inside the Galaxy container, had drained its only node
(`SlurmdSpoolDir is full`), which stays drained until resumed by hand, so
every job sat `queued`. After any disk-full incident, check `docker exec
<container> true` for every container and `sinfo -R` inside Galaxy.
IFB_CLOUD.md (untracked) has the commands.

### Recovery when galaxy.pasteur.fr came back (2026-12-01): new `id_secret` and API key

When `galaxy.pasteur.fr` (Galaxy 22.05.1) returned after the 2026-11-17
outage, both the `ngphylogeny` API key and Galaxy's `id_secret` had
changed. Tool IDs were unaffected: all 26 `Tool` rows in the prod DB
(25 in the `phylogeny` panel plus `FastME 2.1.6.1_1`, which step 4 of
`FastME/OneClick` uses) and all 4 Pasteur BLAST wrappers in
`settings.BLASTS['pasteur']['progs']` still resolved `HTTP 200` with
identical IDs and versions.

Every encoded Galaxy ID from before the outage, however, returned
`HTTP 400: Wrong id (...) specified, unable to decode` (`err_code:
400009`):
- **Base workflows**: the 4 original workflows (`create_time` 2018-04-17)
  still existed under new encoded IDs (`dbfbd382d833a474`,
  `38633fa4b21726f3`, `ade26f416efc9a5d`, `501a69be666867c4`), with every
  step's `tool_id` still an exact match for the prod DB `Tool` table.
  `GALAXY_WORKFLOW_IDS` (GitLab CI/CD and local `.env`) was updated so
  `init`'s `importworkflows --wfids=...` refreshes all 4 `category='base'`
  rows in place via `update_or_create(..., slug=slugify(wfname))`.
- **Pre-outage rows & Galaxy backlog**: because `deleteoldgalaxyworkflows`
  and `deleteoldgalaxyhistory` only mark rows deleted when Galaxy confirms
  deletion, any pre-outage `deleted=False` rows would otherwise fail with
  `HTTP 400` and retry every night forever, while their Galaxy-side
  counterparts (now under new encoded IDs) could never be matched by
  Django. Cleaned manually before redeploying:
  - Prod DB (`ngphylogenyfr-prod`): deleted 4,654 non-base `deleted=False`
    `Workflow` rows (keeping the 4 `base` rows); marked 4,680 pre-outage
    `WorkspaceHistory` rows `deleted=True` with `history_content_json`/
    `history_info_json` cleared (preserving all 726,553 rows for usage
    reports).
  - Dev DB (`ngphylogenyfr-dev`): deleted 11 non-base `deleted=False`
    `Workflow` rows and marked 14 pre-outage `WorkspaceHistory` rows
    `deleted=True`.
  - Galaxy (`galaxy.pasteur.fr`): deleted 4,521 pre-outage non-base
    workflows (leaving only the 4 base workflows) and deleted+purged all
    4,622 pre-outage active histories (`0` active, `0` unpurged left).
- **Usage history from the temporary IFB VM (`vm344`, 2026-11-17 →
  2026-12-01)**: imported 4,577 `WorkspaceHistory` rows and 13 `BlastRun`
  rows into `ngphylogenyfr-prod` (all marked `deleted=True`). Because
  `workspace_workspacehistory` has `UNIQUE (history, galaxy_server_id)`
  and 941 standalone-Galaxy IDs collided with the September IFB VM's
  already-imported rows (same default `id_secret`), each imported
  `history` value was prefixed with `ifb_` (20 chars, fitting
  `varchar(20)`). Tracked in untracked `ifb_vm344_imported_*_ids.txt`;
  see `IFB_CLOUD.md` for the wind-down Caddy redirect and import notes.

### Python 3.13 + Django 6.1.3 + dependency upgrade (2026-12-02)

Moved off EOL Python 3.8 / Debian Buster / Django 4.2 / Biopython 1.70 to
`python:3.13-bookworm`, `Django==6.1.3`, `biopython==1.88`,
`bibtexparser==2.1.0`, `django-crispy-forms==2.7` + `crispy-bootstrap3==2024.1`,
`django-formtools==2.7`, `bioblend==1.9.0`, `celery[redis]==5.7.0`,
`matplotlib==3.11.2`, `whitenoise==6.12.0`, `psycopg2==2.9.13`,
`numpy==2.5.5`, `markdown2==2.5.6`, `python-slugify==9.2.0`,
`python_magic==0.4.27`, `PyYAML==6.0.4`, `certifi==2026.11.20`. Drops the
EOL Buster `snapshot.debian.org` and `certifi` CA-bundle hacks from
`Dockerfile`/`.gitlab-ci.yml`.

Code changes required by the upgrade:
- **Biopython 1.88 + Python 3.13**: removed `Bio.Alphabet` from
  `blast/msa.py` (unused) and `utils/biofile.py` (switched to
  `Bio.Data.IUPACData` letter constants, verified identical to the old
  IUPAC alphabets, and dropped `generic_dna` from `Seq(...)`); moved
  mid-pattern `(?i)` to the start of the regex in `biofile.newick_clean()`
  (Python 3.11+ `re.error`); wrapped `SeqIO.parse(..., "fasta")` in
  `biofile.valid_fasta()` to catch `ValueError` (Biopython >=1.80 raises
  on non-FASTA/leading garbage lines instead of returning 0 records);
  fixed raw-string `SyntaxWarning`s in `blast/models.py`/`utils/biofile.py`.
- **`bibtexparser` 2.1.0**: migrated `tools.models.Citation` from v1
  (`BibTexParser` + `convert_to_unicode` + `loads()`) to v2
  (`bibtexparser.parse_string()` with `NormalizeFieldKeys()` +
  `LatexDecodingMiddleware()`). v2 gracefully parses bare non-standard
  month tokens (`month=june,`) instead of crashing, while genuinely broken
  BibTeX lands in `library.failed_blocks` and still degrades to `[]`/`""`.
- **Django 6.1.3 + `django-crispy-forms` 2.7**: replaced removed
  `STATICFILES_STORAGE` with `STORAGES`; removed `USE_L10N` and inert
  `default_app_config` entries; added `crispy_bootstrap3` +
  `CRISPY_ALLOWED_TEMPLATE_PACKS`; converted the navbar Logout link in
  `templates/base.html` to a POST form (`LogoutView` removed GET in
  Django 5.0); replaced removed `EmailMessage.mixed_subtype = 'related'`
  + deprecated `MIMEImage` in `workspace/emails.py` and `workspace/tasks.py`
  with `RelatedEmailMultiAlternatives` + `email.message.MIMEPart`
  (RFC 2387 `multipart/alternative` -> `multipart/related` around the HTML
  part).

Verified in a fresh Python 3.13.18 env: `flake8` clean, `makemigrations`
shows zero schema drift, `manage.py check` clean, `350/350` tests pass,
`collectstatic` with whitenoise under `settings.prod` succeeds (`380`
files), WSGI/Celery apps import cleanly, and `bioblend 1.9.0` smoke-tested
live against `galaxy.pasteur.fr`. Deployed to `ngphylogenyfr-dev` and
verified end to end with both a real OneClick workflow and a real Pasteur
BLAST run (Galaxy submit, `checkblastruns` XML download, Biopython 1.88
`NCBIXML` parsing, and NJ tree construction, clean worker logs). During
dev BLAST testing, applied the previously-missing `blast_blastrun` DDL
(`history`/`history_fileid` widened from `varchar(20)` to `varchar(250)`)
on `ngphylogenyfr-dev` and verified `ngphylogenyfr-prod` already had
`varchar(250)` on both columns with zero schema differences across all
`public` tables between `dev` and `prod`. Note: Django 6.1 emits
`RemovedInDjango2028Warning` for `EMAIL_HOST*` settings (migrate to
`MAILERS` before Django 2028).

### Bootstrap 5.3.9 + frontend modernization (2026-12-02)

Replaced EOL Bootstrap 3.3.7 (`maxcdn.bootstrapcdn.com`) and all remaining
third-party script/CSS CDN dependencies with locally vendored libraries
under `assets/vendor/` (each verified byte-identical across jsDelivr and
unpkg, served by WhiteNoise):
- **Bootstrap `5.3.9`** (`bootstrap.min.css`, `bootstrap.bundle.min.js`) +
  **Bootstrap Icons `1.13.2`** (`bootstrap-icons.min.css` + woff/woff2) +
  **`crispy-bootstrap5==2026.9`** (replacing `crispy-bootstrap3==2024.1`).
- **DataTables `3.1.6`** + `datatables.net-bs5` (replacing 2017 `1.10.16`
  BS3 CDN links on `history_contents_provenance_ajax.html`,
  `display_params.html`, `display_galaxyerror.html`).
- **`underscore 1.13.8`** (fixes CVE-2021-23358) + **`lodash 4.18.1`**
  vendored locally for `phylotree-2.6.0`'s `underscore-lodash-shim.js`.
- **Removed legacy plugins/files**:
  - Replaced `bootstrap-toggle 2.2.2` (`gitcdn.github.io`) in
    `tools/forms.py`, `templates/tools/tool_form.html`, and
    `templates/workflows/workflows_adv_singlepage_form.html` with native
    Bootstrap 5 `.form-check.form-switch` toggles (retaining hidden `false`
    fallbacks and `[data-test]` conditional visibility).
  - Migrated `templates/blast/result.html` (the last consumer of
    `phylotree.js-0.1.9` + `d3.v3` + unused `highlight.js 9.12.0`) to
    `phylotree-2.6.0` and deleted `assets/phylotree.js-0.1.9/`.
  - Deleted unused 7k-line `assets/css/bootstrap.css` (Bootswatch 3.3.7).
- **Template & CSS migration highlights**:
  - Updated ~33 templates + `assets/css/{custom,workflows_form}.css` +
    `assets/js/ngphylo.js` + `data/forms.py` from BS3 classes/attributes
    (`panel-*`, `glyphicon-*`, `col-md-offset-*`, `btn-default`/`btn-xs`,
    `data-toggle`/`data-dismiss`/`data-placement`, `label-*`, `hidden`,
    `sr-only`, `pull-*`, `input-group-addon`/`btn`, `.affix()`) to BS5
    equivalents (`card`, `bi bi-*`, `offset-md-*`, `btn-outline-secondary`,
    `data-bs-*`, `badge text-bg-*`, `d-none`, `visually-hidden`, `float-*`,
    `input-group-text`, CSS `position: sticky`).
  - Converted `base.html`/`maintenance.html` footer logos to flexbox
    (`.footer-logos`), fixed `$('form:not(.navbar-logout-form)')` in
    `waiting_modal.html`/`workflows_list.html`/`workflows_oneclick_list.html`
    so the navbar POST logout form isn't affected by workflow form scripts,
    and updated `workspace.tests.TreePreviewTest` for `.visually-hidden`.
- **Verified**: `flake8` clean, `manage.py check` clean, `350/350` tests
  pass, `collectstatic` under `settings.prod` succeeds, and headless Chrome
  smoke checks confirm `bootstrap 5.3.9`, loaded Bootstrap Icons font,
  zero JS/page errors, zero missing static assets, and `phylotree-2.6.0`
  rendering + blue query highlight on `blast/result.html`.
- **Follow-up UI & `bio.tools` modal polish (2026-12-02)**:
  - Added `tools/biotools.py` (`GET /tools/tool/<pk>/info`, `tool_info_json`)
    and shared `templates/tools/include/tool_info_modal.html`: clicking the
    `i` icon on `/tools/` or on any OneClick/Advanced workflow skeleton card
    opens a BS5 modal showing local DB metadata (name, version, Galaxy ID,
    ToolShed revision, I/O extensions, server limits, formatted citations)
    plus 24h-cached (`tools:biotools:v2:*`) `bio.tools` metadata (ID,
    homepage, license, maturity, EDAM topics/operations, docs). Explicit
    Galaxy `xrefs` (`reftype="bio.tools"`) take precedence; `'tnt'` is
    excluded from heuristic lookup (`BIOTOOLS_EXCLUDED_HEURISTIC_SLUGS`)
    because `bio.tools/tnt` is an unrelated Bioconductor package. Added 4
    tests in `tools/tests.py` (`354/354` total).
  - Unified `templates/workflows/include/workflow_overview.html` with A la
    Carte's `.wk-skeleton-*` flex card layout (showing category +
    description directly, removing the collapsible `-` footer, and fitting
    all steps within the page width), toned down BS5 cyan accents to the
    muted steel-blue `.ngp-card` / `--ngp-primary` palette in
    `assets/css/custom.css`, and switched `base.html`'s `xl-content` wrapper
    to symmetric `.container` so OneClick, Advanced, and A la Carte forms
    use the full centered width.
  - Updated `FastME/OneClick` (`dbfbd382d833a474`) on `galaxy.pasteur.fr`
    from `FastME 2.1.6.1_1` (unflagged in DB) to `FastME 2.1.6.3_1` and
    evicted its cached `galaxy_get:<sha256>` entry from `ngphylo_cache_table`
    on both `dev` and `prod`.
  - Renamed `requirement.txt` → `requirements.txt` (updating `Dockerfile`,
    `.gitlab-ci.yml`, `README.md`, `docker-compose.dev.yml`, `manifest.yaml`,
    and comments) so GitHub's dependency graph indexes all 19 Python
    packages and auto-closed all 25 stale Dependabot alerts (`0` open).
- **Page-by-page UI & vector icon redesign (2026-12-02, `b4e3dba`..`2ae3302`)**:
  - **A la Carte** (`templates/workflows/workflows_alacarte.html`): replaced
    legacy raster PNGs (deleted `assets/images/wmaker/{algn,clean,input,model,tree,visu}.png`)
    with cohesive 64×64 vector SVGs (`algn`, `clean`, `tree`, `model`, `visu`,
    plus `conve` and `boot`) in the calm NGPhylogeny palette (`#eef3f8`,
    `#2c3e50`, `#3b6998`, `#2a8f7a`, `#d98a3c`). Rebuilt as 4 equal-height
    numbered `.alacarte-step-card` columns with custom selectable tool rows
    (click-again-to-deselect preserved; `i` modal button kept as a sibling of
    `<label>` so inspecting a tool never toggles selection) and a unified
    bottom **Workflow preview** card (`.alacarte-preview-card`) with live step
    counter, inline optional name input, and launch button.
  - **OneClick, Advanced & Advanced Configuration** (`workflows_list.html`,
    `workflows_oneclick_list.html`, `workflows_advanced_list.html`,
    `workflows_adv_singlepage_form.html`, `workflow_overview.html`,
    `assets/css/workflows_form.css`, `data/forms.py`): replaced the legacy
    gray `.sidenav` column with a full-width responsive `.wk-picker-grid` of
    selectable cards showing compact tool-chip pipeline summaries; wrapped the
    skeleton in the unified `.alacarte-preview-card` with 20×20 step SVG icons
    across OneClick, Advanced, and A la Carte; integrated the **Configure
    workflow** CTA into the Advanced preview card; modernized
    `workflows_form.css` `.accordion` panels (scoped `.accordion.active`,
    Bootstrap Icons chevrons, sticky step nav) and changed `UploadForm`'s
    `Example` button from `btn-info` to `btn-outline-primary`.
  - **Available Tools & standalone tool form** (`templates/tools/tool_list.html`,
    `templates/tools/tool_form.html`): replaced the 4-column table with a
    full-width compact `.tools-card-grid` grouped by category (with category
    filter pills, live search, category SVG icons, and `bio.tools` modal
    button); converted `tool_form.html` to full-width `.container` cards with
    a **Tool info** modal button guarded by `{% if tool.pk %}` (required
    because `NGPhylogeny_fr.tests.UploadSizeLimitTest` renders
    `tools/tool_form.html` directly without `tool` in context).
  - **Phylogeny Analysis hub & Home workflow mode cards**
    (`templates/phylogeny_analysis_choices.html`,
    `templates/include/phylogeny_analysis_list.html`, `assets/css/home.css`,
    `assets/css/custom.css`): replaced legacy glossy `assets/images/{oneclick,custom,build}.svg`
    and added `assets/images/blast.svg` in the unified SVG style; moved card
    styles from `home.css` into `custom.css` so `/analysis` and `/` render
    identically, and added a secondary strip on `/analysis` linking to
    **BLAST Homolog Search** and **Standalone Tools**.
  - **BLAST search & result pages** (`blast/forms.py`,
    `templates/blast/blast.html`, `templates/blast/result.html`): full-width
    two-column search card (full-height sequence textarea aligned with the
    parameter column, single-line threshold row, session runs table),
    modernized result/tree/hit cards, and three legacy bug fixes: removed the
    duplicate `select#id_program` AJAX change listener, switched **Load
    example** from `.text()` to `.val()` so it works after manual edits, and
    set `FormHelper.form_tag = False` in `BlastForm` to eliminate nested
    `<form>` tags. All `354/354` tests verified passing.

### Shared phylogenetic tree viewer engine (`NGPTreeViewer`, 2026-12-03)

Refactored the three previously-duplicated inline `phylotree.js 2.6.0` viewers
(`templates/treeviz/tree.html`, `templates/workspace/include/history_contents_provenance_ajax.html`,
and `templates/blast/result.html`) onto a single shared engine (`83a72a3`,
`fd037b2`, `edf72ed`, net ~`-1,300` lines removed before new features):
- **Shared files**:
  - `assets/js/tree_viewer.js` (`window.NGPTreeViewer`): encapsulates Newick
    negative-branch sanitization (`/:-(?=[\d.])/g`), parse-error fallback UI,
    `phylotree-2.6.0` rendering, declarative `data-tv-action` toolbar binding,
    clade-expanding `getSelectedTipNames()`, clipboard copy, and SVG / 2× PNG /
    Newick (`.nwk`) export (expanding export dimensions via `.phylotree-container`
    `getBBox()` so enlarged long tip labels are never clipped).
  - `assets/css/tree_viewer.css`, `templates/include/tree_viewer_assets.html`,
    and `templates/include/tree_viewer_toolbar.html` (supports full standalone
    mode on `displaytree` and compact sub-header mode on Workspace and BLAST).
- **Features shared across all three views**:
  - Linear / Circular / Unrooted layouts + **Cladogram** toggle.
  - **Tip search & highlight** (case-insensitive substring or `/regex/`),
    `matched/total` badge, and one-click **Select** matches (works with both
    **Copy tips** and BLAST's **Delete selected sequences**).
  - **Midpoint reroot** (exact 2-pass tree-diameter BFS in `computeExactMidpoint`,
    avoiding `phylotree.js`'s root-dependent `computeMidpoint` loop edge cases)
    and **Ladderize** (recursive tip-count sort toggling ascending/descending).
  - **Support value formatting, color-coding & threshold** (auto-detects `0–1`
    vs `0–100` scale; teal `≥90%`, ochre `70–89%`, slate `<70%`; optional
    `All / ≥50% / ≥70% / ≥80% / ≥90%` filter).
  - **Auto-fit initial width & height**, live slider readouts (`A`/`W`/`H`),
    fixed `overflow: hidden` pan/zoom canvas (`width/height: 100%` SVG with no
    `viewBox` so moving sliders never pops scrollbars or clips panned trees),
    **Fullscreen** overlay (`Esc` exits), and **NWK** export (preserving live
    reroots/ladderizing and real branch lengths even while viewing in cladogram
    mode).
- **Four `phylotree.js 2.6.0` bundle bugs worked around in `tree_viewer.js`**
  (in addition to the earlier `refresh()` arrow-function bug, `document.querySelector`
  string-container requirement, and negative-branch unrooted bug):
  1. **Broken built-in cladogram (`scaling: false`)**: `tree_layout()` places
     leaves at `this.max_depth` while `this.max_depth` is still `1` (it's only
     computed afterward), folding branches backwards. Worked around by keeping
     `scaling: true` and assigning ultrametric cladogram lengths via
     `tree.setBranchLength()` on the rendered instance (`_tvOrigBl` + `this.newick`
     keep true lengths intact).
  2. **Broken built-in scale bar (`show-scale: true`)**: linear `range_limit`
     omits `label_width` (~50% wrong scale), circular overlaps the tree and
     ignores zoom, and unrooted hardcodes `draw_scale_bar = null`. Disabled
     built-in scale bar and drew our own exact `.tv-scale-bar` measured directly
     from laid-out edge coordinates (`|Δy|/bl`, `|Δradius|/bl`, `hypot(Δy,Δx)/bl`)
     and updated live via `zoomBehavior.on('zoom.ngptv-scale', ...)`.
  3. **`alignTips()` shifts internal support labels**: `drawNode()` applies
     `shiftTip()` and `.branch-tracer` lines to all labeled nodes, not just
     leaves. `_combinedNodeStyler` removes internal `.branch-tracer` lines and
     strips `shiftTip` translation on non-leaf nodes.
  4. **Silent `shown_font_size` clamping**: `phylotree.js` clamps
     `shown_font_size` to both `scales[0]` (dense trees) and `label_width <= 50%`
     of width (long FASTA/UniProt headers), freezing the tip font slider.
     `_combinedNodeStyler` enforces `options['font-size']` directly on tip
     `<text>` nodes (and 85% on internal support labels) at the end of `drawNode()`.

### Home page, documentation & UI polish (2026-12-04, `cc481bc`..`71d3614`)

- **Home page redesign & ribbon removal** (`cc481bc`, `19a0e94`):
  - Replaced the legacy dark-photo hero on `templates/home.html` with a light
    two-column split hero (`.ngp-hero` in `assets/css/custom.css` +
    `assets/images/hero-phylogeny.svg`), harmonized the Firefox extension card
    (`.extension-banner`, without the `"New"` pill), and dropped the separate
    `home.css` stylesheet include from `home.html`.
  - Removed the `"Fork me on GitHub"` corner ribbon (`templates/base.html`,
    `templates/maintenance.html`, `.github-fork-ribbon` CSS in `custom.css`).
- **Documentation overhaul, screenshots & vector diagrams** (`a251138`):
  - Rewrote `templates/documentation.html` and added `.doc-page` / updated
    `#toc` styling in `assets/css/custom.css`: aligned menu names (`A la Carte`,
    `Available Tools`, `Blast Analysis`), added `trimAl`, fixed OneClick default
    branch supports (**PhyML+SMS**: `SH-like aLRT`, **FastTree**: `SH-like`),
    removed `<span class="badge-new">New</span>` from Browser Extension, and
    documented the shared **Interactive Phylogenetic Tree Viewer**, **Available
    Tools** `bio.tools` modal, and **Workspace** RO-Crate / Permalink / retention
    cutoffs (14d analyses/workflows, 7d BLAST, 24h/3h stale timeouts).
  - Replaced the 8 legacy 2018 BS3 screenshots in `assets/images/doc/` with 9
    current captures (`doc_oneclick.png`, `doc_advanced.png`, `doc_alacarte.png`,
    `doc_tools.png`, `doc_blast.png`, `doc_blast_result.png`,
    `doc_tree_viewer.png`, `doc_workspace_running.png`,
    `doc_workspace_finished.png`).
  - Replaced all 7 legacy PNG/Inkscape schematic diagrams (`workflow.svg`,
    `workflow_tools.svg`, `ngphylo_galaxy.svg`, and
    `doc/menu_oc_{phymlsms,phyml,fastme,fasttree}.svg`) with crisp SVGs matching
    the redesigned palette/icons and deleted their obsolete `.png` exports.
- **BLAST finished-result alert fix** (`a251138`, `templates/blast/result.html`):
  - Wrapped `#info-refresh` and its 10s countdown JS in
    `{% if not object.finished %}`: Bootstrap 5's `.d-flex` (`display: flex
    !important`) previously overrode jQuery's `$('#info-refresh').hide()`,
    leaving the "still running" banner visible on finished BLAST results.
- **Workspace history page job metadata & unified section cards** (`40d2b59`,
  `71d3614`):
  - Added `_parse_galaxy_timestamp()` and `build_history_run_info(wsph, now=None)`
    in `workspace/views.py`, passed as `run_info` by `HistoryDetailView` (zero
    extra Galaxy API calls; uses DB fields + already-parsed `history_info` /
    `history_content` with Galaxy `create_time`/`update_time` duration on
    finished runs and live elapsed runtime while running).
  - Rendered the **Job information** card (`#history-run-info`) right above
    citations in `templates/workspace/include/history_contents_provenance_ajax.html`,
    with a 1s elapsed-runtime ticker and `MutationObserver` on
    `#history-refreshable-region` that keeps status pill and step counts in sync
    across 10s polls and freezes runtime on completion.
  - Refactored **References of tools to cite** (`#history-citations-card`,
    BibTeX / Plain text header buttons, scoped `.history-section-card` override
    replacing legacy `biblio.css` vertical timeline circles without affecting
    other pages), **Reproducibility** (`#history-reproducibility-card`,
    `RO-Crate 1.2` badge + Export CTA), and **Files stored in session**
    (`#history-session-files-card`, count badge, `.history-table`, empty state)
    into the same `.history-section-card` layout.
  - Added `HistoryRunInfoTest` in `workspace/tests.py` (`132/132` workspace
    tests passing, `flake8` clean).
- **Note on temporary IFB Cloud fallback**: shut down on 2026-12-04 after
  `ngphylogeny.fr` (Kubernetes `ngphylogenyfr-prod`) was back serving traffic.

### Interactive bioinformatics & viewer upgrades (2026-12-05..06, `4aa6d0a`..`d8db6b5`)

All additions keep **zero DB schema migrations** and **zero external JS/CSS CDNs**:

- **Animated home page MSA → Tree hero** (`4aa6d0a`, `templates/include/hero_phylogeny_anim.html`):
  - Replaced the static hero illustration with a pure SVG+CSS play-once 4-stage
    animation encoding a real phylogenetic signal (`(((1,2)96,(3,4)84)99,5)`),
    resting on the finished tree.
- **Live FASTA preflight, 1-click header sanitizer & Accession/OrthoDB fetcher**
  (`864de9b`, `data/seqfetch.py`, `assets/js/sequence_tools.js`,
  `assets/css/sequence_tools.css`, `data/views.py`, `data/urls.py`):
  - Client-side FASTA preflight (`NGPSequenceTools.attachPreflight`) checks
    sequence count, alphabet, length range/median, aligned status, duplicate IDs,
    NBSP/Newick-unsafe header chars, and `?` symbols on both paste and file
    upload (`FileReader`), with a 1-click **Sanitize headers** action mirroring
    `utils/biofile.py`.
  - Built-in fetcher (`NGPSequenceTools.attachFetcher`) backed by
    `GET /data/fetch/accession` (UniProt REST + NCBI E-utilities, up to 40 IDs,
    1h Django cache), `GET /data/fetch/orthodb/search`, and
    `GET /data/fetch/orthodb/fasta` (OrthoDB `/current/{taxonomy,search,group,fasta}`,
    optional 1-per-species deduplication and header sanitization). Wired into
    One Click (`UploadForm.Media`), Advanced/A la Carte, Standalone Tools, and
    BLAST (`singleSequence: true`).
- **One-click "Download all (.zip)" on finished Workspace histories**
  (`864de9b`, `acd4aed`, `workspace/views.py`, `workspace/urls.py`,
  `templates/workspace/include/history_contents_provenance_ajax.html`):
  - `GET /workspace/history/<history_id>/download_all` (`export_all_zip`)
    bundles every visible `ok` dataset (numbered safely via
    `_safe_zip_filename()`, capped at 100 MB) alongside `citations.bib` and
    `ro-crate-metadata.json`. (An initial Materials & Methods text generator was
    removed in `acd4aed` per user preference.)
- **Modern canvas Alignment Viewer (`NGPMSAViewer`) & Linked Tree + MSA view**
  (`864de9b`, `d8db6b5`, `assets/js/msa_viewer.js`, `assets/css/msa_viewer.css`,
  `templates/msaviz/msa.html`, `templates/msaviz/tree_msa.html`, `data/views.py`,
  `data/urls.py`, `workspace/views.py`):
  - Replaced legacy BioJS `msa.min.gz.js` on `/data/displaymsa/<file_id>` with a
    high-DPI virtualized Canvas renderer (ClustalX / Nucleotide / Hydrophobicity
    / Identity color schemes, Diff mode, sticky ruler + conservation histogram +
    consensus track, sticky sequence labels with search highlight, hover
    inspector, interactive overview minimap, fullscreen, PNG & FASTA export).
  - Added `/data/displaytreemsa/<tree_id>/<msa_id>` (`display_tree_msa`) and a
    **Tree + Alignment** button in the Workspace history tree preview header
    whenever both a completed tree and alignment exist (preferring the latest
    `hid > 1` alignment). Reorders MSA rows to match
    `NGPTreeViewer.getOrderedTipNames()` on load/reroot/ladderize, renders
    matching clade color dots on MSA labels, and supports bidirectional hover
    highlighting plus a Tree order / Original order toggle.
- **Mini-iTOL tree styling & UX fixes in `NGPTreeViewer`**
  (`864de9b`, `8bbc1e9`, `d8db6b5`, `assets/js/tree_viewer.js`,
  `assets/css/tree_viewer.css`, `templates/include/tree_viewer_toolbar.html`):
  - **Annotate** drawer: 7-swatch clade coloring, outgroup **Reroot on selected**
    (supporting cladogram mode), **Collapse `<70%`** / **Expand all**, and
    upload/paste/drag-and-drop TSV/CSV metadata (column 2 colors tips/branches;
    columns 3+ render aligned Mini-iTOL color strips with stacked legends,
    exported in SVG/PNG).
  - **Support symbols mode** (`Nums` / `Dots` selector: filled teal `≥90%`,
    filled ochre `70–89%`, open slate `<70%`; hides phylotree's synthetic
    `"root"` label).
  - **Share view** button encoding layout, support mode/threshold, ladderize,
    clade annotations, and metadata strips into `#tv=...` URL hash (auto-restored
    on load).
  - **Unselect** button (`clearSelection()`), viewport-pinned `.tv-legend`
    anchored to `clientWidth` (never pushed off-screen when increasing `W`, while
    repositioned to full width on SVG/PNG export), and `_clampContextMenu()`
    wrapping `display.handle_node_click` so phylotree's node dropdown never clips
    off the bottom or right edge of `.tree-viewer-viewport`.
- **Interactive BLAST hit filtering, Tree ↔ Filter sync, Send to Phylogeny & bug fixes**
  (`864de9b`, `acd4aed`, `8543f5a`, `d8db6b5`, `blast/views.py`,
  `blast/models.py`, `templates/blast/result.html`, `data/views.py`,
  `workflows/views/{wkadvanced,wkmaker}.py`):
  - `compute_blast_hit_metrics()` derives pairwise `% identity`, `% query
    coverage`, and full length from the stored pseudo-MSA (zero schema changes);
    `/blast/<pk>` adds live search, identity/coverage sliders, sort dropdown,
    color-coded pills, bulk **Prune filtered-out (N)**, live quick-tree sync
    (filtered-out tips dimmed/struck-through in crimson; hovered hit cards
    highlighted in amber), and a **Send N seqs to Phylogeny** dropdown
    pre-selecting `?blast=<run_id>` across One Click, Advanced, and A la Carte.
  - Fixed `DeleteBlastSubjectView` 500 on single-hit **Remove** (same Django
    4.x+ `DeleteView`/`FormMixin` unbound-form bug previously fixed on
    `DeleteBlastRunView`; audited all other `DeleteView` subclasses) and guarded
    `BlastRun.build_nj_tree()` for `< 2` sequences (`acd4aed`).
  - Fixed `BlastView.form_valid()` to save submitted `blastprog`, `database`,
    `evalue`, `coverage`, and `maxseqs` immediately on `BlastRun` creation
    instead of showing model defaults (`swissprot`/`blastp`) while `Pending`
    (`8543f5a`).
  - Test suite at `372 / 372` passing (`flake8` clean).

### Security hardening & Django 6.1.4 upgrade (2026-12-23, `006d10c`..`eba6215`)

Summary of current security invariants to preserve in future changes:

- **Dataset & job access scoping (`workspace/access.py`)**:
  - `is_managed_history()` and `get_managed_dataset()` restrict `/data/*`,
    `GalaxyErrorView`, `get_dataset_toolprovenance`, and `get_dataset_citations*`
    to non-deleted `WorkspaceHistory` rows on the active `Server`.
  - `display_raw` serves `text/plain; charset=utf-8` with
    `X-Content-Type-Options: nosniff` and `Content-Security-Policy: default-src 'none'; sandbox`;
    `download_file` forces `application/octet-stream` with a sanitized quoted
    `Content-Disposition` filename; `display_params` allowlists safe job fields
    via `_sanitize_job_params()`.
  - `templates/display.html`, `templates/display_params.html`, and
    `templates/tools/tool_form.html` build dynamic DOM nodes with `.text()`/`.val()`.
- **Ownership, CSRF & input validation**:
  - `can_modify_history()` / `can_modify_blastrun()` enforce session, account,
    or staff ownership on Workspace delete/rename/email (`WorkspaceHistoryOwnerMixin`,
    `WorkspaceChangeEmailForm`, with `w.history_info['id']` fallback) and BLAST
    run/subject/sequence deletion.
  - Mutating actions (BLAST delete/prune, `RerunWorkflow`, `add_file_to_session`,
    `remove_file_from_session`, `export_to_itol`) are POST-only with CSRF tokens;
    `export_to_itol` validates redirect targets against `ALLOWED_ITOL_HOSTS`
    (`itol.embl.de`, `www.itol.embl.de`) and `.history-table .icon-btn` resets
    native `<button>` borders/padding (`assets/css/custom.css`).
  - `utils/ip.py` resolves client IPs from the right-hand side of
    `X-Forwarded-For` using `NGPHYLO_TRUSTED_PROXY_COUNT` (default `1`) and
    validates via `ipaddress.ip_address()`; `WorkspaceHistory.source_ip` uses
    `max_length=45` for IPv6.
  - `ToolForm` initializes fresh per-instance dicts; `tools/views.py` scopes to
    `visible=True, galaxy_server__current=True` and reads `cleaned_data`;
    session `galaxyfile` inputs are validated and measured via
    `measure_managed_galaxy_dataset()` across tools, OneClick, and Advanced
    workflows; BLAST server/program/DB allowlists are enforced in `blast/forms.py`
    and `blast/tasks.py` before opening a Galaxy connection; `workflows_alacarte_build`
    validates visible `wmake`-flagged tool PKs and UUID `blast` params;
    `AccountDeleteView` requires current-password confirmation and detaches all
    user-owned histories before `user.delete()`.
- **Production settings, headers & resource bounds**:
  - `NGPhylogeny_fr/settings/prod.py` fails closed on missing/short/default
    `NGPHYLO_SECRET_KEY`, restricts `ALLOWED_HOSTS` to `NGPHYLO_ALLOWED_HOSTS`
    + `NGPHYLO_HTTPS_HOST` + `NGPHYLO_POD_IP`, and enables HSTS when
    `NGPHYLO_HTTPS_HOST` is set.
  - `SecurityHeadersMiddleware` applies `NGPHYLO_CSP_POLICY` without
    overriding stricter per-view CSP headers; BibTeX citations (`tools/models.py`),
    `step.annotation` (`workflows_form.html`), and the `|markdown` template filter
    (`markdown_extras.py`) escape untrusted HTML.
  - Streaming uploads are bounded by `MaxSizeUploadHandler`
    (`NGPhylogeny_fr/uploadhandlers.py`), `UploadSizeLimitMiddleware` (`413`),
    and uWSGI `--limit-post`; `data/seqfetch.py` enforces deadline/count/byte
    limits; `export_all_zip()` uses a bounded `SpooledTemporaryFile`; rate-limit
    and PoW state use `CACHES['security']` (Redis DB 1 when `NGPHYLO_REDIS_URL`
    is set).
- **Container & Kubernetes hardening**:
  - `Dockerfile` and `manifest.yaml` run as non-root (`uid/gid 1000`) with
    dropped capabilities, `Host` headers on `/status` probes, and least-privilege
    secrets per workload (`NGPHYLO_ADMIN_*` on `init` only; no Galaxy/SMTP
    secrets on `celery-beat`); `importworkflows` uses `x-api-key` headers,
    `GalaxyUser.__str__()` omits `api_key`, and `addgalaxykey` reads
    `NGPHYLO_GALAXY_KEY` from env.
  - `manifest_datastores.yaml` supports optional `REDIS_PASSWORD` auth
    (`redis-credentials` Secret, explicit `envsubst` var allowlist in
    `.gitlab-ci.yml`) and Postgres/Redis `NetworkPolicy` isolation (with
    `"networkpolicies"` in `k8s-rbac-gitlab-runner.yaml`).
- **Django 6.1.4 & tests**:
  - Bumped `Django==6.1.3` → `6.1.4` in `requirements.txt`, deflaked
    `PasswordResetFlowTest.test_requesting_a_reset_emails_a_working_link`
    across 1-second token boundaries, and removed unused `assets/biojs/msa.min.gz.js`.
  - `445/445` tests passing in GitLab CI (`flake8` clean).
