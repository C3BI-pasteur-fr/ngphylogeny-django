# NGPhylogeny.fr
# https://ngphylogeny.fr
#
# One image, reused for the web (runserver), celery-worker, and celery-beat
# services in docker-compose.yml (each just overrides the command). Postgres
# and Redis run as their own separate compose services rather than being
# built into this image.

FROM python:3.13-bookworm

LABEL maintainer="Frederic Lemoine <frederic.lemoine@pasteur.fr>"

WORKDIR /home/ngphylo

RUN apt-get update \
    && apt-get install -y --no-install-recommends libpq-dev postgresql-client libmagic1 \
    && rm -rf /var/lib/apt/lists/*

COPY requirements.txt .
# setuptools provides distutils/packaging hooks needed to build uwsgi's
# sdist on Python 3.12+.
RUN pip install --no-cache-dir setuptools \
    && pip install --no-cache-dir -r requirements.txt

COPY . .

# Baked in at build time, not read from .git at runtime - .dockerignore
# excludes .git from the build context entirely (keeps the context small,
# avoids leaking history), so there's nothing to `git rev-parse` inside
# the running container. .gitlab-ci.yml's build job passes the real
# commit via --build-arg GIT_COMMIT="$CI_COMMIT_SHA"; a local
# `docker compose build` (no CI context) leaves this empty, and
# settings/base.py's own NGPHYLO_GIT_COMMIT falls back to '' the same way
# - the footer simply shows no version line rather than a broken link.
# Placed after COPY . . (which already busts the build cache on nearly
# every real commit) rather than earlier, so changing GIT_COMMIT doesn't
# also force the expensive apt-get/pip install layers above to rebuild.
ARG GIT_COMMIT=""
RUN echo "$GIT_COMMIT" > /home/ngphylo/GIT_COMMIT

RUN chmod +x docker/init.sh \
    && groupadd --gid 1000 ngphylo \
    && useradd --uid 1000 --gid 1000 --home-dir /home/ngphylo --shell /bin/bash ngphylo \
    && chown -R ngphylo:ngphylo /home/ngphylo

USER ngphylo

# Baked in at build time, not run by docker/init.sh alone: on Kubernetes,
# the one-shot init Job and the web Deployment are separate pods with no
# shared filesystem by default (unlike docker-compose.yml's
# ngphylo-static volume) - collectstatic here means every container from
# this image already has STATIC_ROOT populated, no shared volume needed.
# Doesn't need real secrets/DB connectivity: collectstatic only reads
# each app's own static/ directory and settings.STATIC_ROOT, and
# NGPHYLO_SECRET_KEY/DATABASES both have safe fallback defaults (see
# settings/base.py) that let Django's settings module load at all.
RUN python manage.py collectstatic --noinput

CMD ["python", "manage.py", "runserver", "0.0.0.0:8000"]
