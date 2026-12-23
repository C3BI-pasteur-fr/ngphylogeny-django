import os
import requests
import re
from django.core.management.base import BaseCommand, CommandError
from django.contrib.auth.models import User;
from slugify import slugify

from galaxy.models import Server
from galaxy.models import GalaxyUser
from workflows.models import Workflow
from tools.models import Tool
from tools.models import ToolFlag


class Command(BaseCommand):
    help = 'Adds Galaxy Key to given user and given galaxy server'
    requires_system_checks = '__all__'

    def add_arguments(self, parser):
        parser.add_argument('--galaxyurl')
        parser.add_argument('--user')
        parser.add_argument('--galaxykey')

    def handle(self, *args, **options):
        galaxy_url = options.get('galaxyurl')
        galaxy_key = options.get('galaxykey') or os.environ.get('NGPHYLO_GALAXY_KEY')
        user = options.get('user')

        galaxy_server = None
        if not galaxy_key:
            raise CommandError(
                    'Please give a galaxy key with --galaxykey or NGPHYLO_GALAXY_KEY')
        
        if galaxy_url:
            galaxy_server, created = Server.objects.get_or_create(
                url=galaxy_url)
        else:
            try:
                galaxy_server = Server.objects.get(current=True)
            except Server.DoesNotExist:
                raise CommandError(
                    'Server Galaxy does not exist, please use --galaxyurl')
        
        u = User.objects.filter(username=user)
        if u.count() == 0:
            raise CommandError('User {} does not exist, please use --user'.format(user))
        
        g = Server.objects.filter(url=galaxy_url)
        if g.count() == 0:
            raise CommandError('Galaxy server {} does not exist, please use --galaxyurl'.format(galaxy_url))
        # update_or_create, not a plain insert: this command is meant to be
        # re-runnable (e.g. every time the docker-compose init step runs),
        # but a blind GalaxyUser(...).save() crashed with "duplicate key
        # value violates unique constraint
        # galaxy_galaxyuser_user_id_galaxy_server_id_53f2ea9d_uniq" on any
        # second run for the same user/server instead of just refreshing
        # the key.
        GalaxyUser.objects.update_or_create(
            user=u.first(), galaxy_server=g.first(),
            defaults={'api_key': galaxy_key, 'anonymous': True})
