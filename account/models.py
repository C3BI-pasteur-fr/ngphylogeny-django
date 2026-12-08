from django.conf import settings
from django.db import models


class UserProfile(models.Model):
    """
    Minimal per-account record, one per Django User - not tied to a
    specific Galaxy server the way GalaxyUser is (galaxy/models.py).
    Exists as the natural place to grow account-level attributes without
    overloading auth.User directly - for now storing the account
    creation timestamp.

    Created immediately on sign-up in AccountCreateView.form_valid() and
    get_or_create()'d lazily on AccountDetailView for pre-existing
    accounts (backfilling created_date from auth.User.date_joined) so it
    needs no backfill migration.
    """
    user = models.OneToOneField(
        settings.AUTH_USER_MODEL, on_delete=models.CASCADE,
        related_name='profile')
    created_date = models.DateTimeField(auto_now_add=True)

    def __str__(self):
        return str(self.user)
