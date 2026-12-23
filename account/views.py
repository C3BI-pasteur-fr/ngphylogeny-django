from django.conf import settings
from django.contrib import messages
from django.contrib.auth import login, logout
from django.contrib.auth.mixins import LoginRequiredMixin
from django.contrib.auth.views import (
    LoginView, PasswordResetView, PasswordResetDoneView,
    PasswordResetConfirmView, PasswordResetCompleteView)
from django.shortcuts import redirect, render
from django.urls import reverse_lazy
from django.views.generic import CreateView, TemplateView, View

from galaxy.models import Server
from workflows.tasks import deletegalaxyworkflow
from workspace.models import WorkspaceHistory
from workspace.tasks import deletegalaxyhistory
from .forms import (
    AccountCreationForm, AccountLoginForm, AccountPasswordResetForm)
from .models import UserProfile
from utils.ratelimit import (
    check_password_reset_rate_limit, clear_login_failures)


class AccountCreationGateMixin:
    """
    Shared dispatch() gate for AccountCreateView and the password-reset
    views below - both self-service account management, gated off
    together behind the same setting.NGPHYLO_ACCOUNT_CREATION_ENABLED
    (NGPHYLO_ACCOUNT_CREATION_ENABLED env var / ACCOUNT_CREATION_ENABLED
    GitLab CI/CD variable - see settings/base.py). Off by default for
    now. Same code-level "quick disable" shape already established for
    BLAST (see CLAUDE.md's "BLAST analysis was briefly, temporarily
    disabled" section and templates/blast/blast_disabled.html), just
    settings-driven rather than a bare module constant, and now shared
    across every view this applies to instead of duplicated per-view.
    """

    def dispatch(self, request, *args, **kwargs):
        if not settings.NGPHYLO_ACCOUNT_CREATION_ENABLED:
            return render(
                request, 'account/create_account_disabled.html', status=503)
        return super().dispatch(request, *args, **kwargs)


class AccountLoginView(LoginView):
    """
    Plain django.contrib.auth.views.LoginView, except it also exposes
    settings.NGPHYLO_ACCOUNT_CREATION_ENABLED to the template
    (account/login.html's own "Create an account" link) - the stock
    LoginView has no context hook for this, and the link needs to
    reflect the real, current setting rather than a manually-maintained
    commented-out block that only updates when someone remembers to
    edit the template by hand.
    """
    template_name = 'account/login.html'
    authentication_form = AccountLoginForm

    def get_context_data(self, **kwargs):
        context = super().get_context_data(**kwargs)
        context['account_creation_enabled'] = \
            settings.NGPHYLO_ACCOUNT_CREATION_ENABLED
        return context

    def form_valid(self, form):
        clear_login_failures(self.request, form.cleaned_data.get('username', ''))
        return super().form_valid(form)


class AccountCreateView(AccountCreationGateMixin, CreateView):
    """
    Public account sign-up (GET/POST /account/create) - see
    account/forms.py's AccountCreationForm for the actual validation.
    Logs the new account straight in and sends them to the existing
    /account page (name="account", AccountDetailView below).

    Gated off by default - see AccountCreationGateMixin above. Nothing
    else about the feature is removed - AccountCreationForm/the URL/
    form_valid() all still work exactly as before; only dispatch() is
    gated. The login page's own "Create an account"/"Forgot your
    password?" links (AccountLoginView below) read the same setting,
    so they appear/disappear automatically alongside this.

    Its own "redirect an already-authenticated visitor" check has to
    run as its own step *before* calling up to
    AccountCreationGateMixin/CreateView's real dispatch() - not after,
    which would mean the mixin (and, once past it, the full form
    GET/POST handling) already did its real work for nothing before
    this got a chance to redirect away from it.
    """
    form_class = AccountCreationForm
    template_name = 'account/create_account.html'
    success_url = reverse_lazy('account')

    def dispatch(self, request, *args, **kwargs):
        if request.user.is_authenticated:
            return redirect('account')
        return super().dispatch(request, *args, **kwargs)

    def form_valid(self, form):
        # Shown as a visible error, not dropped silently like the contact
        # form's: a real person who got flagged here (a password-manager
        # autofill submitting too fast, say) would otherwise be redirected
        # as if their account was created, then find they can't log in.
        # Retrying succeeds once the form has been open a few seconds.
        if form.looks_like_spam():
            form.add_error(None,
                "We couldn't verify this sign-up. Please try again.")
            return self.form_invalid(form)
        response = super().form_valid(form)
        UserProfile.objects.get_or_create(user=self.object)
        # login() needs to know which backend authenticated this user -
        # normally set by authenticate(), which isn't called here since
        # the account was just created directly (its password is
        # already known to be correct, nothing to authenticate against).
        # ModelBackend is this project's only configured backend
        # (AUTHENTICATION_BACKENDS isn't overridden anywhere in
        # settings/, so it's Django's own default).
        login(self.request, self.object,
              backend='django.contrib.auth.backends.ModelBackend')
        return response


class AccountPasswordResetView(AccountCreationGateMixin, PasswordResetView):
    """
    "Forgot your password?" (GET/POST /account/password-reset) - the
    first of the 4 stock django.contrib.auth password-reset views
    (PasswordResetView/-Done/-Confirm/-Complete), wired up with this
    app's own templates/URL names and gated off together with account
    creation (AccountCreationGateMixin) - see that mixin's own
    docstring for why. Sends via settings.DEFAULT_FROM_EMAIL (see
    settings/base.py) since PasswordResetForm.save() has no other hook
    for the from address; uses this project's already-configured SMTP
    settings (NGPHYLO_EMAIL_HOST etc.), same as every other outbound
    email in this codebase. Deliberately plain text (Django's own
    default shape), not workspace/emails.py's branded build_branded_
    html_email() - that helper's inline-CID-image MIME wiring doesn't
    fit PasswordResetForm.save()'s own email-sending path without
    overriding it, and this is a low-traffic, currently-disabled
    utility flow, not worth that extra complexity.
    """
    template_name = 'account/password_reset_form.html'
    form_class = AccountPasswordResetForm
    email_template_name = 'account/password_reset_email.html'
    subject_template_name = 'account/password_reset_subject.txt'
    success_url = reverse_lazy('password_reset_done')

    def form_valid(self, form):
        allowed, retry_after = check_password_reset_rate_limit(self.request)
        if not allowed:
            mins = max(1, (retry_after + 59) // 60)
            form.add_error(
                None,
                "Too many password reset requests. Please try again in about "
                "%d minute(s)." % mins,
            )
            return self.form_invalid(form)
        return super().form_valid(form)


class AccountPasswordResetDoneView(AccountCreationGateMixin, PasswordResetDoneView):
    template_name = 'account/password_reset_done.html'


class AccountPasswordResetConfirmView(AccountCreationGateMixin, PasswordResetConfirmView):
    template_name = 'account/password_reset_confirm.html'
    success_url = reverse_lazy('password_reset_complete')


class AccountPasswordResetCompleteView(AccountCreationGateMixin, PasswordResetCompleteView):
    template_name = 'account/password_reset_complete.html'


class AccountDetailView(LoginRequiredMixin, TemplateView):
    """
    /account - a logged-in NGPhylogeny account's own page. Used to be
    galaxy.views.UpdateApiKey, a form for managing a *personal* Galaxy
    API key - removed along with that whole concept (every visitor now
    authenticates to Galaxy through one single, shared key regardless
    of their NGPhylogeny account - see galaxy.decorator.
    connection_galaxy) rather than leaving a form on the page that no
    longer affects anything. Now just account info plus this account's
    own analyses (WorkspaceHistory.user already gets set correctly for
    every authenticated submission by workspace.views.create_history() -
    nothing needed there).
    """
    template_name = 'account/user_info.html'

    def get_context_data(self, **kwargs):
        context = super().get_context_data(**kwargs)
        profile, created = UserProfile.objects.get_or_create(
            user=self.request.user)
        if created and self.request.user.date_joined:
            UserProfile.objects.filter(pk=profile.pk).update(
                created_date=self.request.user.date_joined)
            profile.created_date = self.request.user.date_joined
        context['profile'] = profile
        context['galaxy_server'] = Server.objects.filter(
            current=True).first()
        context['histories'] = (
            WorkspaceHistory.objects
            .filter(user=self.request.user, deleted=False)
            .order_by('-created_date'))
        return context


class AccountDeleteView(LoginRequiredMixin, View):
    """
    Self-service "delete my account" (GET/POST /account/delete). A plain
    View with its own get()/post() - not Django's DeleteView, which has
    a real Django 4.x quirk already hit and fixed once in this codebase
    for BLAST (see CLAUDE.md's "Deleting a BLAST run" section:
    BaseDeleteView.get() no longer shows a real confirmation page the
    way callers here expect, and its post()/form_valid() calls
    self.object.delete() directly, bypassing any custom delete() at
    all). Mirrors workspace.views.DeleteAllHistories's own simple
    get()-renders-a-confirm-page / post()-checks-"yes" shape instead,
    already established and working in this codebase.

    Per an explicit decision with the user: deleting the account also
    deletes every one of this account's own WorkspaceHistory rows - the
    same soft-delete-and-queue-Galaxy-cleanup effect as clicking
    "Delete all histories" on the Workspace page (workspace.views.
    DeleteAllHistories), not a separate/different cleanup path.

    Critically, each such row is also detached (user set to None)
    *before* the User row itself is deleted, not just marked deleted=True
    - WorkspaceHistory.user has on_delete=CASCADE, so without this,
    deleting the User row would hard-delete every one of these rows from
    the database outright, undoing the soft-delete and permanently
    losing them from workspace.reports's usage counts. That report
    explicitly counts deleted=True rows too (see its own module
    docstring: "a usage report, not a what's-still-retained report") -
    the row surviving, deleted and unlinked, is what keeps historical
    workflow/BLAST usage stats accurate even after the account that ran
    them is gone. The account itself (auth.User, and UserProfile via its
    OneToOneField's own CASCADE) is a real, hard delete - no PII is kept
    around for reporting; only total_users/the user-growth chart
    (workspace.reports.gather_user_growth(), which counts live User rows)
    will reflect one fewer account from this point forward - the normal,
    expected shape of a "current number of accounts" metric, not a loss
    of the workflow-usage history above.
    """
    template_name = 'account/delete_account_confirm.html'

    def get(self, request):
        return render(request, self.template_name)

    def post(self, request):
        if 'yes' not in request.POST:
            return redirect('account')

        user = request.user
        password = request.POST.get('password', '')
        if not password or not user.check_password(password):
            return render(request, self.template_name, {
                'password_error': 'Please enter your current password to confirm account deletion.',
            })

        # Detach every WorkspaceHistory row owned by this user (including
        # already soft-deleted rows) before deleting auth.User so on_delete=CASCADE
        # never hard-deletes historical usage rows.
        for h in WorkspaceHistory.objects.filter(user=user):
            if not h.deleted:
                if h.workflow is not None:
                    deletegalaxyworkflow.delay(h.workflow.id_galaxy)
                    h.workflow.deleted = True
                    h.workflow.save()
                deletegalaxyhistory.delay(h.history)
                h.deleted = True
            h.user = None
            h.save()

        logout(request)
        user.delete()
        messages.add_message(
            request, messages.INFO,
            "Your account and its analyses have been deleted.")
        return redirect('home')
