from crispy_forms.bootstrap import FormActions
from crispy_forms.helper import FormHelper
from crispy_forms.layout import HTML, Field, Layout, Submit
from django import forms
from django.contrib.auth.forms import (
    AuthenticationForm, PasswordResetForm, UserCreationForm)
from django.contrib.auth.models import User
from django.core.validators import MinLengthValidator

from utils.antispam import AntiSpamFormMixin
from utils.powcaptcha import (
    NONCE_FIELD, TOKEN_FIELD, PowCaptchaFormMixin, consume_token)
from utils.ratelimit import check_login_rate_limit, record_login_failure


class AccountCreationForm(AntiSpamFormMixin, PowCaptchaFormMixin, UserCreationForm):
    """
    Public account sign-up. Builds on django.contrib.auth's own
    UserCreationForm (username uniqueness, password confirmation, and
    AUTH_PASSWORD_VALIDATORS - see settings/base.py - all for free)
    rather than hand-rolling that validation, plus an email field (not
    part of the base form), a minimum username length, and a
    proof-of-work captcha (utils/powcaptcha.py) - matching
    surveys.forms.FeedbackForm's own established pattern for this
    codebase's public-facing forms, and if anything more warranted here:
    an account sign-up form is a more obvious bot/spam target than a
    contact form, so it also gets the same honeypot/form-age layers
    (utils/antispam.py) - see AccountCreateView.form_valid() for how a
    flagged submission is handled differently here than on the contact
    form.
    """
    MIN_USERNAME_LENGTH = 4

    email = forms.EmailField(required=True)

    class Meta(UserCreationForm.Meta):
        model = User
        fields = ('username', 'email')

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        username_field = self.fields['username']
        username_field.validators.append(
            MinLengthValidator(self.MIN_USERNAME_LENGTH))
        username_field.widget.attrs['minlength'] = self.MIN_USERNAME_LENGTH
        username_field.help_text = (
            "Required. %d to 150 characters. Letters, digits and @/./+/-/_ only."
            % self.MIN_USERNAME_LENGTH
        )
        self.helper = FormHelper(self)
        self.helper.layout = Layout(
            'username', 'email', 'password1', 'password2',
            *AntiSpamFormMixin.antispam_layout_fields(),
            Field(TOKEN_FIELD), Field(NONCE_FIELD),
            HTML(self.pow_layout_html()),
            FormActions(
                Submit('save', 'Create account'),
            ),
        )

    def clean_email(self):
        email = self.cleaned_data['email']
        if User.objects.filter(email__iexact=email).exists():
            raise forms.ValidationError(
                "An account with this email already exists.")
        return email


class AccountLoginForm(PowCaptchaFormMixin, AuthenticationForm):
    """
    Login form with browser PoW verification (no min form-age so password
    managers autofill seamlessly) and per-IP / per-(IP, username) failure
    rate limiting. Every login attempt - including failed credential checks -
    consumes its PoW token so one solved proof cannot be reused to guess
    multiple passwords.
    """

    def clean(self):
        if TOKEN_FIELD in self.errors or NONCE_FIELD in self.errors:
            return self.cleaned_data

        username = self.cleaned_data.get('username', '')
        allowed, retry_after = check_login_rate_limit(self.request, username)
        if not allowed:
            mins = max(1, (retry_after + 59) // 60)
            raise forms.ValidationError(
                "Too many failed login attempts. Please try again in about "
                "%d minute(s)." % mins
            )

        try:
            return super().clean()
        except forms.ValidationError:
            if getattr(self, '_pow_challenge', None) is not None:
                consume_token(self.cleaned_data.get(TOKEN_FIELD, ''))
            record_login_failure(self.request, username)
            raise


class AccountPasswordResetForm(PowCaptchaFormMixin, PasswordResetForm):
    """Password reset request form protected by single-use browser PoW."""
    pass
