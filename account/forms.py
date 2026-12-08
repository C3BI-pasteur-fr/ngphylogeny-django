from crispy_forms.bootstrap import FormActions
from crispy_forms.helper import FormHelper
from crispy_forms.layout import HTML, Field, Layout, Submit
from django import forms
from django.contrib.auth.forms import UserCreationForm
from django.contrib.auth.models import User
from django.core.validators import MinLengthValidator

from utils.antispam import AntiSpamFormMixin
from utils.powcaptcha import PowCaptchaFormMixin, TOKEN_FIELD, NONCE_FIELD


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
