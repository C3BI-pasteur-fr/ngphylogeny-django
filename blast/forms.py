from django import forms
from crispy_forms.helper import FormHelper

from .models import BlastRun
from utils.antispam import HONEYPOT_FIELD
from utils.powcaptcha import PowCaptchaFormMixin


class BlastForm(PowCaptchaFormMixin, forms.Form):
    sequence = forms.CharField(
        label='Query sequence (FASTA or raw)',
        widget=forms.Textarea(attrs={
            'rows': 10,
            'placeholder': '>query_sequence\nPaste your amino acid or nucleotide sequence here...',
        }),
    )

    init_servers = list(BlastRun.blast_servers().items())
    init_progs = list(BlastRun.blast_progs(init_servers[0][0]).items())
    init_dbs = list(BlastRun.blast_dbs(init_servers[0][0], init_progs[0][0]).items())

    server = forms.CharField(
        label='Server',
        initial=init_servers[0],
        widget=forms.Select(),
    )

    program = forms.CharField(
        label='Program',
        initial=init_progs[0],
        widget=forms.Select(),
    )

    database = forms.CharField(
        label='Database',
        initial=init_dbs[0],
        widget=forms.Select(),
    )

    hitslimit = forms.IntegerField(
        label='Max results',
        help_text='10–200 hits (by bit score)',
        initial=100,
        min_value=10,
        max_value=200,
        widget=forms.NumberInput(),
    )

    evalue = forms.FloatField(
        label='E-value cutoff',
        min_value=0,
        max_value=1,
        initial=1.0E-5,
    )
    coverage = forms.FloatField(
        label='Query coverage',
        min_value=0,
        max_value=1,
        initial=0.8,
    )
    email = forms.CharField(
        label='Contact email (optional)',
        required=False,
        widget=forms.EmailInput(attrs={'placeholder': 'name@example.org'}),
    )

    def __init__(self, *args, **kwargs):
        self.helper = FormHelper()
        self.helper.form_tag = False
        super(BlastForm, self).__init__(*args, **kwargs)
        self.fields[HONEYPOT_FIELD] = forms.CharField(
            required=False, label='',
            widget=forms.TextInput(
                attrs={'autocomplete': 'off', 'tabindex': '-1'}))
