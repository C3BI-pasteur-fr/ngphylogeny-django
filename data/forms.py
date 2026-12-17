# -*- coding: utf-8 -*-
from crispy_forms.bootstrap import FormActions
from crispy_forms.bootstrap import StrictButton
from crispy_forms.helper import FormHelper
from crispy_forms.layout import Field, HTML, Layout, Submit
from django import forms

from Bio import SeqIO

from blast.models import BlastRun
from utils import biofile
from utils.antispam import HONEYPOT_CSS_CLASS, HONEYPOT_FIELD
from utils.powcaptcha import NONCE_FIELD, TOKEN_FIELD, PowCaptchaFormMixin


class UploadForm(PowCaptchaFormMixin, forms.Form):
    input_file = forms.FileField(widget=forms.FileInput(), required=False)
    pasted_text = forms.CharField(widget=forms.Textarea, required=False)
    blast_run = forms.ChoiceField()
    
    def __init__(self, blastruns=None, compatibleinputs=None, *args, **kwargs):
        super(UploadForm, self).__init__(*args, **kwargs)
        self.fields[HONEYPOT_FIELD] = forms.CharField(
            required=False, label='',
            widget=forms.TextInput(
                attrs={'autocomplete': 'off', 'tabindex': '-1'}))

        # We fill the select options with id of blast runs
        blastchoices= []
        blastchoices.append(
            ('--','--'),
        )
        if blastruns is not None:
            for (bid, bname) in blastruns:
                c = (bid,"%s (%s)" % (str(bname), str(bid)))
                blastchoices.append(c)
        self.fields['blast_run'] = forms.ChoiceField(choices=blastchoices)

        compatiblechoices = []
        compatiblechoices.append(
            ('--','--'),
        )
        
        if compatibleinputs is not None:
            for f in compatibleinputs:
                c = (f.get('id'),"%s (%s)" % (str(f.get('name')), str(f.get('id'))))
                compatiblechoices.append(c)
        self.fields['galaxyfile'] = forms.ChoiceField(choices=compatiblechoices)

        
        textarea_id = "id_pasted_text"

        self.helper = FormHelper()
        self.helper.form_method = 'POST'
        self.helper.layout = Layout(
            'input_file', 'pasted_text', 'blast_run', 'galaxyfile',
            Field(HONEYPOT_FIELD, wrapper_class=HONEYPOT_CSS_CLASS),
            Field(TOKEN_FIELD), Field(NONCE_FIELD),
            HTML(self.pow_layout_html()),
            FormActions(
                Submit('submit', 'Submit'),
                StrictButton(
                    "<i class='bi bi-question-circle-fill'></i> Example",
                    css_class="btn btn-outline-primary",
                    onclick="populateExample('" + textarea_id + "', FASTA_AA);",
                ),
                StrictButton(
                    "<i class='bi bi-trash-fill'></i>",
                    css_class="btn btn-outline-secondary",
                    onclick="(function(){var el=document.getElementById('" + textarea_id + "');el.value='';el.dispatchEvent(new Event('input',{bubbles:true}));})();",
                ),
            ),
        )



    class Media:
        js = ("js/jquery.filer.min.js", "js/form_examples.js", "js/sequence_tools.js",)
        css = {
                'all': ("css/jquery.filer.css", "css/sequence_tools.css",)
              }
