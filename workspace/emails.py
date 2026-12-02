"""
HTML job-completion email (see workspace.tasks.updateworkspacestatus) -
NGPhylogeny.fr / Institut Pasteur branded, with inline (Content-ID) logo
images rather than embedded base64 data: URIs - most mail clients,
Outlook chief among them, don't render data: URI images in HTML email at
all (see workspace/reports.py's module docstring - the daily report hit
this exact problem first).

build_branded_html_email()/site_url()/CID_HEADER_LOGO/CID_FOOTER_LOGO are
also reused directly by blast.emails, so every NGPhylogeny.fr completion
notification (workflow job, BLAST search) shares one look rather than
each notification type maintaining its own MIME/branding wiring.
"""
import os
from email.message import MIMEPart

from django.conf import settings
from django.contrib.staticfiles import finders
from django.core.mail import EmailMultiAlternatives
from django.template.loader import render_to_string
from django.urls import reverse


class RelatedEmailMultiAlternatives(EmailMultiAlternatives):
    """
    EmailMultiAlternatives subclass that attaches inline MIMEPart images
    inside a multipart/related wrapper around the text/html alternative
    (RFC 2387: multipart/alternative -> [text/plain, multipart/related ->
    [text/html, image/png...]]) so mail clients like Outlook display
    CID-referenced images inline. Django 6.0 removed the undocumented
    `mixed_subtype` attribute and moved to email.message.MIMEPart.
    """

    def _add_attachments(self, msg):
        if not self.attachments:
            return
        html_part = next(
            (p for p in msg.iter_parts() if p.get_content_type() == 'text/html'),
            None,
        )
        if html_part is not None:
            html_part.make_related()
            for attachment in self.attachments:
                if isinstance(attachment, MIMEPart):
                    html_part.attach(attachment)
                else:
                    self._add_attachment(html_part, *attachment)
            return
        super()._add_attachments(msg)


def inline_png_part(data, cid):
    part = MIMEPart()
    part.set_content(
        data,
        maintype='image',
        subtype='png',
        disposition='inline',
        filename='%s.png' % cid,
        cid='<%s>' % cid,
    )
    return part

CID_HEADER_LOGO = 'ngphylogeny_logo'
CID_FOOTER_LOGO = 'institut_pasteur_logo'

# Static (STATICFILES_DIRS) paths for each - see templates/base.html's own
# footer for the same Institut Pasteur logo used there.
_LOGO_STATIC_PATHS = {
    CID_HEADER_LOGO: 'images/logo_phylogeny_small.png',
    CID_FOOTER_LOGO: 'images/logo_institut_pasteur.png',
}


def _read_logo(cid):
    path = finders.find(_LOGO_STATIC_PATHS[cid])
    if not path:
        return None
    with open(path, 'rb') as f:
        return f.read()


def site_url(path):
    """
    Absolute link back to the site for the given path - https if
    NGPHYLO_HTTPS_HOST is configured (the real deployment always sets
    this - see settings/prod.py), http otherwise (local dev, where
    there's no TLS-terminating proxy in front at all).
    """
    https_host = getattr(settings, 'NGPHYLO_HTTPS_HOST', None)
    if https_host:
        return 'https://%s%s' % (https_host, path)
    host = os.environ.get('NGPHYLO_HOST', 'ngphylogeny.fr')
    return 'http://%s%s' % (host, path)


def build_branded_html_email(subject, plain_text, html, recipient):
    """
    Wraps subject/plain_text/html into an EmailMultiAlternatives with the
    two inline (CID-referenced) logo images attached - the MIME wiring
    shared by every NGPhylogeny.fr HTML notification (job completion,
    BLAST completion), so they render identically instead of each one
    duplicating this.
    """
    msg = RelatedEmailMultiAlternatives(
        # Reuses the daily report's sender setting rather than a separate
        # hardcoded address: it's the same SMTP account either way, and
        # institutional mail servers (Exchange/O365-style "Send As"
        # restrictions) commonly only let an account send as its own
        # authorized address - see NGPHYLO_REPORT_FROM_EMAIL in
        # settings/base.py.
        subject, plain_text, settings.NGPHYLO_REPORT_FROM_EMAIL, [recipient])
    msg.attach_alternative(html, 'text/html')
    for cid in (CID_HEADER_LOGO, CID_FOOTER_LOGO):
        data = _read_logo(cid)
        if data is None:
            continue
        msg.attach(inline_png_part(data, cid))
    return msg


def build_job_completion_email(history_id, recipient, error):
    """
    Returns an unsent EmailMultiAlternatives for a finished job - see
    send_job_completion_email(), which actually sends it. Split out so
    tests can inspect the built message without needing a working SMTP
    backend/recipient.
    """
    results_url = site_url(
        reverse('history_detail', kwargs={'history_id': history_id}))
    site_home_url = site_url('/')
    html = render_to_string('workspace/job_completion_email.html', {
        'error': error,
        'results_url': results_url,
        'site_home_url': site_home_url,
        'header_logo_cid': CID_HEADER_LOGO,
        'footer_logo_cid': CID_FOOTER_LOGO,
        'success_message': (
            'Your analysis has finished running successfully. Your '
            'results are ready to view.'),
        'error_message': (
            'Your analysis has finished running, but one or more steps '
            'reported an error. You can inspect the details of each '
            'step from your results page.'),
    })
    if error:
        subject = 'NGPhylogeny.fr - your analysis finished with errors'
        status_line = 'finished with errors'
    else:
        subject = 'NGPhylogeny.fr - your analysis has finished'
        status_line = 'finished successfully'
    plain_text = (
        'Dear NGPhylogeny.fr user,\n\n'
        'Your analysis has %s.\n\n'
        'View your results: %s\n\n'
        'Thank you for using NGPhylogeny.fr.\n'
        'The NGPhylogeny.fr team\n' % (status_line, results_url)
    )
    return build_branded_html_email(subject, plain_text, html, recipient)


def send_job_completion_email(history_id, recipient, error):
    build_job_completion_email(history_id, recipient, error).send(
        fail_silently=False)
