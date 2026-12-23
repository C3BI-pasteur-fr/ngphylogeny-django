import markdown2
from django import template
from django.conf import settings
from django.utils.safestring import mark_safe

register = template.Library()


def _render_markdown(text, allow_raw_html=False):
    style = getattr(settings, 'MARKDOWN_STYLES', {}).get('default', {})
    extras = list(style.get('extras', {}).keys())
    safe_mode = style.get('safe_mode', False) if allow_raw_html else 'escape'
    html = markdown2.markdown(text or '', extras=extras, safe_mode=safe_mode)
    return mark_safe(html)


@register.filter(name='markdown')
def markdown_filter(text):
    """
    Filter for dynamic/untrusted text: always escapes raw HTML to prevent XSS.
    """
    return _render_markdown(text, allow_raw_html=False)


class MarkdownNode(template.Node):
    def __init__(self, nodelist):
        self.nodelist = nodelist

    def render(self, context):
        # Block tag is reserved for static template content (e.g. documentation.html).
        return _render_markdown(self.nodelist.render(context), allow_raw_html=True)


@register.tag(name='markdown')
def markdown_tag(parser, token):
    nodelist = parser.parse(('endmarkdown',))
    parser.delete_first_token()
    return MarkdownNode(nodelist)
