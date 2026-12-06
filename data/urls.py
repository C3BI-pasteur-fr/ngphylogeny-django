from django.urls import re_path

from .views import ( display_file, download_file, tree_visualization,
                     export_to_itol, display_msa, display_tree_msa, display_raw,
                     display_params, get_example, add_file_to_session,
                     remove_file_from_session, fetch_accession_view,
                     orthodb_search_view, orthodb_fasta_view)

urlpatterns = [
    #url(r'^upload/$', ImportPastedContentView.as_view(), name='upload'),

    re_path(r'^display/(?P<file_id>[\w-]+)$', display_file, name="display_file"),
    re_path(r'^displayraw/(?P<file_id>[\w-]+)$', display_raw, name="display_raw"),
    re_path(r'^displaytree/(?P<file_id>[\w-]+)$', tree_visualization, name="display_tree"),
    re_path(r'^displaymsa/(?P<file_id>[\w-]+)$', display_msa, name="display_msa"),
    re_path(r'^displaytreemsa/(?P<tree_id>[\w-]+)/(?P<msa_id>[\w-]+)$', display_tree_msa, name="display_tree_msa"),
    re_path(r'^fetch/accession$', fetch_accession_view, name="fetch_accession"),
    re_path(r'^fetch/orthodb/search$', orthodb_search_view, name="orthodb_search"),
    re_path(r'^fetch/orthodb/fasta$', orthodb_fasta_view, name="orthodb_fasta"),
    re_path(r'^example/$', get_example, name="get_example"),
    # url(r'^example/(?P<ext_file>[\w-]+)', get_example , name="get_example"),
    re_path(r'^params/(?P<file_id>[\w-]+)$', display_params, name="display_params"),
    re_path(r'^download/(?P<file_id>[\w-]+)$', download_file, name="download_file"),
    re_path(r'^export_to_itol/(?P<file_id>[\w-]+)$', export_to_itol, name="export_to_itol"),
    re_path(r'^add/(?P<file_id>[\w-]+)$', add_file_to_session, name="add_file_to_session"),
    re_path(r'^remove/(?P<file_id>[\w-]+)$', remove_file_from_session, name="remove_file_from_session"),

]
