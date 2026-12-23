"""
Streaming upload-size enforcement for Django file uploads.

UploadSizeLimitMiddleware refuses requests whose Content-Length header
exceeds the configured limit before reading the body, but a request using
Transfer-Encoding: chunked has no Content-Length header. Placing
MaxSizeUploadHandler first in FILE_UPLOAD_HANDLERS enforces the exact same
byte cap across all uploaded chunks as they stream in, preventing /tmp
ephemeral-storage exhaustion.
"""
from django.conf import settings
from django.core.files.uploadhandler import FileUploadHandler


class UploadTooLargeError(Exception):
    """Raised when streamed upload bytes exceed the configured cap."""


class MaxSizeUploadHandler(FileUploadHandler):
    def __init__(self, request=None):
        super().__init__(request)
        self.total_bytes = 0
        self.max_bytes = (
            getattr(settings, 'NGPHYLO_MAX_UPLOAD_MB', 50)
            + getattr(settings, 'UPLOAD_FORM_OVERHEAD_MB', 1)
        ) * 1024 * 1024

    def receive_data_chunk(self, raw_data, start):
        self.total_bytes += len(raw_data)
        if self.total_bytes > self.max_bytes:
            raise UploadTooLargeError("Uploaded file exceeds maximum allowed size.")
        return raw_data

    def file_complete(self, file_size):
        return None
