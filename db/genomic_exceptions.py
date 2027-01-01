"""Exceptions shared across the genomic dataset build.

ImportException lives here rather than in db.genomic_maint because db.genomic_ref raises it too,
and genomic_maint imports genomic_ref -- defining it in either module would make the other's
import circular.
"""


class ImportException(Exception):
    """Raised when a genomic dataset cannot be imported; create_dataset() catches it, prints the
    message and stops the build without a traceback."""
    pass
