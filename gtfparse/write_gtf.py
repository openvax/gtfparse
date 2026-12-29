# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Serialize pandas or Polars feature DataFrames back to GTF files."""

import gzip
import logging
import stat
import sys
from collections.abc import Iterable
from itertools import repeat
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any, Union

from .columns import GTF_FIXED_COLUMNS, MISSING_VALUE, RAW_ATTRIBUTE_COLUMN

logger = logging.getLogger(__name__)


def _lines(df):
    """Format bounded batches, preserving each column's string representation."""
    attribute_columns = [name for name in df.columns if name not in GTF_FIXED_COLUMNS]
    for start in range(0, len(df), 10_000):
        batch = df.iloc[start : start + 10_000]
        fixed = batch[GTF_FIXED_COLUMNS].astype("string").fillna(MISSING_VALUE)
        if RAW_ATTRIBUTE_COLUMN in df.columns:
            attributes = batch[RAW_ATTRIBUTE_COLUMN].astype("string").fillna("")
        elif not attribute_columns:
            attributes = repeat("", len(batch))
        else:
            expanded = batch[attribute_columns].astype("string").fillna("")
            attributes = (
                " ".join(
                    '%s "%s";' % (name, value)
                    for name, value in zip(attribute_columns, row)
                    if value != ""
                )
                for row in expanded.itertuples(index=False, name=None)
            )
        for row, attribute in zip(fixed.itertuples(index=False, name=None), attributes):
            yield "\t".join([*row, attribute]) + "\n"


def write_gtf(
    df: Any,
    path: Union[str, Path],
    header_lines: Iterable[str] | None = None,
) -> None:
    """
    Write a DataFrame of genomic features back out to a GTF file.

    This is the inverse of ``read_gtf``. A DataFrame produced by
    ``read_gtf`` (whether the attribute column was expanded into one column per
    key or left as a raw ``attribute`` string) can be written back out and
    re-read to recover an equivalent DataFrame.

    Parameters
    ----------
    df : pandas.DataFrame or polars.DataFrame
        Feature rows with unique column names. Must contain the fixed GTF columns
        (seqname, source, feature, start, end, score, strand, frame).
        Any additional column is written as an attribute, except a column
        literally named ``attribute``, which is treated as a pre-formatted
        attribute string and emitted verbatim. Mixing raw and expanded
        attribute columns raises ValueError before opening the destination.

    path : str or pathlib.Path
        Destination file path. Existing files are replaced only after a successful write. If the path
        ends in ``.gz`` the output is gzip-compressed (mirroring read_gtf,
        which transparently reads gzip-compressed GTFs).

    header_lines : iterable of str, optional
        Lines to write at the top of the file before any feature rows, e.g.
        ``["##description: example", "##provider: GENCODE"]``. Each is written
        verbatim on its own line, so include a leading ``#`` if you want it to
        be parsed back as a comment.

    Notes
    -----
    Attribute values are enclosed in double quotes, so spaces, apostrophes,
    and semicolons round-trip. This writer does not escape embedded double
    quotes, tabs, or newlines; values containing those characters are outside
    its round-trip guarantees. Empty and missing attributes are both omitted.
    """
    import pandas as pd

    if not isinstance(df, pd.DataFrame):
        polars = sys.modules.get("polars")
        if polars is None or not isinstance(df, polars.DataFrame):
            raise TypeError("df must be a pandas or Polars DataFrame")
        df = df.to_pandas()
    if not df.columns.is_unique:
        duplicates = df.columns[df.columns.duplicated()].unique().tolist()
        raise ValueError(f"Duplicate GTF column names: {duplicates}")
    missing = [name for name in GTF_FIXED_COLUMNS if name not in df.columns]
    if missing:
        raise ValueError("DataFrame is missing required GTF column(s): %s" % ", ".join(missing))

    # A nullable integer column can arrive as floats after conversion from
    # Polars or from a pandas table built with NaN. Emit 0 rather than 0.0.
    if pd.api.types.is_float_dtype(df["frame"]):
        df = df.astype({"frame": "UInt32"})
    if RAW_ATTRIBUTE_COLUMN in df:
        extras = set(df.columns).difference(GTF_FIXED_COLUMNS, [RAW_ATTRIBUTE_COLUMN])
        if extras:
            raise ValueError(
                f"Cannot mix raw attribute text with expanded columns {sorted(extras)}"
            )

    open_file = gzip.open if str(path).lower().endswith(".gz") else open
    destination = Path(path).resolve()
    try:
        mode = destination.stat().st_mode
    except FileNotFoundError:
        mode = None
    if mode is not None and not stat.S_ISREG(mode):
        raise OSError(f"Expected a regular output file at {destination}")

    with TemporaryDirectory(dir=destination.parent) as directory:
        staged = Path(directory) / destination.name
        with open_file(staged, "wt", encoding="utf-8", newline="\n") as output_file:
            if header_lines is not None:
                for header_line in header_lines:
                    output_file.write("%s\n" % header_line)
            output_file.writelines(_lines(df))
        if mode is not None:
            staged.chmod(stat.S_IMODE(mode))
        staged.replace(destination)

    logger.info("Wrote %d GTF rows to %s", len(df), path)
