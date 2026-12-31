"""Read GTF fixed columns without importing an optional dataframe library."""

import gzip
import importlib
import io
from contextlib import contextmanager
from os import PathLike
from typing import Any, cast

import pyarrow as pa
import pyarrow.csv as pacsv

from .columns import CATEGORICAL_COLUMNS, MISSING_VALUE, REQUIRED_COLUMNS
from .parsing_error import ParsingError

pc: Any = importlib.import_module("pyarrow.compute")


class _PrefixedReader:
    def __init__(self, stream, prefix):
        self.stream = stream
        self.prefix = prefix

    def read(self, size=-1):
        if size < 0:
            prefix, self.prefix = self.prefix, self.prefix[:0]
            return prefix + self.stream.read()
        prefix, self.prefix = self.prefix[:size], self.prefix[size:]
        return prefix + self.stream.read(size - len(prefix))


@contextmanager
def _uncompressed(stream):
    prefix = stream.read(2)
    while prefix and len(prefix) < 2:
        extra = stream.read(2 - len(prefix))
        if not extra:
            break
        prefix += extra
    prefixed = _PrefixedReader(stream, prefix)
    if prefix == b"\x1f\x8b":
        with gzip.GzipFile(fileobj=cast(Any, prefixed)) as uncompressed:
            yield uncompressed
    else:
        yield prefixed


@contextmanager
def _open_input(source):
    if isinstance(source, (str, PathLike)):
        with open(source, "rb") as stream, _uncompressed(stream) as uncompressed:
            yield uncompressed
    else:
        with _uncompressed(source) as uncompressed:
            yield uncompressed


class _GtfReader(io.RawIOBase):
    """Filter whole comments and validate fields in bounded input chunks.

    Filtering whole lines preserves literal # inside attributes and skips
    comments even when they contain tabs. Validate fields before CSV parsing.
    """

    def __init__(self, stream):
        super().__init__()
        self.stream = stream
        self.pending = b""
        self.buffer = b""
        self.first = True
        self.finished = False

    def readable(self):
        return True

    def read(self, size=-1):
        while not self.finished and (size < 0 or len(self.buffer) < size):
            chunk = self.stream.read(max(size, 64 * 1024))
            self.finished = not chunk
            if isinstance(chunk, str):
                chunk = chunk.encode("utf-8")
            lines = (self.pending + chunk).split(b"\n")
            self.pending = b"" if self.finished else lines.pop()
            if self.first and lines:
                lines[0] = lines[0].removeprefix(b"\xef\xbb\xbf")
                self.first = False
            valid = []
            for line in lines:
                if not line.strip() or line.startswith(b"#"):
                    continue
                if line.count(b"\t") != 8:
                    raise ParsingError("Wrong number of columns: expected nine GTF fields")
                valid.append(line + b"\n")
            self.buffer += b"".join(valid)
        if size < 0:
            result, self.buffer = self.buffer, b""
        else:
            result, self.buffer = self.buffer[:size], self.buffer[size:]
        return result


def read_fixed_columns_table(source):
    """Read the nine fixed GTF columns from a path or stream into a PyArrow Table."""
    types = dict.fromkeys(CATEGORICAL_COLUMNS, pa.dictionary(pa.int32(), pa.string()))
    types.update(
        start=pa.int64(),
        end=pa.int64(),
        score=pa.float32(),
        frame=pa.uint32(),
        attribute=pa.string(),
    )
    try:
        with _open_input(source) as stream, _GtfReader(stream) as cleaned:
            table = pacsv.read_csv(
                cleaned,
                read_options=pacsv.ReadOptions(column_names=REQUIRED_COLUMNS),
                parse_options=pacsv.ParseOptions(delimiter="\t", quote_char=False),
                convert_options=pacsv.ConvertOptions(
                    column_types=types, null_values=[MISSING_VALUE, ""], strings_can_be_null=True
                ),
            )
    except pa.ArrowInvalid as error:
        raise ParsingError("Invalid or empty GTF input: %s" % error) from error
    if table["seqname"].null_count:
        table = table.filter(pc.is_valid(table["seqname"]))
    return table


def filter_table_features(table, features, *, exclude=False):
    """Keep rows with the specified features, or their complement when excluding."""
    feature_set = {features} if isinstance(features, str) else set(features)
    values = pa.array(sorted(feature_set), type=pa.string())
    mask = pc.is_in(table["feature"], value_set=values)
    return table.filter(pc.invert(mask) if exclude else mask)


def table_to_pandas(table):
    """Convert a PyArrow GTF table to pandas, preserving nullable UInt32 frame values."""
    # Preserve both missing phase and explicit zero without promoting to float.
    import pandas as pd

    return table.to_pandas(types_mapper={pa.uint32(): pd.UInt32Dtype()}.get)


def read_fixed_columns(source, features=None):
    """Read the nine fixed GTF columns from a path or stream into a pandas DataFrame."""
    table = read_fixed_columns_table(source)
    if features is not None:
        table = filter_table_features(table, features)
    return table_to_pandas(table)
