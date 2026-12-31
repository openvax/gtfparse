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
from .filters import GtfRowFilter, build_row_filter, match_attribute_filter
from .parsing_error import ParsingError

pc: Any = importlib.import_module("pyarrow.compute")

_FIXED_COLUMN_TYPES = {
    **dict.fromkeys(CATEGORICAL_COLUMNS, pa.dictionary(pa.int32(), pa.string())),
    "start": pa.int64(),
    "end": pa.int64(),
    "score": pa.float32(),
    "frame": pa.uint32(),
    "attribute": pa.string(),
}


def empty_fixed_columns_table():
    """Return an empty nine-column PyArrow Table with the fixed GTF schema."""
    return pa.table(
        {name: pa.array([], type=_FIXED_COLUMN_TYPES[name]) for name in REQUIRED_COLUMNS}
    )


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
    """Filter whole comments, validate fields, and push down row predicates.

    Filtering whole lines preserves literal # inside attributes and skips
    comments even when they contain tabs. Validate fields before CSV parsing
    and discard non-matching rows before PyArrow CSV ingestion.
    """

    def __init__(self, stream, row_filter: GtfRowFilter | None = None):
        super().__init__()
        self.stream = stream
        self.row_filter = row_filter
        self.pending = b""
        self.buffer = bytearray()
        self.first = True
        self.finished = False
        self.rows_seen = 0
        self.rows_kept = 0

    def readable(self):
        return True

    def read(self, size=-1):
        if size == 0:
            return b""
        row_filter = self.row_filter
        seqnames = row_filter.seqnames if row_filter is not None else None
        features = row_filter.features if row_filter is not None else None
        attr_filters = row_filter.attribute_filters if row_filter is not None else ()
        single_attr = attr_filters[0] if len(attr_filters) == 1 else None
        has_filters = row_filter is not None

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
            if not has_filters:
                for line in lines:
                    if not line or line[0] == 35 or (line[0] <= 32 and not line.strip()):
                        continue
                    if line.count(b"\t") != 8:
                        raise ParsingError("Wrong number of columns: expected nine GTF fields")
                    self.rows_seen += 1
                    self.rows_kept += 1
                    valid.append(line + b"\n")
            else:
                for line in lines:
                    if not line or line[0] == 35 or (line[0] <= 32 and not line.strip()):
                        continue
                    if line.count(b"\t") != 8:
                        raise ParsingError("Wrong number of columns: expected nine GTF fields")
                    self.rows_seen += 1
                    t1 = -1
                    if seqnames is not None:
                        t1 = line.find(b"\t")
                        if line[:t1] not in seqnames:
                            continue
                    if features is not None:
                        if t1 < 0:
                            t1 = line.find(b"\t")
                        t2 = line.find(b"\t", t1 + 1)
                        t3 = line.find(b"\t", t2 + 1)
                        if line[t2 + 1 : t3] not in features:
                            continue
                    if attr_filters:
                        attrs = line[line.rfind(b"\t") + 1 :]
                        if attrs.endswith(b"\r"):
                            attrs = attrs[:-1]
                        if single_attr is not None:
                            if not match_attribute_filter(attrs, single_attr):
                                continue
                        else:
                            matched = True
                            for flt in attr_filters:
                                if not match_attribute_filter(attrs, flt):
                                    matched = False
                                    break
                            if not matched:
                                continue
                    self.rows_kept += 1
                    valid.append(line + b"\n")
            if valid:
                self.buffer.extend(b"".join(valid))
        if size < 0:
            result = bytes(self.buffer)
            self.buffer.clear()
        else:
            result = bytes(self.buffer[:size])
            del self.buffer[:size]
        return result


def read_fixed_columns_table(source, row_filter: GtfRowFilter | None = None):
    """Read the nine fixed GTF columns from a path or stream into a PyArrow Table."""
    with _open_input(source) as stream, _GtfReader(stream, row_filter=row_filter) as cleaned:
        try:
            table = pacsv.read_csv(
                cleaned,
                read_options=pacsv.ReadOptions(column_names=REQUIRED_COLUMNS),
                parse_options=pacsv.ParseOptions(delimiter="\t", quote_char=False),
                convert_options=pacsv.ConvertOptions(
                    column_types=_FIXED_COLUMN_TYPES,
                    null_values=[MISSING_VALUE, ""],
                    strings_can_be_null=True,
                ),
            )
        except pa.ArrowInvalid as error:
            if cleaned.rows_seen > 0 and cleaned.rows_kept == 0:
                return empty_fixed_columns_table()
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


def read_fixed_columns(source, features=None, *, row_filter: GtfRowFilter | None = None):
    """Read the nine fixed GTF columns from a path or stream into a pandas DataFrame."""
    if features is not None and row_filter is not None:
        raise ValueError("Pass either features or row_filter, not both")
    if row_filter is None and features is not None:
        row_filter = build_row_filter(features=features)
    table = read_fixed_columns_table(source, row_filter=row_filter)
    return table_to_pandas(table)
