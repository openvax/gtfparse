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

"""Read and parse GTF genomic annotation files into DataFrames or dicts."""

import logging
import warnings
from os.path import exists

import pandas as pd
import pyarrow as pa

from ._polars import require_polars
from ._read_csv import feature_mask, read_fixed_columns, read_fixed_table
from .attribute_parsing import ATTRIBUTE_PATTERN, expand_attribute_strings
from .columns import REQUIRED_COLUMNS as REQUIRED_COLUMNS
from .completeness import (
    DEFAULT_REQUIRED_CODING_FEATURES,
    attach_transcript_completeness,
)

logger = logging.getLogger(__name__)


# GENCODE GTFs use *_type where Ensembl GTFs use *_biotype. Pass this
# (or a superset) as `attribute_aliases` to read_gtf to normalize a
# GENCODE-format GTF onto the Ensembl column names that downstream
# tools like pyensembl expect.
GENCODE_BIOTYPE_ALIASES = {
    "gene_type": "gene_biotype",
    "transcript_type": "transcript_biotype",
}


# Ensembl-style attribute columns that are always integer-valued when
# present. read_gtf casts these from string to pandas nullable Int64 by
# default; pass cast_version_columns=False to keep them as strings.
INTEGER_VERSION_COLUMNS = (
    "gene_version",
    "transcript_version",
    "protein_version",
    "exon_version",
)


def parse_with_polars_lazy(
    filepath_or_buffer, split_attributes=True, features=None, fix_quotes_columns=None
):
    """Deprecated: read eagerly and return an optional Polars LazyFrame.

    Despite its name, the whole file is read before this function returns,
    so nothing is scanned lazily. The exact equivalent is
    ``polars.from_pandas(parse_gtf(...)).lazy()``, which keeps the unexpanded
    ``attribute`` and ``attribute_split`` columns this function returns. For
    attributes expanded into columns (with read_gtf's version-column casts),
    use ``read_gtf(..., result_type="polars").lazy()`` instead.
    Install ``gtfparse[polars]`` to use this compatibility adapter.

    Deprecated since 3.2.0; will be removed in gtfparse 4.0.

    Parameters
    ----------
    filepath_or_buffer, split_attributes, features, fix_quotes_columns
        Passed to parse_gtf unchanged.

    Returns
    -------
    polars.LazyFrame
        A lazy view of the frame parse_gtf returns, already held in memory.

    Warns
    -----
    DeprecationWarning
        On every call.
    """
    polars = require_polars()
    warnings.warn(
        "parse_with_polars_lazy is deprecated and will be removed in gtfparse 4.0. "
        "It reads the whole file eagerly; the exact equivalent is "
        "polars.from_pandas(parse_gtf(...)).lazy(). For expanded attribute "
        'columns use read_gtf(..., result_type="polars").lazy().',
        DeprecationWarning,
        stacklevel=2,
    )
    return polars.from_pandas(
        parse_gtf(filepath_or_buffer, split_attributes, features, fix_quotes_columns)
    ).lazy()


def parse_gtf(
    filepath_or_buffer,
    split_attributes=True,
    features=None,
    fix_quotes_columns=None,
    *,
    progress_callback=None,
):
    """Read the fixed GTF columns, preserving raw attribute text.

    Parameters
    ----------
    filepath_or_buffer : str, path-like, or binary/text buffer
        GTF file (may be gzip compressed) or an open stream such as StringIO.

    split_attributes : bool
        If True, add an ``attribute_split`` list column with the quoted
        key/value pairs of each row's attribute field kept intact.

    features : set of str or None
        Keep only rows whose ``feature`` is in this set.

    fix_quotes_columns : list of str or None
        Legacy semicolon cleanup for these columns; disabled by default.

    progress_callback : callable, optional
        Follows read_gtf's callback contract and emits only the ``read`` stage.

    Returns
    -------
    pandas.DataFrame
        One row per feature with the nine columns in ``REQUIRED_COLUMNS``,
        plus ``attribute_split`` when requested.

    Raises
    ------
    ParsingError
        If the input is empty or a line is malformed.
    """
    if progress_callback is not None:
        progress_callback("read", 0, None)
    # Apply the normal filter before conversion so discarded null coordinates
    # do not change the retained columns' integer dtypes. Opt-in quote cleanup
    # can change feature names, so preserve its order ahead of filtering.
    read_features = None if fix_quotes_columns else features
    df = read_fixed_columns(filepath_or_buffer, features=read_features)
    for name in fix_quotes_columns or ():
        df[name] = (
            df[name]
            .str.replace(';"', '"', n=1, regex=False)
            .str.replace(";-", "-", n=1, regex=False)
        )
    if features is not None and fix_quotes_columns:
        df = df.loc[df["feature"].isin(set(features))].reset_index(drop=True)
    if split_attributes:
        df["attribute_split"] = df["attribute"].str.findall(ATTRIBUTE_PATTERN)
    if progress_callback is not None:
        progress_callback("read", len(df), len(df))
    return df


def parse_gtf_pandas(*args, **kwargs):
    """Deprecated: like parse_gtf, also reporting a ``convert`` progress stage.

    Kept for compatibility from when parse_gtf returned Polars; parse_gtf now
    returns pandas itself, so the conversion stage does no work. Use
    parse_gtf instead. The ``convert`` progress events are still emitted
    while this function remains.

    Deprecated since 3.2.0; will be removed in gtfparse 4.0.

    Parameters
    ----------
    *args, **kwargs
        Passed to parse_gtf unchanged, including ``progress_callback``.

    Returns
    -------
    pandas.DataFrame
        The same frame parse_gtf returns.

    Warns
    -----
    DeprecationWarning
        On every call.
    """
    warnings.warn(
        "parse_gtf_pandas is deprecated and will be removed in gtfparse 4.0. "
        "Use parse_gtf, which returns the same pandas DataFrame but does not "
        "emit the no-op 'convert' progress events.",
        DeprecationWarning,
        stacklevel=2,
    )
    df = parse_gtf(*args, **kwargs)
    progress_callback = kwargs.get("progress_callback")
    if progress_callback is not None:
        progress_callback("convert", 0, None)
    result = df
    if progress_callback is not None:
        progress_callback("convert", len(result), len(result))
    return result


_ATTRIBUTE_BATCH_SIZE = 250_000


def _expand_attributes_as_arrow(attributes, usecols, progress_callback):
    """Keep temporary Python values bounded while retaining Arrow column chunks."""
    total = len(attributes)
    columns = {}
    string_type = pa.large_string()
    empty = pa.scalar("", type=string_type)
    if progress_callback is not None:
        progress_callback("attributes", 0, total)

    def report(stage, completed, _total):
        absolute = start + completed
        if completed and (absolute % 10_000 == 0 or absolute == total):
            progress_callback(stage, absolute, total)

    for start in range(0, total, _ATTRIBUTE_BATCH_SIZE):
        stop = min(start + _ATTRIBUTE_BATCH_SIZE, total)
        values = attributes.iloc[start:stop].to_numpy(dtype=object, na_value=None)
        expanded = expand_attribute_strings(
            values,
            usecols=usecols,
            progress_callback=report if progress_callback is not None else None,
        )
        del values
        missing = columns.keys() - expanded.keys()
        if missing:
            blank = pa.repeat(empty, stop - start)
            for name in missing:
                columns[name].append(blank)
        prefix = None
        for name in list(expanded):
            if name not in columns:
                if start and prefix is None:
                    prefix = pa.repeat(empty, start)
                columns[name] = [prefix] if start else []
            columns[name].append(pa.array(expanded.pop(name), type=string_type))
    return {name: pa.chunked_array(chunks, type=string_type) for name, chunks in columns.items()}


def parse_gtf_and_expand_attributes(
    filepath_or_buffer, restrict_attribute_columns=None, features=None, *, progress_callback=None
):
    """
    Parse a GTF into a pandas DataFrame and then expand
    the 'attribute' column into multiple columns. This expansion happens
    by replacing strings of semi-colon separated key-value values in the
    'attribute' column with one column per distinct key, with a list of
    values for each row (using empty strings for rows where the key didn't occur).

    Parameters
    ----------
    filepath_or_buffer : str or buffer object

    restrict_attribute_columns : list/set of str or None
        If given, then only use these attribute columns.

    features : set or None
        Ignore entries which don't correspond to one of the supplied features

    progress_callback : callable, optional
        Follows read_gtf's callback contract, emitting read and attributes stages.
    """
    df = parse_gtf(
        filepath_or_buffer=filepath_or_buffer,
        features=features,
        split_attributes=False,
        progress_callback=progress_callback,
    )
    return _expand_attributes(df, restrict_attribute_columns, progress_callback)


def _expand_attributes(df, restrict_attribute_columns, progress_callback=None):
    if isinstance(restrict_attribute_columns, str):
        restrict_attribute_columns = {restrict_attribute_columns}
    elif restrict_attribute_columns:
        restrict_attribute_columns = set(restrict_attribute_columns)
    attributes = df.pop("attribute")
    string_dtype = pd.Series([""]).dtype
    arrow_strings = isinstance(string_dtype, pd.StringDtype) and string_dtype.storage == "pyarrow"
    if arrow_strings:
        expanded = _expand_attributes_as_arrow(
            attributes, restrict_attribute_columns, progress_callback
        )
    else:
        expanded = expand_attribute_strings(
            attributes.to_numpy(dtype=object, na_value=None),
            usecols=restrict_attribute_columns,
            progress_callback=progress_callback,
        )
    # Release raw strings before assembling the final pandas columns.
    del attributes
    # Assigning a colliding attribute replaces its fixed column, matching the
    # previous reader, while preserving the fixed columns' original positions.
    for name in list(expanded):
        values = expanded.pop(name)
        if arrow_strings:
            values = pd.array(values, dtype=string_dtype)
        df[name] = values
    return df


def _apply_attribute_aliases(result_df, attribute_aliases):
    """
    Rename alias attribute columns onto canonical names in-place.

    For each (alias -> canonical) pair, in iteration order:
      * if only the alias is present, rename it to the canonical name.
      * if both are present, drop the alias and warn (canonical wins).
      * if neither is present, do nothing.

    When two aliases target the same canonical (e.g. both ``gene_type``
    and a hypothetical ``gene_kind`` map to ``gene_biotype``), the first
    rename in iteration order wins; subsequent aliases targeting an
    already-renamed canonical are treated as collisions, dropped, and
    warned about.
    """
    if not attribute_aliases:
        return result_df
    columns_present = set(result_df.columns)
    rename_map = {}
    drop_aliases = []
    for alias, canonical in attribute_aliases.items():
        if alias == canonical or alias not in columns_present:
            continue
        if canonical in columns_present:
            logger.warning(
                "Both alias column '%s' and canonical column '%s' are present; "
                "dropping alias and keeping canonical values.",
                alias,
                canonical,
            )
            drop_aliases.append(alias)
        else:
            rename_map[alias] = canonical
            # Reflect the rename in the running column set so a later
            # alias mapping to the same canonical sees the collision
            # instead of silently producing a duplicate-named column.
            columns_present.discard(alias)
            columns_present.add(canonical)
    if drop_aliases:
        result_df = result_df.drop(columns=drop_aliases)
    if rename_map:
        result_df = result_df.rename(columns=rename_map)
    return result_df


def _cast_version_columns(result_df, version_columns=INTEGER_VERSION_COLUMNS):
    """
    Cast known Ensembl *_version attribute columns from strings to
    pandas nullable Int64 in-place. Missing/empty values become pd.NA.
    """
    for column_name in version_columns:
        if column_name not in result_df.columns:
            continue
        result_df[column_name] = pd.to_numeric(
            result_df[column_name].replace("", None), errors="coerce"
        ).astype("Int64")
    return result_df


def _expand_parse_usecols(usecols, attribute_aliases, flag_incomplete_transcripts):
    """Expand parse-time usecols to retain alias and completeness columns."""
    if usecols is None:
        return None
    usecols_set = set(usecols)
    requested = (
        usecols_set | {"feature", "transcript_id"} if flag_incomplete_transcripts else usecols_set
    )
    expanded_usecols = requested.copy()
    if attribute_aliases:
        for alias, canonical in attribute_aliases.items():
            if canonical in requested:
                expanded_usecols.add(alias)
    return expanded_usecols if expanded_usecols != usecols_set else usecols


def _apply_column_conversions(result_df, column_converters, column_cast_types):
    """Apply user-supplied column converter functions and dtype casts."""
    converters = {} if column_converters is None else column_converters
    cast_types = {} if column_cast_types is None else column_cast_types
    if not converters and not cast_types:
        return result_df

    def wrap_to_always_accept_none(f):
        def wrapped_fn(x):
            if x is None or x == "":
                return None
            return f(x)

        return wrapped_fn

    column_names = set(converters).union(cast_types)
    for column_name in column_names:
        if column_name in converters:
            column_fn = wrap_to_always_accept_none(converters[column_name])
            result_df[column_name] = result_df[column_name].apply(column_fn)

        if column_name in cast_types:
            column_type = cast_types[column_name]
            result_df[column_name] = result_df[column_name].astype(column_type)
    return result_df


def _infer_biotype_from_source(result_df):
    """Infer missing gene/transcript biotype columns from Ensembl source values."""
    unique_source_values = set(result_df["source"])
    if "protein_coding" in unique_source_values:
        column_names = set(result_df.columns)
        # Disambiguate between the two biotypes by checking if
        # gene_biotype is already present in another column. If it is,
        # the 2nd column is the transcript_biotype (otherwise, it's the
        # gene_biotype)
        if "gene_biotype" not in column_names:
            logger.info("Using column 'source' to replace missing 'gene_biotype'")
            result_df["gene_biotype"] = result_df["source"]
        if "transcript_biotype" not in column_names:
            logger.info("Using column 'source' to replace missing 'transcript_biotype'")
            result_df["transcript_biotype"] = result_df["source"]
    return result_df


_COMPLETENESS_COLUMNS = (
    *(f"has_{feat.lower()}" for feat in DEFAULT_REQUIRED_CODING_FEATURES),
    "transcript_complete",
)


def _project_usecols(result_df, usecols, flag_incomplete_transcripts):
    """Select requested usecols (plus completeness columns if enabled)."""
    column_names = set(result_df.columns)
    requested = list(usecols)
    if flag_incomplete_transcripts:
        for col in _COMPLETENESS_COLUMNS:
            if col not in requested:
                requested.append(col)
    valid_columns = [c for c in requested if c in column_names]
    return result_df[valid_columns]


def _filtered_transcript_flags(
    table, keep, attribute_aliases, column_converters, column_cast_types
):
    # Compute flags in input row order, using only the columns that determine
    # transcript identity and feature type. Project by the original row mask
    # so converters or aliases cannot change which flags belong to a row.
    columns = _expand_parse_usecols(["feature", "transcript_id"], attribute_aliases, True)
    fixed = [name for name in table.column_names if name == "attribute" or name in columns]
    evidence = _expand_attributes(table.select(fixed).to_pandas(), columns)
    evidence = _apply_column_conversions(
        evidence,
        {k: v for k, v in (column_converters or {}).items() if k in evidence},
        {k: v for k, v in (column_cast_types or {}).items() if k in evidence},
    )
    evidence = _apply_attribute_aliases(evidence, attribute_aliases)
    annotated = attach_transcript_completeness(evidence)
    return annotated.loc[keep.to_numpy(), list(_COMPLETENESS_COLUMNS)].reset_index(drop=True)


def read_gtf(
    filepath_or_buffer,
    expand_attribute_column=True,
    infer_biotype_column=False,
    column_converters=None,
    column_cast_types=None,
    usecols=None,
    features=None,
    result_type="pandas",
    attribute_aliases=None,
    cast_version_columns=True,
    *,
    flag_incomplete_transcripts=False,
    progress_callback=None,
):
    """
    Parse a GTF into a Polars DataFrame, pandas DataFrame, or dictionary.

    Parameters
    ----------
    filepath_or_buffer : str or buffer object
        Path to GTF file (may be gzip compressed) or buffer object
        such as StringIO

    expand_attribute_column : bool
        Replace strings of semi-colon separated key-value values in the
        'attribute' column with one column per distinct key, with a list of
        values for each row (using empty strings for rows where the key didn't occur).

    infer_biotype_column : bool
        Due to the annoying ambiguity of the second GTF column across multiple
        Ensembl releases, figure out if an older GTF's source column is actually
        the gene_biotype or transcript_biotype.

    column_converters : dict, optional
        Dictionary mapping column names to conversion functions. Will replace
        empty strings with None and otherwise passes them to given conversion
        function.

    column_cast_types : dict, optional
        Dictionary mapping column names to dtypes. Will cast columns to given
        pandas-compatible types.

    usecols : iterable of str or None
        Restrict which columns are loaded to the give set. If None, then
        load all columns.

    features : set of str or None
        Drop rows which aren't one of the features in the supplied set

    result_type : One of 'pandas', 'dict', or 'polars' (requires the optional extra)
        Return a pandas DataFrame by default. Polars output requires
        ``pip install 'gtfparse[polars]'``; dictionary output is also supported.

    attribute_aliases : dict of str -> str, optional
        Maps alias attribute names onto canonical ones. After attributes
        are expanded into columns, each alias column is renamed to its
        canonical name when the canonical column is absent. If both are
        present the alias is dropped and a warning is logged. Pass
        `GENCODE_BIOTYPE_ALIASES` to normalize a GENCODE GTF's
        `gene_type`/`transcript_type` onto Ensembl's
        `gene_biotype`/`transcript_biotype`.

    cast_version_columns : bool
        When True (default), cast the well-known integer version
        attribute columns (`gene_version`, `transcript_version`,
        `protein_version`, `exon_version`) from strings to pandas
        nullable Int64 when present. Set to False to keep them as
        strings.

    flag_incomplete_transcripts : bool, optional
        When True, aggregate over rows sharing ``transcript_id`` and attach
        nullable boolean columns ``has_start_codon``, ``has_stop_codon``, and
        ``transcript_complete``. A transcript with ``CDS`` rows is complete
        when both ``start_codon`` and ``stop_codon`` rows are present;
        non-coding transcripts (without ``CDS``) are marked complete; rows
        without a ``transcript_id`` receive ``pd.NA``. Selecting output rows
        with ``features`` preserves the flags derived from the input GTF. Requires
        ``expand_attribute_column=True``. Defaults to False.

    progress_callback : callable, optional
        Called synchronously as ``callback(stage, completed, total)``. Counts
        are rows retained after feature filtering. Stages occur in order:
        ``read``, ``attributes`` (if expanded), and ``convert``. Read and convert
        emit ``(stage, 0, None)`` before work and ``(stage, rows, rows)`` after
        success; None means the total is unknown, so show an indeterminate
        indicator. Attribute expansion reports a known total at the start,
        every 10,000 rows, and at completion (one event for zero rows).
        Exceptions, including those raised by the callback, propagate without
        reporting completion of the failed stage. Default: no callback or UI.
    """
    if result_type not in ("polars", "pandas", "dict"):
        raise ValueError("result_type must be one of 'polars', 'pandas', or 'dict'")
    if result_type == "polars":
        require_polars()
    if flag_incomplete_transcripts and not expand_attribute_column:
        raise ValueError("flag_incomplete_transcripts=True requires expand_attribute_column=True")
    if isinstance(filepath_or_buffer, str) and not exists(filepath_or_buffer):
        raise ValueError("GTF file does not exist: %s" % filepath_or_buffer)

    # If usecols asks for a canonical column that's only present in the
    # GTF under an alias name, expand the parse-time column filter to
    # also pull the alias through — otherwise it gets dropped at parse
    # time before _apply_attribute_aliases can see it. The end-of-function
    # usecols filter still narrows the result down to the canonical name.
    if usecols is not None:
        usecols = [usecols] if isinstance(usecols, str) else list(usecols)
    parse_usecols = _expand_parse_usecols(usecols, attribute_aliases, flag_incomplete_transcripts)

    filtered_flags = None
    if flag_incomplete_transcripts and features is not None:
        if progress_callback is not None:
            progress_callback("read", 0, None)
        table = read_fixed_table(filepath_or_buffer)
        keep = feature_mask(table, features)
        selected = table.filter(keep).to_pandas()
        if progress_callback is not None:
            progress_callback("read", len(selected), len(selected))
        result_df = _expand_attributes(selected, parse_usecols, progress_callback)
        if 0 < len(selected) < len(table):
            filtered_flags = _filtered_transcript_flags(
                table, keep, attribute_aliases, column_converters, column_cast_types
            )
        del table
    elif expand_attribute_column:
        result_df = parse_gtf_and_expand_attributes(
            filepath_or_buffer,
            restrict_attribute_columns=parse_usecols,
            features=features,
            progress_callback=progress_callback,
        )
    else:
        # When the caller opts out of attribute expansion they want the raw
        # 'attribute' column verbatim — no need to also produce the
        # 'attribute_split' helper that parse_gtf adds by default.
        result_df = parse_gtf(
            filepath_or_buffer,
            features=features,
            split_attributes=False,
            progress_callback=progress_callback,
        )

    if progress_callback is not None:
        progress_callback("convert", 0, None)
    result_df = _apply_column_conversions(result_df, column_converters, column_cast_types)

    # Rename alias attribute columns onto their canonical names. Done before
    # infer_biotype_column so an aliased gene_biotype/transcript_biotype is
    # visible to the inference logic.
    result_df = _apply_attribute_aliases(result_df, attribute_aliases)

    # Cast Ensembl *_version columns from strings to nullable integers so
    # downstream consumers (e.g. pyensembl) don't have to int(...) themselves.
    if cast_version_columns:
        result_df = _cast_version_columns(result_df)

    # Hackishly infer whether the values in the 'source' column of this GTF
    # are actually representing a biotype by checking for the most common
    # gene_biotype and transcript_biotype value 'protein_coding'
    if infer_biotype_column:
        result_df = _infer_biotype_from_source(result_df)

    if filtered_flags is not None:
        result_df[filtered_flags.columns] = filtered_flags
    elif flag_incomplete_transcripts:
        result_df = attach_transcript_completeness(result_df)

    if usecols is not None:
        result_df = _project_usecols(result_df, usecols, flag_incomplete_transcripts)

    if result_type == "pandas":
        result = result_df
    elif result_type == "polars":
        result = require_polars().from_pandas(result_df)
    else:
        result = result_df.to_dict()
    if progress_callback is not None:
        progress_callback("convert", len(result_df), len(result_df))
    return result
