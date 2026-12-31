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

from ._polars import require_polars
from .attribute_parsing import ATTRIBUTE_PATTERN, expand_attribute_strings
from .columns import REQUIRED_COLUMNS as REQUIRED_COLUMNS
from .completeness import (
    DEFAULT_REQUIRED_CODING_FEATURES,
    attach_transcript_completeness,
    transcript_completeness,
)
from .filters import GtfRowFilter, build_row_filter, filter_dataframe_rows
from .parsing_error import ParsingError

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
    seqnames=None,
    gene_names=None,
    gene_ids=None,
    transcript_ids=None,
    attribute_filters=None,
    normalize_seqnames=False,
    strip_ensembl_versions=True,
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

    features : str or iterable of str or None
        Keep only rows whose ``feature`` is in this set.

    fix_quotes_columns : list of str or None
        Legacy semicolon cleanup for these columns; disabled by default.

    seqnames : str or iterable of str or None, optional
        Keep only rows whose ``seqname`` (chromosome/contig) matches.

    gene_names : str or iterable of str or None, optional
        Keep only rows whose ``gene_name`` attribute matches.

    gene_ids : str or iterable of str or None, optional
        Keep only rows whose ``gene_id`` attribute matches. Ensembl version
        suffixes (``.N``) are normalized when ``strip_ensembl_versions=True``.

    transcript_ids : str or iterable of str or None, optional
        Keep only rows whose ``transcript_id`` attribute matches. Ensembl
        version suffixes (``.N``) are normalized when
        ``strip_ensembl_versions=True``.

    attribute_filters : mapping of str -> (str or iterable of str), optional
        General raw-attribute pushdown filter mapping attribute keys to
        allowed values. Matches rows where any occurrence of each key matches.

    normalize_seqnames : bool, optional
        When True, normalize ``chr`` prefixes and mitochondrial aliases
        (``MT``/``M``/``chrM``/``chrMT``) for ``seqnames``. Defaults to False.

    strip_ensembl_versions : bool, optional
        When True (default), ignore Ensembl ``.<digits>`` version suffixes
        (while preserving ``_PAR_Y``) when matching ``gene_id`` and
        ``transcript_id`` filters.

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
    from ._read_csv import read_fixed_columns

    row_filter = build_row_filter(
        features=features,
        seqnames=seqnames,
        gene_names=gene_names,
        gene_ids=gene_ids,
        transcript_ids=transcript_ids,
        attribute_filters=attribute_filters,
        normalize_seqnames=normalize_seqnames,
        strip_ensembl_versions=strip_ensembl_versions,
    )
    if progress_callback is not None:
        progress_callback("read", 0, None)

    fix_cols = set(fix_quotes_columns) if fix_quotes_columns else set()
    pushdown_filter: GtfRowFilter | None = row_filter
    deferred_filter: GtfRowFilter | None = None
    if row_filter is not None and fix_cols:
        # Opt-in quote cleanup can mutate targeted fixed columns or raw
        # attributes, so defer any predicate touching a cleaned column.
        push_seqnames = None if "seqname" in fix_cols else row_filter.seqnames
        push_features = None if "feature" in fix_cols else row_filter.features
        push_attrs = () if "attribute" in fix_cols else row_filter.attribute_filters
        defer_seqnames = row_filter.seqnames if "seqname" in fix_cols else None
        defer_features = row_filter.features if "feature" in fix_cols else None
        defer_attrs = row_filter.attribute_filters if "attribute" in fix_cols else ()
        pushdown_filter = (
            GtfRowFilter(
                seqnames=push_seqnames,
                features=push_features,
                attribute_filters=push_attrs,
            )
            if (push_seqnames is not None or push_features is not None or push_attrs)
            else None
        )
        deferred_filter = (
            GtfRowFilter(
                seqnames=defer_seqnames,
                features=defer_features,
                attribute_filters=defer_attrs,
            )
            if (defer_seqnames is not None or defer_features is not None or defer_attrs)
            else None
        )

    df = read_fixed_columns(filepath_or_buffer, row_filter=pushdown_filter)
    for name in fix_quotes_columns or ():
        df[name] = (
            df[name]
            .str.replace(';"', '"', n=1, regex=False)
            .str.replace(";-", "-", n=1, regex=False)
        )
    if deferred_filter is not None:
        df = filter_dataframe_rows(df, deferred_filter)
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
    import pyarrow as pa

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


def _expand_df_attributes(df, restrict_attribute_columns, progress_callback):
    """Pop the raw ``attribute`` column from ``df`` and attach expanded columns."""
    import pandas as pd

    if isinstance(restrict_attribute_columns, str):
        restrict_attribute_columns = {restrict_attribute_columns}
    elif restrict_attribute_columns is not None:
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
    collisions = sorted(set(expanded).intersection(REQUIRED_COLUMNS))
    if collisions:
        raise ParsingError(
            f"Attributes conflict with fixed GTF columns {', '.join(collisions)}. "
            "Use read_gtf(..., expand_attribute_column=False) to preserve the raw attributes."
        )
    for name in list(expanded):
        values = expanded.pop(name)
        if arrow_strings:
            values = pd.array(values, dtype=string_dtype)
        df[name] = values
    return df


def parse_gtf_and_expand_attributes(
    filepath_or_buffer,
    restrict_attribute_columns=None,
    features=None,
    *,
    seqnames=None,
    gene_names=None,
    gene_ids=None,
    transcript_ids=None,
    attribute_filters=None,
    normalize_seqnames=False,
    strip_ensembl_versions=True,
    progress_callback=None,
):
    """
    Parse a GTF into a pandas DataFrame and then expand
    the 'attribute' column into multiple columns. This expansion happens
    by replacing strings of semi-colon separated key-value values in the
    'attribute' column with one column per distinct key, with a list of
    values for each row (using empty strings for rows where the key didn't occur).

    An attribute that would replace a fixed GTF column raises ParsingError.

    Parameters
    ----------
    filepath_or_buffer : str or buffer object

    restrict_attribute_columns : list/set of str or None
        If given, then only use these attribute columns.

    features : str or iterable of str or None
        Ignore entries which don't correspond to one of the supplied features.

    seqnames, gene_names, gene_ids, transcript_ids, attribute_filters
        Optional predicate-pushdown filters applied while streaming raw GTF lines.

    normalize_seqnames : bool, optional
        Normalize ``chr`` prefixes and mitochondrial aliases for ``seqnames``.

    strip_ensembl_versions : bool, optional
        Ignore Ensembl ``.<digits>`` version suffixes for ``gene_id`` and
        ``transcript_id`` filters. Defaults to True.

    progress_callback : callable, optional
        Follows read_gtf's callback contract, emitting read and attributes stages.
    """
    df = parse_gtf(
        filepath_or_buffer=filepath_or_buffer,
        features=features,
        split_attributes=False,
        seqnames=seqnames,
        gene_names=gene_names,
        gene_ids=gene_ids,
        transcript_ids=transcript_ids,
        attribute_filters=attribute_filters,
        normalize_seqnames=normalize_seqnames,
        strip_ensembl_versions=strip_ensembl_versions,
        progress_callback=progress_callback,
    )
    return _expand_df_attributes(df, restrict_attribute_columns, progress_callback)


def _apply_attribute_aliases(result_df, attribute_aliases):
    """
    Return the normalized frame and the renames actually applied.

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
        return result_df, {}, set()
    occupied = set(result_df.columns)
    rename_map = {}
    drop_aliases = []
    for alias, canonical in attribute_aliases.items():
        # Only input columns can be renamed or dropped. A target created
        # by another rule is reserved, but is never itself an alias source.
        if alias not in result_df.columns:
            continue
        if alias in REQUIRED_COLUMNS or canonical in REQUIRED_COLUMNS:
            raise ValueError(
                f"Attribute alias {alias!r} -> {canonical!r} involves a fixed GTF column"
            )
        if alias == canonical:
            continue
        if canonical in occupied:
            logger.warning(
                "Both alias column '%s' and canonical column '%s' are present; "
                "dropping alias and keeping canonical values.",
                alias,
                canonical,
            )
            drop_aliases.append(alias)
        else:
            rename_map[alias] = canonical
            occupied.add(canonical)
    if drop_aliases:
        result_df = result_df.drop(columns=drop_aliases)
    if rename_map:
        result_df = result_df.rename(columns=rename_map)
    return result_df, rename_map, set(drop_aliases)


def _resolve_conversion_targets(mapping, columns, renames, dropped_aliases):
    """Map column converter/cast keys onto post-alias column names.

    Accepts both canonical post-alias names (e.g. ``gene_biotype``) and
    pre-alias names that were renamed (e.g. ``rev`` -> ``gene_version``).
    Aliases dropped due to a pre-existing canonical column are skipped so
    they do not override the surviving canonical column.
    """
    if not mapping:
        return {}
    resolved = {}
    for col, value in mapping.items():
        if col in columns:
            resolved[col] = value
        elif col in renames and renames[col] in columns:
            if renames[col] not in mapping:
                resolved[renames[col]] = value
        elif col in dropped_aliases:
            continue
        else:
            resolved[col] = value
    return resolved


def _cast_version_columns(result_df, version_columns=INTEGER_VERSION_COLUMNS):
    """
    Cast known Ensembl *_version attribute columns from strings to
    pandas nullable Int64 in-place. Missing/empty values become pd.NA.
    """
    import pandas as pd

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
    expanded_usecols = {usecols} if isinstance(usecols, str) else set(usecols)
    if flag_incomplete_transcripts:
        expanded_usecols.update({"feature", "transcript_id"})
    if attribute_aliases:
        for alias, canonical in attribute_aliases.items():
            if canonical in expanded_usecols:
                expanded_usecols.add(alias)
    return expanded_usecols


def _apply_column_conversions(result_df, column_converters, column_cast_types):
    """Apply user-supplied column converter functions and dtype casts."""
    import pandas as pd

    converters = {} if column_converters is None else column_converters
    cast_types = {} if column_cast_types is None else column_cast_types
    if not converters and not cast_types:
        return result_df

    def wrap_to_always_accept_none(f):
        def wrapped_fn(x):
            if x is None or x is pd.NA:
                return None
            if isinstance(x, str):
                return None if x == "" else f(x)
            if bool(pd.isna(x)):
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


def _project_usecols(result_df, usecols, flag_incomplete_transcripts):
    """Select requested usecols (plus completeness columns if enabled)."""
    column_names = set(result_df.columns)
    requested = list(usecols)
    if flag_incomplete_transcripts:
        for col in (
            *(f"has_{feat.lower()}" for feat in DEFAULT_REQUIRED_CODING_FEATURES),
            "transcript_complete",
        ):
            if col not in requested:
                requested.append(col)
    valid_columns = [c for c in requested if c in column_names]
    return result_df[valid_columns]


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
    seqnames=None,
    gene_names=None,
    gene_ids=None,
    transcript_ids=None,
    attribute_filters=None,
    normalize_seqnames=False,
    strip_ensembl_versions=True,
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
        A collision with a fixed field or the raw column name ``attribute`` raises
        ParsingError. Set this option
        to False to keep both the fixed fields and the raw attribute text.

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

    usecols : list of str or None
        Restrict which columns are loaded to the give set. If None, then
        load all columns.

    features : str or iterable of str or None
        Select rows by their original feature names before column conversions.
        Pushed down into raw-byte GTF reading to skip PyArrow CSV parsing and
        attribute expansion on discarded rows.

    result_type : One of 'pandas', 'dict', or 'polars' (requires the optional extra)
        Return a pandas DataFrame by default. Polars output requires
        ``pip install 'gtfparse[polars]'``; dictionary output is also supported.

    attribute_aliases : dict of str -> str, optional
        Maps alias attribute names onto canonical ones. After attributes
        are expanded into columns, each alias column is renamed to its
        canonical name when the canonical column is absent. If both are
        present the alias is dropped and a warning is logged. Rules
        apply once to original columns, so a chain a → b → c maps an
        input containing only a to b. Pass
        `GENCODE_BIOTYPE_ALIASES` to normalize a GENCODE GTF's
        `gene_type`/`transcript_type` onto Ensembl's
        `gene_biotype`/`transcript_biotype`.

    cast_version_columns : bool
        When True (default), cast the well-known integer version
        attribute columns (`gene_version`, `transcript_version`,
        `protein_version`, `exon_version`) from strings to pandas
        nullable Int64 when present. Explicit `column_converters` and
        `column_cast_types` take precedence for their columns. Set to
        False to skip all automatic version casts.

    seqnames : str or iterable of str or None, optional
        Select rows by their original ``seqname`` (chromosome or contig)
        before column conversions, pushed down into raw-byte GTF reading.

    gene_names : str or iterable of str or None, optional
        Select rows whose raw ``gene_name`` attribute matches, pushed down
        into raw-byte GTF reading.

    gene_ids : str or iterable of str or None, optional
        Select rows whose raw ``gene_id`` attribute matches, pushed down into
        raw-byte GTF reading. Ensembl ``.<digits>`` version suffixes are
        normalized when ``strip_ensembl_versions=True``.

    transcript_ids : str or iterable of str or None, optional
        Select rows whose raw ``transcript_id`` attribute matches, pushed down
        into raw-byte GTF reading. Ensembl ``.<digits>`` version suffixes are
        normalized when ``strip_ensembl_versions=True``.

    attribute_filters : mapping of str -> (str or iterable of str), optional
        General raw-attribute pushdown filter mapping attribute keys to
        allowed values before aliasing and column conversions. Multiple
        predicates combine with logical AND; repeated attributes on a row
        match if any occurrence is in the requested set.

    normalize_seqnames : bool, optional
        When True, match ``seqnames`` across ``chr``/``Chr`` prefix and
        mitochondrial (``MT``/``M``/``chrM``/``chrMT``) spelling variants.
        Defaults to False.

    strip_ensembl_versions : bool, optional
        When True (default), normalize Ensembl ``.<digits>`` version suffixes
        (preserving ``_PAR_Y``) for ``gene_id`` and ``transcript_id`` filters.

    flag_incomplete_transcripts : bool, optional
        When True, aggregate over rows sharing ``transcript_id`` and attach
        nullable boolean columns ``has_start_codon``, ``has_stop_codon``, and
        ``transcript_complete``. A transcript with ``CDS`` rows is complete
        when both ``start_codon`` and ``stop_codon`` rows are present;
        non-coding transcripts (without ``CDS``) are marked complete; rows
        without a ``transcript_id`` receive ``pd.NA``. Flags use converted feature
        names and transcript identifiers across the retained rows, including
        rows excluded by ``features``. Requires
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

    if usecols is not None:
        usecols = [usecols] if isinstance(usecols, str) else list(usecols)
    if features is not None:
        features = {features} if isinstance(features, str) else set(features)

    # Validate and materialize all row-filter predicates (including one-shot
    # iterators) before emitting progress events or touching the input stream.
    row_filter = build_row_filter(
        features=features,
        seqnames=seqnames,
        gene_names=gene_names,
        gene_ids=gene_ids,
        transcript_ids=transcript_ids,
        attribute_filters=attribute_filters,
        normalize_seqnames=normalize_seqnames,
        strip_ensembl_versions=strip_ensembl_versions,
    )

    # If usecols asks for a canonical column that's only present in the
    # GTF under an alias name, expand the parse-time column filter to
    # also pull the alias through — otherwise it gets dropped at parse
    # time before _apply_attribute_aliases can see it. The end-of-function
    # usecols filter still narrows the result down to the canonical name.
    parse_usecols = _expand_parse_usecols(usecols, attribute_aliases, flag_incomplete_transcripts)

    extra_completeness_df = None
    if flag_incomplete_transcripts and features is not None:
        from ._read_csv import filter_table_features, read_fixed_columns_table, table_to_pandas

        tx_cols = {"transcript_id"}
        for alias, canonical in (attribute_aliases or {}).items():
            if canonical == "transcript_id" and alias not in REQUIRED_COLUMNS:
                tx_cols.add(alias)
        # Any omitted feature could convert to CDS or a codon. Likewise, a
        # canonical ID anywhere in the input takes precedence over an alias.
        inspect_all_omitted = (
            "feature" in (column_converters or {})
            or "feature" in (column_cast_types or {})
            or len(tx_cols) > 1
        )
        missing_features = {"CDS", *DEFAULT_REQUIRED_CODING_FEATURES} - features
        completeness_filter = row_filter.without_features() if row_filter is not None else None
        if not inspect_all_omitted:
            needed_features = features | {"CDS", *DEFAULT_REQUIRED_CODING_FEATURES}
            completeness_filter = (
                completeness_filter.with_features(needed_features)
                if completeness_filter is not None
                else build_row_filter(features=needed_features)
            )
        if progress_callback is not None:
            progress_callback("read", 0, None)
        table = read_fixed_columns_table(filepath_or_buffer, row_filter=completeness_filter)
        kept_table = filter_table_features(table, features)
        extra_table = None
        if inspect_all_omitted or missing_features:
            extra_table = filter_table_features(
                table.select(["feature", "attribute"]),
                features if inspect_all_omitted else missing_features,
                exclude=inspect_all_omitted,
            )
        del table
        result_df = table_to_pandas(kept_table)
        del kept_table
        if progress_callback is not None:
            progress_callback("read", len(result_df), len(result_df))
        result_df = _expand_df_attributes(result_df, parse_usecols, progress_callback)
        if (
            extra_table is not None
            and len(extra_table)
            and not tx_cols.isdisjoint(result_df.columns)
        ):
            extra_completeness_df = _expand_df_attributes(
                table_to_pandas(extra_table), tx_cols, progress_callback=None
            )
            # Resolve aliases once using all observed ID columns. Missing
            # attribute values have the same empty string as in a full read.
            for name in tx_cols.intersection(extra_completeness_df.columns):
                if name not in result_df:
                    result_df[name] = ""
        del extra_table
    elif expand_attribute_column:
        from ._read_csv import read_fixed_columns

        if progress_callback is not None:
            progress_callback("read", 0, None)
        result_df = read_fixed_columns(filepath_or_buffer, row_filter=row_filter)
        if progress_callback is not None:
            progress_callback("read", len(result_df), len(result_df))
        result_df = _expand_df_attributes(result_df, parse_usecols, progress_callback)
    else:
        from ._read_csv import read_fixed_columns

        # When the caller opts out of attribute expansion they want the raw
        # 'attribute' column verbatim — no need to also produce the
        # 'attribute_split' helper that parse_gtf adds by default.
        if progress_callback is not None:
            progress_callback("read", 0, None)
        result_df = read_fixed_columns(filepath_or_buffer, row_filter=row_filter)
        if progress_callback is not None:
            progress_callback("read", len(result_df), len(result_df))

    if progress_callback is not None:
        progress_callback("convert", 0, None)

    # Rename alias attribute columns onto their canonical names before
    # column_converters/column_cast_types and infer_biotype_column so callers
    # can target canonical aliased names (e.g. gene_biotype) as well as
    # pre-alias attribute names.
    result_df, renames, dropped_aliases = _apply_attribute_aliases(result_df, attribute_aliases)

    resolved_converters = _resolve_conversion_targets(
        column_converters, result_df.columns, renames, dropped_aliases
    )
    resolved_cast_types = _resolve_conversion_targets(
        column_cast_types, result_df.columns, renames, dropped_aliases
    )
    result_df = _apply_column_conversions(result_df, resolved_converters, resolved_cast_types)

    # Cast Ensembl *_version columns from strings to nullable integers so
    # downstream consumers (e.g. pyensembl) don't have to int(...) themselves.
    if cast_version_columns:
        converted = set(resolved_converters).union(resolved_cast_types)
        automatic = [name for name in INTEGER_VERSION_COLUMNS if name not in converted]
        result_df = _cast_version_columns(result_df, automatic)

    # Hackishly infer whether the values in the 'source' column of this GTF
    # are actually representing a biotype by checking for the most common
    # gene_biotype and transcript_biotype value 'protein_coding'
    if infer_biotype_column:
        result_df = _infer_biotype_from_source(result_df)

    if flag_incomplete_transcripts:
        if extra_completeness_df is not None:
            extra_completeness_df = extra_completeness_df.rename(columns=renames)
        if (
            extra_completeness_df is not None
            and "transcript_id" in extra_completeness_df
            and "transcript_id" in result_df
        ):
            import pandas as pd

            columns = ["feature", "transcript_id"]
            extra = _apply_column_conversions(
                extra_completeness_df[columns].copy(),
                {k: v for k, v in resolved_converters.items() if k in columns},
                {k: v for k, v in resolved_cast_types.items() if k in columns},
            )
            summary = transcript_completeness(
                pd.concat([result_df[columns], extra], ignore_index=True)
            )
            result_df = attach_transcript_completeness(result_df, completeness=summary)
        else:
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
