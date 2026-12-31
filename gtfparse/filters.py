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

"""Compiled raw-byte row filters for predicate pushdown in GTF reading."""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass

from .attribute_parsing import iter_attribute_pairs
from .columns import REQUIRED_COLUMNS

_FIXED_COLUMN_SET = frozenset(REQUIRED_COLUMNS)
_ENSEMBL_VERSION_KEYS = frozenset({"gene_id", "transcript_id"})
_MITOCHONDRIAL_VARIANTS = frozenset({"MT", "M", "chrM", "chrMT", "ChrM", "ChrMT"})
_PAR_Y_SUFFIX = "_PAR_Y"
_PAR_Y_SUFFIX_BYTES = b"_PAR_Y"
_TOKEN_BOUNDARY_BYTES = (32, 59)  # ASCII ' ' and ';'
_VALUE_END_BYTES = (32, 59, 13)  # ASCII ' ', ';', '\r'


def strip_ensembl_version(identifier: str) -> str:
    """Strip a trailing ``.<digits>`` version suffix from an Ensembl identifier.

    Preserves GENCODE's ``_PAR_Y`` locus suffix (for example
    ``"ENSG00000182378.14_PAR_Y"`` becomes ``"ENSG00000182378_PAR_Y"``) and
    leaves non-Ensembl identifiers (such as TAIR ``"AT1G01010.1"`` or
    StringTie ``"MSTRG.1"``) unchanged.
    """
    if not identifier.startswith("ENS") or "." not in identifier:
        return identifier
    par_y = identifier.endswith(_PAR_Y_SUFFIX)
    core = identifier[: -len(_PAR_Y_SUFFIX)] if par_y else identifier
    dot = core.find(".")
    if dot <= 3:
        return identifier
    version = core[dot + 1 :]
    if not version or not version.isascii() or not version.isdigit():
        return identifier
    bare = core[:dot]
    return f"{bare}{_PAR_Y_SUFFIX}" if par_y else bare


def strip_ensembl_version_bytes(identifier: bytes) -> bytes:
    """Byte-level equivalent of :func:`strip_ensembl_version`."""
    if not identifier.startswith(b"ENS") or b"." not in identifier:
        return identifier
    par_y = identifier[-1] == 89 and identifier.endswith(_PAR_Y_SUFFIX_BYTES)
    core = identifier[:-6] if par_y else identifier
    dot = core.find(b".")
    if dot <= 3:
        return identifier
    version = core[dot + 1 :]
    if not version or not version.isdigit():
        return identifier
    bare = core[:dot]
    return bare + _PAR_Y_SUFFIX_BYTES if par_y else bare


def expand_seqname_variants(seqname: str) -> frozenset[str]:
    """Return canonical chromosome/contig spellings matching ``seqname``.

    Normalizes ``chr`` / ``Chr`` prefixes (e.g. ``"17"`` <-> ``"chr17"``) and
    mitochondrial aliases (``"MT"``, ``"M"``, ``"chrM"``, ``"chrMT"``).
    """
    if seqname.lower() == "chr":
        return frozenset({seqname})
    bare = seqname[3:] if len(seqname) > 3 and seqname[:3].lower() == "chr" else seqname
    if bare.upper() in ("M", "MT"):
        return _MITOCHONDRIAL_VARIANTS | {seqname}
    return frozenset({seqname, bare, f"chr{bare}", f"Chr{bare}"})


def coerce_string_values(values: str | Iterable[str], name: str) -> frozenset[str]:
    """Normalize a single string or iterable of strings into a ``frozenset``."""
    if isinstance(values, str):
        return frozenset({values})
    if isinstance(values, (bytes, bytearray)):
        raise TypeError(f"{name} must be a str or iterable of str, not {type(values).__name__}")
    result: set[str] = set()
    for item in values:
        if not isinstance(item, str):
            raise TypeError(f"{name} values must be str, got {type(item).__name__}")
        result.add(item)
    return frozenset(result)


@dataclass(frozen=True, slots=True)
class AttributeFilter:
    """Compiled byte-level predicate for a single GTF attribute key."""

    key: str
    key_bytes: bytes
    needle: bytes
    needle_len: int
    values: frozenset[bytes]
    str_values: frozenset[str]
    strip_versions: bool
    has_comma_target: bool

    @classmethod
    def create(
        cls,
        key: str,
        raw_values: frozenset[str],
        *,
        strip_versions: bool = False,
    ) -> "AttributeFilter":
        if strip_versions:
            str_values = frozenset(strip_ensembl_version(v) for v in raw_values)
        else:
            str_values = raw_values
        key_bytes = key.encode("utf-8")
        needle = key_bytes + b' "'
        return cls(
            key=key,
            key_bytes=key_bytes,
            needle=needle,
            needle_len=len(needle),
            values=frozenset(v.encode("utf-8") for v in str_values),
            str_values=str_values,
            strip_versions=strip_versions,
            has_comma_target=any("," in v for v in str_values),
        )


def match_attribute_fallback(attrs: bytes, flt: AttributeFilter) -> bool:
    """Evaluate an attribute filter via full GTF attribute tokenization."""
    text = attrs.decode("utf-8", errors="surrogateescape")
    key = flt.key
    str_values = flt.str_values
    strip_versions = flt.strip_versions
    collected: list[str] | None = [] if flt.has_comma_target else None
    for attr_name, attr_value in iter_attribute_pairs(text):
        if attr_name != key:
            continue
        candidate = strip_ensembl_version(attr_value) if strip_versions else attr_value
        if candidate in str_values:
            return True
        if collected is not None:
            collected.append(attr_value)
    if collected and len(collected) > 1:
        return ",".join(collected) in str_values
    return False


def match_attribute_filter(attrs: bytes, flt: AttributeFilter) -> bool:
    """Test whether raw GTF column-9 ``attrs`` matches ``flt`` in O(1) on standard lines."""
    values = flt.values
    if not values:
        return False
    if flt.has_comma_target or b'"' in flt.key_bytes or b"'" in flt.key_bytes:
        return match_attribute_fallback(attrs, flt)

    needle = flt.needle
    key_bytes = flt.key_bytes
    pos = attrs.find(needle)
    if pos == -1:
        if key_bytes not in attrs:
            return False
        return match_attribute_fallback(attrs, flt)

    needle_len = flt.needle_len
    strip_versions = flt.strip_versions
    attrs_len = len(attrs)
    matched_standard = 0

    while pos != -1:
        if pos == 0 or attrs[pos - 1] in _TOKEN_BOUNDARY_BYTES:
            val_start = pos + needle_len
            val_end = attrs.find(b'"', val_start)
            if val_end == -1:
                return match_attribute_fallback(attrs, flt)
            val = attrs[val_start:val_end]
            if val in values or (
                strip_versions
                and val.startswith(b"ENS")
                and b"." in val
                and strip_ensembl_version_bytes(val) in values
            ):
                # Validate quoting boundaries only on candidate matches so
                # non-matching lines never pay for extra scans.
                if (
                    b"'" in attrs
                    or (val_end + 1 < attrs_len and attrs[val_end + 1] not in _VALUE_END_BYTES)
                    or (attrs.count(b'"', 0, pos) & 1)
                ):
                    return match_attribute_fallback(attrs, flt)
                return True
            if matched_standard == 0 and attrs.find(key_bytes, val_end + 1) == -1:
                if (pos == 0 or attrs.find(key_bytes, 0, pos) == -1) and key_bytes not in val:
                    return False
                return match_attribute_fallback(attrs, flt)
            matched_standard += 1
            search_from = val_end + 1
        else:
            search_from = pos + 1
        pos = attrs.find(needle, search_from)

    if matched_standard and attrs.count(key_bytes) == matched_standard:
        return False
    return match_attribute_fallback(attrs, flt)


@dataclass(frozen=True, slots=True)
class GtfRowFilter:
    """Compiled predicate pushed down into raw-byte GTF line reading."""

    seqnames: frozenset[bytes] | None = None
    features: frozenset[bytes] | None = None
    attribute_filters: tuple[AttributeFilter, ...] = ()

    def matches_line(self, line: bytes) -> bool:
        """Return True if a validated 9-column GTF line passes every predicate."""
        t1 = -1
        if self.seqnames is not None:
            t1 = line.find(b"\t")
            if line[:t1] not in self.seqnames:
                return False
        if self.features is not None:
            if t1 < 0:
                t1 = line.find(b"\t")
            t2 = line.find(b"\t", t1 + 1)
            t3 = line.find(b"\t", t2 + 1)
            if line[t2 + 1 : t3] not in self.features:
                return False
        if self.attribute_filters:
            attrs = line[line.rfind(b"\t") + 1 :]
            if attrs.endswith(b"\r"):
                attrs = attrs[:-1]
            for flt in self.attribute_filters:
                if not match_attribute_filter(attrs, flt):
                    return False
        return True

    def without_features(self) -> "GtfRowFilter | None":
        """Return a copy omitting the ``features`` predicate, or None if empty."""
        if self.seqnames is None and not self.attribute_filters:
            return None
        return GtfRowFilter(seqnames=self.seqnames, attribute_filters=self.attribute_filters)

    def with_features(self, features: Iterable[str]) -> "GtfRowFilter":
        """Return a copy replacing the ``features`` predicate."""
        feature_values = coerce_string_values(features, "features")
        return GtfRowFilter(
            seqnames=self.seqnames,
            features=frozenset(f.encode("utf-8") for f in feature_values),
            attribute_filters=self.attribute_filters,
        )


def build_row_filter(
    *,
    features: str | Iterable[str] | None = None,
    seqnames: str | Iterable[str] | None = None,
    gene_names: str | Iterable[str] | None = None,
    gene_ids: str | Iterable[str] | None = None,
    transcript_ids: str | Iterable[str] | None = None,
    attribute_filters: Mapping[str, str | Iterable[str]] | None = None,
    normalize_seqnames: bool = False,
    strip_ensembl_versions: bool = True,
) -> GtfRowFilter | None:
    """Validate and compile fixed-column and attribute pushdown filters.

    Returns ``None`` when no filter predicate is active.
    """
    seqname_bytes: frozenset[bytes] | None = None
    if seqnames is not None:
        raw_seqnames = coerce_string_values(seqnames, "seqnames")
        if normalize_seqnames:
            expanded_seqnames: set[str] = set()
            for name in raw_seqnames:
                expanded_seqnames.update(expand_seqname_variants(name))
            seqname_bytes = frozenset(s.encode("utf-8") for s in expanded_seqnames)
        else:
            seqname_bytes = frozenset(s.encode("utf-8") for s in raw_seqnames)

    feature_bytes: frozenset[bytes] | None = None
    if features is not None:
        raw_features = coerce_string_values(features, "features")
        feature_bytes = frozenset(f.encode("utf-8") for f in raw_features)

    merged_attrs: dict[str, tuple[frozenset[str], bool]] = {}

    def _merge_attr(key: str, raw_values: frozenset[str], strip_versions: bool) -> None:
        normalized = (
            frozenset(strip_ensembl_version(v) for v in raw_values)
            if strip_versions
            else raw_values
        )
        if key in merged_attrs:
            existing_vals, existing_strip = merged_attrs[key]
            merged_attrs[key] = (existing_vals & normalized, existing_strip or strip_versions)
        else:
            merged_attrs[key] = (normalized, strip_versions)

    if attribute_filters is not None:
        if not isinstance(attribute_filters, Mapping):
            raise TypeError(
                f"attribute_filters must be a mapping, got {type(attribute_filters).__name__}"
            )
        for key, values in attribute_filters.items():
            if not isinstance(key, str):
                raise TypeError(f"attribute_filters keys must be str, got {type(key).__name__}")
            if not key or any(ch.isspace() or ch == ";" for ch in key):
                raise ValueError(f"Invalid GTF attribute filter key: {key!r}")
            if key in _FIXED_COLUMN_SET:
                raise ValueError(
                    f"attribute_filters key {key!r} is a fixed GTF column; "
                    "use seqnames= or features= for fixed-column filtering"
                )
            parsed_values = coerce_string_values(values, f"attribute_filters[{key!r}]")
            strip = strip_ensembl_versions and key in _ENSEMBL_VERSION_KEYS
            _merge_attr(key, parsed_values, strip)

    for key, param_name, raw_param in (
        ("gene_name", "gene_names", gene_names),
        ("gene_id", "gene_ids", gene_ids),
        ("transcript_id", "transcript_ids", transcript_ids),
    ):
        if raw_param is not None:
            parsed_values = coerce_string_values(raw_param, param_name)
            strip = strip_ensembl_versions and key in _ENSEMBL_VERSION_KEYS
            _merge_attr(key, parsed_values, strip)

    compiled_attrs = tuple(
        AttributeFilter.create(key, values, strip_versions=strip)
        for key, (values, strip) in merged_attrs.items()
    )

    if seqname_bytes is None and feature_bytes is None and not compiled_attrs:
        return None

    return GtfRowFilter(
        seqnames=seqname_bytes,
        features=feature_bytes,
        attribute_filters=compiled_attrs,
    )


def filter_dataframe_rows(df, row_filter: GtfRowFilter):
    """Apply ``row_filter`` to a fixed-column pandas DataFrame (used after quote cleanup)."""
    import pandas as pd

    mask = pd.Series(True, index=df.index, dtype=bool)
    if row_filter.seqnames is not None:
        allowed_seqnames = {s.decode("utf-8") for s in row_filter.seqnames}
        mask &= df["seqname"].isin(allowed_seqnames)
    if row_filter.features is not None:
        allowed_features = {f.decode("utf-8") for f in row_filter.features}
        mask &= df["feature"].isin(allowed_features)
    if row_filter.attribute_filters and len(df):
        raw_attrs = df["attribute"]
        attr_mask = []
        for idx, value in zip(df.index, raw_attrs):
            if not mask.loc[idx] or value is None or pd.isna(value):
                attr_mask.append(False)
                continue
            attr_bytes = str(value).encode("utf-8")
            attr_mask.append(
                all(match_attribute_filter(attr_bytes, flt) for flt in row_filter.attribute_filters)
            )
        mask &= pd.Series(attr_mask, index=df.index, dtype=bool)
    return df.loc[mask].reset_index(drop=True)
