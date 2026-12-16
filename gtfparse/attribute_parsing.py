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

"""Parse and expand GTF semicolon-delimited attribute fields into columns."""

import logging
import re
from collections import OrderedDict

logger = logging.getLogger(__name__)

# Quoted values may contain semicolons. Keep this compatible with both Python's
# re module so the low-level split column agrees with
# attribute expansion. Unquoted values and single quotes are accepted as well.
ATTRIBUTE_PATTERN = r"""[^\s;]+[ \t]+(?:"[^"]*"|'[^']*'|[^;]+)"""
# Capture double-quoted values without their delimiters. Other values retain
# their original quoting for custom quote_char and pre-split input support.
_ATTRIBUTE_PAIRS = re.compile(r"""([^\s;]+)[ \t]+(?:"([^"]*)"|('[^']*'|[^;]+))""")


def _attribute_tokens(field):
    if isinstance(field, str):
        return _ATTRIBUTE_PAIRS.findall(field)
    if field is None:
        return ()
    # Already separated pairs retain their permissive split behavior.
    return (
        (parts[0], "", parts[1])
        for token in field
        if len(parts := token.strip().split(None, 1)) == 2
    )


def _unquote_other(other, quote_char):
    value = other.strip()
    if not value:
        return None
    if len(value) >= 2 and value[0] in ('"', quote_char) and value[-1] == value[0]:
        return value[1:-1]
    return value


def iter_attribute_pairs(field, quote_char="'"):
    """Yield ordered (name, value) pairs from one GTF attribute field.

    Accept a raw field, a sequence of pre-split entries, or None. Preserve
    repeated names, empty quoted values, and punctuation inside quotes.
    Double quotes and the optional additional quote character are stripped.
    """
    for name, double_quoted, other in _attribute_tokens(field):
        value = _unquote_other(other, quote_char) if other else double_quoted
        if value is not None:
            yield name, value


def expand_attribute_strings(
    attribute_strings, quote_char="'", missing_value="", usecols=None, *, progress_callback=None
):
    """
    The last column of GTF has a variable number of key value pairs
    of the format: "key1 value1; key2 value2;"
    Parse these into a dictionary mapping each key onto a list of values,
    using missing_value for any row where the key was missing.

    Parameters
    ----------
    attribute_strings : sequence of str or sequences of str
        Raw attribute fields or already separated key/value pairs per row.
        None represents a row with no attributes.

    quote_char : str
        Additional surrounding quote character to remove from values.
        Standard double quotes are always recognized.

    missing_value : any
        If an attribute is missing from a row, give it this value.

    usecols : list of str or None
        If not None, then only expand columns included in this set,
        otherwise use all columns.

    progress_callback : callable, optional
        Called as ``callback("attributes", completed_rows, total_rows)`` at
        the start, every 10,000 rows, and at completion. An empty input emits
        one ``("attributes", 0, 0)`` event. Callback exceptions propagate.

    Returns
    -------
    collections.OrderedDict
        Column-to-value-list mappings, in the order the columns appeared in
        the attribute strings.
    """
    n = len(attribute_strings)
    if usecols is not None:
        usecols = {usecols} if isinstance(usecols, str) else set(usecols)

    extra_columns = {}
    seen_in_row = set()

    if progress_callback is not None:
        progress_callback("attributes", 0, n)

    for i, kv_strings in enumerate(attribute_strings):
        seen_in_row.clear()
        for column_name, double_quoted, other in _attribute_tokens(kv_strings):
            if usecols is not None and column_name not in usecols:
                continue
            value = _unquote_other(other, quote_char) if other else double_quoted
            if value is None:
                continue

            if column_name in seen_in_row:
                extra_columns[column_name][i] = "%s,%s" % (
                    extra_columns[column_name][i],
                    value,
                )
            else:
                seen_in_row.add(column_name)
                column = extra_columns.get(column_name)
                if column is None:
                    column = [missing_value] * n
                    extra_columns[column_name] = column
                column[i] = value

        if progress_callback is not None:
            completed = i + 1
            if completed % 10_000 == 0 or completed == n:
                progress_callback("attributes", completed, n)

    logger.info("Extracted GTF attributes: %s", list(extra_columns))
    return OrderedDict(extra_columns)
