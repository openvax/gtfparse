# API reference

Signatures, parameters and return values of the public functions. Most code
needs only [`read_gtf()`](#gtfparse.read_gtf); the table maps other tasks to
their functions.

| Task | Interface |
| --- | --- |
| Read a file with expanded attributes and output conversion | `read_gtf()` |
| Write annotation rows | `write_gtf()` |
| Read fixed fields without attribute expansion | `parse_gtf()` |
| Parse and expand attribute strings | `parse_gtf_and_expand_attributes()` |
| Deprecated compatibility wrapper (removal planned for 4.0): `parse_gtf()` plus a `convert` progress stage | `parse_gtf_pandas()` |
| Iterate over one field’s ordered attribute pairs, including repeated keys | `iter_attribute_pairs()` |
| Expand a collection of attribute strings | `expand_attribute_strings()` |
| Synthesize missing parent rows explicitly | `create_missing_features()` |
| Summarize required-feature completeness per transcript | `transcript_completeness()` |
| Attach per-transcript completeness columns to a GTF frame | `attach_transcript_completeness()` |

::: gtfparse.read_gtf

::: gtfparse.write_gtf

::: gtfparse.parse_gtf

::: gtfparse.parse_gtf_and_expand_attributes

::: gtfparse.parse_gtf_pandas

::: gtfparse.iter_attribute_pairs

::: gtfparse.expand_attribute_strings

::: gtfparse.create_missing_features

::: gtfparse.transcript_completeness

::: gtfparse.attach_transcript_completeness

::: gtfparse.ParsingError
