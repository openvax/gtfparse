from io import StringIO

from gtfparse import read_gtf

ALIASES = {"a": "b", "b": "c"}


def read(attributes, **kwargs):
    row = "1\ts\tgene\t1\t2\t.\t+\t.\t%s\n" % attributes
    df = read_gtf(StringIO(row), attribute_aliases=ALIASES, **kwargs)
    return {name: list(df[name]) for name in df.columns}


def test_alias_chain_keeps_existing_final_column():
    result = read('a "first"; c "last";')
    assert result["c"] == ["last"]
    assert "a" not in result
    assert "b" not in result


def test_alias_chain_renames_first_alias_to_final_name():
    result = read('a "first";')
    assert result["c"] == ["first"]
    assert "a" not in result
    assert "b" not in result


def test_alias_chain_with_usecols():
    assert read('a "first";', usecols=["c"]) == {"c": ["first"]}
