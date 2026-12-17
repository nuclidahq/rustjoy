"""The version of rustjoy and the NJOY2016 that it ports."""

import re

import rustjoy


def test_the_ported_njoy2016_is_named() -> None:
    assert re.fullmatch(r"20\d\d\.\d+", rustjoy.NJOY_VERSION)
    assert re.fullmatch(r"[0-9a-f]{7,40}", rustjoy.NJOY_COMMIT)
    assert rustjoy.__version__
