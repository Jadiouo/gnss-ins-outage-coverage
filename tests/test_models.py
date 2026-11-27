import pytest

from coast.models import canon_model, family, is_known, mapping_rows, norm_key


@pytest.mark.parametrize("raw,exp", [
    ("Pixel 4", "pixel4"), ("GooglePixel4", "pixel4"), ("pixel4", "pixel4"),
    ("Pixel 4 XL", "pixel4xl"), ("GooglePixel4XL", "pixel4xl"), ("Pixel4XL", "pixel4xl"),
    ("Pixel4XLModded", "pixel4xl-modded"), ("Pixel4Modded", "pixel4-modded"),
    ("Pixel 5", "pixel5"), ("GooglePixel5", "pixel5"), ("Pixel 6 Pro", "pixel6pro"), ("GooglePixel6Pro", "pixel6pro"),
    ("MI 8", "mi8"), ("XiaomiMi8", "mi8"), ("Mi8", "mi8"),
    ("Galaxy S20 Ultra", "sm-g988b"), ("SamsungGalaxyS20Ultra", "sm-g988b"), ("SamsungS20Ultra", "sm-g988b"), ("sm-g988b", "sm-g988b"), ("SM-G988B", "sm-g988b"),
    ("samsungs22ultra", "sm-s908b"), ("sm-s908b", "sm-s908b"), ("SM-S908B", "sm-s908b"),
])
def test_known_names(raw, exp):
    assert canon_model(raw) == exp and is_known(raw)


def test_modded_not_merged_with_stock():
    assert canon_model("Pixel4XLModded") != canon_model("Pixel4XL")
    assert canon_model("Pixel4Modded") != canon_model("Pixel4")


def test_unknown_passthrough_and_idempotent():
    assert canon_model("Foo Bar-9") == "foobar9" and not is_known("Foo Bar-9")
    for r in ["Pixel 4 XL", "sm-s908b", "Galaxy S20 Ultra", "zzz"]:
        assert canon_model(canon_model(r)) == canon_model(r)


def test_canonical_values_are_fixed_points():
    # every canonical value must map to itself, otherwise the table is not closed
    from coast import models
    for c in set(models._MAP.values()):
        assert canon_model(c) == c, c


def test_family_and_mapping_rows():
    assert family("pixel5") == "google" and family("mi8") == "xiaomi" and family("samsungs22ultra") == "samsung" and family("zz") == "other"
    rows = mapping_rows(["Pixel 5", "Pixel 5", "weird"])
    assert rows == [("Pixel 5", "pixel5", True), ("weird", "weird", False)]
    assert norm_key(" SM-S908B ") == "sms908b"
