import importlib.util
from pathlib import Path


spec = importlib.util.spec_from_file_location(
    "simplesam_module",
    Path(__file__).resolve().parents[1] / "simplesam.py",
)
simplesam = importlib.util.module_from_spec(spec)
spec.loader.exec_module(simplesam)

decode_tag = simplesam.decode_tag


def test_decode_tag_preserves_colons_in_string_value():
    assert decode_tag('RG:Z:HLJJNADXX:1:GCCAAT.1') == (
        'RG',
        'Z',
        'HLJJNADXX:1:GCCAAT.1',
    )


def test_decode_tag_accepts_colon_as_character_value():
    assert decode_tag('XX:A::') == ('XX', 'A', ':')
