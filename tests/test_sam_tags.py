def test_decode_tag_preserves_colons_in_string_value(simplesam_module):
    assert simplesam_module.decode_tag('RG:Z:HLJJNADXX:1:GCCAAT.1') == (
        'RG',
        'Z',
        'HLJJNADXX:1:GCCAAT.1',
    )


def test_decode_tag_accepts_colon_as_character_value(simplesam_module):
    assert simplesam_module.decode_tag('XX:A::') == ('XX', 'A', ':')
