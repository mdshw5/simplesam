from io import StringIO


SAM_TEXT = (
    '@HD\tVN:1.6\tSO:coordinate\n'
    '@SQ\tSN:chr1\tLN:1000\n'
    'read1\t99\tchr1\t10\t60\t4M\t=\t30\t24\tACGT\tIIII\tNM:i:1\tRG:Z:group:1\n'
)


def test_reader_writer_round_trip(tmp_path, simplesam_module):
    reader = simplesam_module.Reader(StringIO(SAM_TEXT))
    record = next(reader)

    assert list(reader.seqs) == ['chr1']
    assert record.qname == 'read1'
    assert record.tags == {'NM': 1, 'RG': 'group:1'}
    reader.close()

    output_path = tmp_path / 'roundtrip.sam'
    with output_path.open('w') as output:
        writer = simplesam_module.Writer(output, reader.header)
        writer.write(record)

    assert output_path.read_text() == SAM_TEXT


def test_alignment_cigar_and_coordinates(simplesam_module):
    record = simplesam_module.Sam(
        qname='read2',
        flag=0,
        rname='chr1',
        pos=10,
        cigar='2M1I2M1D1M',
        seq='ACGTTG',
        qual='IIIIII',
    )

    assert record.cigars == ((2, 'M'), (1, 'I'), (2, 'M'), (1, 'D'), (1, 'M'))
    assert len(record) == 6
    assert record.gapped('seq') == 'ACTT-G'
    assert list(record.coords) == [10, 11, 12, 13, 14, 15]


def test_round_trip_without_optional_tags(tmp_path, simplesam_module):
    sam_text = (
        '@HD\tVN:1.6\tSO:coordinate\n'
        '@SQ\tSN:chr1\tLN:1000\n'
        'read1\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\n'
    )
    reader = simplesam_module.Reader(StringIO(sam_text))
    record = next(reader)
    reader.close()

    output_path = tmp_path / 'no_tags.sam'
    with output_path.open('w') as output:
        writer = simplesam_module.Writer(output, reader.header)
        writer.write(record)

    assert output_path.read_text() == sam_text

    with output_path.open('r') as reread_file:
        rereader = simplesam_module.Reader(reread_file)
        reread_record = next(rereader)
        assert reread_record.tags == {}
        assert str(reread_record) == 'read1\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\n'


def test_str_omits_cleared_tags(simplesam_module):
    record = simplesam_module.Sam(
        qname='read1',
        flag=0,
        rname='chr1',
        pos=10,
        mapq=60,
        cigar='4M',
        seq='ACGT',
        qual='IIII',
        tags=['NM:i:1'],
    )
    record.tags.clear()
    assert str(record) == 'read1\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\n'


def test_gapped_rejects_huge_reference_span(simplesam_module):
    import pytest

    record = simplesam_module.Sam(
        qname='r1', flag=0, rname='chr1', pos=1, cigar='1M2000000000D',
        seq='A', qual='I', tags=['MD:Z:1'],
    )

    with pytest.raises(ValueError):
        record.gapped('seq')
    with pytest.raises(ValueError):
        record.parse_md()


def test_gapped_max_gap_is_configurable(simplesam_module):
    import pytest

    record = simplesam_module.Sam(
        qname='r1', flag=0, rname='chr1', pos=1, cigar='1M5D1M',
        seq='AC', qual='II',
    )

    assert record.gapped('seq') == 'A-----C'
    assert record.gapped('seq', max_gap=5) == 'A-----C'
    with pytest.raises(ValueError):
        record.gapped('seq', max_gap=4)


def test_subsample_starts_at_first_read(simplesam_module):
    lines = ['@SQ\tSN:chr1\tLN:1000\n']
    for i in range(6):
        lines.append('r{}\t0\tchr1\t{}\t30\t4M\t*\t0\t0\tACGT\tIIII\tXX:Z:ab\n'.format(i, i + 1))
    sam_text = ''.join(lines)

    def names(n):
        reader = simplesam_module.Reader(StringIO(sam_text))
        return [sam.qname for sam in reader.subsample(n)]

    assert names(1) == ['r0', 'r1', 'r2', 'r3', 'r4', 'r5']
    assert names(2) == ['r0', 'r2', 'r4']
    assert names(4) == ['r0', 'r4']

    reader = simplesam_module.Reader(StringIO(sam_text))
    record = next(reader.subsample(2))
    assert record.tags == {'XX': 'ab'}
    assert str(record) == lines[1]
