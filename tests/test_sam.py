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
