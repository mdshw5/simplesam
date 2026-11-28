[![PyPI](https://img.shields.io/pypi/v/simplesam.svg?)](https://pypi.org/project/simplesam/)
[![Tests](https://github.com/mdshw5/simplesam/actions/workflows/tests.yml/badge.svg)](https://github.com/mdshw5/simplesam/actions/workflows/tests.yml)
[![Package Builds](https://github.com/mdshw5/simplesam/actions/workflows/deploy.yml/badge.svg)](https://github.com/mdshw5/simplesam/actions/workflows/deploy.yml)
[![Documentation Status](https://readthedocs.org/projects/simplesam/badge/?version=latest)](https://simplesam.readthedocs.io/en/latest/?badge=latest)

# Simple SAM parsing

simplesam is a Python library for reading SAM alignments and working with
individual records. Reading BAM files additionally requires `samtools` on
`PATH`; Python dependencies are installed by pip.

## Installation

```bash
pip install simplesam
```

## Quickstart

`Reader` iterates over `Sam` records. The following example uses an in-memory
SAM stream, but a text file opened with `open("input.sam")` works too:

```python
from io import StringIO
from simplesam import Reader

data = (
    "@HD\tVN:1.6\tSO:coordinate\n"
    "@SQ\tSN:chr1\tLN:1000\n"
    "read1\t0\tchr1\t10\t60\t2M1I2M1D1M\t*\t0\t0\tACGTTG\tIIIIII\tNM:i:2\n"
)

with Reader(StringIO(data)) as reader:
    record = next(reader)
    print(record.qname, record.rname, record.pos)  # read1 chr1 10
    print(record.cigars)                           # ((2, 'M'), (1, 'I'), (2, 'M'), (1, 'D'), (1, 'M'))
    print(record.gapped("seq"))                    # ACTT-G
    print(list(record.coords))                     # [10, 11, 12, 13, 14, 15]
    print(record["NM"])                            # 2
    print(list(reader.seqs))                       # ['chr1']
```

For mapped records, `pos` and `coords` use 1-based reference coordinates. `len(record)` is the
reference span, including deletions and reference skips but excluding
insertions and soft clips. `gapped()` removes insertions and soft clips and
represents deletions and reference skips with `-` by default.

## Reading and writing files

Pass a text-mode SAM file to `Reader` and a writable text file to `Writer`.
Pass the reader's header to preserve it in the output:

```python
from simplesam import Reader, Writer

with Reader(open("input.sam", "r")) as reader:
    with Writer(open("output.sam", "w"), reader.header) as writer:
        for record in reader:
            writer.write(record)
```

Closing a SAM `Reader` or a `Writer` also closes its underlying file or stream.
Without a header, `Writer` emits a default `@HD` header. BAM writing is not
implemented; write SAM and use `samtools view -b` to convert it to BAM.

For BAM input, open a `.bam` file and pass it to `Reader`; `samtools view`
is used to read it. For example, an indexed, coordinate-sorted BAM can be
queried as follows:

```python
from simplesam import Reader

with open("input.bam", "rb") as bam:
    with Reader(bam, regions="chr1:1-1000") as reader:
        for record in reader:
            print(record.qname)
```

The BAM file handle is managed separately from the reader's samtools process.
If the `.bam.bai` index is missing, the reader attempts to create it with
`samtools index`. `samtools_path` can be passed to `Reader` to select a
different executable. Region queries are not supported for SAM input.

## Optional tags

`record.tags` is a dictionary, and individual values can be read or changed
with `record["NM"]`. Tags of type `A`, `i`, `f`, and `Z` are decoded;
`H` and `B` tags raise `NotImplementedError` when accessed. When a record is
written, tag types are inferred from Python values: strings are written as
`Z`, integers as `i`, and floats as `f`. Consequently an `A` tag is written
back as `Z`.

## Example script

The installed `pileup.py` script produces a pileup-like tabular summary from a
sorted/indexed BAM file with MD tags. It skips unmapped, duplicate, and
secondary alignments. Use `pileup.py --help` for available options; `-c` adds
mismatch-base-count columns and `-i` writes mismatch statistics.

For the API reference, see the [documentation](https://simplesam.readthedocs.io/en/latest/).
