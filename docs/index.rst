Simplesam
=========
Simple pure Python SAM parser and objects for working with SAM records

Installation
------------

Install with ``pip install simplesam``. BAM reading additionally requires
``samtools``; BAM writing is not implemented.

Usage
-----

``Reader`` iterates over records in a text-mode SAM file or a BAM file. Use
``Writer`` with a writable text file and the reader's header to write SAM::

   from simplesam import Reader, Writer

   with Reader(open("input.sam", "r")) as reader:
       with Writer(open("output.sam", "w"), reader.header) as writer:
           for record in reader:
               writer.write(record)

A SAM reader and writer close their underlying file or stream. For BAM input,
manage the input file handle separately; the reader closes its samtools
process. BAM region queries require an indexed BAM file and ``samtools``.
The reader attempts to create a missing ``.bam.bai`` index. For mapped
records, ``Sam.pos`` and ``Sam.coords`` use 1-based reference coordinates.

Optional tags of type ``A``, ``i``, ``f``, and ``Z`` are decoded; ``H`` and
``B`` raise ``NotImplementedError`` when accessed. On output, tag types are
inferred from Python values, so an ``A`` tag is written as ``Z``.

API reference
-------------

.. automodule:: simplesam
   :members:
   :special-members:


Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
