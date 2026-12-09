
.. _conventions_ranges:

Ranges
------

Some inputs accept ranges of numbers in place of listing each of them:
atom numbers in :ref:`DISPLACEMENTS` and :ref:`SITEDEF`, layer numbers
in the ``L(...)`` expressions of :ref:`DISPLACEMENTS`, and the sections
in :ref:`RUN`. A range is written as ``start-stop`` or ``start:stop``,
and contains both ``start`` and ``stop`` (e.g., ``4-10`` and ``4:10``
are both ``4 5 6 7 8 9 10``).

-  Repeated separators count as one (e.g., ``4--10`` is ``4-10``).
-  A range has exactly two ends: ``1-5-3`` is not valid, nor are ranges
   with an empty end (e.g., ``4-``).
-  Only one kind of separator may appear in a range: ``4-:10`` and
   ``1-5:10`` are not valid.
-  There are no spaces around the separator, as spaces separate the
   items of a list (e.g., ``4 - 10`` is not a range).

Some inputs have further rules for their ranges (see, e.g., :ref:`RUN`).

.. versionchanged:: 0.15.0
   Ranges with more than two ends are not valid. In earlier versions,
   only their first and last ends were used (e.g., ``1-5-3`` was
   ``1-3``, and ``RUN = 0-3-1`` was ``RUN = 0-1``).
