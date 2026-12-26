.. _tensor_output:

TENSOR_OUTPUT
=============

TENSOR_OUTPUT defines whether Tensor output is required for non-bulk
layers (starting from the top) in the refcalc. Layers are defined by
the :ref:`LAYER_CUTS`  parameter.

**Default:** 1 for all layers

**Allowed values:** 0, 1, T, F, True, False

**Syntax:** 1 = TRUE, 0 = FALSE

::

   TENSOR_OUTPUT = 1 1 1 0 0

OR (same result):

::

   TENSOR_OUTPUT = 3*1 2*0

OR:

::

   TENSOR_OUTPUT = False   ! disables tensor output for all layers

Give a space-separated list of values (0 or 1), or specify to repeat values
several times using ``times*value``. Layers are numbered from top to bottom,
so the first value given in TENSOR_OUTPUT will be assigned to the top layer,
the second value to the first subsurface layer, and so on.

If only one value is specified, this value will be applied to all
layers; so, ``TENSOR_OUTPUT = True`` explicitly turns tensor output
on, and ``TENSOR_OUTPUT = False`` disables output for all layers.

.. warning::
   TensErLEED versions v1.7.2 to v2.1.1 compute **wrong tensors** for every
   layer with tensor output that lies below a layer without tensor output,
   unless the latter is the topmost layer. For example,
   ``TENSOR_OUTPUT = 1 1 0 0 1`` gives wrong tensors for layer 5. This affects
   delta amplitudes, structure searches and error curves that displace atoms
   of these layers, but not the I(V) curves of the reference calculation. A
   warning is logged when a reference calculation uses such an input. We
   recommend computing tensors for all layers or for none. Turning tensor
   output off only for the lowest layers (e.g., ``TENSOR_OUTPUT = 1 1 1 0 0``)
   is also safe. The bug is fixed from TensErLEED v2.1.2 on.

   Tensors that were already computed with such an input remain wrong, and
   no warning is logged when they are used. In this case, repeat the
   reference calculation with one of the safe inputs above (or with a fixed
   TensErLEED version), then the delta amplitudes and any structure search
   or error calculation based on them.

**Notes**:

-  Only those layers for which tensors are output will be accessible for the
   structural optimization!
-  Setting this parameter to 0 for some layers will speed up the calculation
-  This parameter can generally be left undefined, unless: (1) you want to run
   the very final reference calculation, and have no intention of optimizing
   any longer; (2) you want to create a thick 'pseudobulk' whose geometry will
   not be optimized
-  Notice that defining this parameter requires you to know already how many
   layers you are going to split your slab into. Therefore, it's a good idea
   to check layer numbering in the :ref:`POSCAR` file after
   initialization to make sure you are addressing the correct layers.
