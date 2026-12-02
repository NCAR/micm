Changelog
=========

Version 3.15.0
--------------

Breaking Changes
^^^^^^^^^^^^^^^^

- The ``System`` class is removed. It was only a wrapper around the gas phase. Use
  ``SetGasPhase()`` in place of ``SetSystem()`` on the solver builder.
  (`#1121 <https://github.com/NCAR/micm/pull/1121>`_)

New Features
^^^^^^^^^^^^

- A new JPL-19 ternary chemical activation rate constant uses the equation from JPL
  Evaluation 19. (`#1103 <https://github.com/NCAR/micm/pull/1103>`_)
- The initialization of the DAE constraints now uses a damped Newton method with backtracking.
  The concentrations of the differential variables stay fixed, and only the algebraic guesses
  change before the first time step. The defaults are 24 backtracks, a factor of 0.5, and a
  sufficient decrease of 1e-4. Set the number of backtracks to 0 to stop the damping.
  (`#1091 <https://github.com/NCAR/micm/pull/1091>`_)
- MICM now makes the UUID-based names for constraints and processes, and MIAM uses the same
  names. The random number generator gets its seed once for each thread, so the names do not
  repeat. (`#1120 <https://github.com/NCAR/micm/pull/1120>`_)

Bug Fixes
^^^^^^^^^

- The Jacobian rows of algebraic variables now hold only the constraint terms. Before, an
  external process also added its terms to these rows.
  (`#1095 <https://github.com/NCAR/micm/pull/1095>`_)
- The vector-ordered solver now works with MIAM processes.
  (`#1098 <https://github.com/NCAR/micm/pull/1098>`_)
- MICM now compiles with the NVHPC compiler.
  (`#1101 <https://github.com/NCAR/micm/pull/1101>`_)

Earlier Versions
----------------

For the changes in earlier versions, see the
`GitHub releases <https://github.com/NCAR/micm/releases>`_.
