# Python reference

## Data

```{eval-rst}
.. autoclass:: rustjoy.Evaluation
   :members:
   :inherited-members:

.. autoclass:: rustjoy.Library
   :members:
   :special-members: __getitem__, __contains__, __len__, __iter__

.. autoclass:: rustjoy.Pointwise
   :members:
   :inherited-members:

.. autoclass:: rustjoy.Groupwise
   :members:
   :inherited-members:

.. autoclass:: rustjoy.Product
   :members:

.. autoclass:: rustjoy.Record
   :members:

.. autofunction:: rustjoy.formats
```

## Operations

```{eval-rst}
.. automodule:: rustjoy.operations
   :no-members:

.. autoclass:: rustjoy.operations.Reconstruct
.. autoclass:: rustjoy.operations.Broaden
.. autoclass:: rustjoy.operations.Unresolved
.. autoclass:: rustjoy.operations.ProbabilityTables
.. autoclass:: rustjoy.operations.Heating
.. autoclass:: rustjoy.operations.GasProduction
.. autoclass:: rustjoy.operations.Thermal
.. autoclass:: rustjoy.operations.GroupAverage
.. autoclass:: rustjoy.operations.ThermalFissionWeight
.. autoclass:: rustjoy.operations.FluxCalculator
.. autoclass:: rustjoy.operations.PhotonGroupAverage
.. autoclass:: rustjoy.operations.DtfTables
.. autoclass:: rustjoy.operations.ClawLayout
.. autoclass:: rustjoy.operations.TableLayout
.. autoclass:: rustjoy.operations.DtfThermal
.. autoclass:: rustjoy.operations.DtfEdit
.. autoclass:: rustjoy.operations.PowrLibrary
.. autoclass:: rustjoy.operations.FastLibrary
.. autoclass:: rustjoy.operations.ThermalLibrary
.. autoclass:: rustjoy.operations.CpmLibrary
```

## Pipelines

```{eval-rst}
.. autoclass:: rustjoy.operations.Operation
   :members: run, check, describe, replace, pipeline

.. autoclass:: rustjoy.operations.Pipeline
   :members: run, run_all, check, describe, replace, paths, operations, input_kind, output_kind

.. autoclass:: rustjoy.operations.Tap
```

## PREPRO operations and recipe operations

See {doc}`../guide/recipes`.

```{eval-rst}
.. autoclass:: rustjoy.operations.Linear
.. autoclass:: rustjoy.operations.Recent
.. autoclass:: rustjoy.operations.Sigma1
.. autoclass:: rustjoy.operations.Activate
.. autoclass:: rustjoy.operations.Fixup
.. autoclass:: rustjoy.operations.Dictin
.. autoclass:: rustjoy.operations.Groupie
.. autodata:: rustjoy.operations.ALL
   :annotation:
.. autoclass:: rustjoy.operations.Keep
.. autoclass:: rustjoy.operations.Merger
.. autoclass:: rustjoy.operations.Select
.. autoclass:: rustjoy.operations.Sixpak
.. autoclass:: rustjoy.operations.Fork
.. autoclass:: rustjoy.pipeline.FuncOperation
```

## Hooks

```{eval-rst}
.. autoclass:: rustjoy.OperationEvent
   :members:

.. autoclass:: rustjoy.CancelToken
   :members:

.. automodule:: rustjoy.hooks
   :members: progress, log, write_each
```

## Functions

```{eval-rst}
.. autofunction:: rustjoy.mix
.. autoclass:: rustjoy.Mix
.. autofunction:: rustjoy.resxs
.. autoclass:: rustjoy.Resxs
.. autofunction:: rustjoy.scattering_law
.. autoclass:: rustjoy.ScatteringLaw
.. autoclass:: rustjoy.ScatteringTemperature
.. autoclass:: rustjoy.SecondaryScatterer
.. autofunction:: rustjoy.names
```

## Errors

```{eval-rst}
.. automodule:: rustjoy.errors
   :members:
   :show-inheritance:
```

## NJOY functions (0.3)

```{eval-rst}
.. automodule:: rustjoy.njoy
   :members:
```
