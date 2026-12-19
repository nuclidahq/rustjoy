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

## Steps

```{eval-rst}
.. automodule:: rustjoy.steps
   :no-members:

.. autoclass:: rustjoy.Reconstruct
.. autoclass:: rustjoy.Broaden
.. autoclass:: rustjoy.Unresolved
.. autoclass:: rustjoy.ProbabilityTables
.. autoclass:: rustjoy.Heating
.. autoclass:: rustjoy.GasProduction
.. autoclass:: rustjoy.Thermal
.. autoclass:: rustjoy.GroupAverage
.. autoclass:: rustjoy.ThermalFissionWeight
.. autoclass:: rustjoy.FluxCalculator
.. autoclass:: rustjoy.PhotonGroupAverage
.. autoclass:: rustjoy.DtfTables
.. autoclass:: rustjoy.ClawLayout
.. autoclass:: rustjoy.TableLayout
.. autoclass:: rustjoy.DtfThermal
.. autoclass:: rustjoy.DtfEdit
.. autoclass:: rustjoy.PowrLibrary
.. autoclass:: rustjoy.FastLibrary
.. autoclass:: rustjoy.ThermalLibrary
.. autoclass:: rustjoy.CpmLibrary
```

## Pipelines

```{eval-rst}
.. autoclass:: rustjoy.Step
   :members: run, check, describe, replace, pipeline

.. autoclass:: rustjoy.Pipeline
   :members: run, run_all, check, describe, replace, paths, steps, input_kind, output_kind

.. autoclass:: rustjoy.Tap
```

## PREPRO steps and recipe steps

See {doc}`../guide/recipes`.

```{eval-rst}
.. autoclass:: rustjoy.steps.Linear
.. autoclass:: rustjoy.steps.Recent
.. autoclass:: rustjoy.steps.Sigma1
.. autoclass:: rustjoy.steps.Activate
.. autoclass:: rustjoy.steps.Fixup
.. autoclass:: rustjoy.steps.Dictin
.. autoclass:: rustjoy.steps.Groupie
.. autodata:: rustjoy.steps.ALL
   :annotation:
.. autoclass:: rustjoy.steps.Keep
.. autoclass:: rustjoy.steps.Merger
.. autoclass:: rustjoy.steps.Select
.. autoclass:: rustjoy.steps.Sixpak
.. autoclass:: rustjoy.steps.Fork
.. autoclass:: rustjoy.pipeline.FuncStep
```

## Hooks

```{eval-rst}
.. autoclass:: rustjoy.StepEvent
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
