# VIEWR: PostScript plots

VIEWR reads plot commands and writes a PostScript file. The modules {doc}`plotr`, {doc}`covr`,
{doc}`dtfr`, {doc}`heatr` and {doc}`acer` write these commands. You can also write them by hand. In
Python, use {func}`rustjoy.njoy.viewr`.

## What it does

* **2-D plots**: axes (linear or logarithmic), curves, symbols, error bars, histograms, shaded areas,
  legends and tags.
* **3-D plots**: a surface in perspective, with the hidden lines removed.
* **Automatic axes**: if you do not give limits, VIEWR selects "good" steps (1, 2 or 5 times a power
  of 10) that contain the data.

For a 3-D plot, VIEWR moves each point $(x,y,z)$ of the surface to the plane of the paper. The
position of the eye is a point outside the box of the plot. Lines that are far away are smaller.

## Input

| Card | Values | Meaning |
| --- | --- | --- |
| 1 | `infile nps` | Plot commands, PostScript output |

```{literalinclude} ../../examples/b10-plotr/input
:language: text
:lines: 63-64
```

To change the PostScript file to PDF, you can use a program such as `ps2pdf`.

## Plot commands

The commands are almost the same as the cards of {doc}`plotr`. The data are in the command file, as
lines with $x$ and $y$. A `/` ends a list.

## Limits

* NJOY2016 keeps the dash pattern of the last curve from one VIEWR run to the next in the same deck.
  rustjoy does the same in a deck.
* A maximum of 20 000 points for each curve.
