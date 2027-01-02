# MODER: tape formats

MODER changes the format of a tape. It does not change the physics. Use it to

* change a text tape to a binary tape, or a binary tape to a text tape;
* put materials from some tapes on one new tape.

## Why binary tapes exist

A text ENDF number has 11 columns. This gives 7 significant figures, or 9 with
the special form that RECONR uses for energies. A binary tape keeps the full
value (8 bytes). So a deck that uses binary tapes between its modules does not
round the data at each step. Binary tapes are also faster to read.

NJOY marks a binary tape with a negative unit number: `-21` is binary and `21`
is text. An NJOY binary tape has long records in pages, so only NJOY and rustjoy
can read it.

## Method

MODER reads one record at a time. It knows the record layout of each file, from
MF1 to MF40, and of GENDF and ERRORR tapes. It makes new line numbers in each
section when it writes text.

## Input

| Card | Values | Meaning |
| --- | --- | --- |
| 1 | `nin nout` | Input and output units |

If `nin` is 1, 2 or 3, MODER makes a new tape from selected materials: 1 for
ENDF or PENDF data, 2 for GENDF data, 3 for ERRORR data. Then it reads:

| Card | Values | Meaning |
| --- | --- | --- |
| 2 | `'text'` | Label of the new tape |
| 3 | `nin matd` | Input unit and material. Repeat this card; `0/` ends the list |

## In Python

You do not need MODER. rustjoy keeps the tapes in memory and reads the two forms.
`Evaluation.from_file` and `to_file` read and write the files. See
{doc}`../guide/data`. Three functions of {mod}`rustjoy.njoy` do the work of the
module: `to_text`, `to_binary` and `select_materials`.
