# JSON input

`paralleltestbed` reads the same configuration in two spellings. The classic one
is the XML in `inputs/*.xml`; the other is a JSON document that says exactly the
same thing, and this file is what "exactly" means.

There is no second parser. `src/input_module/json_input.c` converts the JSON to
an in-memory XML document and hands it to `load_configuration_from_doc()`, the
single field-mapping layer both formats reach. Every validation, every
`ERROR[nn]` and every default below is therefore the same code that runs for an
XML input -- which is the reason the JSON front end can be trusted, and the
reason a JSON-only bug is almost always in the conversion rather than in the
meaning of a field.

- Schema: [`inputs/json/schema.json`](../inputs/json/schema.json) (JSON Schema
  draft-07), generated from the field table in
  [`tools/input_fields.py`](../tools/input_fields.py).
- Twins: every shipped `inputs/**/X.xml` has its JSON twin `X.json` next to it,
  written by `tools/gen_json_inputs.py` (the NIST ones by
  `tools/gen_nist_inputs.py`, through the same converter);
  [`inputs/json/`](../inputs/json/) holds five named examples, each an exact twin
  of its source, and [`inputs/campaign_json/`](../inputs/campaign_json/) the
  campaign set built from them. Block 1uc checks that every twin is what its
  generator writes, block 1u that it parses to the same configuration as its XML.
- Checked by `validation/test_json_schema.py` (suite block 1t).

## Which files are read as JSON

Two questions, in this order:

1. **The name**, case-insensitively: anything ending in `.json`, `.JSON` or
   `.Json`. Nothing on this cluster gives an extension a case-sensitive meaning,
   and `input.JSON` used to go down the XML path and come back as
   `Error in load configuration` with not a word about the extension.
2. **The content**, for a file whose name says nothing: a `.txt`, a `.in` or a
   name with no extension at all is still JSON when its first non-whitespace
   byte is `{`. This can only ever add a file to the JSON path, never take one
   away -- an XML document starts with `<`, never with a brace.

## The document

The JSON mirrors the XML element for element. Four rules cover the whole
grammar.

**An object key is an element.** `{"run": {"verbose": 1}}` is
`<run><verbose>1</verbose></run>`. `stopping_criteria` is nested inside `run`,
exactly as the XML nests it.

**A key beginning with `@` is an attribute of the enclosing element.** There are
three of them in the whole grammar: `method`'s name, `parallelization`'s name,
and a point's objective value.

```json
"method": { "@name": "saCeSS", "local_options": { "solver": "dhc" } }
```

becomes `<method name="saCeSS"><local_options><solver>dhc</solver>…`.

**`x` is the text of an element written as an object.** An element that has both
an attribute and a value cannot be a plain key/value pair, so it is written as an
object whose `@…` keys are its attributes and whose `x` key is its text. `x` is
the point vector's name everywhere else in the program (`bench.X0`), and
`<point>` is the only element in the grammar that has both:

```json
"point": { "@fx": -1.5, "x": [0.1, 0.2, 0.3] }
```

is `<point fx="-1.5">0.1,0.2,0.3</point>`. `x` is reserved in EVERY object, not
only in a point: wherever it appears it becomes the enclosing element's text
instead of a child element. No field of the configuration is called `x`, so that
costs nothing.

**An array is either a vector or a repetition.** An array of numbers or strings
is one element whose text is the items joined with commas. An array whose items
are themselves arrays or objects makes the element REPEAT, once per item -- which
is how the XML writes several `<point>`s, and the only shape in this grammar that
repeats at all: such an array anywhere but `problem.point` is refused, naming its
path.

**A key appears once per object.** A key written twice is refused, naming its path.

## Vectors: `lb`, `ub`, `cl`, `cu`, `point`

Three spellings, all equivalent:

```json
"lb": [-5.0, -5.0, -5.0],          ← a JSON array, the readable one
"lb": "-5.0,-5.0,-5.0",            ← the XML string
"lb": ["-5d0", "-5d0", "-5d0"]     ← Fortran exponent notation, preserved
```

A vector of ONE value may also be a plain number: `"cu": 4` is `<cu>4</cu>`.

`5d0` and `-2.048d0` are how sixteen of the shipped inputs write their bounds.
The `d`/`D` marker is a Fortran spelling of `e`/`E` that `strtod` does not know;
the parser rewrites it before parsing, so it survives in either spelling above.
A JSON number cannot carry it -- `-5d0` is not JSON -- which is why a vector may
be a string or hold strings.

An infinite side is legal in a constraint bound and only there:

```json
"ineq": 2,
"cl": "-inf,-inf",
"cu": [0.0, 0.0]
```

`lb`, `ub`, `cl` and `cu` go through `hpcopt_num_bound`, which accepts an
infinity because an unbounded side says something -- of a constraint. A box with
an infinite side is parsed (`--dump-config` prints it) but no run starts from it:
every point is drawn inside `[lb, ub]`, so the setup refuses a variable whose `lb`
or `ub` is not finite with `ERROR[61]`, naming it, whatever `log_scale` says
(`hpcopt_setup_sampling_space`, since d99e467). Every other numeric field goes
through `hpcopt_num_field`, which refuses one: an infinite tolerance or an
infinite value-to-reach says nothing anyone can act on. **A point is not a
bound** -- its coordinates and its `fx` are read with `hpcopt_num_field` too, so
an infinity is refused there as well; `-inf` describes a side of a box, not a
place to start searching. A NaN is refused everywhere -- every comparison against
it is false, so whatever criterion it belongs to would simply never fire.

`lb` and `ub` must hold exactly `dim` values, `cl` and `cu` exactly `ineq`, or
the input is `ERROR[37]`. Declaring `ineq` above 0 without both `cl` and `cu` is
`ERROR[38]`.

## Initial points

All four shapes below are accepted. `fx` is the objective value at that point
when it is known; leave it out when it is not, and the parser records `DBL_MAX`,
which is how it spells "not known".

```json
"point": [0.1, 0.2, 0.3]
"point": { "@fx": -1.5, "x": [0.1, 0.2, 0.3] }
"point": [[0.1, 0.2, 0.3], [0.4, 0.5, 0.6]]
"point": [{ "@fx": -1.5, "x": [0.1, 0.2, 0.3] },
          { "x": [0.4, 0.5, 0.6] }]
```

Each point must hold exactly `dim` values (`ERROR[37]`, naming the point number,
its count and the dimension). A point is written in the problem's own (natural)
coordinates whatever `log_search` says; the log variant maps it into the sampling
space itself.

## `log_search`: ScatterSearch and shade in the sampling space

```json
"run": { "log_scale": 1, "log_search": 1, ... }
```

is `<log_search>1</log_search>` next to `<log_scale>`. Optional; absent is 0, the
search every run made before the field existed. `true` is 1; any value but 0 or 1
is `ERROR[44]`, naming the element. With 1, ScatterSearch and shade keep every new
point in the coordinates it was drawn in (the log of the shifted variable for a
variable sampled in log) and search there, local search included; the objective
and every output still see natural `x`. The parser accepts it on any input, so
`--dump-config` prints `run.log_search` as written; the setup refuses what the log
variant cannot run: another method, `log_scale` 0, or integer or binary variables
(`ERROR[66]`), and a `solver`, `finish` or `local_solvers` name off the log variant's list when
`local_search` is 1 (`ERROR[67]`). That list holds every name `solver` accepts -- `dhc`,
`nl2sol.dn2gb`, `nl2sol.dn2fb`, `misqp`, `nlopt.SBPLX`, `nlopt.BOBYQA`, `nlopt.PRAXIS`,
`nlopt.LBFGS`, `nlopt.VAR1`, `cmaes`, `fides`, `fides.gn`, `fidesc` and `fidesc.gn` -- so an
input cannot reach `ERROR[67]`.

## Numbers, and the string `"default"`

A numeric field takes a JSON number or a string. The string exists for the two
things JSON numbers cannot express -- the Fortran `5d0` notation and an exponent
too large to be written comfortably (`"1e10"`) -- and for `"default"`.

`"default"` means *leave this at whatever the solver's own default is*, and it
parses to the same sentinel as leaving the key out. It is accepted in
`user_options`, `global_options` and `local_options`, and **nowhere else**:
`"dim": "default"` is `ERROR[44]`, and `"solver": "default"` is `ERROR[13]`,
because `<solver>` is read without the `"default"` test its siblings have.
`"local_solvers"` is the roulette pair: exactly two names from the `solver` list, either
as the comma-separated string the XML writes (`"dhc, nl2sol.dn2fb"`) or as a JSON array
(`["dhc", "nl2sol.dn2fb"]`), which the converter joins with a comma. Fewer names, more,
an unknown name, `"default"`, or the field together with a non-empty `solver` are
`ERROR[13]` on both routes. `fides.gn` and `fidesc.gn` (Gauss-Newton Hessian) in `solver`
or `finish` need a problem class with residuals -- `systemBiology_AMIGO`,
`systemBiology_PETAB`, `pythonNLP`, `nist` -- and are `ERROR[47]` on any other;
`fides` and `fidesc` (BFGS) need only the gradient. `fides`/`fides.gn` run on fides-cpp,
`fidesc`/`fidesc.gn` on fidesc, the C translation of fides 0.8.2 in `src/fidesc/`.

Integer and double fields are not the same field:

| | parsed by | accepts |
|---|---|---|
| `id`, `verbose`, `n1`, `evalmax`, `n_run`, `seed`, `dim`, … | `strtol`, base 10 | `7`, `"7"`, `7.0`, `true`/`false` (1/0) |
| `maxevaluation`, `maxtime`, `vtr`, `tolf`, `balance`, … | `strtod` | all of the above plus `2.5`, `"1e10"`, `"5d0"` |

So `"maxevaluation": "1e10"` is right and `"n_run": "1e3"` is `ERROR[44]`:
`strtol` stops at the `e` and the parser refuses a field it did not consume
whole. A stray unit (`"maxtime": "120s"`) and a decimal comma are refused the
same way, by name -- they used to become 0 through `atof` and look like a run
that converged suspiciously fast.

A JSON number is a value, and the converter writes it as the shortest text that
names the same double: `0.1` reaches the parser as `0.1`, `37` and `37.0` as
`37`, `-0` as `-0`. So `7.0` is a legal integer (the XML text `7.0` is not:
`strtol` stops at the dot). A literal outside the range of a double is refused,
naming the key: past the largest (`1e400`, which JSON cannot mean as an
infinity -- an unbounded side is the string `"-inf"`) or below the smallest
normal one (`1e-400`, which would read as 0, and a subnormal such as `1e-310`).
`strtod` reports exactly those as out of range, and the XML route refuses the
same literals with `ERROR[44]`; as a string (`"1e-400"`) the JSON route reaches
that same `ERROR[44]`.

A number literal may be up to 127 characters long -- the longest number text
the XML route reads, the size of the parser's buffer. One of 128 characters or
more is refused on both routes: `ERROR[44]` as XML text or as a JSON string,
and a parse error at its 128th character as a JSON number. (cJSON copied 63
characters, so a longer literal used to be a parse error here while its XML
text was read.)

## `null` is not "absent"

**To leave a field unset, leave the key out.** `null` is refused, with the path
of the key that carried it:

```
JSON input: inputs/json/AMIGO.json: run.seed: unsupported value
```

This is deliberate. "Absent" already has a meaning in this parser -- each field
has a sentinel it takes when its element is missing, `-1` almost everywhere,
`5000` for `evalmax`, `-2` for the `n1` that means *there is no
`local_options` block at all* -- and `null` would have to pick one of those to
mean, silently, for every field. It does not get to.

The same goes for the reverse: an EMPTY `local_options` object is not the same
as no `local_options` at all. `{}` is a block whose every field defaults; a
missing block sets `n1` to `-2`, which is how the Fortran learns there is no
local search to configure.

## Unknown keys

The schema lists every field the parser reads, and `additionalProperties` is
`false` everywhere, so a key outside the list is a schema error naming the
section it is in. That matters more than it looks: a misspelled key is not a
parse failure, it is an element the parser never looks at, and the run proceeds
with a setting the author believes they changed. `<maxtime>` inside `<run>`
rather than inside `<stopping_criteria>` was exactly that for years -- read,
thrown away, and impossible to see from the outside.

At run time an unknown key is reported on stderr and ignored, on both routes:

```
WARNING: unknown key "maxTime" in "run.stopping_criteria" ignored
```

The XML route says `unknown element <maxTime> in <stopping_criteria>` for the
same mistake. The key is removed with whatever it holds before anything else
reads the document, so **what an unknown key holds is never examined** --
`"foo": 1e400`, `"foo": null`, a key twice or an array of arrays inside it are
the same warning and nothing more, because the XML route never looks inside an
element it does not know either. Its own name is examined: a key no XML element
could have (`"max time"`) is refused, as below.

One difference is left, on stderr only: an unknown ATTRIBUTE of a block or of a
point (`"@nmae"` in `method`) is warned about on the JSON route, while the XML
route never looks at an attribute it does not read, so
`<method name="saCeSS" nmae="x">` loads without a word. Both ignore it, and the
dump is the same.

The fields that are NOT in the whitelist, and why, are documented at the top of
`tools/input_fields.py`: element names declared in the parser but never read,
struct fields `--dump-config` prints that come from the launcher rather than
from the input, and the dead run-level `maxtime`.

## Comments

A key whose first character is `_` is a comment: `"_comment"`, `"_why"`, `"_"`.
It may appear in any object -- inside a point object too -- and hold anything,
`null` and nested arrays included. The converter removes every such key before it
reads anything else, so it is never an unknown key, never a duplicate and never
part of the configuration. The schema allows it everywhere. No field of the
grammar begins with `_`.

```json
"run": {
  "_comment": "the 3-hour budget of campaign C4",
  "stopping_criteria": { "maxtime": 10800, "vtr": "-1e100" }
}
```

## Error messages

**A parse error** -- malformed JSON, or a second document after the first --
prints `file:line:column`, the way a compiler writes it, so an editor can jump
to the byte:

```
inputs/json/AMIGO.json:12:5: JSON parse error near "  "hdf5_output": 1,"
```

The column is a byte column (a tab counts as one), and the excerpt is one short
line with its newlines flattened. The file is read with
`require_null_terminated`, so a file holding two documents -- a merge conflict
resolved by keeping both halves -- fails at the first byte after the first
document instead of running it and saying nothing about the second.

**A structural refusal** -- something the JSON says that cannot be written as
XML -- prints the file and the JSON path of the offending key, and **no line or
column**: cJSON discards source positions once the document is parsed, so the
path is the most precise thing available. None of them is made inside a key the
grammar does not have (see "Unknown keys"), except the name of that key itself.

```
JSON input: <file>: root must be an object
JSON input: <file>: "max time" cannot be an XML element name
JSON input: <file>: problem.lb[1]: unsupported item
JSON input: <file>: run.seed: unsupported value
JSON input: <file>: method.@name: control character 0x01 at byte 3 cannot be written into XML
JSON input: <file>: duplicate key "run.verbose": a key may appear only once in an object
JSON input: <file>: problem.lb: an array of arrays or of objects repeats its element, and only problem.point may repeat
JSON input: <file>: problem.ub[0]: number outside the range of a double
```

`duplicate key` is a key written twice in one object. It used to be resolved
without a word -- the last copy of a field, the first copy of a block -- while
Python's `json` keeps the last of anything, so one file meant different things
to the program and to the scripts that read it. `repeats its element` is an
array of arrays or of objects outside `problem.point`: `"lb": [[0,0],[1,1]]`
used to become two `<lb>`, and the bounds were the second.

`unsupported item` is an array entry that is neither a number nor a string --
`{"lb": [1, true]}` -- and it is refused rather than skipped, because dropping it
made the complaint that finally reached the user a bounds count about a different
element. `cannot be written into XML` is a C0 control character, which no
spelling of XML 1.0 can carry.

**A validation failure** is the shared layer's, identical for both formats: the
numbered `ERROR[nn]` on stderr and `exit(nn)`. A JSON-only failure -- anything
above -- exits 1.

## Checking a JSON input against its XML twin

`--dump-config` parses an input with the very loader a real run uses, prints
every field the parser wrote as sorted `key=value` lines, and exits. Nothing is
run and nothing is written to disk; it works from a plain shell, without
`mpirun`, because the dispatch sits before `MPI_Init`.

```
$ bin/paralleltestbed_CORE --dump-config inputs/bbob_noise_sacess.xml > a.dump
$ bin/paralleltestbed_CORE --dump-config inputs/json/BBOB.json        > b.dump
$ diff a.dump b.dump && echo IDENTICAL
```

Byte-identical dumps are what "the JSON says the same thing" means, and a
difference names its field instead of showing up as a different best value three
hours later. Doubles print as `%.17g`, the round-trip width of an IEEE double, so
two inputs that differ in the last bit of a bound cannot dump the same.

The suite makes this comparison at four scales (`validation/TEST_SUITE.md`,
"Input parity"): block `1r` on hand-written twins, one per shape and per refusal;
block `1u` over every shipped XML and its shipped twin; block `1um` over every
field of the grammar, mutated, with the exit code and stderr compared as well as
the dump; and block `1us` on a sequential build. Block `1t`
(`validation/test_json_schema.py`) checks every shipped JSON against the schema,
and that the schema and `include/input/input_fields.h` are still what
`tools/input_fields.py` generates; block `1uc` that every generated JSON is what
its generator writes.

## Converting an XML input

    python3 tools/gen_json_inputs.py convert inputs/AMIGO/TEMPLATE_B2_SACESS.xml   # writes the .json next to it
    python3 tools/gen_json_inputs.py convert my_input.xml my_input.json
    python3 tools/gen_json_inputs.py convert my_input.xml -                          # to stdout

The twin says exactly what the XML says: `--dump-config` prints the same
configuration for both, and suite block 1u checks it for every shipped input. A
number becomes a JSON number only when that is exact on every reader, and stays a
string otherwise (`"1e10"`, `"-5d0"`, `"-inf"`, `"default"`); a name
(`typebench`, `solver`, `finish`, `delete`, `local_solvers`, `@name`) is always
text. What the parser refuses in the XML stays text it refuses in the twin, with
the same exit code: `7.0` or `7e0` in an integer field (`strtol` stops at the
dot, where the JSON number `7.0` would be the integer 7), a literal below the
range of a double even when it rounds up to the smallest one
(`2.2250738585072012e-308`), and a text of 128 characters or more, kept exactly
as written. Such a refusal quotes the value without the blanks around it. Text
written directly inside a block, which the parser never reads, is left out with
a note on stderr. An element other than `<point>` written twice cannot be
expressed -- the JSON route refuses repeating arrays -- and is an error naming
the element.

The destination is never an XML input: `convert X.xml X.xml`, or any
destination ending in `.xml`, is refused (exit 2) and nothing is written.

## Building run inputs for a campaign

New campaigns build each run's input from the JSON twin of a template, naming
what they change:

    python3 tools/derive_input.py inputs/AMIGO/TEMPLATE_B2_SACESS.json $OUT/input.json \
        --set run.output=0 --set run.local_search=1 \
        --set run.stopping_criteria.maxtime=10800 --set run.stopping_criteria.vtr=-1e100 \
        --set method.@name=coshade --set method.local_options.solver= \
        --set "method.local_options.local_solvers=dhc, nl2sol.dn2gb" \
        --set run.seed=20260903 --set run.hdf5_output=1 --set run.logfile=0
    bin/paralleltestbed_CORE --dump-config $OUT/input.json      # before the job is spent on it

That is what the sed lines of the 2026-09-29 drivers did (`run_case.sh`), and
suite block 1ud checks that the two give the same configuration. A path is the
JSON keys joined with dots, an attribute with its `@` (`method.@name`); a path
outside the grammar is an error, a field the template lacks is added, a numeric
value becomes a JSON number only when that is exact (`1e10`, `5d0`, `-inf` stay
text), a name keeps its text, `--set-json` takes a JSON literal
(`'method.local_options.local_solvers=["dhc","nl2sol.dn2gb"]'`), `--unset` removes
a key, and a key beginning with `_` is a comment that may be set anywhere. The
finished campaigns keep their XML drivers.

## A complete example

```json
{
  "run": {
    "typebench": "noiseBBOB_suite",
    "id": 101,
    "log_scale": 1,
    "detail_output": 1,
    "verbose": 1,
    "hdf5_output": 0,
    "seed": 12345,
    "local_search": 1,
    "stopping_criteria": {
      "maxevaluation": "1e6",
      "maxtime": 3600,
      "vtr": "-10e10",
      "n_run": 1
    }
  },
  "method": {
    "@name": "saCeSS",
    "user_options": {
      "weight": "default",
      "tolc": "default",
      "prob_bound": "default",
      "nstuck_solution": "default"
    },
    "global_options": {
      "dim_ref": "default",
      "ndiverse": "default",
      "combination": "default",
      "n_stuck": "default"
    },
    "local_options": {
      "solver": "dhc",
      "tol": 2,
      "evalmax": 10000,
      "iterprint": 0,
      "n1": 1,
      "n2": 10,
      "balance": 0.25,
      "bestx": "default"
    }
  },
  "parallelization": {
    "@name": "cooperative",
    "reception_threshold": 1,
    "evals_threshold": 1000,
    "mult_num_sendSol": 10,
    "minimum_num_sendSol": 20,
    "migration_max_time": 10
  },
  "problem": {
    "dim": 10,
    "ineq": 0,
    "neq": 0,
    "int_var": 0,
    "bin_var": 0,
    "lb": "-5d0,-5d0,-5d0,-5d0,-5d0,-5d0,-5d0,-5d0,-5d0,-5d0",
    "ub": "5d0,5d0,5d0,5d0,5d0,5d0,5d0,5d0,5d0,5d0"
  }
}
```

`<parallelization>` is required in a build with MPI2 or OpenMP (`ERROR[27]`) and
absent from the sequential `_SEC` inputs, which is why the schema does not
require it.
