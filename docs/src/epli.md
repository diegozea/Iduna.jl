# EPLI Score

EPLI means Estimated Profile-Level Identities. It measures how stable an aligner
is when the input sequence set is subsampled.

## Quick Example

This example creates four fake protein sequences with MIToS, aligns them with
ProGraphMSA, and computes EPLI with the default sampling settings.

```jldoctest; output = false
using Iduna
using MIToS.MSA

sequences = [
    AnnotatedSequence("ref", "MKTAYIAKQRQISFVKSHFSRQDILD"),
    AnnotatedSequence("seq2", "MKTAYIAKQRQISFVKSHFSRQNILD"),
    AnnotatedSequence("seq3", "MKTAYIAKQKQISFVKSHFSRQDILD"),
    AnnotatedSequence("seq4", "MKTAYIAKQRQISFVKSHFTRQDILD"),
]

workdir = mktempdir()

result = Iduna.EPLI.epli_score(
    sequences,
    workdir,
    Iduna.EPLI.prographmsa_aligner,
)

(result.n_samples, isfinite(epli_value(result)), isfile(result.summary_path))

# output

(45, true, true)
```

The call aligns the full input and each sample, then compares each sample alignment
with the full alignment. EPLI is the median of the resulting sample scores.

### Read the score

A successful call to `epli_score` stores the median in `result.epli` as an
`EPLIScore`. Use `epli_value` when you need a `Float64` for a calculation.

```julia
value = epli_value(result)
```

The same function works on a **seed**, a starting alignment that `iduna` keeps
from a ThorAxe run for later expansion or validation. A seed can have no score.
For example, setting `pid_sample_count=0` skips scoring. In that case `seed.epli`
is `nothing` and `epli_value(seed)` raises `ArgumentError`. This lets you require a
number for a calculation or [check for an absent score](@ref epli-seeds) when
displaying results.

### Find the output files

The example writes two tables directly in `workdir`. Use the paths on the result
to open them.

| Result field | File | Contents |
| --- | --- | --- |
| `result.summary_path` | `summary.csv` | The run settings and final EPLI |
| `result.scores_path` | `scores.csv` | One row per sample, including the value used for the median |
| `result.reference_msa_fasta` | `msa/reference_msa.fasta` | The alignment of the full input |

## Input Types

`epli_score` accepts these sequence sources:

- An unaligned FASTA path.
- A `Vector` of MIToS `AbstractSequence` objects, such as `AnnotatedSequence`.
- A single MIToS `AbstractSequence`.
- A `MIToS.MSA.AbstractMultipleSequenceAlignment`.

MIToS sequence and MSA inputs are converted to unaligned FASTA before the aligner
runs. Gap characters `-` and `.` are removed from each sequence.

For aligned MSA input:

```julia
using Iduna
using MIToS.MSA

msa = read_file("aligned_sequences.fasta", FASTA)

result = Iduna.EPLI.epli_score(
    msa,
    "msa_epli",
    Iduna.EPLI.prographmsa_aligner;
    reference_sequence = "seq1",
)
```

The returned result and `summary.csv` use `input_fasta = missing` for MIToS
object inputs.

## Wrap An Aligner

An aligner wrapper is a Julia function with this required contract:

```julia
function my_aligner(input_fasta, output_fasta; logs_dir = nothing,
        run_label = "run", aligner_args = Cmd(String[]))
    run(`my-aligner --input $input_fasta --output $output_fasta $aligner_args`)
    return output_fasta
end
```

The wrapper receives an unaligned FASTA and must write an aligned FASTA. It can
return the output path, return `nothing`, or return a named tuple with a
`fasta_path` field.

EPLI sets these arguments when it calls the wrapper:

- `input_fasta`: unaligned FASTA for this run. It can contain the full input set
  or one sampled subset.
- `output_fasta`: path where EPLI expects the aligned FASTA for this run.
- `logs_dir`: optional directory for logs.
- `run_label`: stable label for the current run, such as `full` or
  `sequence_subset_001`.
- `aligner_args`: extra command arguments supplied by the `epli_score` caller.

`aligner_args` is intentionally a `Cmd`, not open-ended Julia keywords. This
keeps EPLI options separate from command-line options for the external aligner.
Wrappers must accept `run_label` and `aligner_args`, even when callers use the
default empty command.

## Optional JLL Aligners

Iduna also provides unexported wrappers for FAMSA, Kalign, MAFFT, Clustal
Omega, and MUSCLE through Julia package extensions. These wrappers are
available only after loading the matching JLL package.

All bundled aligner wrappers return aligned FASTA records in the same order as
the input FASTA. This keeps EPLI's reference row stable across aligners.
Wrappers that reorder aligner output use MIToS FASTA parsing and writing, so
input and aligned output sequences should use the MIToS residue alphabet.

For MAFFT:

```julia
using Iduna
using MAFFT_jll

result = Iduna.EPLI.epli_score(
    "sequences.fasta",
    "mafft_epli",
    Iduna.EPLI.mafft_aligner,
    aligner_args = `--thread 4 --localpair --maxiterate 1000`,
)
```

For FAMSA:

```julia
using Iduna
using FAMSA_jll

result = Iduna.EPLI.epli_score(
    "sequences.fasta",
    "famsa_epli",
    Iduna.EPLI.famsa_aligner,
    aligner_args = `-t 4`,
)
```

For Kalign:

```julia
using Iduna
using kalign_jll

result = Iduna.EPLI.epli_score(
    "sequences.fasta",
    "kalign_epli",
    Iduna.EPLI.kalign_aligner,
    aligner_args = `-n 4`,
)
```

The Kalign wrapper fixes FASTA output with `--format fasta`. It does not force
`--type protein`, because Kalign rejects DNA-like protein alphabets such as
`AAAA` before alignment when that flag is set. Pass `--type` in `aligner_args`
only when you want Kalign to validate a specific sequence type.

For Clustal Omega:

```julia
using Iduna
using ClustalO_jll

result = Iduna.EPLI.epli_score(
    "sequences.fasta",
    "clustalo_epli",
    Iduna.EPLI.clustalo_aligner,
    aligner_args = `--threads=4 --auto`,
)
```

For MUSCLE:

```julia
using Iduna
using MUSCLE_jll

result = Iduna.EPLI.epli_score(
    "sequences.fasta",
    "muscle_epli",
    Iduna.EPLI.muscle_aligner,
)
```

Use the qualified names `Iduna.EPLI.famsa_aligner`,
`Iduna.EPLI.kalign_aligner`, `Iduna.EPLI.mafft_aligner`,
`Iduna.EPLI.clustalo_aligner`, and `Iduna.EPLI.muscle_aligner`; they are
intentionally not exported.

## Alternative Scores

By default, `hhsuite_identity_score` counts how many positions matched and how many
could be compared. `comparable_positions_normalization` turns those counts into a
percentage. Three matches out of four give a sample score of 75.

```jldoctest
using Iduna.EPLI

counts = IdentityCounts(3, 4)
(raw_score(counts), comparable_positions_normalization(counts).normalized_score)

# output

(3.0, 75.0)
```

### Why a sample can have a score of zero

Sometimes the reference row contains only gaps in the part being compared. There
are no positions to count, so the usual division would be `0 / 0`. Iduna uses zero
for this sample and includes it in the median. You can tell this case apart from
a sample where every position differed by looking at `result.scores_path`.

| Counts | Meaning | `no_comparable_positions` in `scores.csv` |
| --- | --- | --- |
| `IdentityCounts(0, 0)` | No positions could be compared | `true` |
| `IdentityCounts(0, 4)` | Four positions were compared and none matched | `false` |
| No counts supplied | The scoring function reported only a number | Empty (read as `missing`) |

The summary records how many samples had no positions to compare in
`no_comparable_samples` and how many came without counts in
`samples_without_identity_counts`. Incomplete or malformed HHsuite output raises
an error.

### Choose the units of the median

The default percentage calculation needs counts. If you already have a number
in the units you want, choose `normalization_fn=no_normalization`. For example,
a probability of `0.8` then enters the median as `0.8`. You can also use this
option to keep a tool's original score units.

To express an HHalign profile score as a percentage of the reference alignment's
own score, use the following settings.

```julia
using Iduna
using Iduna.EPLI

result = epli_score(
    "sequences.fasta",
    "epli_work",
    Iduna.EPLI.prographmsa_aligner;
    score_fn = hhsuite_profile_score,
    normalization_fn = self_reference_normalization,
)
```

Iduna compares the full reference alignment with itself once. It divides each
sample's raw score by that reference score and multiplies by 100. The divisor
must be nonzero. Negative scores and percentages above 100 are allowed.

## Write a Custom Scoring Function

Use `score_fn` to change what you measure and `normalization_fn` to choose how
each measurement enters the median.

| What your function returns | What to use for `normalization_fn` |
| --- | --- |
| `IdentityCounts(matched, comparable)` | `comparable_positions_normalization` (the default) for a percentage |
| A number such as `0.8` | `no_normalization` to keep its units |
| A number to compare with the reference's own score | `self_reference_normalization` |

`IdentityCounts` accepts whole numbers with `0 ≤ matched ≤ comparable`.
`raw_score(counts)` returns the number of matches as a `Float64`. All scores and
any supplied divisors must convert to finite `Float64` values.

### Example using saved probabilities

Suppose you have a probability for each sample from an earlier run and want the
median on the original 0 to 1 scale. A value of `80` could mean someone saved a
percentage by mistake. Check the range when reading each value so that the run
stops if the units are wrong.

Iduna passes two aligned FASTA paths to your function, first the reference and
then the sample. It also passes two keywords, even if your function ignores them.

- `label` identifies the comparison, for example `"sequence_subset_001"` or
  `"reference_self"`. Use it to look up a saved value or name a log file.
- `logs_dir` tells you where to write optional logs. For `epli_score`, this is
  `joinpath(workdir, "logs", "hhalign")`. Skip file output when it is `nothing`.

This example uses one saved value so you can try the function without any files.

```jldoctest
saved = Dict("sequence_subset_001" => 0.8)

function saved_probability(reference_path, sample_path; logs_dir, label)
    p = saved[label]
    0 <= p <= 1 || throw(ArgumentError("Probability outside [0, 1] for $label"))
    return p
end

saved_probability("full.fasta", "sample.fasta";
    logs_dir = nothing, label = "sequence_subset_001")

# output

0.8
```

Pass `score_fn=saved_probability` and `normalization_fn=no_normalization` to
`epli_score`. Use values for the same input and samples, with an entry for each
label. If Iduna processes samples in parallel, keep the lookup table read-only.

### Include extra information

The built-in HHsuite functions include tool output automatically. To keep extra
information alongside a number, return a `RawScore`. For counts, use the same
`diagnostics` keyword on `IdentityCounts`.

```jldoctest
using Iduna.EPLI

score = RawScore(-2.0; diagnostics = (; e_value = 1e-6, run_id = "trial"))
(raw_score(score), score.diagnostics.run_id)

# output

(-2.0, "trial")
```

Iduna copies `hhalign_score`, `probability` and `e_value` by name into
`joinpath(workdir, "scores.csv")`. You can choose other names, such as
`run_id`, for information that only your normalizer needs. Those fields stay on
the object. Diagnostics can be missing or non-finite. They do not change the
raw value or supply identity counts.

### Write a normalization function

If a report uses fractions between 0 and 1, you can reuse Iduna's percentage
calculation and divide by 100. This keeps the same rule for zero comparisons.

```jldoctest
using Iduna.EPLI

function identity_fraction(score; reference_score = nothing)
    percent = comparable_positions_normalization(score)
    return percent.normalized_score / 100
end

identity_fraction(IdentityCounts(3, 4))

# output

0.75
```

Pass `normalization_fn=identity_fraction` to `epli_score`. The number you return
enters the median. To record a divisor as well, return a named tuple using the
CSV field names, for example `(; normalized_score = 0.75, normalization_score = 4)`.
If you omit `normalization_score`, its cell is empty.

Your function receives the original return value of `score_fn`. The keyword
`reference_score` is normally `nothing`. Set `compute_reference_self_score=true`
to have Iduna call `score_fn` once with the reference path twice and pass that
result to your function. Iduna does this automatically for
`self_reference_normalization`.

### Use your own Julia type

For a score that needs its own fields or validation rules, define a subtype of
`Iduna.EPLI.ScoreResult`. You choose the field names. Iduna reads the object
through methods with these fixed names.

| Method | When to implement it |
| --- | --- |
| [`Iduna.EPLI.raw_score`](@ref Iduna.EPLI.raw_score) | Required. Return the number before normalization. |
| [`Iduna.EPLI.identity_counts`](@ref Iduna.EPLI.identity_counts) | Return `IdentityCounts` if available. The default is `nothing`. |
| [`Iduna.EPLI.score_diagnostics`](@ref Iduna.EPLI.score_diagnostics) | Return optional tool output. The default is an empty named tuple. |

Iduna checks each score and its counts before calling the normalizer, including
the reference self score. Invalid results stop the run before Iduna writes the
tables.

## [EPLI for ThorAxe Seed Selection](@id epli-seeds)

The full `iduna` pipeline can choose among starting alignments that ThorAxe
generated at different percent identity thresholds. With `pid_sample_count=0`,
it keeps every eligible alignment and skips EPLI. If `pipeline_result` came
from `iduna` or `load_result`, you can display the first seed's score like this
when at least one seed is available.

```julia
seed = first(pipeline_result.thoraxe_msa.seeds)
if seed.epli === nothing
    println("EPLI unavailable (", something(seed.epli_reason, :not_recorded), ")")
else
    println(epli_value(seed))
end
```

`seed.epli_reason` can tell you why a value is absent. Sampling was disabled
(`:sampling_disabled`), the candidate was ineligible (`:ineligible`), or the
saved result had no score on record (`:not_recorded`). The reason itself can
also be `nothing`. An empty EPLI cell in CSV or `null` in JSON means the score is
unavailable. A measured zero is stored as a number.

## Function Reference

```@docs
Iduna.EPLI.epli_score
Iduna.EPLI.hhsuite_identity_score
Iduna.EPLI.hhsuite_profile_score
Iduna.EPLI.comparable_positions_normalization
Iduna.EPLI.self_reference_normalization
Iduna.EPLI.no_normalization
Iduna.EPLI.prographmsa_aligner
```
