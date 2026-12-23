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

You can also use `epli_value(seed)` to read the score of a **seed MSA**, a
starting alignment that `iduna` keeps from ThorAxe. Set `pid_sample_count=0` in
`iduna` to skip scoring. The seed MSA then has no score, so `seed.epli` is
`nothing` and `epli_value(seed)` raises `ArgumentError`. When displaying results,
you can [check for an absent score](@ref epli-seeds) first.

### Find the output files

Running `epli_score` as in the [Quick Example](@ref) writes two tables and the
full alignment under `workdir`. These fields give the location of each file.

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

By default, `hhsuite_identity_score` counts matches and **comparable positions**.
A comparable position is a residue in the first reference sequence shown in the
HHalign comparison. Iduna skips gaps and counts each distinct position once.
A `|` at any occurrence of that position marks a match.

The default `normalization=:comparable_positions` in `epli_score` gives the
percentage of comparable positions that matched. For example, three matches
out of four give a sample score of 75.

### Why a sample can have a score of zero

Sometimes the reference row contains only gaps in the part being compared. There
are no positions to count, so the usual division would be `0 / 0`. Iduna uses zero
for this sample and includes it in the median. You can tell this case apart from
a sample where every position differed by looking at `result.scores_path`.

| Counts | Meaning | `no_comparable_positions` in `scores.csv` |
| --- | --- | --- |
| `IdentityCounts(0, 0)` | No positions could be compared | `true` |
| `IdentityCounts(0, 4)` | Four positions were compared and none matched | `false` |
| No counts supplied | The number of positions is unknown | Empty (read as `missing`) |

For example, `hhsuite_profile_score` reports a profile score without identity
counts. A function that returns just a number, such as a saved probability,
also leaves the count fields empty. In both cases, choose a normalization that
does not require counts.

The summary records how many samples had no positions to compare in
`no_comparable_samples` and how many came without counts in
`samples_without_identity_counts`. Missing or malformed alignment rows raise an
error. If an optional diagnostic cannot be parsed, its cell is empty.

### Choose how each value enters the median

Use the `normalization` keyword of `epli_score` to choose a built-in option or
supply your own function. If you already have the value you want, choose
`:none`. Iduna uses the validated raw value directly and leaves the divisor
empty in `scores.csv`. For example, a probability of `0.8` enters the median as
`0.8`. For `IdentityCounts(3, 4)`, the raw value is the number of matches, `3.0`.

| `normalization` | What enters the median | Example |
| --- | --- | --- |
| `:none` | The raw value | 12 stays 12 |
| `:comparable_positions` (default) | Percentage of positions that matched | 3 matches out of 4 give 75 |
| `:self_reference` | Percentage of the reference's own score | 15 relative to 10 gives 150 |

For a built-in option, `result.normalization_function` and the corresponding
column in `summary.csv` record the option name without the colon, such as `none`.

Dividing one position count by another cancels the units. Dividing a score in
bits by a position count gives bits per position. For other calculations, see
[Write a normalization function](@ref).

For example, to express each HHalign profile score relative to the reference
alignment's own score, use `:self_reference`.

```julia
using Iduna
using Iduna.EPLI

result = epli_score(
    "sequences.fasta",
    "epli_work",
    Iduna.EPLI.prographmsa_aligner;
    score_fn = hhsuite_profile_score,
    normalization = :self_reference,
)
```

Iduna compares the full reference alignment with itself once. It divides each
sample's raw score by that nonzero reference score and multiplies by 100. A
sample can exceed the reference score or have the opposite sign. With a reference
score of 10, samples of 15 and −2 give 150% and −20%. Iduna keeps these values.
Only the percentage of matched positions is guaranteed to fall between 0 and 100.

## Write a Custom Scoring Function

Your `score_fn` can return a real number, an `IdentityCounts` or a `RawScore`.
Use `raw_score` to read the value before normalization from any of the three.

```jldoctest
using Iduna.EPLI

let counts = IdentityCounts(3, 4)
    score = RawScore(12; counts)
    (raw_score(0.8), raw_score(counts), raw_score(score))
end

# output

(0.8, 3.0, 12.0)
```

For the `RawScore` above, `normalization=:none` uses the raw value, `12.0`.
The default `:comparable_positions` uses the attached counts, so the value
that enters the median is `75.0` (three matches out of four).

`IdentityCounts` checks that both counts are whole numbers that fit in an `Int`
and satisfy `0 ≤ matched ≤ comparable`. `RawScore` checks that the value converts
to a finite `Float64`. Both constructors reject invalid values immediately.
For example, `IdentityCounts(5, 4)` and `RawScore(Inf)` raise `ArgumentError`.

Iduna applies the same finite-value check to plain numbers returned by `score_fn`,
including the reference self score, before calling the normalizer. Normalized
values and any supplied divisors must also convert to finite `Float64` values.
Invalid results stop the run before Iduna writes the score tables.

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

Pass the saved values to a function that creates the callback. Each callback
keeps its own lookup table. This example needs only one value and no files.

```jldoctest
function probability_lookup(saved)
    function saved_probability(reference_path, sample_path; logs_dir, label)
        p = saved[label]
        0 <= p <= 1 || throw(ArgumentError("Probability outside [0, 1] for $label"))
        return p
    end
    return saved_probability
end

let score_fn = probability_lookup(Dict("sequence_subset_001" => 0.8))
    score_fn("full.fasta", "sample.fasta";
        logs_dir = nothing, label = "sequence_subset_001")
end

# output

0.8
```

Pass `score_fn=probability_lookup(saved_values)` and `normalization=:none` to
`epli_score`. Use values for the same input and samples, with an entry for each
label. If Iduna processes samples in parallel, keep the lookup table read-only.

### Include extra information

The built-in HHsuite functions include tool output automatically. To keep extra
information alongside a number, return a `RawScore`. For counts, use the same
`diagnostics` keyword on `IdentityCounts`.

```jldoctest
using Iduna.EPLI

let score = RawScore(-2.0; diagnostics = (; e_value = 1e-6, run_id = "trial"))
    (raw_score(score), score.diagnostics.run_id)
end

# output

(-2.0, "trial")
```

Iduna copies `hhalign_score`, `probability` and `e_value` by name into
`joinpath(workdir, "scores.csv")`. You can choose other names, such as
`run_id`, for information that only your normalizer needs. Those fields stay on
the object. Diagnostics can be missing or non-finite. They do not change the
raw value or supply identity counts.

You can also put your own Julia object in `diagnostics`. A custom normalizer
receives the original score and can read the extra fields directly.

```jldoctest
using Iduna.EPLI

struct RunInfo
    run_id::String
end

let info = RunInfo("trial")
    score = RawScore(12; counts = IdentityCounts(3, 4), diagnostics = info)
    (raw_score(score), score.counts.matched_positions, score.diagnostics.run_id)
end

# output

(12.0, 3, "trial")
```

Keep shared diagnostic data read-only when processing samples in parallel.

### Write a normalization function

Suppose your `score_fn` returns percentages and your report needs fractions.
Use `raw_score` to read the percentage from a number or a `RawScore`.

```jldoctest
using Iduna.EPLI

function as_fraction(score; reference_score = nothing)
    return raw_score(score) / 100
end

(as_fraction(75), as_fraction(RawScore(75)))

# output

(0.75, 0.75)
```

Pass `normalization=as_fraction` to `epli_score`. The number you return
enters the median. To record a divisor as well, return a named tuple using the
CSV field names, for example `(; normalized_score = 0.75, normalization_score = 100)`.
If you omit `normalization_score`, its cell is empty.

Your function receives the original return value of `score_fn`. The keyword
`reference_score` is normally `nothing`. Set `compute_reference_self_score=true`
to have Iduna call `score_fn` once with the reference path twice and pass that
result to your function. Iduna does this automatically for
`normalization=:self_reference`.

## [EPLI for ThorAxe Seed Selection](@id epli-seeds)

The full `iduna` pipeline can choose among starting alignments that ThorAxe
generated at different percent identity thresholds. With `pid_sample_count=0`,
it keeps every eligible seed MSA and skips EPLI. If `pipeline_result` came from
`iduna` or `load_result` and contains at least one seed MSA, you can display the
score of the first one as follows.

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

In `candidate_summary.csv`, write `pid_sample_count` as a nonnegative integer.
If `selection_mode` is also present, `all_candidates` requires zero and
`sampled_selection` requires a positive count.

## Function Reference

```@docs
Iduna.EPLI.epli_score
Iduna.EPLI.hhsuite_identity_score
Iduna.EPLI.hhsuite_profile_score
Iduna.EPLI.prographmsa_aligner
```
