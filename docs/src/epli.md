# EPLI Score

EPLI (Estimated Profile-Level Identities) measures how stable a multiple sequence
alignment (MSA) is when some input sequences are left out.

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

value = epli_value(result)
(result.n_samples, isfinite(value), isfile(result.summary_path))

# output

[ Info: EPLI alignment reuse disabled: no aligner_cache_id was supplied.
(45, true, true)
```

The example uses a temporary directory. Iduna reports that it will rebuild
the alignments because this run has no `aligner_cache_id`.

### Read the score

Iduna compares each sample alignment with the full alignment. With the default
settings, a higher percentage means closer agreement. Iduna stores the median
of the sample scores in `result.epli` as an `EPLIScore`. Use
`epli_value(result)` to get a number (`Float64`) for calculations.
For a [ThorAxe seed alignment](@ref epli-seeds), the score can be absent.

### Find the output files

The [Quick Example](@ref) writes these files under `workdir`.

| Result field | File | Contents |
| --- | --- | --- |
| `result.summary_path` | `summary.csv` | The run settings and final EPLI |
| `result.scores_path` | `scores.csv` | One row per sample with its score |
| `result.reference_msa_fasta` | `msa/reference_msa.fasta` | The full alignment |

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

Each invocation gets a fresh temporary output path. Write the file there even
when rebuilding an existing result. Iduna validates the file before replacing
the published output. If a wrapper explicitly returns a path outside the
temporary directory, the wrapper is responsible for providing a current file
at that path. Iduna validates it in place. Returning the previous published
output as a substitute for a new file raises an error.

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

## Reusing Alignments

By default, `epli_score` runs the aligner again. To enable persistent alignment
reuse, supply a nonblank `aligner_cache_id` that identifies the callback code,
external tool build, optional dependencies and any other state that affects its
output. Change this ID when any of those inputs changes. Iduna trusts this caller
assertion; a label or function name alone does not establish provenance. The same
rule applies to the bundled aligner wrappers.

Reuse also requires known Iduna source and Julia dependency identities, matching
input sequences, arguments and run labels, and verified output contents. The
implementation record is saved in each alignment's `.iduna_cache.json` sidecar.
An unavailable identity disables reuse; computation remains available. Old
function-hash caches rebuild once a trustworthy identity is supplied. Scores are
always recomputed, and sampling and the EPLI formula are unchanged.

Source files and loaded dependencies must stay unchanged for the Julia process;
restart Julia after editing them. A fixed `sample_seed` reproduces sequence-row
subsets, but does not make a stochastic external aligner deterministic. Include
relevant tool seeds and configuration in the callback identity or its arguments.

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

In `epli_score`, `score_fn` measures each sample and `normalization` sets the
scale of the values used to calculate the median.

By default, `hhsuite_identity_score` reads the
[HHalign report (HHR)](https://github.com/soedinglab/hh-suite/wiki#hmm-hmm-pairwise-alignments).
**Comparable positions** are distinct positions in the first reference sequence
shown by HHalign. Iduna skips gaps and counts a position as a match if any
comparison row marks it with `|`. This symbol describes agreement between
profiles. The two displayed residues can differ.

For alignment files, `Iduna.ResultsValidation.load_msa` uses MIToS to read
[A3M](https://github.com/soedinglab/hh-suite/wiki#multiple-sequence-alignment-formats)
and [Stockholm](https://sonnhammer.sbc.su.se/Stockholm.html).
These files lack the HHR comparison row.

### Why a sample can have a score of zero

The default percentage is zero when no positions match or when there are no
positions to compare. Both zeros count towards the median. Check `scores.csv`
to tell them apart.

| `score_fn` result | Meaning | `no_comparable_positions` |
| --- | --- | --- |
| `IdentityCounts(0, 4)` | Four positions compared, no matches | `false` |
| `IdentityCounts(0, 0)` | No positions to compare | `true` |
| `RawScore(12)` | No counts supplied | Empty (`missing`) |

`summary.csv` reports how many samples had no positions to compare
(`no_comparable_samples`) and how many lacked counts
(`samples_without_identity_counts`). Missing or malformed alignment rows
raise an error.

### Choose how each value enters the median

In Julia, the leading colon in `:none` makes it a symbol. Pass the option
as written, for example `normalization=:none`, without quotation marks.

| `normalization` | Value used for each sample | Example |
| --- | --- | --- |
| `:comparable_positions` (default) | Percentage of comparable positions that match | 3 of 4 gives 75 |
| `:none` | Raw score, before any scaling | 12 stays 12 |
| `:self_reference` | Percentage of the reference score | 15 relative to 10 gives 150 |

The default requires `IdentityCounts`. Using it with a `RawScore` causes a
`MethodError`, which may appear inside a task error when samples run in parallel.
The other options accept either type. With `:none`, the divisor in `scores.csv`
is empty. For other scales, see [Write a normalization function](@ref).

For example, `hhsuite_profile_score` returns a `RawScore` without counts.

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

With `:self_reference`, Iduna compares the reference alignment with itself
once. The reference score must be nonzero. The percentage can be negative
or exceed 100. For built-in options, `result.normalization_function` and
`summary.csv` record the name without the colon, such as `self_reference`.

## Write a Custom Scoring Function

Iduna calls `score_fn(reference_path, sample_path; logs_dir, label)` with two
aligned FASTA paths. The keyword `label` identifies the comparison, such as
`"sequence_subset_001"` or `"reference_self"`. The keyword `logs_dir` gives a
directory for optional logs or `nothing` to skip them.

Return one of these two types. Julia checks the values when you create them.

- `IdentityCounts(matched, comparable)` takes whole numbers that fit in an `Int`
  and satisfy `0 ≤ matched ≤ comparable`. Its raw score is the number of matches.
- `RawScore(value)` uses the supplied number as the raw score. It must convert
  to a finite `Float64`, so `Inf` and `NaN` raise `ArgumentError`.

### Example using saved probabilities

Suppose you already have a probability for each sample. A Julia dictionary
(`Dict`) lets you look up a value by its label. The `let` block keeps the
dictionary local to this example, which uses one sample and needs no files.

```jldoctest
using Iduna.EPLI

let probabilities = Dict("sequence_subset_001" => 0.8)
    function saved_probability(reference_path, sample_path; logs_dir, label)
        p = probabilities[label]
        0 <= p <= 1 || throw(ArgumentError("Probability outside [0, 1] for $label"))
        return RawScore(p)
    end

    score = saved_probability("full.fasta", "sample.fasta";
        logs_dir = nothing, label = "sequence_subset_001")
    raw_score(score)
end

# output

0.8
```

To keep the 0 to 1 scale, call `epli_score` inside the same `let` block with
`score_fn=saved_probability` and `normalization=:none`. Include a value for
every sample label in your run.
Use values from the same input and samples, and leave the dictionary unchanged
while Iduna processes samples in parallel.

### Include extra information

Use `metadata` on `RawScore` or `IdentityCounts` to attach a run identifier,
tool output or other information. Here, `(; run_id = "trial")` creates a named
tuple, a collection of values you can read by name.

```jldoctest
using Iduna.EPLI

score = IdentityCounts(3, 4; metadata = (; run_id = "trial"))
(raw_score(score), score.metadata.run_id)

# output

(3.0, "trial")
```

`epli_score` saves the sample table at `joinpath(workdir, "scores.csv")`.
The result gives you this path in `result.scores_path`. Iduna copies the
`hhalign_score`, `probability` and `e_value` properties into the table when
present. For example, it reads `score.metadata.probability`. Dictionary keys
alone do not populate these columns. Missing values leave empty cells.
Metadata can include non-finite values.

Your normalization function can read any other information, such as `run_id`,
through `score.metadata`. You can also supply your own Julia object as metadata.

### Write a normalization function

If your `score_fn` returns a percentage as a `RawScore`, pass
`normalization=as_fraction` to `epli_score` to convert it to a fraction.
The function receives the original score returned by `score_fn`.

```jldoctest
using Iduna.EPLI

function as_fraction(score::RawScore; reference_score = nothing)
    return NormalizedScore(raw_score(score) / 100; divisor = 100)
end

as_fraction(RawScore(75)).value

# output

0.75
```

Return a `NormalizedScore` with the value that should enter the median.
In this example, Iduna records 0.75 in `normalized_score` and 100 in
`normalization_score` in `scores.csv`. The division happens only in
`as_fraction`. Use `NormalizedScore(value)` to leave the divisor column empty.
The constructor checks that both numbers convert to finite `Float64` values.
Invalid scores stop the run before Iduna writes the tables.

The keyword `reference_score` defaults to `nothing` for custom functions.
Set `compute_reference_self_score=true` to receive the result of calling
`score_fn` with the reference path twice.

## [EPLI for ThorAxe Seed Selection](@id epli-seeds)

A **seed MSA** is a starting alignment from ThorAxe. With `pid_sample_count=0`,
`iduna` still checks eligibility. It skips both EPLI calculation and ranking
by EPLI, so every eligible candidate becomes a seed.

Calling `epli_value(seed)` when the score is absent raises `ArgumentError`.
For a result from `iduna` or `load_result` with at least one seed, check for
`nothing` first.

```julia
seed = first(pipeline_result.thoraxe_msa.seeds)
if seed.epli === nothing
    reason = something(seed.missing_epli_reason, :not_recorded)
    println("EPLI unavailable ($reason)")
else
    println(epli_value(seed))
end
```

An absent score appears as an empty CSV cell or JSON `null`. A measured zero
is a number. The optional `missing_epli_reason` field explains an absent score.
`:sampling_disabled` means sampling was off, `:ineligible` means the candidate
failed eligibility checks, and `:not_recorded` means no reason was saved.
A seed with a score always has `missing_epli_reason === nothing`.

In `candidate_summary.csv`, use `true` or `false` for `eligible` and `selected`.
Iduna also accepts `1` and `0`. The `pid_sample_count` must be a nonnegative integer.
If `selection_mode` is present, `all_candidates` requires zero and
`sampled_selection` requires a positive count.

## Function Reference

```@docs
Iduna.EPLI.epli_score
Iduna.EPLI.hhsuite_identity_score
Iduna.EPLI.hhsuite_profile_score
Iduna.EPLI.prographmsa_aligner
```
