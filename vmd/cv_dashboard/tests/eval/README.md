# Evaluation of the Dashboard's AI assistant

Measures how well language models write Colvars configurations through the AI assistant
of the Dashboard, on a fixed set of requests (`cases.tcl`). Used to compare models and to
check that changes to the prompt, the examples or the automatic checks actually help.
Runs take several minutes per model, and results vary between runs: this is not part of
the regular tests.

Requirements: VMD with a display (use `xvfb-run` without one), a local Ollama server with
the models to evaluate, `tclsh` for the summary.

```
./run_eval.sh                 # both systems
./run_eval.sh gabaa           # one system
COLVARS_EVAL_MODELS=qwen2.5-coder:3b,qwen2.5-coder:7b COLVARS_EVAL_RUNS=3 ./run_eval.sh
COLVARS_EVAL_CASES='*hydration*' ./run_eval.sh gabaa
```

Variables: `COLVARS_EVAL_MODELS` (model names, separated by commas; default
`qwen2.5-coder:7b`), `COLVARS_EVAL_RUNS` (runs per case and model; default 3),
`COLVARS_EVAL_CASES` (glob pattern on case ids), `COLVARS_EVAL_OUT` (output directory;
default `eval_<date>` here), `COLVARS_EVAL_FORMAT` (`ollama`, the default, `openai` or
`anthropic`), `COLVARS_EVAL_URL` (chat endpoint; default: local Ollama server),
`COLVARS_EVAL_OPTIONS` (Ollama options added to each request, as JSON members; default
`"temperature":0,"seed":1`), `VMD`.

Other providers, e.g. Google Gemini as a reference for what large models do (the key is
taken from `GEMINI_API_KEY`, as in the Dashboard):
```
COLVARS_EVAL_FORMAT=openai \
COLVARS_EVAL_URL=https://generativelanguage.googleapis.com/v1beta/openai/chat/completions \
COLVARS_EVAL_MODELS=gemini-3.1-flash-lite ./run_eval.sh
```

With Ollama, sampling is deterministic by default, so that two evaluations differ because
of the change being measured rather than by chance; repeated runs of a case then give
mostly the same reply, and one run per case is enough for comparisons
(`COLVARS_EVAL_RUNS=1`). Users of the Dashboard get the default sampling of the model,
which this does not measure. Other providers use their default sampling.

## Test systems

- `dala`: deca-alanine (`lammps/tests/library/common/da.psf`), 104 atoms.
- `gabaa`: GABA-A receptor (`gabaa.psf`, `gabaa.dcd`, 3 frames): five protein subunits
  (segments PROA to PROE), POPC/cholesterol membrane (MEMB) centered near z = -35 A, TIP3
  water, sodium (SOD) and chloride (CLA) ions; 163601 atoms.

## Scoring

Each run starts from a reset Dashboard, sends the request (with the automatic correction
rounds of the Dashboard), and records every reply. For each run:
- `first_valid`: the first reply's configuration passes the automatic checks and loads in
  Colvars (for impossible requests: the reply has no configuration);
- `final_valid`: the same for the last reply, after the automatic corrections;
- `content_ok`: the final configuration is valid and meets all the expectations of the case
  (components, biases, option values, atoms selected; see `cases.tcl`). Selected atoms are
  compared with expected VMD selections, with an overlap of at least 80%. Placeholders
  `<<...>>` (values left for the user) count as failures, except in cases where the request
  lacks information (`missing_info`): there, asking the user without a configuration, or
  leaving placeholders for the missing values, is also correct;
- `rounds`, `seconds`: automatic correction rounds and time.

A generated configuration may crash VMD (this is how the evaluation found crashes in
Colvars and VMD): `run_eval.sh` then starts VMD again, the run in progress is recorded as
failed ("VMD crashed"), and the evaluation continues; replies are written to the run's log
as they arrive, so that the configuration that caused the crash can be found. Starting
`run_eval.sh` again with the same `COLVARS_EVAL_OUT` resumes an interrupted evaluation.

To compare evaluations, e.g. before and after a change of the instructions:
```
tclsh compare.tcl before=eval_1/results.tsv after=eval_2/results.tsv
```
With 3 runs per case, differences of one run in a case are mostly noise: look at totals
and at cases that change consistently across models.

Output, in `COLVARS_EVAL_OUT`: `results.tsv` (one line per run), `summary.txt` (per model,
per case, and most frequent failures), `logs/` (conversation, final configuration and all
replies of each run), `vmd_<system>.log`.
