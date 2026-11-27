# Colvars Dashboard tests

These tests cover the AI assistant of the Dashboard (`cv_dashboard_llm.tcl`) and the
editor features it relies on. They are not installed with the plugin.

## Without VMD

```
./run_tests.sh [tclsh]
```
runs, in a plain Tcl shell (Tcl 8.6):

- `test_json.tcl`: JSON encoder and decoder.
- `test_llm_api.tcl`: requests and responses for the three API formats (Anthropic,
  OpenAI-compatible, native Ollama), model lists, Ollama context window size, detection of
  truncated input, choice of the API key.
- `test_config_names.tcl`: names of the colvars and biases defined in a configuration.
- `test_llm_transport.tcl`: requests to a mock server (`mock_llm_server.py`, needs
  `python3`), through `curl` and through Tcl's `http` package (used without `curl`):
  replies, errors, timeout, cancellation, model lists, Ollama context window, warning
  about truncated input, choice of the provider at startup.

Each test can also be run alone, e.g. `tclsh test_json.tcl`. A test script exits with a
non-zero status if a check fails.

## In VMD

These need VMD with graphics (the Dashboard uses Tk); on a machine without a display, use
for example `xvfb-run`. They use the deca-alanine files in `lammps/tests/library/common/`
of the Colvars source tree, and load the Dashboard from this tree rather than the one
installed with VMD. Run them from this directory:

```
vmd -e vmd_test_reference.tcl
vmd -e vmd_test_editor.tcl
```

- `vmd_test_reference.tcl`: applies every example given to the model
  (`templates/llm_reference*.txt`), and checks the `# reference positions: frame N`
  comments. The OPES example is only applied if `COLVARS_TEST_OPES` is set, because Colvars
  versions without the fix for a zero restart frequency crash on it.
- `vmd_test_editor.tcl`: replacing existing objects on Apply, restoring them after an error,
  sending the error to the assistant ("Fix error"), the conversation log, with `mock_llm_server.py` as the model.
- `vmd_test_ollama.tcl` (optional, about a minute): a real request to a local Ollama server
  (model from `OLLAMA_MODEL`, default `qwen2.5-coder:14b`). Its last checks depend on the
  quality of the model's reply.
- `vmd_test_llamacpp.tcl` (optional, about a minute): the same with a llama.cpp server,
  started beforehand with a large enough context (`llama-server -m model.gguf -c 16384`);
  the chat endpoint is taken from `LLAMACPP_URL` (default `http://localhost:8080/v1/chat/completions`).

Each script ends with a line `<test>: N checks, M failures`; failed checks start with `FAIL`.

## Evaluation of language models

`eval/` holds a separate evaluation of the AI assistant with local models (requests on
deca-alanine and on a membrane protein system, scored automatically): see `eval/README.md`.
It needs an Ollama server and takes several minutes per model.
