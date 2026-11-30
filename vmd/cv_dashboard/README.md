When using the Dashboard, please cite the reference article:

J. Hénin, Laura J. S. Lopes, G. Fiorin, **Human learning for molecular simulations: the Collective Variables Dashboard in VMD**, J. Chem. Theo. Comput., 2022, 18, 3, 1945–1956 (https://pubs.acs.org/doi/10.1021/acs.jctc.1c01081).

# How to use the Colvars Dashboard in VMD

## Using the version included with VMD 1.9.4 alpha or later

Open the graphical interface by clicking the `Extensions/Analysis/Colvars Dashboard` menu item,
or by typing `cv_dashboard` in the VMD terminal.

Complete documentation is available here:
http://colvars.github.io/colvars-refman-vmd/colvars-refman-vmd.html#sec:dashboard

## AI assistant

The colvar and bias editors can generate configurations from a plain-language description, using
a large language model (Anthropic, OpenAI, Google AI Studio, Mistral, DeepSeek, any OpenAI-compatible server, or a local
model through Ollama or llama.cpp). Choose the provider and model in the AI assistant tab; type the API key there, or set
it in the provider's environment variable (`ANTHROPIC_API_KEY`, `OPENAI_API_KEY`, `GEMINI_API_KEY`, `MISTRAL_API_KEY`, `DEEPSEEK_API_KEY`). Online providers require the `curl` program; local
servers (`http://` addresses) also work without it.
When the Dashboard starts, the first provider that answers is selected: a local Ollama or llama.cpp
server (`llama-server`, port 8080), or an online provider whose key is set in its own environment
variable (`ANTHROPIC_API_KEY`, `OPENAI_API_KEY`, `GEMINI_API_KEY`, `MISTRAL_API_KEY`, `DEEPSEEK_API_KEY`).
To choose which providers are tried, in which order, and with which models, set
`COLVARS_AI_PROVIDERS` to a comma-separated list of provider names (`anthropic`, `openai`, `google`,
`mistral`, `deepseek`, `ollama`, `llamacpp`), each optionally followed by a colon and a model name,
e.g. `export COLVARS_AI_PROVIDERS="ollama:qwen3:8b, anthropic:claude-opus-5-5"`.
With Ollama, use the "Ollama (local)" preset: it sets a context window large enough for the requests
(up to the "Max context" setting), whereas the server's default is often too small.
With llama.cpp, set the context size when starting the server, e.g. `llama-server -m model.gguf -c 16384`.
A summary of the loaded molecule and the current configuration is sent with each request.
The generated text replaces the editor contents and must be reviewed before pressing Apply.
The instructions given to the model are in `templates/llm_prompt.txt`; "Show prompt" displays
the last request in full, as sent to the model.
See http://colvars.github.io/colvars-refman-vmd/colvars-refman-vmd.html#sec:dashboard_ai_assistant

## Updating the Dashboard manually

The plugin can be updated manually to access recent features that are not yet included in official
releases of VMD.

**Using VMD 1.9.3 (released in 2016) is not recommended**.
as of 2021, VMD 1.9.4 "alpha" releases are the de facto current versions.

First, download the Colvars tree from https://github.com/Colvars/colvars/archive/master.zip
or clone the git repository.
Navigate to the `vmd/cv_dashboard` subdirectory.

### On a Unix-like system with GNU make

Edit the `DESTINATION` variable in Makefile.local with the path where VMD is installed,
and run `make -f Makefile.local install`
(`Makefile` is used within the VMD plugin distribution, by VMD's own build script, which is why we use
`Makefile.local`).
Then start VMD and open the interface using `Extensions/Analysis/Colvars Dashboard`.


### On Windows or if GNU make is not available
Find the path where VMD is installed
(by default: `C:\Program Files\University of Illinois\VMD`)
and replace the contents of `plugins/noarch/tcl/cv_dashboard1.x` with those of `vmd/cv_dashboard`
from the Colvars tree.
