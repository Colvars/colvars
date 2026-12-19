When using the Dashboard, please cite the reference article:

J. Hénin, Laura J. S. Lopes, G. Fiorin, **Human learning for molecular simulations: the Collective Variables Dashboard in VMD**, J. Chem. Theo. Comput., 2022, 18, 3, 1945–1956 (https://pubs.acs.org/doi/10.1021/acs.jctc.1c01081).

# How to use the Colvars Dashboard in VMD

## Using the version included with VMD

Open the graphical interface by clicking the `Extensions/Analysis/Colvars Dashboard` menu item,
or by typing `cv_dashboard` in the VMD terminal.

Complete documentation is available here:
http://colvars.github.io/colvars-refman-vmd/colvars-refman-vmd.html#sec:dashboard

The Dashboard was rewritten in 2026 by Diego Gomes. Its window and its scripting command, `cvdash`,
replace those of the previous versions; the menu item and the `cv_dashboard` command are the same.

## AI assistant

The editor can generate configurations from a plain-language description, using
a large language model (Anthropic, OpenAI, Google AI Studio, Mistral, DeepSeek, any OpenAI-compatible server, or a local
model through Ollama or llama.cpp). Choose the provider and model in the settings (Settings in the toolbar, or in the editor's AI tab); type the API key there, or set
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

## Scripting (works in text mode)

```tcl
package require cv_dashboard
cvdash attach top                       ;# the module on a molecule (its config moves with it)
cvdash load run.colvars                 ;# or: cvdash config $text ?-replace {d1}?
cvdash auto protein                     ;# or: cvdash auto labels
cvdash restrain d1 ang -k 10            ;# harmonic, centred on the current values
cvdash -first 0 -last -1 -step 1 -dt 2.0
# -> molid 0 version 2025-04-18 units real colvars {d1 ang ...} biases {...} frames 1000 ...
cvdash columns                          ;# d1 ang dv[1] dv[2] dv[3] E:h1 E:total F:d1 atoms:rms ...
cvdash series d1                        ;# {frames} {values}
cvdash stats d1                         ;# n mean sd min max median tau g neff sem (circular for periodic)
cvdash value d1                         ;# at VMD's current frame
cvdash text d1                          ;# its text, as written; cvdash text: the whole configuration
cvdash units gromacs                    ;# the configuration read again in other units
cvdash traj save run.colvars.traj       ;# cvdash traj load a.traj b.traj ?-stride n -skip k?
cvdash view targets {d1 ang} {h1}; cvdash view atoms on; cvdash view grads on
cvdash focus d1
cvdash export results -prefix run1      ;# config, series, stats, histograms, colvars.traj, metadata
cvdash session save my.cvdash           ;# cvdash session load my.cvdash
cvdash figures figs -plots {timeline dist pair} -formats {pdf png} -3d 1 -letters 1 -sheet 1
cvdash movie cv.mp4 -plots {timeline pair} -3d 1 -step 5
```

Every command checks its arguments before anything changes and names what
is wrong; a failed change leaves the configuration and the series as they
were. If the window is open, it shows the changes.

## Notes and limits

- Rebuilding the module (editing a colvar, changing units, another molecule)
  starts every bias afresh: the state of history-dependent biases
  (metadynamics hills, ABF samples) loaded into the module is lost. Adding
  colvars and biases does not rebuild.
- Computing the series calls `cv update` at each frame, as the original
  dashboard did; a history-dependent bias accumulates as it would in a
  simulation.
- Scripted colvars need their Tcl procedures defined before the
  configuration is applied.
- The snapshot renderer of some VMD 2 builds renders black in scripts; the
  internal Tachyon renderer works everywhere.
- Correlations of the components of a unit quaternion are those of numbers,
  not of rotations.
- VMD's 3D window only uses the dashboard's keys (arrows, Home, End, A) if this is chosen in the 3D menu.

## Updating the Dashboard manually

The plugin can be updated manually to access recent features that are not yet included in official
releases of VMD.

The Dashboard needs VMD 2 (or a late alpha version of VMD 1.9.4), with Tcl/Tk 8.6.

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

### Optional programs and compiled backend

Figures in formats other than EPS need Ghostscript, and movies need ffmpeg.

Autocorrelations, plot lines and running means are computed in Tcl, or much faster by a small C++
extension of Tcl, with the same results. It is built with VMD's plugins, as the package `cvdash_native`
(`plugins/<ARCH>/tcl/cvdash_native1.0`). To build it by hand, with CMake and the headers and stubs library
of Tcl 8.6 (e.g. the package `tcl8.6-dev`):
```
cmake -S native -B native/build && cmake --build native/build
```
before installing the Dashboard with `Makefile.local`. `cvdash info` says whether it is used and, if not, why.
`CVDASH_NATIVE=0` in the environment turns it off.

See `DEVELOPERS.md` for the design of the code and its tests.
