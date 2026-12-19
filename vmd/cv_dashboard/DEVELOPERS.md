# The Colvars Dashboard: notes for developers

## Design

The Dashboard follows the principles of Diego Gomes's plugins DihedralView and DynNetView:

- **One package, scriptable.** `cv_dashboard` opens the window; `cvdash`, its options
  and subcommands do everything the window does.
- **Science without Tk.** `config.tcl`, `core.tcl`, `stats.tcl`,
  `traj.tcl`, `viz3d.tcl`, `export.tcl`, `session.tcl`, `prefs.tcl` and `llm.tcl` never
  use Tk; the window's modules are loaded only when it opens. Everything but
  the window is tested in `vmd -dispdev text`, the 3D overlay included.
- **Changed whole, or not at all.** A change of the configuration (an edit,
  a file, a paste, a change of units, another molecule, a session) is
  applied completely, or the module is built again as it was and the
  module's error is raised. If part of the previous configuration cannot be
  built again (a file that has gone), that part is never dropped: it stays in
  the configuration, shown greyed as *not built* with the module's reason,
  and is tried again after every later change. The series are computed by a
  job and published whole when it ends; a cancelled or failed job, or one
  made obsolete by a change of the configuration, leaves the previous series.
  Nothing of the configuration or the series changes while a movie is made.
- **Never trust what is read.** Sessions, preferences and colvars.traj files
  are parsed as data and every value is checked; nothing is evaluated. A
  session may not expand beyond 400 MB when decompressed. Values that are
  not numbers (a colvar the module cannot compute, `nan` in a colvars.traj
  file) are kept as missing values: statistics, correlations and plots leave
  them out, instead of failing or counting them as 0.
- **VMD state is borrowed, not taken.** Every `atomselect` is deleted, also
  on errors; the dashboard deletes only its own graphics and
  representations; the view of every molecule is kept when the module reads
  its configuration again; the biases' `apply_force` is restored after the
  forces of one bias are drawn; atom coordinates are restored after *Animate
  colvar*.
- **Responsive.** The series are computed, and export runs, about 50 ms at
  a time; the tables and plot markers that follow the trajectory are
  refreshed at most every 120 ms. The autocorrelation behind τ is computed,
  in Tcl, by direct sums for its first lags and by an FFT for long windows
  (the same sums to rounding: 10,000 frames of a slowly decorrelating series
  in 0.1 s instead of 0.8 s), or by the compiled backend (1 ms); its sums
  are kept with the series, so the table, the autocorrelation plot and
  export compute them once.
  Hovering over the 2D plot looks only at the points near the pointer.
  Trajectories of 100 to 10,000 frames are the target: constant costs count as
  much as scaling (measure with `tests/profile_scaling.tcl`). The tables take
  the values of a frame from the series when they have it, without updating the
  module; bursts of events make one redraw; 3D arrows that take more than 50 ms
  to draw wait for VMD to stay on a frame.
- **The compiled backend is optional: slower without it, never wrong with it.**
  It is a Tcl package of its own, `cvdash_native`, built with VMD's plugins
  (`Makefile`, target `dynlibs`) and installed in `plugins/<ARCH>/tcl`, as
  the dashboard itself is the same on every platform (`plugins/noarch/tcl`).
  For development, a library built by hand in `native/` (`CMakeLists.txt`) is
  used first. Each of its functions has a Tcl equivalent giving the same
  numbers. The dashboard asks for exactly the version it knows
  (`Stats::native_version`; increase it when a function changes), and tests
  the library when it loads it; `cvdash info` says why it is not used.

And, as in the original dashboard, **the module interprets the
configuration, the dashboard does not.** It only splits the text into its
top-level pieces (keywords, and the blocks of colvars and biases), so that
each object keeps the text it was written with and can be edited, replaced or
removed on its own. Choices specific to Colvars:

- **The dashboard keeps the text.** Each colvar and bias keeps its block as
  written, comments and all; the whole configuration is the top-level lines
  followed by the blocks. What the console changes with `cv` is adopted
  (objects made there get the module's text, those deleted there are
  dropped).
- **Rebuilding is how a change is undone.** Replacing a colvar rebuilds the
  module from the text (`cv reset`, then the whole configuration), so that
  the biases acting on it are made again. Adding objects without replacing
  any is applied incrementally, and keeps the state of existing biases.
- **Stable names.** Unnamed biases get the name the module would give them
  (`harmonic1` …) written into their text, so that a rebuild never renames
  a bias.
- **Numbers the module can read.** Atom numbers are VMD atom indices + 1, as
  the module's VMD interface reads them (not PDB serial numbers).
- **No long lines.** Colvars prints its configuration, and VMD's message buffer
  is 8 kB: a longer line crashes VMD with Colvars versions before 2026-11-28.
  Long atom lists are written on several lines, and the reference positions of
  automatic colvars in a file when they are too long.
- **File names that stay valid.** The module reads relative file names
  (`refPositionsFile ref.pdb`) from VMD's working folder, and the dashboard
  builds the configuration again later, from wherever VMD is then. So a
  relative name of an existing file is written as an absolute one when the
  configuration is applied (a loaded file: relative to its folder; the editor
  and the console: to the working folder).
- **Imported series are data, not colvars.** A colvars.traj file becomes
  columns matched to the frames (the old dashboard made scripted colvars of
  them): they are plotted, compared and exported with the colvars, but have
  no atoms or gradients and take no biases.
- **The AI assistant only proposes.** Its reply goes to the editor, after
  automatic checks and a test load (`Core::try_config`, whose objects never
  enter the dashboard's configuration); the user applies it. API keys are kept
  in memory only.

## Files

- `cv_dashboard.tcl`: the package, and the commands `cv_dashboard` (opens the window) and `cvdash`
  (scripting)
- without Tk, in `lib/`:
  - `config.tcl`: configuration text: blocks, names, special comments, templates, automatic colvars
  - `core.tcl`: the module: attach, apply (all or nothing), sync with the console, units, series
  - `stats.tcl`, `traj.tcl`: statistics; colvars.traj files
  - `viz3d.tcl`: atoms, gradients, forces, rotations and maps in the 3D window
  - `export.tcl`, `session.tcl`, `prefs.tcl`: exported files, sessions, preferences
  - `llm.tcl`: AI assistant: requests, prompt, context, checks of the replies
- with Tk, loaded when the window opens, in `lib/`:
  - `gui.tcl`, `gui_io.tcl`, `gui_opts.tcl`: main window, dialogs, plot options
  - `plots.tcl`, `plotlib.tcl`, `colormaps.tcl`: the six plots
  - `editor.tcl`, `llm_gui.tcl`: the editor; the assistant's panel and settings
  - `figures.tcl`, `movie.tcl`: figures and movies
  - `fonts.tcl`, `theme.tcl`, `tooltip.tcl`, `icons.tcl`: appearance
- `templates/`: templates of the editor, instructions and examples given to the language model
- `icons/`: drawn by `make_icons.py` (needs Pillow)
- `native/`: source of the optional compiled backend
- `tests/`: see `tests/README.md`
